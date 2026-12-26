#pragma once

#include "nurbs_interval.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace laika_cpp::nurbs_implicit {

inline constexpr int degree_limit = 32;
inline constexpr double rounding = std::numeric_limits<double>::epsilon();

// ═══════════════════════════════════════════════════════════════════════════
// Bernstein polynomials
// ═══════════════════════════════════════════════════════════════════════════

/// Bernstein coefficients of a polynomial on the unit square, each within `error` of exact.
struct Bernstein {
    int m = 0; // Degree along the first parameter.
    int n = 0; // Degree along the second parameter.
    std::vector<double> c; // Coefficients, m + 1 rows of n + 1.
    double error = 0.0; // Largest error of a coefficient.

    Bernstein() = default;

    /// Zero polynomial of the given degrees.
    Bernstein(int rows, int columns)
        : m(rows),
        n(columns),
        c(static_cast<size_t>(rows + 1) * (columns + 1)) {}

    /// Return a coefficient to change.
    double& at(int i, int j) {
        return c[i * (n + 1) + j];
    }

    /// Return a coefficient.
    double at(int i, int j) const {
        return c[i * (n + 1) + j];
    }

    /// Return the largest absolute coefficient.
    double peak() const {

        double value = 0.0;

        for (double x : c)
            value = std::max(value, std::abs(x));

        return value;
    }

    /// Return the lowest and highest coefficient.
    std::array<double, 2> range() const {

        const std::pair<std::vector<double>::const_iterator, std::vector<double>::const_iterator>
            ends = std::minmax_element(c.begin(), c.end());

        return {*ends.first, *ends.second};
    }

    /// Return the degree along a direction.
    int degree(int direction) const {

        if (direction == 0)
            return m;

        return n;
    }

    /// Return the difference of the coefficient after (i, j) along a direction and the one there.
    double step(int direction, int i, int j) const {
        return at(i + (direction == 0), j + (direction == 1)) - at(i, j);
    }
};

/// Rows or columns of coefficients along one direction.
struct Lines {
    int count; // Degree along the direction.
    int lines; // Degree across it.
    int stride; // Distance between coefficients of one line.
    int step; // Distance between lines.
};

/// Return the lines of coefficients along a direction.
inline Lines lines_along(const Bernstein& f, int direction) {

    if (direction == 0)
        return {f.m, f.n, f.n + 1, 1};

    return {f.n, f.m, 1, f.n + 1};
}

/// Return Pascal's triangle up to the degree limit.
inline std::array<std::array<double, degree_limit + 1>, degree_limit + 1> pascal_triangle() {

    std::array<std::array<double, degree_limit + 1>, degree_limit + 1> table{};

    for (int i = 0; i <= degree_limit; ++i) {
        table[i][0] = 1.0;

        for (int j = 1; j <= i; ++j) {
            table[i][j] = table[i - 1][j - 1];

            if (j < i)
                table[i][j] += table[i - 1][j];
        }
    }

    return table;
}

/// Return n over k.
inline double binomial(int n, int k) {

    static const std::array<std::array<double, degree_limit + 1>, degree_limit + 1> table =
        pascal_triangle();

    return table[n][k];
}

/// Weighted sum of polynomials of one degree.
inline Bernstein sum(std::initializer_list<std::pair<double, const Bernstein*>> terms) {

    Bernstein result(terms.begin()->second->m, terms.begin()->second->n);
    double scale = 0.0;

    for (const std::pair<double, const Bernstein*>& item : terms) {
        const double weight = item.first;
        const Bernstein& term = *item.second;

        for (size_t i = 0; i < result.c.size(); ++i)
            result.c[i] += weight * term.c[i];

        result.error += std::abs(weight) * term.error;
        scale += std::abs(weight) * term.peak();
    }

    result.error += (terms.size() + 2) * rounding * scale;

    return result;
}

/// Product of two polynomials, of the summed degrees.
inline Bernstein product(const Bernstein& a, const Bernstein& b) {

    Bernstein result(a.m + b.m, a.n + b.n);
    std::vector<double> scaled(b.c.size());

    for (int k = 0; k <= b.m; ++k)
        for (int l = 0; l <= b.n; ++l)
            scaled[k * (b.n + 1) + l] = binomial(b.m, k) * binomial(b.n, l) * b.at(k, l);

    for (int i = 0; i <= a.m; ++i)
        for (int j = 0; j <= a.n; ++j) {
            const double x = binomial(a.m, i) * binomial(a.n, j) * a.at(i, j);

            for (int k = 0; k <= b.m; ++k)
                for (int l = 0; l <= b.n; ++l)
                    result.at(i + k, j + l) += x * scaled[k * (b.n + 1) + l];
        }

    for (int i = 0; i <= result.m; ++i)
        for (int j = 0; j <= result.n; ++j)
            result.at(i, j) /= binomial(result.m, i) * binomial(result.n, j);

    const double first = a.peak();
    const double second = b.peak();
    const int terms = (std::min(a.m, b.m) + 1) * (std::min(a.n, b.n) + 1);
    result.error = a.error * (second + b.error) + b.error * first +
        (terms + 8) * rounding * first * second;

    return result;
}

/// The derivative along the first (direction 0) or second parameter of the square.
inline Bernstein derivative(const Bernstein& f, int direction) {

    const int count = f.degree(direction);
    Bernstein result(std::max(f.m - (direction == 0), 0), std::max(f.n - (direction == 1), 0));
    double size = 0.0;

    for (int i = 0; count > 0 && i <= result.m; ++i)
        for (int j = 0; j <= result.n; ++j) {
            const double step = f.step(direction, i, j);
            result.at(i, j) = count * step;
            size = std::max(size, std::abs(step));
        }

    result.error = count * (2.0 * f.error + 2.0 * rounding * size);

    return result;
}

/// Cross product of the first three coordinates.
inline std::array<Bernstein, 3> cross(
    const std::array<Bernstein, 4>& a,
    const std::array<Bernstein, 4>& b
) {

    std::array<Bernstein, 3> result;

    for (int d = 0; d < 3; ++d) {
        const Bernstein first = product(a[(d + 1) % 3], b[(d + 2) % 3]);
        const Bernstein second = product(a[(d + 2) % 3], b[(d + 1) % 3]);
        result[d] = sum({{1.0, &first}, {-1.0, &second}});
    }

    return result;
}

/// The normal, times the weight cubed, of a patch in homogeneous coordinates (x w, y w, z w, w).
inline std::array<Bernstein, 3> normal(const std::array<Bernstein, 4>& h) {

    std::array<Bernstein, 4> hu;
    std::array<Bernstein, 4> hv;

    for (int d = 0; d < 4; ++d) {
        hu[d] = derivative(h[d], 0);
        hv[d] = derivative(h[d], 1);
    }

    const std::array<Bernstein, 3> tangents = cross(hu, hv);
    const std::array<Bernstein, 3> first = cross(hu, h);
    const std::array<Bernstein, 3> second = cross(h, hv);
    std::array<Bernstein, 3> result;

    for (int d = 0; d < 3; ++d) {
        const Bernstein along = product(h[3], tangents[d]);
        const Bernstein across = product(hv[3], first[d]);
        const Bernstein back = product(hu[3], second[d]);
        result[d] = sum({{1.0, &along}, {-1.0, &across}, {-1.0, &back}});
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Implicit surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// A plane, sphere, cylinder, cone or torus as the zero set of a polynomial.
struct Implicit {
    int kind = 0; // 1 plane, 2 sphere, 3 cylinder, 4 cone, 5 torus, 0 none.
    std::array<double, 3> point{}; // On the plane, the centre, on the axis, or the apex.
    std::array<double, 3> axis{}; // Unit normal or axis.
    double radius = 0.0; // Radius, half angle of a cone, or major radius of a torus.
    double minor = 0.0; // Minor radius of a torus.

    /// Return the degree of the polynomial.
    int degree() const {

        if (kind == 1)
            return 1;

        if (kind == 5)
            return 4;

        return 2;
    }
};

/// The analytic surface that samples of the surface fit within tolerance, kind 0 where none does.
Implicit recognize(const NurbsSurface& surface, double tolerance);

/// The implicit polynomial of homogeneous coordinates about `origin`, times a power of the weight.
inline Bernstein compose(
    const std::array<Bernstein, 4>& h,
    const Implicit& f,
    const std::array<double, 3>& origin
) {

    std::array<Bernstein, 3> d;

    for (int k = 0; k < 3; ++k)
        d[k] = sum({{1.0, &h[k]}, {origin[k] - f.point[k], &h[3]}});

    const Bernstein along = sum({{f.axis[0], &d[0]}, {f.axis[1], &d[1]}, {f.axis[2], &d[2]}});

    if (f.kind == 1)
        return along;

    const Bernstein x = product(d[0], d[0]);
    const Bernstein y = product(d[1], d[1]);
    const Bernstein z = product(d[2], d[2]);
    const Bernstein square = sum({{1.0, &x}, {1.0, &y}, {1.0, &z}});
    const Bernstein weight = product(h[3], h[3]);

    if (f.kind == 2)
        return sum({{1.0, &square}, {-f.radius * f.radius, &weight}});

    const Bernstein height = product(along, along);

    if (f.kind == 3)
        return sum({{1.0, &square}, {-1.0, &height}, {-f.radius * f.radius, &weight}});

    if (f.kind == 4) {
        const double cosine = std::cos(f.radius);

        return sum({{1.0, &height}, {-cosine * cosine, &square}});
    }

    const double major = f.radius * f.radius;
    const Bernstein shell = sum({{1.0, &square}, {major - f.minor * f.minor, &weight}});
    const Bernstein ring = sum({{1.0, &square}, {-1.0, &height}});
    const Bernstein first = product(shell, shell);
    const Bernstein second = product(weight, ring);

    return sum({{1.0, &first}, {-4.0 * major, &second}});
}

// ═══════════════════════════════════════════════════════════════════════════
// Subdivision
// ═══════════════════════════════════════════════════════════════════════════

/// The two halves of a polynomial cut at the middle of its first (direction 0) or second parameter.
inline void halve(
    const Bernstein& f,
    int direction,
    Bernstein& low,
    Bernstein& high
) {

    low = f;
    high = f;
    const Lines along = lines_along(f, direction);
    std::array<double, degree_limit + 1> t;

    for (int line = 0; line <= along.lines; ++line) {
        const int start = line * along.step;

        for (int i = 0; i <= along.count; ++i)
            t[i] = f.c[start + i * along.stride];

        for (int k = 0; k <= along.count; ++k) {
            const int last = along.count - k;
            low.c[start + k * along.stride] = t[0];
            high.c[start + last * along.stride] = t[last];

            for (int i = 0; i < last; ++i)
                t[i] = 0.5 * (t[i] + t[i + 1]);
        }
    }

    low.error = f.error + along.count * rounding * f.peak();
    high.error = low.error;
}

/// The polynomial on [lo, lo + share (1 - lo)] of one parameter, again on [0, 1].
inline Bernstein part(
    const Bernstein& f,
    int direction,
    double lo,
    double share
) {

    Bernstein result = f;
    const Lines along = lines_along(f, direction);
    std::array<double, degree_limit + 1> t{};

    for (int line = 0; line <= along.lines; ++line) {
        const int start = line * along.step;

        for (int i = 0; i <= along.count; ++i)
            t[i] = f.c[start + i * along.stride];

        for (int k = 1; k <= along.count; ++k)
            for (int i = 0; i + k <= along.count; ++i)
                t[i] += lo * (t[i + 1] - t[i]);

        result.c[start] = t[0];

        for (int k = 1; k <= along.count; ++k) {
            for (int i = 0; i + k <= along.count; ++i)
                t[i] += share * (t[i + 1] - t[i]);

            result.c[start + k * along.stride] = t[0];
        }
    }

    result.error = f.error + 6 * along.count * rounding * f.peak();

    return result;
}

/// Return the value at t of the polynomial with the first coefficients of the row.
inline double row_value(std::array<double, degree_limit + 1>& row, int degree, double t) {

    for (int k = degree; k > 0; --k)
        for (int i = 0; i < k; ++i)
            row[i] += t * (row[i + 1] - row[i]);

    return row[0];
}

/// An enclosure of the polynomial where its parameters lie in s and t, taken within the square.
inline nurbs_interval::Interval value(
    const Bernstein& f,
    nurbs_interval::Interval s,
    nurbs_interval::Interval t
) {

    const std::array<double, 4> box = {
        std::clamp(s.lo, 0.0, 1.0),
        std::clamp(s.hi, 0.0, 1.0),
        std::clamp(t.lo, 0.0, 1.0),
        std::clamp(t.hi, 0.0, 1.0)
    };
    const double x = std::midpoint(box[0], box[1]);
    const double y = std::midpoint(box[2], box[3]);
    std::array<double, degree_limit + 1> row{};
    std::array<double, degree_limit + 1> column{};
    std::array<double, 2> rise{};

    for (int i = 0; i <= f.m; ++i) {
        for (int j = 0; j <= f.n; ++j) {
            row[j] = f.at(i, j);

            if (j > 0)
                rise[1] = std::max(rise[1], std::abs(row[j] - row[j - 1]));

            if (i > 0)
                rise[0] = std::max(rise[0], std::abs(row[j] - f.at(i - 1, j)));
        }

        column[i] = row_value(row, f.n, y);
    }

    const double middle = row_value(column, f.m, x);
    const double rounded = f.error + 3.0 * (f.m + f.n) * rounding * f.peak();
    const double along = f.m * (rise[0] + 2.0 * f.error) * std::max(x - box[0], box[1] - x);
    const double across = f.n * (rise[1] + 2.0 * f.error) * std::max(y - box[2], box[3] - y);
    const double spread = (rounded + along + across) * (1.0 + 64.0 * rounding);

    return nurbs_interval::outward(middle - spread, middle + spread);
}

/// Enclose the points of a patch and its weight; false where a weight is not proved positive.
inline bool point_bounds(
    const std::array<Bernstein, 4>& h,
    std::array<nurbs_interval::Interval, 3>& point,
    nurbs_interval::Interval& weight
) {

    const Bernstein& w = h[3];
    double light = std::numeric_limits<double>::infinity();
    double heavy = 0.0;
    double slack = 0.0;
    std::array<double, 3> low;
    std::array<double, 3> high;
    low.fill(std::numeric_limits<double>::infinity());
    high.fill(-std::numeric_limits<double>::infinity());

    for (size_t k = 0; k < w.c.size(); ++k) {
        const double least = nurbs_interval::next_down(w.c[k] - w.error);

        if (!(least > 0.0))
            return false;

        light = std::min(light, least);
        heavy = std::max(heavy, nurbs_interval::next_up(w.c[k] + w.error));

        for (int d = 0; d < 3; ++d) {
            const double ratio = h[d].c[k] / w.c[k];
            const double size = std::abs(ratio);
            low[d] = std::min(low[d], ratio);
            high[d] = std::max(high[d], ratio);
            slack = std::max(slack, size * rounding + (h[d].error + size * w.error) / least);
        }
    }

    slack *= 1.0 + 8.0 * rounding;

    for (int d = 0; d < 3; ++d) {
        point[d] = nurbs_interval::outward(low[d] - slack, high[d] + slack);

        if (!nurbs_interval::finite(point[d]))
            return false;
    }

    weight = {light, heavy};

    return true;
}

/// Enclose the derivative of a polynomial along a direction of the square.
inline nurbs_interval::Interval slope_bounds(const Bernstein& f, int direction) {

    double least = 0.0;
    double most = 0.0;
    double size = 0.0;

    for (int i = 0; i + (direction == 0) <= f.m; ++i)
        for (int j = 0; j + (direction == 1) <= f.n; ++j) {
            const double step = f.step(direction, i, j);

            if (i + j == 0) {
                least = step;
                most = step;
            } else {
                least = std::min(least, step);
                most = std::max(most, step);
            }

            size = std::max(size, std::abs(step));
        }

    const double margin = 2.0 * f.error + rounding * size;
    const nurbs_interval::Interval degree(f.degree(direction));

    return degree * nurbs_interval::outward(least - margin, most + margin);
}

/// Enclose the points and derivatives of a patch; false where a weight may not be positive.
inline bool bounds(
    const std::array<Bernstein, 4>& h,
    std::array<nurbs_interval::Interval, 3>& point,
    std::array<std::array<nurbs_interval::Interval, 3>, 2>& slopes
) {

    nurbs_interval::Interval weight;

    if (!point_bounds(h, point, weight))
        return false;

    for (int direction = 0; direction < 2; ++direction) {
        const nurbs_interval::Interval rate = slope_bounds(h[3], direction);

        for (int d = 2; d >= 0; --d) {
            const nurbs_interval::Interval change = slope_bounds(h[d], direction);
            slopes[direction][d] = (change - point[d] * rate) / weight;
        }
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Zeros
// ═══════════════════════════════════════════════════════════════════════════

/// The polynomial along the side of the square where the other parameter starts (end 0) or ends.
inline Bernstein side(const Bernstein& f, int direction, int end) {

    const Lines along = lines_along(f, direction);
    Bernstein edge(along.count, 0);
    int start = 0;

    if (end != 0)
        start = along.lines * along.step;

    for (int i = 0; i <= edge.m; ++i)
        edge.c[i] = f.c[start + i * along.stride];

    edge.error = f.error;

    return edge;
}

/// Whether the polynomial is proved to rise, or to fall, along the direction over the whole square.
inline bool monotone(const Bernstein& f, int direction) {

    if (f.degree(direction) == 0)
        return false;

    const double bound = 3.0 * f.error;
    bool rising = true;
    bool falling = true;

    for (int i = 0; i <= f.m - (direction == 0); ++i)
        for (int j = 0; j <= f.n - (direction == 1); ++j) {
            const double change = f.step(direction, i, j);
            rising = rising && change > bound;
            falling = falling && change < -bound;
        }

    return rising || falling;
}

/// Whether a range of coefficients lies beyond the bound on one side of zero.
inline bool clear_of_zero(const std::array<double, 2>& range, double bound) {
    return range[0] > bound || range[1] < -bound;
}

/// Zeros of a monotone polynomial of one parameter; false when both ends are within the bound.
inline bool crossing(const Bernstein& edge, double bound, std::vector<double>& roots) {

    const double first = edge.c.front();
    const double last = edge.c.back();

    if ((first > bound && last > bound) || (first < -bound && last < -bound))
        return true;

    if (std::abs(first) <= bound && std::abs(last) <= bound)
        return false;

    if (std::abs(first) <= bound)
        roots.push_back(0.0);

    if (std::abs(last) <= bound)
        roots.push_back(1.0);

    if ((first < 0.0) == (last < 0.0))
        return true;

    double lo = 0.0;
    double hi = 1.0;

    for (int iteration = 0; iteration < 52; ++iteration) {
        const double t = std::midpoint(lo, hi);
        std::array<double, degree_limit + 1> w{};
        std::copy(edge.c.begin(), edge.c.end(), w.begin());
        const bool below = row_value(w, edge.m, t) < 0.0;

        if (below == (first < 0.0))
            lo = t;
        else
            hi = t;
    }

    roots.push_back(std::midpoint(lo, hi));

    return true;
}

/// A polynomial of one parameter on a part of [0, 1].
struct EdgePart {
    Bernstein f; // Polynomial on the part.
    double lo = 0.0; // Start of the part.
    double hi = 1.0; // End of the part.
    int depth = 0; // Number of halvings.
};

/// Every zero on [0, 1] of a polynomial of one parameter; false where one can not be proved.
inline bool edge_roots(
    const Bernstein& edge,
    double band,
    size_t& budget,
    std::vector<double>& roots
) {

    std::vector<EdgePart> work;
    work.push_back({edge, 0.0, 1.0, 0});

    while (!work.empty()) {
        if (budget == 0)
            return false;

        --budget;
        const EdgePart part = std::move(work.back());
        work.pop_back();
        const double bound = part.f.error + band;

        if (clear_of_zero(part.f.range(), bound))
            continue;

        if (monotone(part.f, 0)) {
            std::vector<double> found;

            if (!crossing(part.f, bound, found))
                return false;

            for (double t : found)
                roots.push_back(std::lerp(part.lo, part.hi, t));

            continue;
        }

        if (part.depth >= 48)
            return false;

        const double middle = std::midpoint(part.lo, part.hi);
        EdgePart first{{}, part.lo, middle, part.depth + 1};
        EdgePart second{{}, middle, part.hi, part.depth + 1};
        halve(
            part.f,
            0,
            first.f,
            second.f
        );
        work.push_back(std::move(second));
        work.push_back(std::move(first));
    }

    return true;
}

/// Return the two halves of a parameter box along a direction.
inline std::array<std::array<double, 4>, 2> halved_box(
    const std::array<double, 4>& box,
    int direction
) {

    const double middle = std::midpoint(box[2 * direction], box[2 * direction + 1]);
    std::array<std::array<double, 4>, 2> halves = {box, box};
    halves[0][2 * direction + 1] = middle;
    halves[1][2 * direction] = middle;

    return halves;
}

/// A polynomial on a rectangle of the unit square.
struct LoopCell {
    Bernstein f; // Polynomial on the rectangle.
    std::array<double, 4> box{0.0, 1.0, 0.0, 1.0}; // Parameter ranges of the rectangle.
    int depth = 0; // Number of halvings.
};

/// Return the direction the polynomial is proved monotone along, or -1.
inline int monotone_direction(const Bernstein& f) {

    if (monotone(f, 0))
        return 0;

    if (monotone(f, 1))
        return 1;

    return -1;
}

/// Return the direction the coefficients change the most along.
inline int steepest_direction(const Bernstein& f) {

    std::array<double, 2> spread{};

    for (int i = 0; i <= f.m; ++i)
        for (int j = 0; j <= f.n; ++j) {
            if (i < f.m)
                spread[0] = std::max(spread[0], f.m * std::abs(f.step(0, i, j)));

            if (j < f.n)
                spread[1] = std::max(spread[1], f.n * std::abs(f.step(1, i, j)));
        }

    if (spread[0] >= spread[1])
        return 0;

    return 1;
}

/// Append the zeros on the two sides of a cell its polynomial is monotone along.
inline bool side_roots(
    const LoopCell& cell,
    int along,
    double bound,
    std::vector<std::array<double, 2>>& roots
) {

    for (int end = 0; end < 2; ++end) {
        std::vector<double> found;

        if (!crossing(side(cell.f, along, end), bound, found))
            return false;

        for (double t : found) {
            std::array<double, 2> point;
            point[along] = std::lerp(cell.box[2 * along], cell.box[2 * along + 1], t);
            point[1 - along] = cell.box[2 * (1 - along) + end];
            roots.push_back(point);
        }
    }

    return true;
}

/// Zeros on the sides of monotone cells, at least one on every closed curve; false where unproved.
inline bool loop_roots(
    const Bernstein& f,
    double band,
    size_t& budget,
    std::vector<std::array<double, 2>>& roots
) {

    std::vector<LoopCell> work;
    work.push_back({f, {0.0, 1.0, 0.0, 1.0}, 0});

    while (!work.empty()) {
        if (budget == 0)
            return false;

        --budget;
        const LoopCell cell = std::move(work.back());
        work.pop_back();
        const double bound = cell.f.error + band;
        const std::array<double, 2> range = cell.f.range();

        if (clear_of_zero(range, bound))
            continue;

        if (range[0] >= -bound && range[1] <= bound)
            return false;

        const int along = monotone_direction(cell.f);

        if (along >= 0) {
            if (!side_roots(
                cell,
                along,
                bound,
                roots
            ))
                return false;

            continue;
        }

        if (cell.depth >= 64)
            return false;

        const int direction = steepest_direction(cell.f);
        const std::array<std::array<double, 4>, 2> halves = halved_box(cell.box, direction);
        LoopCell first{{}, halves[0], cell.depth + 1};
        LoopCell second{{}, halves[1], cell.depth + 1};
        halve(
            cell.f,
            direction,
            first.f,
            second.f
        );
        work.push_back(std::move(second));
        work.push_back(std::move(first));
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Patches
// ═══════════════════════════════════════════════════════════════════════════

/// The Bezier patches of a surface as homogeneous coordinates, taken as they are asked for.
struct Patches {
    const NurbsSurface& surface; // Surface the patches are taken from.
    std::array<double, 3> origin; // Point the coordinates are relative to.
    std::array<std::vector<double>, 2> spans; // Distinct knots by direction.
    std::array<bool, 2> closed; // Whether the surface closes by direction.
    mutable std::vector<std::array<Bernstein, 4>> store; // Patches taken so far.
    mutable std::vector<char> taken; // 0 not yet taken, 1 taken, 2 without a Bezier form.

    /// Prepare the patches of a surface about an origin.
    Patches(const NurbsSurface& source, const std::array<double, 3>& about)
        : surface(source),
        origin(about),
        spans{source.get_span_vector(0), source.get_span_vector(1)},
        closed{source.is_closed(0), source.is_closed(1)} {

        store.resize(count(0) * count(1));
        taken.resize(store.size());
    }

    /// Return the number of patches along a direction.
    int count(int direction) const {
        return static_cast<int>(spans[direction].size()) - 1;
    }

    /// Return the homogeneous coordinates of a patch, null where it has no Bezier form.
    const std::array<Bernstein, 4>* at(int i, int j) const {

        const size_t index = static_cast<size_t>(i) * count(1) + j;

        if (taken[index] == 0)
            take(index, {spans[0][i], spans[0][i + 1], spans[1][j], spans[1][j + 1]});

        if (taken[index] == 1)
            return &store[index];

        return nullptr;
    }

    /// Return the surface parameters of a point of the unit square of a patch.
    std::array<double, 2> parameters(
        int i,
        int j,
        double s,
        double t
    ) const {
        return {
            std::lerp(spans[0][i], spans[0][i + 1], s),
            std::lerp(spans[1][j], spans[1][j + 1], t)
        };
    }

private:

    /// Store the Bezier form of the patch over a rectangle.
    void take(size_t index, const std::array<double, 4>& rectangle) const {

        taken[index] = 2;
        const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::surface_controls(
            surface,
            rectangle,
            origin
        );

        if (controls.empty())
            return;

        taken[index] = 1;

        for (int d = 0; d < 4; ++d) {
            Bernstein& h = store[index][d];
            h = Bernstein(surface.degree(0), surface.degree(1));

            for (size_t k = 0; k < controls.size(); ++k) {
                const nurbs_interval::Interval range = controls[k][d];
                h.c[k] = std::midpoint(range.lo, range.hi);
                const double gap = std::max(range.hi - h.c[k], h.c[k] - range.lo);
                h.error = std::max(
                    h.error,
                    std::nextafter(gap, std::numeric_limits<double>::infinity())
                );
            }
        }
    }
};

/// The lowest and highest of each coordinate over the control points of a patch.
inline std::array<double, 6> hull(const std::array<Bernstein, 4>& h) {

    const double infinity = std::numeric_limits<double>::infinity();
    std::array<double, 6> box = {infinity, infinity, infinity, -infinity, -infinity, -infinity};

    for (size_t k = 0; k < h[3].c.size(); ++k) {
        const double light = h[3].c[k] - h[3].error;
        const double heavy = h[3].c[k] + h[3].error;

        if (!(light > 0.0))
            return {-infinity, -infinity, -infinity, infinity, infinity, infinity};

        for (int d = 0; d < 3; ++d) {
            const double lo = h[d].c[k] - h[d].error;
            const double hi = h[d].c[k] + h[d].error;
            box[d] = std::min({box[d], lo / light, lo / heavy});
            box[d + 3] = std::max({box[d + 3], hi / light, hi / heavy});
        }
    }

    for (int d = 0; d < 3; ++d) {
        box[d] -= 4.0 * rounding * std::abs(box[d]);
        box[d + 3] += 4.0 * rounding * std::abs(box[d + 3]);
    }

    return box;
}

// ═══════════════════════════════════════════════════════════════════════════
// Inversion
// ═══════════════════════════════════════════════════════════════════════════

/// Return uv after a step, wrapped where the surface closes and kept in the domain.
inline std::array<double, 2> stepped(
    const Patches& patches,
    const std::array<double, 2>& uv,
    const std::array<double, 2>& step
) {

    std::array<double, 2> next;

    for (int d = 0; d < 2; ++d) {
        const double lo = patches.spans[d].front();
        const double hi = patches.spans[d].back();
        next[d] = uv[d] - step[d];

        if (patches.closed[d] && (next[d] < lo || next[d] > hi))
            next[d] -= std::floor((next[d] - lo) / (hi - lo)) * (hi - lo);

        next[d] = std::clamp(next[d], lo, hi);
    }

    return next;
}

/// Gauss-Newton from uv to the nearest surface point; true when it ends within `reach`.
inline bool nearest(
    const Patches& patches,
    const std::array<double, 3>& point,
    double reach,
    std::array<double, 2>& uv
) {

    const NurbsSurface& surface = patches.surface;

    for (int iteration = 0; iteration < 16; ++iteration) {
        const std::vector<Vector> e = surface.evaluate(uv[0], uv[1], 1);
        const Vector gap(e[0][0] - point[0], e[0][1] - point[1], e[0][2] - point[2]);
        const double uu = e[2].dot(e[2]);
        const double mixed = e[2].dot(e[1]);
        const double vv = e[1].dot(e[1]);
        const double determinant = uu * vv - mixed * mixed;

        if (!(determinant > 1e-24 * uu * vv))
            break;

        const double u = e[2].dot(gap);
        const double v = e[1].dot(gap);
        const std::array<double, 2> step = {
            (u * vv - v * mixed) / determinant,
            (v * uu - u * mixed) / determinant
        };
        const std::array<double, 2> next = stepped(patches, uv, step);

        if (!std::isfinite(next[0]) || !std::isfinite(next[1]))
            return false;

        if (next == uv)
            break;

        uv = next;
    }

    const Point found = surface.point_at(uv[0], uv[1]);

    for (int d = 0; d < 3; ++d)
        if (!(std::abs(found[d] - point[d]) <= reach))
            return false;

    return true;
}

/// Offsets from a point, times the weight, on a rectangle of a patch.
struct InversionCell {
    std::array<Bernstein, 3> g; // Offset by coordinate.
    std::array<double, 4> box{0.0, 1.0, 0.0, 1.0}; // Parameter ranges of the rectangle.
    int depth = 0; // Number of halvings.
};

/// Return the whole of a patch as offsets from a point.
inline InversionCell whole_patch(
    const Patches& patches,
    const std::array<Bernstein, 4>& h,
    const std::array<double, 3>& point
) {

    InversionCell cell;

    for (int d = 0; d < 3; ++d)
        cell.g[d] = sum({{1.0, &h[d]}, {patches.origin[d] - point[d], &h[3]}});

    return cell;
}

/// Whether some coordinate proves the cell further than reach from the point.
inline bool cell_away(const InversionCell& cell, double reach, double weight) {

    for (int d = 0; d < 3; ++d)
        if (clear_of_zero(cell.g[d].range(), cell.g[d].error + reach * weight))
            return true;

    return false;
}

/// Whether the point lies outside a patch's box widened by twice the reach.
inline bool box_away(
    const Patches& patches,
    const std::array<double, 6>& box,
    const std::array<double, 3>& point,
    double reach
) {

    for (int d = 0; d < 3; ++d) {
        const double offset = point[d] - patches.origin[d];

        if (offset < box[d] - 2.0 * reach || offset > box[d + 3] + 2.0 * reach)
            return true;
    }

    return false;
}

/// Append the two halves of a cell, the lower one last.
inline void push_halves(const InversionCell& cell, std::vector<InversionCell>& work) {

    const int direction = cell.depth % 2;
    const std::array<std::array<double, 4>, 2> halves = halved_box(cell.box, direction);
    InversionCell first{{}, halves[0], cell.depth + 1};
    InversionCell second{{}, halves[1], cell.depth + 1};

    for (int d = 0; d < 3; ++d)
        halve(
            cell.g[d],
            direction,
            first.g[d],
            second.g[d]
        );

    work.push_back(std::move(second));
    work.push_back(std::move(first));
}

/// Parameters near a point on one patch: 1 found, 0 proved to have none, -1 undecided.
inline int invert_patch(
    const Patches& patches,
    int i,
    int j,
    const std::array<double, 3>& point,
    double reach,
    size_t& budget,
    std::array<double, 2>& uv
) {

    const std::array<Bernstein, 4>& h = *patches.at(i, j);
    const double weight = h[3].peak() + h[3].error;
    std::vector<InversionCell> work = {whole_patch(patches, h, point)};
    int state = 0;

    while (!work.empty()) {
        const InversionCell cell = std::move(work.back());
        work.pop_back();

        if (cell_away(cell, reach, weight))
            continue;

        if (cell.depth >= 2 && cell.depth % 2 == 0) {
            const double s = std::midpoint(cell.box[0], cell.box[1]);
            const double t = std::midpoint(cell.box[2], cell.box[3]);
            uv = patches.parameters(
                i,
                j,
                s,
                t
            );

            if (nearest(
                patches,
                point,
                reach,
                uv
            ))
                return 1;
        }

        if (cell.depth >= 48 || budget == 0) {
            state = -1;
            continue;
        }

        --budget;
        push_halves(cell, work);
    }

    return state;
}

/// Parameters where the surface passes within `reach` of a point: 1 found, 0 none, -1 undecided.
inline int invert(
    const Patches& patches,
    const std::vector<std::array<double, 6>>& boxes,
    const std::array<double, 3>& point,
    double reach,
    std::array<double, 2>& uv
) {

    int state = 0;
    size_t budget = 4096;

    for (int i = 0; i < patches.count(0); ++i)
        for (int j = 0; j < patches.count(1); ++j) {
            if (box_away(
                patches,
                boxes[i * patches.count(1) + j],
                point,
                reach
            ))
                continue;

            if (patches.at(i, j) == nullptr)
                return -1;

            const int found = invert_patch(
                patches,
                i,
                j,
                point,
                reach,
                budget,
                uv
            );

            if (found == 1)
                return 1;

            if (found == -1)
                state = -1;
        }

    return state;
}

}
