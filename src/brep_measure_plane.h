#pragma once

#include "brep_measure_polynomial.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace laika_cpp::brep_measure::plane {

// ═══════════════════════════════════════════════════════════════════════════
// Trimmed polynomial primitive
// ═══════════════════════════════════════════════════════════════════════════

/// Return true when surface has C1 continuity across every interior knot in both directions.
inline bool c1(const NurbsSurface& surface) {
    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        const std::vector<double>& knots = surface.m_nurbsknot[d];
        for (size_t i = 0; i < knots.size();) {
            size_t j = i + 1;
            while (j < knots.size() && knots[j] == knots[i])
                ++j;
            const bool interior = knots[i] > domain.first && knots[i] < domain.second;
            if (interior && j - i > static_cast<size_t>(surface.degree(d) - 1))
                return false;
            i = j;
        }
    }

    return true;
}

/// Crop surface span knot vector along axis d to the minimal span sub-range covering [lo, hi].
inline std::vector<double> crop_span_knots(
    const NurbsSurface& surface,
    int d,
    double lo,
    double hi
) {
    const std::vector<double> all = surface.get_span_vector(d);
    const bool invalid =
        all.size() < 2 ||
        !std::isfinite(lo) ||
        !std::isfinite(hi) ||
        lo < all.front() ||
        hi > all.back() ||
        lo > hi;
    if (invalid)
        return {};

    size_t first = 0;
    size_t last = all.size() - 2;
    while (first < last && all[first + 1] < lo)
        ++first;
    while (last > first && all[last] > hi)
        --last;

    return std::vector<double>(
        all.begin() + static_cast<std::ptrdiff_t>(first),
        all.begin() + static_cast<std::ptrdiff_t>(last + 2)
    );
}

/// Midpoint doubles and outward rounding radii of one Bernstein cell for fast de Casteljau.
struct Midpoints {
    std::vector<double> values; // Midpoints of each interval Bernstein coefficient.
    double size = 0.0; // Maximum absolute midpoint magnitude in the cell.
    double spread = 0.0; // Maximum half-width radius across all cell intervals.

    /// Extract midpoint coefficients and maximum magnitude/radius bounds from grid.
    explicit Midpoints(const polynomial::Grid& grid) {
        for (const nurbs_interval::Interval& value : grid.values) {
            values.push_back(std::midpoint(value.lo, value.hi));
            size = std::max(size, std::abs(values.back()));
            const double radius = std::max(value.hi - values.back(), values.back() - value.lo);
            spread = std::max(spread, radius);
        }
    }
};

/// Cropped piecewise Bernstein u-antiderivative with C1-shared derivative memo and fast evaluation.
struct Primitive {
    std::vector<double> u; // Cropped span knot boundaries along u.
    std::vector<double> v; // Cropped span knot boundaries along v.
    std::vector<polynomial::Grid> cells; // Row-major cell antiderivative Bernstein grids.
    std::vector<Midpoints> middles; // Precomputed double midpoints and bounds per cell.
    std::map<std::tuple<int, int, size_t, size_t>, nurbs_interval::Interval> derivatives; // Memo.
    bool shared = false; // True when C1 continuity shares boundary derivative coefficients.

    /// Compute or reuse C1-shared partial derivative Bernstein grid for one coordinate component.
    polynomial::Grid derivative(
        const polynomial::Grid& point,
        int component,
        int direction,
        nurbs_interval::Interval width,
        size_t cell_u,
        size_t cell_v,
        const std::function<void()>& charge
    ) {
        if (!shared) {
            return polynomial::derivative(
                point,
                direction,
                width,
                charge
            );
        }

        int du = 0;
        int dv = 1;
        int deg = point.v;
        if (direction == 0) {
            du = 1;
            dv = 0;
            deg = point.u;
        }

        polynomial::Grid result(point.u - du, point.v - dv);
        for (int i = 0; i <= result.u; ++i) {
            for (int j = 0; j <= result.v; ++j) {
                const size_t deg_u = static_cast<size_t>(result.u);
                const size_t deg_v = static_cast<size_t>(result.v);
                const size_t idx_u = cell_u * deg_u + static_cast<size_t>(i);
                const size_t idx_v = cell_v * deg_v + static_cast<size_t>(j);
                const std::tuple<int, int, size_t, size_t> key(
                    component,
                    direction,
                    idx_u,
                    idx_v
                );
                const std::map<
                    std::tuple<int, int, size_t, size_t>,
                    nurbs_interval::Interval
                >::const_iterator found = derivatives.find(key);
                if (found != derivatives.end()) {
                    result.at(i, j) = found->second;
                    continue;
                }

                charge();
                const nurbs_interval::Interval diff =
                    point.at(i + du, j + dv) - point.at(i, j);
                const nurbs_interval::Interval value =
                    nurbs_interval::Interval(deg) * diff / width;
                derivatives.emplace(key, value);
                result.at(i, j) = value;
            }
        }

        return result;
    }

    /// Populate antiderivative and midpoint grids across cropped span cells (u, v).
    void build_cells(
        const NurbsSurface& surface,
        int p,
        int q,
        const std::function<void()>& charge
    ) {
        for (size_t j = 1; j < v.size(); ++j) {
            std::vector<nurbs_interval::Interval> prefix(static_cast<size_t>(3 * q));
            const nurbs_interval::Interval width_v =
                nurbs_interval::Interval(v[j]) - nurbs_interval::Interval(v[j - 1]);
            for (size_t i = 1; i < u.size(); ++i) {
                const std::array<double, 4> cell = {u[i - 1], u[i], v[j - 1], v[j]};
                const std::vector<nurbs_interval::Homogeneous> controls =
                    nurbs_interval::surface_controls(surface, cell, {0.0, 0.0, 0.0});
                if (controls.empty())
                    throw std::runtime_error(
                        "Native plane volume could not enclose a support knot cell"
                    );

                const nurbs_interval::Interval width_u =
                    nurbs_interval::Interval(u[i]) - nurbs_interval::Interval(u[i - 1]);
                std::vector<polynomial::Grid> point;
                std::vector<polynomial::Grid> du;
                std::vector<polynomial::Grid> dv;
                for (int d = 0; d < 3; ++d) {
                    point.emplace_back(p, q);
                    for (size_t k = 0; k < controls.size(); ++k)
                        point.back().values[k] = controls[k][d];
                    du.push_back(derivative(
                        point.back(),
                        d,
                        0,
                        width_u,
                        i - 1,
                        j - 1,
                        charge
                    ));
                    dv.push_back(derivative(
                        point.back(),
                        d,
                        1,
                        width_v,
                        i - 1,
                        j - 1,
                        charge
                    ));
                }

                polynomial::Grid value(3 * p - 1, 3 * q - 1);
                for (int d = 0; d < 3; ++d) {
                    const int a = (d + 1) % 3;
                    const int b = (d + 2) % 3;
                    const polynomial::Grid cross = polynomial::cross_component(
                        du[a],
                        dv[b],
                        du[b],
                        dv[a],
                        charge
                    );
                    const polynomial::Grid term = polynomial::product(point[d], cross, charge);
                    for (size_t k = 0; k < value.values.size(); ++k) {
                        value.values[k] =
                            value.values[k] + term.values[k] / nurbs_interval::Interval(3);
                    }
                }

                cells.push_back(polynomial::antiderivative(
                    value,
                    width_u,
                    prefix,
                    charge
                ));
                middles.emplace_back(cells.back());
            }
        }
    }

    /// Construct cropped polynomial volume primitive when budget and gauge permit.
    Primitive(
        const NurbsSurface& surface,
        const std::array<double, 4>& trim,
        size_t remaining,
        const std::function<void()>& charge,
        const std::function<bool(double, size_t)>& permit = {}
    ) {
        const int p = surface.degree(0);
        const int q = surface.degree(1);
        if (surface.is_rational() || p < 1 || q < 1 || p > 3 || q > 3)
            return;

        u = crop_span_knots(
            surface,
            0,
            trim[0],
            trim[1]
        );
        v = crop_span_knots(
            surface,
            1,
            trim[2],
            trim[3]
        );
        if (u.size() < 2 || v.size() < 2)
            return;

        shared = c1(surface) && p > 1 && q > 1;
        const size_t nu = u.size() - 1;
        const size_t nv = v.size() - 1;
        if (nu > remaining || nv > remaining || nu > remaining / nv)
            return;

        const size_t count = nu * nv;
        const size_t up = static_cast<size_t>(p);
        const size_t uq = static_cast<size_t>(q);
        size_t derivative_count = count * (6 * up * uq + 3 * up + 3 * uq);
        if (shared) {
            derivative_count =
                3 * ((nu * (up - 1) + 1) * (nv * uq + 1) + (nu * up + 1) * (nv * (uq - 1) + 1));
        }

        const size_t fixed = count * 48 * up * uq;
        if (fixed > remaining || derivative_count > remaining - fixed)
            return;
        if (permit && !permit(u.front(), fixed + derivative_count))
            return;

        build_cells(
            surface,
            p,
            q,
            charge
        );
    }

    /// Evaluate cell Bernstein grid in double precision with certified outward error bound.
    static nurbs_interval::Interval evaluate_de_casteljau(
        const polynomial::Grid& grid,
        const Midpoints& middle,
        nurbs_interval::Interval x,
        nurbs_interval::Interval y
    ) {
        const double a = std::clamp(std::midpoint(x.lo, x.hi), 0.0, 1.0);
        const double b = std::clamp(std::midpoint(y.lo, y.hi), 0.0, 1.0);
        double row[32] = {};
        double column[32] = {};
        for (int l = 0; l <= grid.v; ++l) {
            for (int k = 0; k <= grid.u; ++k)
                column[k] = middle.values[static_cast<size_t>(k * (grid.v + 1) + l)];
            for (int count = grid.u; count > 0; --count) {
                for (int k = 0; k < count; ++k)
                    column[k] = (1.0 - a) * column[k] + a * column[k + 1];
            }
            row[l] = column[0];
        }

        for (int count = grid.v; count > 0; --count) {
            for (int l = 0; l < count; ++l)
                row[l] = (1.0 - b) * row[l] + b * row[l + 1];
        }

        const double bound = middle.size + middle.spread;
        const double eps = std::numeric_limits<double>::epsilon();
        const double round_err = 3.0 * (grid.u + grid.v + 1) * eps * middle.size;
        const double lip_u = 2.0 * grid.u * bound * std::max(x.hi - a, a - x.lo);
        const double lip_v = 2.0 * grid.v * bound * std::max(y.hi - b, b - y.lo);
        const double reach = (middle.spread + round_err + lip_u + lip_v) * (1.0 + 1e-9);
        return nurbs_interval::outward(row[0] - reach, row[0] + reach);
    }

    /// Evaluate enclosed u-antiderivative interval at surface parameters (first, second).
    nurbs_interval::Interval at(double first, double second) const {
        const double slack_u = (u.back() - u.front()) * 1e-12;
        const double slack_v = (v.back() - v.front()) * 1e-12;
        const bool out_of_range =
            cells.empty() ||
            !std::isfinite(first) ||
            !std::isfinite(second) ||
            first < u.front() - slack_u ||
            first > u.back() + slack_u ||
            second < v.front() - slack_v ||
            second > v.back() + slack_v;
        if (out_of_range) {
            const double inf = std::numeric_limits<double>::infinity();
            return {-inf, inf};
        }

        first = std::clamp(first, u.front(), u.back());
        second = std::clamp(second, v.front(), v.back());
        const size_t upper_u =
            static_cast<size_t>(std::upper_bound(u.begin(), u.end(), first) - u.begin());
        const size_t upper_v =
            static_cast<size_t>(std::upper_bound(v.begin(), v.end(), second) - v.begin());
        const size_t i = std::min(upper_u, u.size() - 1) - 1;
        const size_t j = std::min(upper_v, v.size() - 1) - 1;
        const nurbs_interval::Interval x =
            (nurbs_interval::Interval(first) - nurbs_interval::Interval(u[i])) /
            (nurbs_interval::Interval(u[i + 1]) - nurbs_interval::Interval(u[i]));
        const nurbs_interval::Interval y =
            (nurbs_interval::Interval(second) - nurbs_interval::Interval(v[j])) /
            (nurbs_interval::Interval(v[j + 1]) - nurbs_interval::Interval(v[j]));
        const size_t cell_idx = j * (u.size() - 1) + i;
        const polynomial::Grid& grid = cells[cell_idx];
        if (grid.u > 31 || grid.v > 31)
            return polynomial::evaluate(grid, x, y);

        return evaluate_de_casteljau(
            grid,
            middles[cell_idx],
            x,
            y
        );
    }
};

} // namespace laika_cpp::brep_measure::plane
