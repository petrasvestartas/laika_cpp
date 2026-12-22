#pragma once

#include "nurbs_interval.h"
#include "nurbsknot.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace laika_cpp::brep_measure::polynomial {

// ═══════════════════════════════════════════════════════════════════════════
// Bernstein grid operations
// ═══════════════════════════════════════════════════════════════════════════

/// Return true when fine and coarse interval quadrature enclosures agree within tolerance.
inline bool resolved(
    nurbs_interval::Interval fine,
    nurbs_interval::Interval coarse,
    double tolerance
) {
    const double mid_fine = std::midpoint(fine.lo, fine.hi);
    const double mid_coarse = std::midpoint(coarse.lo, coarse.hi);
    return nurbs_interval::finite(fine) &&
           nurbs_interval::finite(coarse) &&
           std::abs(mid_fine - mid_coarse) <= tolerance &&
           nurbs_interval::magnitude(fine - coarse) <= tolerance;
}

/// Tensor-product bivariate Bernstein coefficient grid of interval enclosures.
struct Grid {
    int u; // Polynomial degree along u.
    int v; // Polynomial degree along v.
    std::vector<nurbs_interval::Interval> values; // Row-major (u + 1) * (v + 1) coefficients.

    /// Allocate a zero-initialized Bernstein grid of degrees (first, second).
    Grid(int first, int second)
        : u(first),
          v(second),
          values(static_cast<size_t>((first + 1) * (second + 1))) {
    }

    /// Return mutable reference to coefficient (i, j).
    nurbs_interval::Interval& at(int i, int j) {
        return values[static_cast<size_t>(i * (v + 1) + j)];
    }

    /// Return const reference to coefficient (i, j).
    const nurbs_interval::Interval& at(int i, int j) const {
        return values[static_cast<size_t>(i * (v + 1) + j)];
    }
};

/// Compute exact binomial coefficient C(n, k) in double precision for small Bernstein degrees.
inline double binomial(int n, int k) {
    double result = 1.0;
    for (int i = 1; i <= k; ++i)
        result = result * (n - k + i) / i;

    return result;
}

/// Precompute 1D Bernstein product weights C(first, k) * C(second, i - k) / C(first + second, i).
inline std::vector<nurbs_interval::Interval> product_weights(int first, int second) {
    const size_t total = static_cast<size_t>((first + second + 1) * (first + 1));
    std::vector<nurbs_interval::Interval> weights(total);
    for (int i = 0; i <= first + second; ++i) {
        const nurbs_interval::Interval denom(binomial(first + second, i));
        for (int k = std::max(0, i - second); k <= std::min(first, i); ++k) {
            const nurbs_interval::Interval num =
                nurbs_interval::Interval(binomial(first, k)) *
                nurbs_interval::Interval(binomial(second, i - k));
            weights[static_cast<size_t>(i * (first + 1) + k)] = num / denom;
        }
    }

    return weights;
}

/// Multiply two bivariate Bernstein grids with outward interval rounding.
inline Grid product(
    const Grid& a,
    const Grid& b,
    const std::function<void()>& charge
) {
    Grid result(a.u + b.u, a.v + b.v);
    const std::vector<nurbs_interval::Interval> along_u = product_weights(a.u, b.u);
    const std::vector<nurbs_interval::Interval> along_v = product_weights(a.v, b.v);
    for (int i = 0; i <= result.u; ++i) {
        for (int j = 0; j <= result.v; ++j) {
            charge();
            for (int k = std::max(0, i - b.u); k <= std::min(a.u, i); ++k) {
                for (int l = std::max(0, j - b.v); l <= std::min(a.v, j); ++l) {
                    const nurbs_interval::Interval wu =
                        along_u[static_cast<size_t>(i * (a.u + 1) + k)];
                    const nurbs_interval::Interval wv =
                        along_v[static_cast<size_t>(j * (a.v + 1) + l)];
                    const nurbs_interval::Interval weight = wu * wv;
                    result.at(i, j) =
                        result.at(i, j) + weight * a.at(k, l) * b.at(i - k, j - l);
                }
            }
        }
    }

    return result;
}

/// Compute Bernstein grid of 2x2 determinant a * b - c * d for surface normal cross-products.
inline Grid cross_component(
    const Grid& a,
    const Grid& b,
    const Grid& c,
    const Grid& d,
    const std::function<void()>& charge
) {
    Grid result(a.u + b.u, a.v + b.v);
    const std::vector<nurbs_interval::Interval> along_u = product_weights(a.u, b.u);
    const std::vector<nurbs_interval::Interval> along_v = product_weights(a.v, b.v);
    for (int i = 0; i <= result.u; ++i) {
        for (int j = 0; j <= result.v; ++j) {
            charge();
            for (int k = std::max(0, i - b.u); k <= std::min(a.u, i); ++k) {
                for (int l = std::max(0, j - b.v); l <= std::min(a.v, j); ++l) {
                    const nurbs_interval::Interval wu =
                        along_u[static_cast<size_t>(i * (a.u + 1) + k)];
                    const nurbs_interval::Interval wv =
                        along_v[static_cast<size_t>(j * (a.v + 1) + l)];
                    const nurbs_interval::Interval weight = wu * wv;
                    const nurbs_interval::Interval determinant =
                        a.at(k, l) * b.at(i - k, j - l) - c.at(k, l) * d.at(i - k, j - l);
                    result.at(i, j) = result.at(i, j) + weight * determinant;
                }
            }
        }
    }

    return result;
}

/// Differentiate a bivariate Bernstein grid along parameter axis direction (0 for u, 1 for v).
inline Grid derivative(
    const Grid& source,
    int direction,
    nurbs_interval::Interval width,
    const std::function<void()>& charge
) {
    int du = 0;
    int dv = 1;
    int deg = source.v;
    if (direction == 0) {
        du = 1;
        dv = 0;
        deg = source.u;
    }

    Grid result(source.u - du, source.v - dv);
    for (int i = 0; i <= result.u; ++i) {
        for (int j = 0; j <= result.v; ++j) {
            charge();
            const nurbs_interval::Interval diff =
                source.at(i + du, j + dv) - source.at(i, j);
            result.at(i, j) = nurbs_interval::Interval(deg) * diff / width;
        }
    }

    return result;
}

/// Build the Bernstein grid of radial flux r . (r_u x r_v) / 3 over one polynomial knot cell.
inline Grid integrand(
    const NurbsSurface& surface,
    const std::array<double, 4>& cell,
    const std::function<void()>& charge
) {
    const std::vector<nurbs_interval::Homogeneous> controls =
        nurbs_interval::surface_controls(surface, cell, {0.0, 0.0, 0.0});
    if (controls.empty())
        throw std::runtime_error("Native polynomial volume could not enclose a support knot cell");

    std::vector<Grid> point;
    std::vector<Grid> du;
    std::vector<Grid> dv;
    const nurbs_interval::Interval width_u =
        nurbs_interval::Interval(cell[1]) - nurbs_interval::Interval(cell[0]);
    const nurbs_interval::Interval width_v =
        nurbs_interval::Interval(cell[3]) - nurbs_interval::Interval(cell[2]);
    for (int d = 0; d < 3; ++d) {
        point.emplace_back(surface.degree(0), surface.degree(1));
        for (size_t i = 0; i < controls.size(); ++i)
            point.back().values[i] = controls[i][d];
        du.push_back(derivative(
            point.back(),
            0,
            width_u,
            charge
        ));
        dv.push_back(derivative(
            point.back(),
            1,
            width_v,
            charge
        ));
    }

    Grid result(3 * surface.degree(0) - 1, 3 * surface.degree(1) - 1);
    for (int d = 0; d < 3; ++d) {
        const int a = (d + 1) % 3;
        const int b = (d + 2) % 3;
        const Grid cross = cross_component(
            du[a],
            dv[b],
            du[b],
            dv[a],
            charge
        );
        const Grid term = product(point[d], cross, charge);
        for (size_t i = 0; i < result.values.size(); ++i)
            result.values[i] = result.values[i] + term.values[i] / nurbs_interval::Interval(3);
    }

    return result;
}

/// Integrate a Bernstein grid with respect to u across cell width, chaining row offsets in prefix.
inline Grid antiderivative(
    const Grid& source,
    nurbs_interval::Interval width,
    std::vector<nurbs_interval::Interval>& prefix,
    const std::function<void()>& charge
) {
    Grid result(source.u + 1, source.v);
    const nurbs_interval::Interval denom(source.u + 1);
    for (int j = 0; j <= source.v; ++j) {
        result.at(0, j) = prefix[static_cast<size_t>(j)];
        for (int i = 0; i <= source.u; ++i) {
            charge();
            result.at(i + 1, j) = result.at(i, j) + width * source.at(i, j) / denom;
        }
        prefix[static_cast<size_t>(j)] = result.at(result.u, j);
    }

    return result;
}

/// Evaluate a bivariate Bernstein grid at local cell coordinates (u, v) via interval de Casteljau.
inline nurbs_interval::Interval evaluate(
    const Grid& grid,
    nurbs_interval::Interval u,
    nurbs_interval::Interval v
) {
    nurbsknot::Scratch<nurbs_interval::Interval, 32> storage(
        static_cast<size_t>(grid.u + grid.v + 2)
    );
    nurbs_interval::Interval* row = storage.data;
    nurbs_interval::Interval* column = row + grid.v + 1;
    const nurbs_interval::Factor before_u(nurbs_interval::Interval(1) - u);
    const nurbs_interval::Factor after_u(u);
    const nurbs_interval::Factor before_v(nurbs_interval::Interval(1) - v);
    const nurbs_interval::Factor after_v(v);

    for (int j = 0; j <= grid.v; ++j) {
        for (int i = 0; i <= grid.u; ++i)
            column[i] = grid.at(i, j);
        for (int count = grid.u; count > 0; --count) {
            for (int i = 0; i < count; ++i)
                column[i] = before_u * column[i] + after_u * column[i + 1];
        }
        row[j] = column[0];
    }

    for (int count = grid.v; count > 0; --count) {
        for (int j = 0; j < count; ++j)
            row[j] = before_v * row[j] + after_v * row[j + 1];
    }

    return row[0];
}

// ═══════════════════════════════════════════════════════════════════════════
// Exact polynomial primitive
// ═══════════════════════════════════════════════════════════════════════════

/// Piecewise Bernstein antiderivative along u of radial volume flux over a polynomial surface.
struct Primitive {
    std::vector<double> u; // Span knot boundaries along u.
    std::vector<double> v; // Span knot boundaries along v.
    std::vector<Grid> cells; // Row-major cell antiderivative Bernstein grids.

    /// Build piecewise Bernstein u-antiderivative cells when surface is polynomial of degree <= 3.
    Primitive(
        const NurbsSurface& surface,
        size_t remaining,
        const std::function<void()>& charge
    ) : u(surface.get_span_vector(0)),
        v(surface.get_span_vector(1)) {
        const bool eligible =
            !surface.is_rational() &&
            surface.degree(0) >= 1 &&
            surface.degree(1) >= 1 &&
            surface.degree(0) <= 3 &&
            surface.degree(1) <= 3;
        if (!eligible)
            return;
        if (u.size() < 2 || v.size() < 2)
            throw std::runtime_error("Native polynomial volume has no support knot cells");

        const size_t deg_u = static_cast<size_t>(surface.degree(0));
        const size_t deg_v = static_cast<size_t>(surface.degree(1));
        const size_t per_cell = 54 * deg_u * deg_v + 3 * deg_u + 3 * deg_v;
        if (u.size() - 1 > (remaining / per_cell) / (v.size() - 1))
            throw std::runtime_error("Native BRep volume exceeded its quadrature budget");

        for (size_t j = 1; j < v.size(); ++j) {
            std::vector<nurbs_interval::Interval> prefix(3 * deg_v);
            for (size_t i = 1; i < u.size(); ++i) {
                const Grid value = integrand(
                    surface,
                    {u[i - 1], u[i], v[j - 1], v[j]},
                    charge
                );
                const nurbs_interval::Interval width =
                    nurbs_interval::Interval(u[i]) - nurbs_interval::Interval(u[i - 1]);
                cells.push_back(antiderivative(
                    value,
                    width,
                    prefix,
                    charge
                ));
            }
        }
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
        return evaluate(cells[j * (u.size() - 1) + i], x, y);
    }
};

} // namespace laika_cpp::brep_measure::polynomial
