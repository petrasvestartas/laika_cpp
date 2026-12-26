#include "surface_ray.h"
#include "nurbs_interval.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>

namespace laika_cpp::surface_ray {

// ═══════════════════════════════════════════════════════════════════════════
// Ray coordinate frame and interval bounds
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Ray frame with dominant-axis projection and outward interval coefficients.
struct Frame {
    Point origin; // Ray origin point.
    Vector direction; // Normalized ray direction vector.
    std::array<double, 3> origin_coordinates{}; // Raw origin coordinates for interval shifts.
    std::array<nurbs_interval::Interval, 3> coefficients{}; // Scaled direction ratios.
    std::array<int, 2> transverse{}; // Two axes orthogonal to dominant axis.
    int dominant = 0; // Index of largest-magnitude direction component.
    double sign = 1.0; // Sign (+1 or -1) of dominant direction component.
    nurbs_interval::Interval distance_scale{}; // Outward norm of scaled direction ratios.
    const std::array<std::vector<double>, 2>& spans; // Surface knot span vectors.
};

/// Transverse residual, Jacobian derivative, and forward distance enclosures over a UV cell.
struct Bounds {
    std::array<nurbs_interval::Interval, 2> value{}; // Transverse residual hull.
    std::array<std::array<nurbs_interval::Interval, 2>, 2> derivative{}; // Jacobian hull.
    nurbs_interval::Interval forward{}; // Signed forward coordinate hull.
    std::vector<std::array<nurbs_interval::Interval, 2>> controls; // Transverse control hulls.
};

/// Result of one interval Krawczyk existence and uniqueness step on a UV rectangle.
struct Krawczyk {
    bool valid = false; // True when interval evaluation succeeded.
    bool empty = false; // True when Krawczyk image misses rectangle.
    bool unique = false; // True when unique regular root is certified inside rectangle.
    double contraction = std::numeric_limits<double>::infinity(); // Maximum row norm of I - R*J.
    std::array<double, 4> enclosure{}; // Contracted root enclosure inside rectangle.
    int crossing = 0; // Certified crossing orientation sign (+1 or -1).
};

/// A cell of the search as the ray sees it in homogeneous Bernstein form.
struct Sight {
    std::array<nurbs_implicit::Bernstein, 3> f{}; // Two transverse and one forward coordinates times weight.
    std::array<double, 3> slip{}; // Parameter-rounding drift bound per subdivision step.
};

/// UV parameter cell and subdivision depth on explicit search stack.
struct Cell {
    std::array<double, 4> rectangle{}; // Parameter box [u0, u1, v0, v1].
    int depth = 0; // Subdivision depth from initial knot cell.
    std::optional<Sight> sight; // Ray-frame Bernstein form, unset when unavailable.
};

/// Certified uniqueness chart paired with its emitted root slot index.
struct Chart {
    Root root; // Certified root and uniqueness chart.
    int result_index = -1; // Index in Result::roots, or -1 if behind origin.
};

/// Comparator ordering certified roots by increasing signed ray distance.
struct RootDistanceOrder {

    /// Return true when root a precedes root b along the ray.
    bool operator()(const Root& a, const Root& b) const {
        return a.distance < b.distance;
    }
};

/// Return true when all three components of Vector value are finite.
bool finite(const Vector& value) {
    return std::isfinite(value[0]) && std::isfinite(value[1]) && std::isfinite(value[2]);
}

/// Return true when all three coordinates of xyz value are finite.
bool finite(const xyz& value) {
    return std::isfinite(value[0]) && std::isfinite(value[1]) && std::isfinite(value[2]);
}

/// Return true when outer UV rectangle contains inner UV rectangle.
bool contains(const std::array<double, 4>& outer, const std::array<double, 4>& inner) {
    return outer[0] <= inner[0] && outer[1] >= inner[1] &&
        outer[2] <= inner[2] && outer[3] >= inner[3];
}

/// Return true when UV rectangles a and b have empty intersection.
bool disjoint(const std::array<double, 4>& a, const std::array<double, 4>& b) {
    return a[1] < b[0] || b[1] < a[0] || a[3] < b[2] || b[3] < a[2];
}

/// Return outward-rounded non-negative square of interval value.
nurbs_interval::Interval square(nurbs_interval::Interval value) {
    const double maximum = nurbs_interval::magnitude(value);
    double minimum = std::min(std::abs(value.lo), std::abs(value.hi));
    if (value.lo <= 0.0 && value.hi >= 0.0)
        minimum = 0.0;

    nurbs_interval::Interval result = nurbs_interval::outward(
        minimum * minimum,
        maximum * maximum
    );
    result.lo = std::max(0.0, result.lo);
    return result;
}

/// Return outward-rounded principal square root of interval value.
nurbs_interval::Interval square_root(nurbs_interval::Interval value) {
    if (!nurbs_interval::finite(value) || value.hi < 0.0) {
        const double inf = std::numeric_limits<double>::infinity();
        return {-inf, inf};
    }

    return nurbs_interval::outward(std::sqrt(std::max(0.0, value.lo)), std::sqrt(value.hi));
}

/// Build dominant-axis ray Frame for origin, direction, and surface knot spans.
Frame make_frame(
    const Point& origin,
    const Vector& direction,
    const std::array<std::vector<double>, 2>& spans
) {
    int k = 0;
    for (int d = 1; d < 3; ++d) {
        if (std::abs(direction[d]) > std::abs(direction[k]))
            k = d;
    }

    const double maximum = std::abs(direction[k]);
    Vector unit = direction / maximum;
    if (!unit.normalize_self())
        unit = Vector(0, 0, 0);

    double dom_sign = -1.0;
    if (direction[k] > 0.0)
        dom_sign = 1.0;

    Frame result{
        origin,
        unit,
        {origin[0], origin[1], origin[2]},
        {},
        {},
        k,
        dom_sign,
        {},
        spans
    };

    nurbs_interval::Interval squared;
    int index = 0;
    for (int d = 0; d < 3; ++d) {
        result.coefficients[d] = nurbs_interval::Interval(direction[d]) /
            nurbs_interval::Interval(maximum);
        squared = squared + square(result.coefficients[d]);
        if (d != k)
            result.transverse[index++] = d;
    }

    result.distance_scale = square_root(squared);
    return result;
}

/// Project homogeneous control point cv onto the two transverse ray planes.
std::array<nurbs_interval::Interval, 2> transverse(
    const nurbs_interval::Homogeneous& cv,
    const Frame& frame
) {
    std::array<nurbs_interval::Interval, 2> result;
    for (int d = 0; d < 2; ++d) {
        const int axis = frame.transverse[d];
        result[d] = frame.coefficients[frame.dominant] * cv[axis] -
            frame.coefficients[axis] * cv[frame.dominant];
    }

    return result;
}

/// Accumulate derivative enclosures on one Bezier sub-patch into result.derivative.
bool accumulate_patch_derivatives(
    const NurbsSurface& surface,
    const std::array<double, 4>& part,
    int p,
    int q,
    bool first_subpatch,
    const std::array<nurbs_interval::Interval, 2>* values,
    Bounds& result
) {
    for (int direction = 0; direction < 2; ++direction) {
        const nurbs_interval::Interval width = nurbs_interval::Interval(part[2 * direction + 1]) -
            nurbs_interval::Interval(part[2 * direction]);
        if (!(width.lo > 0.0))
            return false;

        const nurbs_interval::Interval factor =
            nurbs_interval::Interval(surface.degree(direction)) / width;
        bool initial = first_subpatch;
        int du = 0;
        if (direction == 0)
            du = 1;
        int dv = 0;
        if (direction == 1)
            dv = 1;
        for (int i = 0; i <= p - du; ++i) {
            for (int j = 0; j <= q - dv; ++j) {
                const std::array<nurbs_interval::Interval, 2>& low = values[i * (q + 1) + j];
                const std::array<nurbs_interval::Interval, 2>& high =
                    values[(i + du) * (q + 1) + j + dv];
                for (int d = 0; d < 2; ++d) {
                    const nurbs_interval::Interval deriv = factor * (high[d] - low[d]);
                    if (!nurbs_interval::finite(deriv))
                        return false;

                    if (initial) {
                        result.derivative[d][direction] = deriv;
                    } else {
                        result.derivative[d][direction] = nurbs_interval::interval_hull(
                            result.derivative[d][direction],
                            deriv
                        );
                    }
                }
                initial = false;
            }
        }
    }

    return true;
}

/// Compute certified Bezier transverse residual, forward, and Jacobian bounds on rectangle.
bool bounds(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& rectangle,
    Bounds& result,
    bool derivatives = true
) {
    std::array<std::vector<double>, 2> cuts;
    for (int d = 0; d < 2; ++d) {
        cuts[d] = {rectangle[2 * d]};
        for (double knot : frame.spans[d]) {
            if (knot > rectangle[2 * d] && knot < rectangle[2 * d + 1])
                cuts[d].push_back(knot);
        }
        cuts[d].push_back(rectangle[2 * d + 1]);
    }

    bool first = true;
    const int p = surface.degree(0);
    const int q = surface.degree(1);
    const int count = (p + 1) * (q + 1);
    nurbsknot::Scratch<nurbs_interval::Homogeneous, 36> controls(count);
    nurbsknot::Scratch<std::array<nurbs_interval::Interval, 2>, 36> values(count);
    result.controls.reserve((cuts[0].size() - 1) * (cuts[1].size() - 1) * count);

    for (std::size_t a = 1; a < cuts[0].size(); ++a) {
        for (std::size_t b = 1; b < cuts[1].size(); ++b) {
            const std::array<double, 4> part = {
                cuts[0][a - 1],
                cuts[0][a],
                cuts[1][b - 1],
                cuts[1][b]
            };
            if (!nurbs_interval::surface_controls(
                    surface,
                    part,
                    frame.origin_coordinates,
                    false,
                    controls.data
                )) {
                return false;
            }

            for (int k = 0; k < count; ++k) {
                const nurbs_interval::Homogeneous& cv = controls.data[k];
                const std::array<nurbs_interval::Interval, 2> val = transverse(cv, frame);
                const nurbs_interval::Interval fwd =
                    nurbs_interval::Interval(frame.sign) * cv[frame.dominant] / cv[3];
                if (!nurbs_interval::finite(val[0]) || !nurbs_interval::finite(val[1]) ||
                    !nurbs_interval::finite(fwd)) {
                    return false;
                }

                values.data[k] = val;
                result.controls.push_back(val);
                for (int d = 0; d < 2; ++d) {
                    if (first)
                        result.value[d] = val[d];
                    else
                        result.value[d] = nurbs_interval::interval_hull(result.value[d], val[d]);
                }
                if (first)
                    result.forward = fwd;
                else
                    result.forward = nurbs_interval::interval_hull(result.forward, fwd);
                first = false;
            }

            if (!derivatives)
                continue;

            if (!accumulate_patch_derivatives(
                    surface,
                    part,
                    p,
                    q,
                    a == 1 && b == 1,
                    values.data,
                    result
                )) {
                return false;
            }
        }
    }

    return !first;
}

/// Shift raw control point (i, j) around ray origin as homogeneous interval coordinates.
nurbs_interval::Homogeneous shifted_homogeneous_cv(
    const NurbsSurface& surface,
    const Frame& frame,
    int i,
    int j,
    double& weight
) {
    const double* cv = surface.cv(i, j);
    weight = 1.0;
    if (surface.is_rational())
        weight = cv[3];

    nurbs_interval::Homogeneous h;
    for (int d = 0; d < 3; ++d) {
        h[d] = nurbs_interval::Interval(cv[d]) -
            nurbs_interval::Interval(frame.origin_coordinates[d]) *
            nurbs_interval::Interval(weight);
    }
    h[3] = nurbs_interval::Interval(weight);
    return h;
}

/// A control of a surface as the ray sees it.
struct SeenControl {
    std::array<nurbs_interval::Interval, 2> across; // Its homogeneous offsets across the ray.
    double weight = 1.0; // Its weight.
    unsigned clear = 0; // Bit 0 when it lies behind the ray, bits 1 to 4 when it lies to one side.
};

/// The controls of a surface as the ray sees them, each looked at once.
struct SeenControls {
    std::vector<SeenControl> controls; // Row after row.
    int columns = 0; // Controls in a row.

    /// Return control (i, j).
    const SeenControl& at(int i, int j) const {
        return controls[static_cast<std::size_t>(i) * columns + j];
    }
};

/// Look at control (i, j) along the ray and note the sides it clears by tolerance.
SeenControl see_control(
    const NurbsSurface& surface,
    const Frame& frame,
    double tolerance,
    int i,
    int j
) {
    SeenControl seen;
    const nurbs_interval::Homogeneous h = shifted_homogeneous_cv(
        surface,
        frame,
        i,
        j,
        seen.weight
    );
    seen.across = transverse(h, frame);
    const double margin = tolerance * seen.weight;
    const nurbs_interval::Interval fwd = nurbs_interval::Interval(frame.sign) * h[frame.dominant];
    const std::array<bool, 5> clear = {
        fwd.hi < -margin,
        seen.across[0].lo > margin,
        seen.across[0].hi < -margin,
        seen.across[1].lo > margin,
        seen.across[1].hi < -margin
    };

    for (std::size_t k = 0; k < clear.size(); ++k)
        if (clear[k])
            seen.clear |= 1u << k;

    return seen;
}

/// Look at every control of a surface along the ray.
SeenControls see_controls(const NurbsSurface& surface, const Frame& frame, double tolerance) {
    SeenControls seen;
    const int rows = surface.cv_count(0);
    seen.columns = surface.cv_count(1);
    seen.controls.reserve(static_cast<std::size_t>(rows) * seen.columns);

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < seen.columns; ++j)
            seen.controls.push_back(see_control(
                surface,
                frame,
                tolerance,
                i,
                j
            ));

    return seen;
}

/// Return true when the controls [i0, i1) x [j0, j1) clear the ray by tolerance.
bool cleared(
    const SeenControls& seen,
    double tolerance,
    int i0,
    int i1,
    int j0,
    int j1
) {
    unsigned clear = 31u;
    double mid0 = 0.0;
    double mid1 = 0.0;

    for (int i = i0; i < i1; ++i)
        for (int j = j0; j < j1; ++j)
            clear &= seen.at(i, j).clear;

    if (clear != 0)
        return true;

    for (int i = i0; i < i1; ++i) {
        for (int j = j0; j < j1; ++j) {
            const SeenControl& control = seen.at(i, j);
            mid0 += std::midpoint(control.across[0].lo, control.across[0].hi);
            mid1 += std::midpoint(control.across[1].lo, control.across[1].hi);
        }
    }

    const double len = std::hypot(mid0, mid1);
    if (!(len > 0.0) || !std::isfinite(len))
        return false;

    const double ax = mid0 / len;
    const double ay = mid1 / len;
    for (int i = i0; i < i1; ++i) {
        for (int j = j0; j < j1; ++j) {
            const SeenControl& control = seen.at(i, j);
            const nurbs_interval::Interval proj =
                nurbs_interval::Interval(ax) * control.across[0] +
                nurbs_interval::Interval(ay) * control.across[1];
            if (!(proj.lo > 2.0 * tolerance * control.weight))
                return false;
        }
    }

    return true;
}

/// Return true when Bezier transverse hull separates strictly from the ray line.
bool separated(const Bounds& value) {
    if (value.forward.hi < 0.0)
        return true;

    for (nurbs_interval::Interval coordinate : value.value) {
        if (coordinate.lo > 0.0 || coordinate.hi < 0.0)
            return true;
    }

    for (std::size_t i = 1; i < value.controls.size(); ++i) {
        const std::array<nurbs_interval::Interval, 2>& a = value.controls[i - 1];
        const std::array<nurbs_interval::Interval, 2>& b = value.controls[i];
        std::array<double, 2> axis = {
            std::midpoint(a[1].lo, a[1].hi) - std::midpoint(b[1].lo, b[1].hi),
            std::midpoint(b[0].lo, b[0].hi) - std::midpoint(a[0].lo, a[0].hi)
        };
        const double length = std::max(std::abs(axis[0]), std::abs(axis[1]));
        if (!std::isfinite(length) || length == 0.0)
            continue;

        axis[0] /= length;
        axis[1] /= length;
        bool positive = true;
        bool negative = true;
        for (const std::array<nurbs_interval::Interval, 2>& ctrl : value.controls) {
            const nurbs_interval::Interval projection =
                nurbs_interval::Interval(axis[0]) * ctrl[0] +
                nurbs_interval::Interval(axis[1]) * ctrl[1];
            positive = positive && projection.lo > 0.0;
            negative = negative && projection.hi < 0.0;
        }
        if (positive || negative)
            return true;
    }

    return false;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Interval Krawczyk contractor and Newton polishing
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Contract normalized Krawczyk operator rows and populate enclosure and uniqueness on result.
bool contract_krawczyk_rows(
    const Frame& frame,
    const std::array<double, 4>& rectangle,
    const std::array<double, 2>& center,
    const std::array<double, 2>& scale,
    const std::array<nurbs_interval::Interval, 2>& lower,
    const std::array<nurbs_interval::Interval, 2>& upper,
    const std::array<nurbs_interval::Interval, 2>& normalized,
    const std::array<nurbs_interval::Interval, 2>& point_value,
    const std::array<std::array<nurbs_interval::Interval, 2>, 2>& jacobian,
    const std::array<std::array<double, 2>, 2>& inverse,
    Krawczyk& result
) {
    bool inclusion = true;
    double contraction = 0.0;

    for (int i = 0; i < 2; ++i) {
        nurbs_interval::Interval image;
        nurbs_interval::Interval row_norm;
        for (int j = 0; j < 2; ++j) {
            if (!std::isfinite(inverse[i][j]))
                return false;

            image = image - nurbs_interval::Interval(inverse[i][j]) * point_value[j];
            double diag = 0.0;
            if (i == j)
                diag = 1.0;

            nurbs_interval::Interval coefficient(diag);
            for (int k = 0; k < 2; ++k) {
                coefficient = coefficient -
                    nurbs_interval::Interval(inverse[i][k]) * jacobian[k][j];
            }

            row_norm = row_norm + nurbs_interval::Interval(nurbs_interval::magnitude(coefficient));
            image = image + coefficient * normalized[j];
        }

        if (!nurbs_interval::finite(image) || !nurbs_interval::finite(row_norm))
            return false;

        contraction = std::max(contraction, row_norm.hi);
        inclusion = inclusion && image.lo > lower[i].hi && image.hi < upper[i].lo;
        const nurbs_interval::Interval absolute =
            nurbs_interval::Interval(center[i]) + nurbs_interval::Interval(scale[i]) * image;
        result.enclosure[2 * i] = std::max(rectangle[2 * i], absolute.lo);
        result.enclosure[2 * i + 1] = std::min(rectangle[2 * i + 1], absolute.hi);
        if (result.enclosure[2 * i] > result.enclosure[2 * i + 1])
            result.empty = true;
    }

    result.valid = true;
    result.contraction = contraction;
    result.unique = !result.empty && inclusion && contraction < 1.0;
    if (result.unique) {
        const nurbs_interval::Interval det_r =
            nurbs_interval::Interval(inverse[0][0]) * nurbs_interval::Interval(inverse[1][1]) -
            nurbs_interval::Interval(inverse[0][1]) * nurbs_interval::Interval(inverse[1][0]);
        int det_sign = 0;
        if (det_r.lo > 0.0)
            det_sign = 1;
        else if (det_r.hi < 0.0)
            det_sign = -1;

        int parity = -1;
        if (frame.dominant % 2 == 0)
            parity = 1;

        result.crossing = det_sign * parity * static_cast<int>(frame.sign);
        result.unique = result.crossing != 0;
    }

    return true;
}

/// Evaluate interval Krawczyk operator on UV rectangle using known or fresh Bounds.
Krawczyk krawczyk(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& rectangle,
    const Bounds* known = nullptr
) {
    Krawczyk result;
    Bounds range;
    if (known != nullptr) {
        range = *known;
    } else if (!bounds(
            surface,
            frame,
            rectangle,
            range
        )) {
        return result;
    }

    std::array<double, 2> center{};
    std::array<double, 2> scale{};
    std::array<nurbs_interval::Interval, 2> normalized{};
    std::array<nurbs_interval::Interval, 2> lower{};
    std::array<nurbs_interval::Interval, 2> upper{};
    std::array<double, 4> at_center{};

    for (int d = 0; d < 2; ++d) {
        center[d] = std::midpoint(rectangle[2 * d], rectangle[2 * d + 1]);
        scale[d] = rectangle[2 * d + 1] - rectangle[2 * d];
        if (!(scale[d] > 0.0) || !std::isfinite(scale[d]))
            return result;

        lower[d] = (nurbs_interval::Interval(rectangle[2 * d]) -
            nurbs_interval::Interval(center[d])) / nurbs_interval::Interval(scale[d]);
        upper[d] = (nurbs_interval::Interval(rectangle[2 * d + 1]) -
            nurbs_interval::Interval(center[d])) / nurbs_interval::Interval(scale[d]);
        normalized[d] = {lower[d].lo, upper[d].hi};
        at_center[2 * d] = center[d];
        at_center[2 * d + 1] = center[d];
    }

    const int n_cv = surface.order(0) * surface.order(1);
    nurbsknot::Scratch<nurbs_interval::Homogeneous, 36> center_controls(n_cv);
    if (!nurbs_interval::surface_controls(
            surface,
            at_center,
            frame.origin_coordinates,
            false,
            center_controls.data
        )) {
        return result;
    }

    const nurbs_interval::Homogeneous& c0 = center_controls.data[0];
    const std::array<nurbs_interval::Interval, 2> point_value = transverse(c0, frame);
    const nurbs_interval::Interval center_fwd =
        nurbs_interval::Interval(frame.sign) * c0[frame.dominant] / c0[3];
    if (!nurbs_interval::finite(point_value[0]) || !nurbs_interval::finite(point_value[1]) ||
        !nurbs_interval::finite(center_fwd)) {
        return result;
    }

    std::array<std::array<nurbs_interval::Interval, 2>, 2> jacobian{};
    std::array<std::array<double, 2>, 2> middle{};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            jacobian[i][j] = range.derivative[i][j] * nurbs_interval::Interval(scale[j]);
            middle[i][j] = std::midpoint(jacobian[i][j].lo, jacobian[i][j].hi);
        }
    }

    const double det = middle[0][0] * middle[1][1] - middle[0][1] * middle[1][0];
    if (!std::isfinite(det) || det == 0.0)
        return result;

    const std::array<std::array<double, 2>, 2> inverse = {{
        {middle[1][1] / det, -middle[0][1] / det},
        {-middle[1][0] / det, middle[0][0] / det}
    }};

    contract_krawczyk_rows(
        frame,
        rectangle,
        center,
        scale,
        lower,
        upper,
        normalized,
        point_value,
        jacobian,
        inverse,
        result
    );
    return result;
}

/// Polish approximate UV root inside chart by 2D Newton iteration up to 32 steps.
bool polish(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& chart,
    double tolerance,
    double& u,
    double& v
) {
    for (int iteration = 0; iteration < 32; ++iteration) {
        std::array<xyz, 6> jet;
        if (!surface.jet(
                u,
                v,
                1,
                jet
            )) {
            return false;
        }

        const std::array<Vector, 3> values = {Vector(jet[0]), Vector(jet[1]), Vector(jet[2])};
        if (!finite(values[0]) || !finite(values[1]) || !finite(values[2]))
            return false;

        const Vector residual = Point(values[0][0], values[0][1], values[0][2]) - frame.origin;
        std::array<double, 2> f{};
        std::array<std::array<double, 2>, 2> j{};
        for (int d = 0; d < 2; ++d) {
            const int axis = frame.transverse[d];
            f[d] = frame.direction[frame.dominant] * residual[axis] -
                frame.direction[axis] * residual[frame.dominant];
            for (int parameter = 0; parameter < 2; ++parameter) {
                const Vector& derivative = values[2 - parameter];
                j[d][parameter] = frame.direction[frame.dominant] * derivative[axis] -
                    frame.direction[axis] * derivative[frame.dominant];
            }
        }

        const double determinant = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if (!std::isfinite(determinant) || determinant == 0.0)
            return false;

        const double a = (j[1][1] * f[0] - j[0][1] * f[1]) / determinant;
        const double b = (j[0][0] * f[1] - j[1][0] * f[0]) / determinant;
        const double displacement = (values[2] * a + values[1] * b).magnitude();
        const double lateral = residual.cross(frame.direction).magnitude();
        if (!std::isfinite(displacement) || !std::isfinite(lateral))
            return false;
        if (displacement <= tolerance * 0.125 && lateral <= tolerance * 0.125)
            return true;

        const double next_u = std::clamp(u - a, chart[0], chart[1]);
        const double next_v = std::clamp(v - b, chart[2], chart[3]);
        if (next_u == u && next_v == v)
            return false;

        u = next_u;
        v = next_v;
    }

    return false;
}

/// Shrink an enclosure to a box about its polished root that the Krawczyk test proves to hold it.
bool shrink_to_root(
    const NurbsSurface& surface,
    const Frame& frame,
    double tolerance,
    const std::array<double, 2>& centre,
    std::array<double, 4>& enclosure
) {
    std::array<xyz, 6> jet;
    if (!surface.jet(
            centre[0],
            centre[1],
            1,
            jet
        )) {
        return false;
    }

    std::array<double, 4> box = enclosure;
    for (int d = 0; d < 2; ++d) {
        const double speed = jet[2 - d].length();
        if (!std::isfinite(speed) || !(speed > 0.0))
            return false;

        const double reach = 0.25 * tolerance / speed;
        box[2 * d] = std::max(enclosure[2 * d], centre[d] - reach);
        box[2 * d + 1] = std::min(enclosure[2 * d + 1], centre[d] + reach);
        if (!(box[2 * d] < box[2 * d + 1]))
            return false;
    }

    if (box == enclosure)
        return false;

    const Krawczyk proof = krawczyk(surface, frame, box);
    if (!proof.valid || proof.empty || !proof.unique)
        return false;

    enclosure = proof.enclosure;
    return true;
}

/// Tighten certified enclosure until world point and distance error lie within tolerance.
bool root_value(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& chart,
    std::array<double, 4> enclosure,
    int crossing,
    double tolerance,
    bool include_origin,
    Root& root
) {
    for (int iteration = 0; iteration < 24; ++iteration) {
        double u = std::midpoint(enclosure[0], enclosure[1]);
        double v = std::midpoint(enclosure[2], enclosure[3]);
        if (polish(
                surface,
                frame,
                chart,
                tolerance,
                u,
                v
            )) {
            if (iteration == 0 && shrink_to_root(
                    surface,
                    frame,
                    tolerance,
                    {u, v},
                    enclosure
                )) {
                continue;
            }

            const Point point(surface.point(u, v));
            nurbs_interval::SurfaceBounds world;
            if (finite(point) && nurbs_interval::surface_bounds(
                    surface,
                    enclosure,
                    frame.origin_coordinates,
                    world,
                    false
                )) {
                nurbs_interval::Interval squared;
                for (int d = 0; d < 3; ++d) {
                    const nurbs_interval::Interval delta =
                        nurbs_interval::Interval(point[d]) -
                        nurbs_interval::Interval(frame.origin[d]);
                    squared = squared + square(world.point[d] - delta);
                }

                const nurbs_interval::Interval error = square_root(squared);
                const nurbs_interval::Interval distance =
                    nurbs_interval::Interval(frame.sign) * world.point[frame.dominant] *
                    frame.distance_scale;
                const nurbs_interval::Interval width =
                    nurbs_interval::Interval(distance.hi) - nurbs_interval::Interval(distance.lo);
                const bool origin_ok = include_origin || distance.lo > 0.0 || distance.hi < 0.0;
                if (nurbs_interval::finite(error) && error.hi <= tolerance &&
                    nurbs_interval::finite(distance) && width.hi <= tolerance && origin_ok) {
                    root = {
                        point,
                        u,
                        v,
                        std::midpoint(distance.lo, distance.hi),
                        enclosure,
                        chart,
                        {distance.lo, distance.hi},
                        crossing
                    };
                    root.tightenings = iteration;
                    return true;
                }
            }
        }

        const Krawczyk next = krawczyk(surface, frame, enclosure);
        if (!next.valid || next.empty || next.enclosure == enclosure)
            return false;

        enclosure = next.enclosure;
    }

    return false;
}

/// Expand UV rectangle by one cell width on each side within domain.
std::array<double, 4> expand(
    const std::array<double, 4>& rectangle,
    const std::array<double, 4>& domain
) {
    std::array<double, 4> result{};
    for (int d = 0; d < 2; ++d) {
        const double width = rectangle[2 * d + 1] - rectangle[2 * d];
        result[2 * d] = std::max(domain[2 * d], rectangle[2 * d] - width);
        result[2 * d + 1] = std::min(domain[2 * d + 1], rectangle[2 * d + 1] + width);
    }

    return result;
}

/// Deduplicate certified root against existing uniqueness charts and append forward hits.
bool append(
    Result& result,
    std::vector<Chart>& charts,
    Root root,
    bool include_origin
) {
    int index = -1;
    for (const Chart& chart : charts) {
        const bool covered = contains(chart.root.chart, root.enclosure) ||
            contains(root.chart, chart.root.enclosure);
        if (covered) {
            index = chart.result_index;
            charts.push_back({std::move(root), index});
            return true;
        }
    }

    for (const Root& previous : result.roots) {
        if (!disjoint(previous.enclosure, root.enclosure))
            return false;
    }

    if (root.distance_enclosure[0] > 0.0 || (include_origin && root.distance_enclosure[1] >= 0.0)) {
        index = static_cast<int>(result.roots.size());
        result.roots.push_back(root);
    }

    charts.push_back({std::move(root), index});
    return true;
}

/// Mark surface-ray Result incomplete with diagnostic failure reason.
void fail(Result& result, const std::string& reason) {
    result.complete = false;
    result.failure = reason;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Fast four-corner bilinear patch solver
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Evaluate interval bilinear blend of four corner values over [0, 1]^2 parameters (s, t).
nurbs_interval::Interval bilinear(
    nurbs_interval::Interval c00,
    nurbs_interval::Interval c01,
    nurbs_interval::Interval c10,
    nurbs_interval::Interval c11,
    nurbs_interval::Interval s,
    nurbs_interval::Interval t
) {
    const nurbs_interval::Interval one(1.0);
    return (one - s) * ((one - t) * c00 + t * c01) + s * ((one - t) * c10 + t * c11);
}

/// Return true when corners a and b of a 2x2 surface have bit-identical 3D coordinates.
bool same_bilinear_corner(const NurbsSurface& surface, int a, int b) {
    const double* ca = surface.cv(a / 2, a % 2);
    const double* cb = surface.cv(b / 2, b % 2);
    return std::equal(ca, ca + 3, cb);
}

/// Return true when one transverse coordinate vanishes on side (a, b) with strict sign opposite.
bool exact_bilinear_side(
    const std::vector<std::array<nurbs_interval::Interval, 2>>& f,
    int a,
    int b,
    int c,
    int d
) {
    for (int k = 0; k < 2; ++k) {
        const bool zero_edge = f[a][k].lo == 0.0 && f[a][k].hi == 0.0 &&
            f[b][k].lo == 0.0 && f[b][k].hi == 0.0;
        const bool strict_opp = (f[c][k].lo > 0.0 && f[d][k].lo > 0.0) ||
            (f[c][k].hi < 0.0 && f[d][k].hi < 0.0);
        if (zero_edge && strict_opp)
            return true;
    }

    return false;
}

/// Test whether normalized coordinate value lies strictly inside [0, 1] or touches patch rim.
bool check_bilinear_side(
    const std::vector<std::array<nurbs_interval::Interval, 2>>& f,
    nurbs_interval::Interval value,
    double margin,
    const std::array<int, 4>& corners,
    bool top,
    bool& rim,
    bool& exact
) {
    const bool low = value.lo <= 0.0 && value.hi >= 0.0;
    if (low || (top && value.lo <= 1.0 && value.hi >= 1.0)) {
        rim = true;
        bool side_ok = false;
        if (low) {
            side_ok = exact_bilinear_side(
                f,
                corners[0],
                corners[1],
                corners[2],
                corners[3]
            );
        } else {
            side_ok = exact_bilinear_side(
                f,
                corners[2],
                corners[3],
                corners[0],
                corners[1]
            );
        }
        exact = exact && side_ok;
        return true;
    }

    return value.lo > margin && (!top || value.hi < 1.0 - margin);
}

/// Return 2D interval determinant a[0]*b[1] - a[1]*b[0].
nurbs_interval::Interval pair_cross(
    const std::array<nurbs_interval::Interval, 2>& a,
    const std::array<nurbs_interval::Interval, 2>& b
) {
    return a[0] * b[1] - a[1] * b[0];
}

/// Solve collapsed triangular 2x2 bilinear patch by interval barycentric coordinates.
bool solve_collapsed_bilinear_triangle(
    const std::vector<std::array<nurbs_interval::Interval, 2>>& f,
    const std::array<int, 7>& tri,
    std::array<nurbs_interval::Interval, 2>& box,
    int& sign,
    bool& rim,
    bool& exact,
    bool& clear_miss
) {
    clear_miss = false;
    const std::array<nurbs_interval::Interval, 2>& start = f[tri[2]];
    const std::array<nurbs_interval::Interval, 2> base = {
        f[tri[3]][0] - start[0],
        f[tri[3]][1] - start[1]
    };
    const std::array<nurbs_interval::Interval, 2> apex = {
        f[tri[4]][0] - start[0],
        f[tri[4]][1] - start[1]
    };
    const std::array<nurbs_interval::Interval, 2> back = {
        nurbs_interval::Interval(0.0) - start[0],
        nurbs_interval::Interval(0.0) - start[1]
    };

    const nurbs_interval::Interval area = pair_cross(base, apex);
    if (!nurbs_interval::finite(area) || (area.lo <= 0.0 && area.hi >= 0.0))
        return false;

    const nurbs_interval::Interval along = pair_cross(back, apex) / area;
    const nurbs_interval::Interval up = pair_cross(base, back) / area;
    const nurbs_interval::Interval rest = nurbs_interval::Interval(1.0) - along - up;
    const bool bary_finite = nurbs_interval::finite(along) &&
        nurbs_interval::finite(up) && nurbs_interval::finite(rest);
    if (!bary_finite)
        return false;

    const double max_w = std::max({along.hi - along.lo, up.hi - up.lo, rest.hi - rest.lo});
    const double margin = 16.0 * max_w + 1e-9;
    if (along.hi < -margin || up.hi < -margin || rest.hi < -margin) {
        clear_miss = true;
        return true;
    }

    const int b0 = tri[2];
    const int b1 = tri[3];
    const int top = tri[4];
    if (!(up.hi < 0.99))
        return false;
    if (!check_bilinear_side(
            f,
            along,
            margin,
            {b0, top, b1, b1},
            false,
            rim,
            exact
        )) {
        return false;
    }
    if (!check_bilinear_side(
            f,
            up,
            margin,
            {b0, b1, top, top},
            false,
            rim,
            exact
        )) {
        return false;
    }
    if (!check_bilinear_side(
            f,
            rest,
            margin,
            {b1, top, b0, b0},
            false,
            rim,
            exact
        )) {
        return false;
    }

    const nurbs_interval::Interval height = nurbs_interval::Interval(1.0) - up;
    const bool flipped = tri[6] != 0;
    box[tri[5]] = along / height;
    if (flipped)
        box[1 - tri[5]] = height;
    else
        box[1 - tri[5]] = up;

    int area_sign = -1;
    if (area.lo > 0.0)
        area_sign = 1;
    int orient_sign = 1;
    if ((tri[5] != 0) != flipped)
        orient_sign = -1;

    sign = area_sign * orient_sign;
    return true;
}

/// Solve non-degenerate 2x2 bilinear patch by one interval Krawczyk step from affine root.
bool solve_quad_bilinear_patch(
    const std::vector<std::array<nurbs_interval::Interval, 2>>& f,
    std::array<nurbs_interval::Interval, 2>& box,
    int& sign,
    bool& rim,
    bool& exact,
    bool& clear_miss
) {
    clear_miss = false;
    std::array<std::array<nurbs_interval::Interval, 2>, 2> jacobian{};
    std::array<std::array<double, 2>, 2> middle{};
    for (int d = 0; d < 2; ++d) {
        jacobian[d][0] = nurbs_interval::interval_hull(f[2][d] - f[0][d], f[3][d] - f[1][d]);
        jacobian[d][1] = nurbs_interval::interval_hull(f[1][d] - f[0][d], f[3][d] - f[2][d]);
        for (int k = 0; k < 2; ++k)
            middle[d][k] = std::midpoint(jacobian[d][k].lo, jacobian[d][k].hi);
    }

    const double det = middle[0][0] * middle[1][1] - middle[0][1] * middle[1][0];
    if (!std::isfinite(det) || det == 0.0)
        return false;

    const std::array<std::array<double, 2>, 2> inverse = {{
        {middle[1][1] / det, -middle[0][1] / det},
        {-middle[1][0] / det, middle[0][0] / det}
    }};

    std::array<double, 2> center{};
    for (int i = 0; i < 2; ++i) {
        const double raw = -inverse[i][0] * std::midpoint(f[0][0].lo, f[0][0].hi) -
            inverse[i][1] * std::midpoint(f[0][1].lo, f[0][1].hi);
        center[i] = std::clamp(raw, 0.0, 1.0);
        if (!std::isfinite(center[i]))
            return false;
    }

    const nurbs_interval::Interval cu(center[0]);
    const nurbs_interval::Interval cv(center[1]);
    const std::array<nurbs_interval::Interval, 2> at_center = {
        bilinear(
            f[0][0],
            f[1][0],
            f[2][0],
            f[3][0],
            cu,
            cv
        ),
        bilinear(
            f[0][1],
            f[1][1],
            f[2][1],
            f[3][1],
            cu,
            cv
        )
    };

    double contraction = 0.0;
    bool outside = false;
    bool settled = true;
    for (int i = 0; i < 2; ++i) {
        nurbs_interval::Interval image(center[i]);
        nurbs_interval::Interval row_norm;
        for (int j = 0; j < 2; ++j) {
            image = image - nurbs_interval::Interval(inverse[i][j]) * at_center[j];
            double diag = 0.0;
            if (i == j)
                diag = 1.0;

            nurbs_interval::Interval coefficient(diag);
            for (int k = 0; k < 2; ++k) {
                coefficient = coefficient -
                    nurbs_interval::Interval(inverse[i][k]) * jacobian[k][j];
            }

            row_norm = row_norm + nurbs_interval::Interval(nurbs_interval::magnitude(coefficient));
            const nurbs_interval::Interval cj(center[j]);
            const double span_lo = (nurbs_interval::Interval(0.0) - cj).lo;
            const double span_hi = (nurbs_interval::Interval(1.0) - cj).hi;
            image = image + coefficient * nurbs_interval::Interval(span_lo, span_hi);
        }

        if (!nurbs_interval::finite(image) || !nurbs_interval::finite(row_norm))
            return false;

        const double margin = 16.0 * (image.hi - image.lo) + 1e-12;
        contraction = std::max(contraction, row_norm.hi);
        outside = outside || image.hi < -margin || image.lo > 1.0 + margin;

        std::array<int, 4> side_corners{0, 2, 1, 3};
        if (i == 0)
            side_corners = {0, 1, 2, 3};

        const bool side_settled = check_bilinear_side(
            f,
            image,
            margin,
            side_corners,
            true,
            rim,
            exact
        );
        settled = side_settled && settled;
        box[i] = image;
    }

    if (outside) {
        clear_miss = true;
        return true;
    }

    const nurbs_interval::Interval det_r =
        nurbs_interval::Interval(inverse[0][0]) * nurbs_interval::Interval(inverse[1][1]) -
        nurbs_interval::Interval(inverse[0][1]) * nurbs_interval::Interval(inverse[1][0]);
    sign = 0;
    if (det_r.lo > 0.0)
        sign = 1;
    else if (det_r.hi < 0.0)
        sign = -1;

    return settled && contraction < 1.0 && sign != 0;
}

/// Finalize world point, distance enclosure, and boundary checks for a 2x2 bilinear root.
bool finalize_bilinear_root(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<std::array<nurbs_interval::Interval, 3>, 4>& corners,
    std::array<nurbs_interval::Interval, 2>& box,
    int sign,
    bool rim,
    bool exact,
    double tolerance,
    const Options& options,
    Result& result
) {
    Root root;
    root.chart = {
        surface.m_nurbsknot[0][0],
        surface.m_nurbsknot[0][1],
        surface.m_nurbsknot[1][0],
        surface.m_nurbsknot[1][1]
    };
    for (int i = 0; i < 2; ++i) {
        box[i] = {std::max(box[i].lo, 0.0), std::min(box[i].hi, 1.0)};
        const nurbs_interval::Interval c0(root.chart[2 * i]);
        const nurbs_interval::Interval c1(root.chart[2 * i + 1]);
        const nurbs_interval::Interval param = c0 + (c1 - c0) * box[i];
        root.enclosure[2 * i] = std::max(root.chart[2 * i], param.lo);
        root.enclosure[2 * i + 1] = std::min(root.chart[2 * i + 1], param.hi);
    }

    root.u = std::midpoint(root.enclosure[0], root.enclosure[1]);
    root.v = std::midpoint(root.enclosure[2], root.enclosure[3]);
    root.point = Point(surface.point(root.u, root.v));

    nurbs_interval::Interval squared;
    nurbs_interval::Interval forward;
    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval world = bilinear(
            corners[0][d],
            corners[1][d],
            corners[2][d],
            corners[3][d],
            box[0],
            box[1]
        );
        const nurbs_interval::Interval pt_off =
            nurbs_interval::Interval(root.point[d]) - nurbs_interval::Interval(frame.origin[d]);
        squared = squared + square(world - pt_off);
        if (d == frame.dominant)
            forward = world;
    }

    const nurbs_interval::Interval error = square_root(squared);
    const nurbs_interval::Interval distance =
        nurbs_interval::Interval(frame.sign) * forward * frame.distance_scale;
    const nurbs_interval::Interval dist_w =
        nurbs_interval::Interval(distance.hi) - nurbs_interval::Interval(distance.lo);
    const bool bad_error = !finite(root.point) || !nurbs_interval::finite(error) ||
        !(error.hi <= tolerance * 0.0625);
    if (bad_error || !nurbs_interval::finite(distance) || !(dist_w.hi <= tolerance * 0.0625)) {
        return false;
    }

    if (rim) {
        if (distance.hi < -tolerance)
            return true;

        const double eps = std::numeric_limits<double>::epsilon();
        for (int d = 0; d < 2; ++d) {
            const double span = root.chart[2 * d + 1] - root.chart[2 * d];
            const double end0 = std::abs(root.chart[2 * d]);
            const double end1 = std::abs(root.chart[2 * d + 1]);
            const double max_end = std::max(end0, end1);
            if (!(std::ldexp(span, -(options.max_depth + 1) / 2) > 4.0 * eps * max_end))
                return false;
        }
        if (!exact || !(distance.lo > tolerance) || options.max_cells < 65536)
            return false;

        fail(result, "Surface ray root isolation depth exceeded");
        return true;
    }

    if (!(options.include_origin || distance.lo > 0.0 || distance.hi < 0.0))
        return false;

    root.distance = std::midpoint(distance.lo, distance.hi);
    root.distance_enclosure = {distance.lo, distance.hi};
    int parity = -1;
    if (frame.dominant % 2 == 0)
        parity = 1;

    root.crossing = sign * parity * static_cast<int>(frame.sign);
    if (distance.lo > 0.0 || (options.include_origin && distance.hi >= 0.0))
        result.roots.push_back(std::move(root));

    return true;
}

/// Fast non-subdividing solver for non-rational 2x2 bilinear patches.
bool bilinear_roots(
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& direction,
    double tolerance,
    const Options& options,
    Result& result
) {
    const bool is_bilinear = !surface.m_is_rat && surface.m_order[0] == 2 &&
        surface.m_order[1] == 2 && surface.m_cv_count[0] == 2 && surface.m_cv_count[1] == 2;
    if (!is_bilinear)
        return false;

    static const std::array<std::vector<double>, 2> none;
    const Frame frame = make_frame(origin, direction, none);
    std::array<std::array<nurbs_interval::Interval, 3>, 4> corners{};
    Bounds cell;

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            const double* cv = surface.cv(i, j);
            nurbs_interval::Homogeneous q;
            for (int d = 0; d < 3; ++d) {
                const nurbs_interval::Interval diff =
                    nurbs_interval::Interval(cv[d]) -
                    nurbs_interval::Interval(frame.origin_coordinates[d]);
                corners[2 * i + j][d] = diff;
                q[d] = diff;
            }
            q[3] = nurbs_interval::Interval(1.0);

            const std::array<nurbs_interval::Interval, 2> val = transverse(q, frame);
            const nurbs_interval::Interval fwd =
                nurbs_interval::Interval(frame.sign) * q[frame.dominant];
            if (!nurbs_interval::finite(val[0]) || !nurbs_interval::finite(val[1]) ||
                !nurbs_interval::finite(fwd)) {
                return false;
            }

            for (int d = 0; d < 2; ++d) {
                if (cell.controls.empty())
                    cell.value[d] = val[d];
                else
                    cell.value[d] = nurbs_interval::interval_hull(cell.value[d], val[d]);
            }
            if (cell.controls.empty())
                cell.forward = fwd;
            else
                cell.forward = nurbs_interval::interval_hull(cell.forward, fwd);
            cell.controls.push_back(val);
        }
    }

    if (separated(cell))
        return true;

    for (int d = 0; d < 2; ++d) {
        if (cell.value[d].lo == 0.0 && cell.value[d].hi == 0.0) {
            fail(result, "Surface ray is tangent, coincident or rank deficient");
            return true;
        }
    }

    std::array<nurbs_interval::Interval, 2> box{};
    int sign = 0;
    bool rim = false;
    bool exact = true;
    bool clear_miss = false;

    const std::array<std::array<int, 7>, 4> triangles = {{
        {1, 3, 0, 2, 1, 0, 0},
        {0, 2, 1, 3, 0, 0, 1},
        {2, 3, 0, 1, 2, 1, 0},
        {0, 1, 2, 3, 0, 1, 1}
    }};

    int tri_idx = -1;
    for (int t = 0; t < 4; ++t) {
        if (same_bilinear_corner(surface, triangles[t][0], triangles[t][1])) {
            tri_idx = t;
            break;
        }
    }

    if (tri_idx >= 0) {
        if (!solve_collapsed_bilinear_triangle(
                cell.controls,
                triangles[tri_idx],
                box,
                sign,
                rim,
                exact,
                clear_miss
            )) {
            return false;
        }
    } else if (!solve_quad_bilinear_patch(
            cell.controls,
            box,
            sign,
            rim,
            exact,
            clear_miss
        )) {
        return false;
    }

    if (clear_miss)
        return true;

    return finalize_bilinear_root(
        surface,
        frame,
        corners,
        box,
        sign,
        rim,
        exact,
        tolerance,
        options,
        result
    );
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Implicit analytic form accelerator
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Return a + weight * b for degree-4 interval polynomials.
std::array<nurbs_interval::Interval, 5> plus(
    const std::array<nurbs_interval::Interval, 5>& a,
    double weight,
    const std::array<nurbs_interval::Interval, 5>& b
) {
    std::array<nurbs_interval::Interval, 5> result{};
    for (int k = 0; k < 5; ++k)
        result[k] = a[k] + nurbs_interval::Interval(weight) * b[k];

    return result;
}

/// Multiply two interval polynomials truncated at degree 4.
std::array<nurbs_interval::Interval, 5> times(
    const std::array<nurbs_interval::Interval, 5>& a,
    const std::array<nurbs_interval::Interval, 5>& b
) {
    std::array<nurbs_interval::Interval, 5> result{};
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; i + j < 5; ++j)
            result[i + j] = result[i + j] + a[i] * b[j];
    }

    return result;
}

/// Evaluate degree-4 interval polynomial g at interval s by Horner's rule.
nurbs_interval::Interval value(
    const std::array<nurbs_interval::Interval, 5>& g,
    nurbs_interval::Interval s
) {
    nurbs_interval::Interval result = g[4];
    for (int k = 3; k >= 0; --k)
        result = result * s + g[k];

    return result;
}

/// Restrict implicit algebraic surface equation f onto ray line start + s * direction.
std::array<nurbs_interval::Interval, 5> along_line(
    const nurbs_implicit::Implicit& f,
    const std::array<double, 3>& origin,
    const std::array<nurbs_interval::Interval, 3>& start,
    const Vector& direction
) {
    std::array<nurbs_interval::Interval, 5> along{};
    std::array<nurbs_interval::Interval, 5> sq_sum{};
    std::array<nurbs_interval::Interval, 5> constant{};

    for (int k = 0; k < 3; ++k) {
        const std::array<nurbs_interval::Interval, 5> e = {
            start[k] + nurbs_interval::Interval(origin[k] - f.point[k]),
            nurbs_interval::Interval(direction[k])
        };
        along = plus(along, f.axis[k], e);
        sq_sum = plus(sq_sum, 1.0, times(e, e));
    }

    constant[0] = nurbs_interval::Interval(1.0);
    const std::array<nurbs_interval::Interval, 5> height = times(along, along);
    if (f.kind == 1)
        return along;
    if (f.kind == 2)
        return plus(sq_sum, -f.radius * f.radius, constant);
    if (f.kind == 3)
        return plus(plus(sq_sum, -1.0, height), -f.radius * f.radius, constant);
    if (f.kind == 4) {
        const double cosine = std::cos(f.radius);
        return plus(height, -cosine * cosine, sq_sum);
    }

    const double major = f.radius * f.radius;
    const std::array<nurbs_interval::Interval, 5> shell =
        plus(sq_sum, major - f.minor * f.minor, constant);
    return plus(times(shell, shell), -4.0 * major, plus(sq_sum, -1.0, height));
}

/// Isolate monotone parameter intervals in [near, far] where |g(s)| <= band.
bool stretches(
    const std::array<nurbs_interval::Interval, 5>& g,
    double band,
    double near,
    double far,
    std::vector<std::array<double, 2>>& found
) {
    std::array<nurbs_interval::Interval, 5> slope{};
    for (int k = 1; k < 5; ++k)
        slope[k - 1] = nurbs_interval::Interval(k) * g[k];

    std::vector<std::array<double, 3>> work = {{near, far, 0.0}};
    for (int budget = 256; !work.empty(); --budget) {
        if (budget == 0)
            return false;

        const std::array<double, 3> item = work.back();
        work.pop_back();
        const double lo = item[0];
        const double hi = item[1];
        const double depth = item[2];
        const double mid = std::midpoint(lo, hi);

        const nurbs_interval::Interval span(lo, hi);
        const nurbs_interval::Interval rate = value(slope, span);
        const nurbs_interval::Interval middle =
            value(g, nurbs_interval::Interval(mid)) + rate * (span - nurbs_interval::Interval(mid));
        const nurbs_interval::Interval range = value(g, span);
        if (std::max(range.lo, middle.lo) > band || std::min(range.hi, middle.hi) < -band)
            continue;

        if (rate.lo > 0.0 || rate.hi < 0.0) {
            double first_x = hi;
            double last_x = lo;
            if (rate.lo > 0.0) {
                first_x = lo;
                last_x = hi;
            }

            const nurbs_interval::Interval first = value(g, nurbs_interval::Interval(first_x));
            const nurbs_interval::Interval last = value(g, nurbs_interval::Interval(last_x));
            if (first.lo > band || last.hi < -band)
                continue;

            double s = mid;
            for (int iteration = 0; iteration < 16; ++iteration) {
                const nurbs_interval::Interval at = value(g, nurbs_interval::Interval(s));
                const nurbs_interval::Interval steep = value(slope, nurbs_interval::Interval(s));
                const double step = std::midpoint(at.lo, at.hi) / std::midpoint(steep.lo, steep.hi);
                const double next = std::clamp(s - step, lo, hi);
                if (!std::isfinite(next) || next == s)
                    break;
                s = next;
            }

            const double val_mag = nurbs_interval::magnitude(value(g, nurbs_interval::Interval(s)));
            const double min_slope = std::min(std::abs(rate.lo), std::abs(rate.hi));
            const nurbs_interval::Interval reach =
                (nurbs_interval::Interval(band) + nurbs_interval::Interval(val_mag)) /
                nurbs_interval::Interval(min_slope);
            const nurbs_interval::Interval low = nurbs_interval::Interval(s) - reach;
            const nurbs_interval::Interval high = nurbs_interval::Interval(s) + reach;
            if (!nurbs_interval::finite(low) || !nurbs_interval::finite(high))
                return false;

            found.push_back({std::max(lo, low.lo), std::min(hi, high.hi)});
            continue;
        }

        if (depth >= 64.0 || !(mid > lo && mid < hi))
            return false;

        work.push_back({mid, hi, depth + 1.0});
        work.push_back({lo, mid, depth + 1.0});
    }

    return true;
}

/// Return true when 3D box [x0, y0, z0, x1, y1, z1] overlaps any interval box in boxes_3d.
bool meets(
    const std::array<double, 6>& box,
    const std::vector<std::array<nurbs_interval::Interval, 3>>& boxes_3d
) {
    for (const std::array<nurbs_interval::Interval, 3>& stretch : boxes_3d) {
        bool overlaps = true;
        for (int k = 0; k < 3; ++k) {
            if (box[k] > stretch[k].hi || stretch[k].lo > box[k + 3]) {
                overlaps = false;
                break;
            }
        }
        if (overlaps)
            return true;
    }

    return false;
}

/// Return true when any chart in charts already covers UV rectangle rect.
bool charts_cover_rectangle(
    const std::vector<Chart>& charts,
    const std::array<double, 4>& rect
) {
    for (const Chart& chart : charts) {
        if (contains(chart.root.chart, rect))
            return true;
    }

    return false;
}

/// Seed, polish, and certify a Krawczyk root on Bezier patch (i, j) near ray zone ahead_zone.
bool certify_form_patch_root(
    const NurbsSurface& surface,
    const nurbs_implicit::Patches& patches,
    const Frame& frame,
    const std::array<double, 4>& domain,
    const std::array<double, 3>& point,
    double reach,
    int i,
    int j,
    const std::vector<std::array<double, 2>>& zones,
    nurbs_interval::Interval scale,
    double tolerance,
    bool include_origin,
    std::vector<Chart>& charts,
    Result& result
) {
    std::array<double, 2> uv = patches.parameters(
        i,
        j,
        0.5,
        0.5
    );
    if (!nurbs_implicit::nearest(
            patches,
            point,
            reach,
            uv
        )) {
        return true;
    }
    if (!polish(
            surface,
            frame,
            domain,
            tolerance,
            uv[0],
            uv[1]
        )) {
        return true;
    }
    if (charts_cover_rectangle(charts, {uv[0], uv[0], uv[1], uv[1]}))
        return true;

    std::array<double, 4> chart{};
    Krawczyk proof;
    for (int d = 0; d < 2; ++d) {
        const auto upper = std::upper_bound(
            patches.spans[d].begin(),
            patches.spans[d].end(),
            uv[d]
        );
        const int raw_idx = static_cast<int>(upper - patches.spans[d].begin()) - 1;
        const int cell = std::clamp(raw_idx, 0, patches.count(d) - 1);
        const double half = (patches.spans[d][cell + 1] - patches.spans[d][cell]) * 0.0625;
        chart[2 * d] = std::max(domain[2 * d], uv[d] - half);
        chart[2 * d + 1] = std::min(domain[2 * d + 1], uv[d] + half);
    }

    for (int attempt = 0; attempt < 6 && !proof.unique; ++attempt) {
        if (attempt > 0) {
            for (int d = 0; d < 2; ++d) {
                const double half = (chart[2 * d + 1] - chart[2 * d]) * 0.25;
                chart[2 * d] = std::max(domain[2 * d], uv[d] - half);
                chart[2 * d + 1] = std::min(domain[2 * d + 1], uv[d] + half);
            }
        }
        proof = krawczyk(surface, frame, chart);
    }
    if (!proof.unique)
        return false;

    std::array<xyz, 6> jet;
    if (!surface.jet(
            uv[0],
            uv[1],
            1,
            jet
        )) {
        return false;
    }

    std::array<double, 4> box = chart;
    for (int d = 0; d < 2; ++d) {
        const double param_reach = tolerance / Vector(jet[2 - d]).magnitude();
        if (std::isfinite(param_reach)) {
            box[2 * d] = std::max(chart[2 * d], uv[d] - param_reach);
            box[2 * d + 1] = std::min(chart[2 * d + 1], uv[d] + param_reach);
        }
    }

    const Krawczyk tight = krawczyk(surface, frame, box);
    std::array<double, 4> init_enc = proof.enclosure;
    if (tight.unique)
        init_enc = tight.enclosure;

    Root root;
    if (!root_value(
            surface,
            frame,
            chart,
            init_enc,
            proof.crossing,
            tolerance,
            include_origin,
            root
        )) {
        return false;
    }

    for (const std::array<double, 2>& zone : zones) {
        const nurbs_interval::Interval z_int(zone[0], zone[1]);
        const nurbs_interval::Interval distance = z_int * scale;
        if (root.distance_enclosure[0] <= distance.hi &&
            distance.lo <= root.distance_enclosure[1] &&
            !(distance.lo > 2.0 * tolerance)) {
            return false;
        }
    }

    if (!(root.distance_enclosure[0] > 0.0))
        return false;

    return append(
        result,
        charts,
        std::move(root),
        include_origin
    );
}

/// Bernstein sub-patch entry used to prove absence of uncertified roots outside charts.
struct FormCell {
    std::array<nurbs_implicit::Bernstein, 4> h{}; // Subdivided homogeneous Bernstein patch.
    std::array<double, 4> box{}; // Normalized [0, 1]^2 sub-box within span.
    int i = 0; // Span index along U.
    int j = 0; // Span index along V.
    int depth = 0; // Subdivision depth.
};

/// Verify every Bezier sub-cell outside certified charts clears all active ray stretches.
bool verify_uncovered_form_cells(
    const Form& form,
    const std::vector<std::array<nurbs_interval::Interval, 3>>& ahead,
    const std::vector<Chart>& charts,
    Result& result
) {
    const nurbs_implicit::Patches& patches = form.patches;
    std::vector<FormCell> work;
    for (int i = 0; i < patches.count(0); ++i) {
        for (int j = 0; j < patches.count(1); ++j) {
            if (meets(form.boxes[i * patches.count(1) + j], ahead))
                work.push_back({*patches.at(i, j), {0.0, 1.0, 0.0, 1.0}, i, j, 0});
        }
    }

    for (int guard = 0; !work.empty() && guard <= 512; ++guard) {
        FormCell cell = std::move(work.back());
        work.pop_back();
        ++result.cells;

        std::array<double, 4> rectangle{};
        for (int d = 0; d < 2; ++d) {
            int index = cell.i;
            if (d != 0)
                index = cell.j;

            const nurbs_interval::Interval first(patches.spans[d][index]);
            const nurbs_interval::Interval width =
                nurbs_interval::Interval(patches.spans[d][index + 1]) - first;
            const nurbs_interval::Interval box_lo(cell.box[2 * d]);
            const nurbs_interval::Interval box_hi(cell.box[2 * d + 1]);
            rectangle[2 * d] = (first + width * box_lo).lo;
            rectangle[2 * d + 1] = (first + width * box_hi).hi;
        }

        if (charts_cover_rectangle(charts, rectangle) ||
            (cell.depth > 0 && !meets(nurbs_implicit::hull(cell.h), ahead))) {
            continue;
        }
        if (cell.depth >= 24 || result.cells >= 512)
            return false;

        const int d = cell.depth % 2;
        FormCell low{{}, cell.box, cell.i, cell.j, cell.depth + 1};
        FormCell high = low;
        const double mid = std::midpoint(cell.box[2 * d], cell.box[2 * d + 1]);
        low.box[2 * d + 1] = mid;
        high.box[2 * d] = mid;
        for (int k = 0; k < 4; ++k) {
            nurbs_implicit::halve(
                cell.h[k],
                d,
                low.h[k],
                high.h[k]
            );
        }
        work.push_back(std::move(high));
        work.push_back(std::move(low));
    }

    return work.empty();
}

/// Certify all forward ray roots via recognized implicit algebraic surface form.
bool form_roots(
    const NurbsSurface& surface,
    std::optional<Form>& slot,
    const Point& origin,
    const Vector& direction,
    double tolerance,
    const Options& options,
    Result& result
) {
    if (!slot) {
        const NurbsSurface* layout_ptr = &surface;
        if (options.layout != nullptr)
            layout_ptr = options.layout;
        slot.emplace(*layout_ptr, nurbs_implicit::recognize(*layout_ptr, tolerance));
    }

    const Form& form = *slot;
    const nurbs_implicit::Patches& patches = form.patches;
    if (!(form.band <= form.gauge * tolerance))
        return false;

    const double infinity = std::numeric_limits<double>::infinity();
    std::array<nurbs_interval::Interval, 3> start{};
    std::array<double, 6> box = {infinity, infinity, infinity, -infinity, -infinity, -infinity};
    for (int k = 0; k < 3; ++k) {
        start[k] = nurbs_interval::Interval(origin[k]) -
            nurbs_interval::Interval(patches.origin[k]);
        for (const std::array<double, 6>& part : form.boxes) {
            box[k] = std::min(box[k], part[k]);
            box[k + 3] = std::max(box[k + 3], part[k + 3]);
        }
    }

    double near = -infinity;
    double far = infinity;
    for (int k = 0; k < 3; ++k) {
        if (direction[k] == 0.0) {
            if (start[k].hi < box[k] || start[k].lo > box[k + 3])
                return true;
            continue;
        }
        const nurbs_interval::Interval dir_k(direction[k]);
        const nurbs_interval::Interval a = (nurbs_interval::Interval(box[k]) - start[k]) / dir_k;
        const nurbs_interval::Interval b =
            (nurbs_interval::Interval(box[k + 3]) - start[k]) / dir_k;
        near = std::max(near, std::min(a.lo, b.lo));
        far = std::min(far, std::max(a.hi, b.hi));
    }
    if (near > far)
        return true;

    std::vector<std::array<double, 2>> zones;
    const std::array<nurbs_interval::Interval, 5> poly = along_line(
        form.implicit,
        patches.origin,
        start,
        direction
    );
    if (!stretches(
            poly,
            form.band,
            near,
            far,
            zones
        )) {
        return false;
    }

    nurbs_interval::Interval squared;
    for (int k = 0; k < 3; ++k)
        squared = squared + square(nurbs_interval::Interval(direction[k]));
    const nurbs_interval::Interval scale = square_root(squared);

    std::vector<std::array<nurbs_interval::Interval, 3>> ahead;
    for (const std::array<double, 2>& zone : zones) {
        const nurbs_interval::Interval z_int(zone[0], zone[1]);
        const nurbs_interval::Interval distance = z_int * scale;
        if (distance.hi < -2.0 * tolerance)
            continue;
        if (!(distance.lo > 2.0 * tolerance))
            return false;

        ahead.push_back({});
        for (int k = 0; k < 3; ++k) {
            ahead.back()[k] = start[k] +
                nurbs_interval::Interval(zone[0], zone[1]) * nurbs_interval::Interval(direction[k]);
        }
    }
    if (ahead.empty())
        return true;

    const Frame frame = make_frame(origin, direction, patches.spans);
    const std::array<double, 4> domain = {
        patches.spans[0].front(),
        patches.spans[0].back(),
        patches.spans[1].front(),
        patches.spans[1].back()
    };

    std::vector<Chart> charts;
    for (size_t z = 0; z < ahead.size(); ++z) {
        std::array<double, 3> point{};
        double reach = 16.0 * tolerance;
        for (int k = 0; k < 3; ++k) {
            point[k] = patches.origin[k] + std::midpoint(ahead[z][k].lo, ahead[z][k].hi);
            reach = std::max(reach, 2.0 * (ahead[z][k].hi - ahead[z][k].lo));
        }

        for (int i = 0; i < patches.count(0); ++i) {
            for (int j = 0; j < patches.count(1); ++j) {
                if (!meets(form.boxes[i * patches.count(1) + j], {ahead[z]}))
                    continue;
                if (!certify_form_patch_root(
                        surface,
                        patches,
                        frame,
                        domain,
                        point,
                        reach,
                        i,
                        j,
                        zones,
                        scale,
                        tolerance,
                        options.include_origin,
                        charts,
                        result
                    )) {
                    return false;
                }
            }
        }
    }

    if (!verify_uncovered_form_cells(
            form,
            ahead,
            charts,
            result
        )) {
        return false;
    }

    std::sort(result.roots.begin(), result.roots.end(), RootDistanceOrder{});
    return true;
}

/// Compute midpoint of the 3D control-point bounding box of surface.
std::array<double, 3> centre(const NurbsSurface& surface) {
    xyz lo = surface.control(0, 0);
    xyz hi = lo;
    for (int i = 0; i < surface.cv_count(0); ++i) {
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const xyz p = surface.control(i, j);
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        }
    }

    return {
        std::midpoint(lo[0], hi[0]),
        std::midpoint(lo[1], hi[1]),
        std::midpoint(lo[2], hi[2])
    };
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public Form constructor and certified surface-ray intersection
// ═══════════════════════════════════════════════════════════════════════════

Form::Form(const NurbsSurface& surface, const nurbs_implicit::Implicit& recognised)
    : implicit(recognised),
      patches(surface, centre(surface)) {
    nurbs_implicit::Implicit& f = implicit;
    const double length = std::hypot(f.axis[0], f.axis[1], f.axis[2]);
    const int max_deg = std::max(surface.degree(0), surface.degree(1));
    const bool bad_torus = f.kind == 5 && !(f.minor > 0.0 && f.minor < f.radius);
    if (f.kind < 1 || f.kind > 5 || (f.kind != 2 && !(length > 0.0)) ||
        (f.kind != 1 && !(f.radius > 0.0)) || bad_torus || surface.dimension() != 3 ||
        f.degree() * max_deg > nurbs_implicit::degree_limit) {
        return;
    }

    if (f.kind != 2) {
        for (double& val : f.axis)
            val /= length;
    }

    double slack = 0.0;
    double weight = std::numeric_limits<double>::infinity();
    for (int i = 0; i < patches.count(0); ++i) {
        for (int j = 0; j < patches.count(1); ++j) {
            const std::array<nurbs_implicit::Bernstein, 4>* h = patches.at(i, j);
            if (h == nullptr)
                return;

            boxes.push_back(nurbs_implicit::hull(*h));
            const nurbs_implicit::Bernstein form = nurbs_implicit::compose(*h, f, patches.origin);
            slack = std::max(slack, form.peak() + form.error);
            const double min_c = *std::min_element((*h)[3].c.begin(), (*h)[3].c.end());
            const double min_w = min_c - (*h)[3].error;
            weight = std::min(weight, min_w);
        }
    }
    if (!(weight > 0.0))
        return;

    nurbs_interval::Interval power(1.0);
    for (int k = 0; k < f.degree(); ++k)
        power = power * nurbs_interval::Interval(weight);

    band = (nurbs_interval::Interval(slack) / power).hi;
    if (f.kind == 1)
        gauge = 1.0;
    else if (f.kind == 5)
        gauge = 8.0 * f.radius * (f.radius - f.minor) * f.minor;
    else
        gauge = 2.0 * f.radius;

    if (f.kind == 4) {
        double reach = 0.0;
        for (int k = 0; k < 3; ++k) {
            double extent = 0.0;
            for (const std::array<double, 6>& part : boxes) {
                const double e0 = std::abs(part[k] + patches.origin[k] - f.point[k]);
                const double e1 = std::abs(part[k + 3] + patches.origin[k] - f.point[k]);
                extent = std::max({extent, e0, e1});
            }
            reach = std::hypot(reach, extent);
        }
        gauge = reach * std::sin(2.0 * f.radius);
    }
}

namespace {

/// Attempt Newton root seeding and Krawczyk certification from initial knot span rect.
bool try_seed_root(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& domain,
    const std::array<double, 4>& rect,
    double tolerance,
    bool include_origin,
    std::vector<Chart>& charts,
    Result& result
) {
    double u = std::midpoint(rect[0], rect[1]);
    double v = std::midpoint(rect[2], rect[3]);
    if (!polish(
            surface,
            frame,
            rect,
            tolerance,
            u,
            v
        )) {
        return false;
    }
    if (charts_cover_rectangle(charts, {u, u, v, v}))
        return false;

    std::array<double, 4> seed_chart{};
    for (int d = 0; d < 2; ++d) {
        double center = v;
        if (d == 0)
            center = u;
        const double half = (rect[2 * d + 1] - rect[2 * d]) * 0.125;
        seed_chart[2 * d] = std::max(domain[2 * d], center - half);
        seed_chart[2 * d + 1] = std::min(domain[2 * d + 1], center + half);
    }

    Krawczyk seeded;
    for (int attempt = 0; attempt < 5 && !seeded.unique; ++attempt) {
        if (attempt > 0) {
            for (int d = 0; d < 2; ++d) {
                double center = v;
                if (d == 0)
                    center = u;
                const double half = (seed_chart[2 * d + 1] - seed_chart[2 * d]) * 0.25;
                seed_chart[2 * d] = std::max(domain[2 * d], center - half);
                seed_chart[2 * d + 1] = std::min(domain[2 * d + 1], center + half);
            }
        }
        seeded = krawczyk(surface, frame, seed_chart);
    }

    Root root;
    if (!seeded.unique || !root_value(
            surface,
            frame,
            seed_chart,
            seeded.enclosure,
            seeded.crossing,
            tolerance,
            include_origin,
            root
        )) {
        return false;
    }

    if (!append(
            result,
            charts,
            std::move(root),
            include_origin
        )) {
        fail(result, "Surface ray root identity remains unresolved");
        return false;
    }

    return contains(charts.back().root.chart, rect);
}

/// Validate positive finite weights, cell count budget, and C0 continuity of surface.
bool validate_surface_support(
    const NurbsSurface& surface,
    const Options& options,
    const std::array<std::vector<double>, 2>& spans,
    Result& result
) {
    for (int i = 0; i < surface.cv_count(0); ++i) {
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const double w = surface.weight(i, j);
            if (!(w > 0.0) || !std::isfinite(w) || !finite(surface.control(i, j))) {
                fail(result, "Surface ray requires finite positive rational weights");
                return false;
            }
        }
    }

    if (spans[0].size() < 2 || spans[1].size() < 2 ||
        spans[0].size() - 1 > options.max_cells / (spans[1].size() - 1)) {
        fail(result, "Surface ray initial knot cells exceed the work limit");
        return false;
    }

    for (int d = 0; d < 2; ++d) {
        for (std::size_t i = 1; i + 1 < spans[d].size(); ++i) {
            const std::ptrdiff_t mult = std::count(
                surface.m_nurbsknot[d].begin(),
                surface.m_nurbsknot[d].end(),
                spans[d][i]
            );
            if (mult > surface.degree(d)) {
                fail(result, "Surface ray does not certify discontinuous supports");
                return false;
            }
        }
    }

    return true;
}

/// Parameter-rounding drift bound for a unit-scale polynomial on a knot cell.
double grain(const nurbs_implicit::Patches& patches, const std::array<int, 2>& cell) {
    double result = 0.0;

    for (int d = 0; d < 2; ++d) {
        const double lo = patches.spans[d][cell[d]];
        const double hi = patches.spans[d][cell[d] + 1];
        const double size = std::max(std::abs(lo), std::abs(hi));
        result = std::max(result, patches.surface.degree(d) * size / (hi - lo));
    }

    return 4.0 * nurbs_implicit::rounding * result;
}

/// Transform the Bezier patch of a knot cell into the ray frame, or nullopt when out of degree reach.
std::optional<Sight> look(
    const nurbs_implicit::Patches& patches,
    const std::array<int, 2>& cell,
    const Frame& frame
) {
    const NurbsSurface& surface = patches.surface;

    if (std::max(surface.degree(0), surface.degree(1)) > nurbs_implicit::degree_limit)
        return std::nullopt;

    const std::array<nurbs_implicit::Bernstein, 4>* patch = patches.at(cell[0], cell[1]);

    if (!patch)
        return std::nullopt;

    std::array<nurbs_interval::Interval, 3> shift{};

    for (int d = 0; d < 3; ++d)
        shift[d] = nurbs_interval::Interval(patches.origin[d]) - nurbs_interval::Interval(frame.origin_coordinates[d]);

    Sight result;
    result.f.fill(nurbs_implicit::Bernstein(surface.degree(0), surface.degree(1)));
    const nurbs_implicit::Bernstein& weight = (*patch)[3];

    for (std::size_t k = 0; k < weight.c.size(); ++k) {
        nurbs_interval::Homogeneous cv{};
        cv[3] = nurbs_interval::outward(weight.c[k] - weight.error, weight.c[k] + weight.error);

        for (int d = 0; d < 3; ++d) {
            const nurbs_implicit::Bernstein& h = (*patch)[d];
            cv[d] = nurbs_interval::outward(h.c[k] - h.error, h.c[k] + h.error) + shift[d] * cv[3];
        }

        const std::array<nurbs_interval::Interval, 2> across = transverse(cv, frame);
        const std::array<nurbs_interval::Interval, 3> seen = {
            across[0],
            across[1],
            nurbs_interval::Interval(frame.sign) * cv[frame.dominant]
        };

        for (int d = 0; d < 3; ++d) {
            if (!nurbs_interval::finite(seen[d]))
                return std::nullopt;

            const double middle = std::midpoint(seen[d].lo, seen[d].hi);
            const double reach = std::max(seen[d].hi - middle, middle - seen[d].lo);
            result.f[d].c[k] = middle;
            result.f[d].error = std::max(result.f[d].error, nurbs_interval::next_up(reach));
        }
    }

    const double slip = grain(patches, cell);

    for (int d = 0; d < 3; ++d)
        result.slip[d] = slip * (result.f[d].peak() + result.f[d].error);

    return result;
}

/// Subdivide a ray-frame Bernstein cell in half along direction with certified rounding slip.
std::array<Sight, 2> halves(const Sight& sight, int direction) {
    std::array<Sight, 2> result{};

    for (int d = 0; d < 3; ++d) {
        nurbs_implicit::halve(
            sight.f[d],
            direction,
            result[0].f[d],
            result[1].f[d]
        );

        for (Sight& half : result) {
            half.f[d].error += sight.slip[d];
            half.slip[d] = sight.slip[d];
        }
    }

    return result;
}

/// Return true when a ray-frame Bernstein cell is certified behind the origin or strictly off the ray.
bool passed(const Sight& sight) {
    const nurbs_implicit::Bernstein& x = sight.f[0];
    const nurbs_implicit::Bernstein& y = sight.f[1];
    const nurbs_implicit::Bernstein& along = sight.f[2];

    if (*std::max_element(along.c.begin(), along.c.end()) < -along.error)
        return true;

    for (const nurbs_implicit::Bernstein* f : {&x, &y}) {
        const auto bounds_it = std::minmax_element(f->c.begin(), f->c.end());

        if (*bounds_it.first > f->error || *bounds_it.second < -f->error)
            return true;
    }

    const double slack = 8.0 * nurbs_implicit::rounding;
    const double wide = x.error + slack * (x.peak() + x.error);
    const double high = y.error + slack * (y.peak() + y.error);

    for (std::size_t i = 1; i < x.c.size(); ++i) {
        const double a = y.c[i - 1] - y.c[i];
        const double b = x.c[i] - x.c[i - 1];
        const double margin = std::abs(a) * wide + std::abs(b) * high;
        double least = std::numeric_limits<double>::infinity();
        double most = -least;

        for (std::size_t k = 0; k < x.c.size(); ++k) {
            const double side = a * x.c[k] + b * y.c[k];
            least = std::min(least, side);
            most = std::max(most, side);
        }

        if (least > margin || most < -margin)
            return true;
    }

    return false;
}

/// Scaled first differences of Bernstein control points along one parameter direction.
nurbs_interval::Interval slopes(const nurbs_implicit::Bernstein& f, int direction) {
    double least = std::numeric_limits<double>::infinity();
    double most = -least;

    for (int i = 0; i <= f.m - (direction == 0 ? 1 : 0); ++i)
        for (int j = 0; j <= f.n - (direction == 1 ? 1 : 0); ++j) {
            const double step = f.at(i + (direction == 0 ? 1 : 0), j + (direction == 1 ? 1 : 0)) - f.at(i, j);
            least = std::min(least, step);
            most = std::max(most, step);
        }

    const std::array<int, 2> degree = {f.m, f.n};

    return {degree[direction] * least, degree[direction] * most};
}

/// Return true when double-precision slopes show Krawczyk contraction cannot hold on this cell.
bool bends(const Sight& sight) {
    std::array<std::array<double, 2>, 2> middle{};
    std::array<std::array<double, 2>, 2> radius{};
    std::array<double, 2> centre_val{};

    for (int d = 0; d < 2; ++d) {
        const nurbs_implicit::Bernstein& f = sight.f[d];
        const double least = 1e3 * f.error;

        if (!(f.peak() > least))
            return false;

        for (int j = 0; j < 2; ++j) {
            const nurbs_interval::Interval slope = slopes(f, j);

            if (!(nurbs_interval::magnitude(slope) > least))
                return false;

            middle[d][j] = std::midpoint(slope.lo, slope.hi);
            radius[d][j] = 0.5 * (slope.hi - slope.lo);
        }

        const nurbs_interval::Interval value = nurbs_implicit::value(f, nurbs_interval::Interval(0.5), nurbs_interval::Interval(0.5));
        centre_val[d] = std::midpoint(value.lo, value.hi);
    }

    const double determinant = middle[0][0] * middle[1][1] - middle[0][1] * middle[1][0];

    if (!std::isfinite(determinant) || determinant == 0.0)
        return false;

    const std::array<std::array<double, 2>, 2> inverse = {{
        {middle[1][1] / determinant, -middle[0][1] / determinant},
        {-middle[1][0] / determinant, middle[0][0] / determinant}
    }};
    double contraction = 0.0;

    for (int i = 0; i < 2; ++i) {
        double norm = 0.0;

        for (int j = 0; j < 2; ++j)
            norm += std::abs(inverse[i][0]) * radius[0][j] + std::abs(inverse[i][1]) * radius[1][j];

        const double step = inverse[i][0] * centre_val[0] + inverse[i][1] * centre_val[1];

        if (!(std::abs(step) < 0.499 * (1.0 + norm)))
            return false;

        contraction = std::max(contraction, norm);
    }

    return contraction > 2.001;
}

/// Return how far across the ray the control points of a cell bound its travel along one parameter.
double travel(const Sight& sight, int direction) {
    return std::hypot(
        nurbs_interval::magnitude(slopes(sight.f[0], direction)),
        nurbs_interval::magnitude(slopes(sight.f[1], direction))
    );
}

/// Bisect a cell along the parameter that moves it most and push both halves onto work.
bool split_cell(const Cell& cell, const std::array<double, 4>& domain, std::vector<Cell>& work) {
    std::array<double, 2> size = {
        (cell.rectangle[1] - cell.rectangle[0]) / (domain[1] - domain[0]),
        (cell.rectangle[3] - cell.rectangle[2]) / (domain[3] - domain[2])
    };

    if (cell.sight)
        size = {travel(*cell.sight, 0), travel(*cell.sight, 1)};

    const int d = size[0] < size[1];
    const double middle = std::midpoint(cell.rectangle[2 * d], cell.rectangle[2 * d + 1]);

    if (!(middle > cell.rectangle[2 * d] && middle < cell.rectangle[2 * d + 1]))
        return false;

    Cell low{cell.rectangle, cell.depth + 1, std::nullopt};
    Cell high = low;
    low.rectangle[2 * d + 1] = middle;
    high.rectangle[2 * d] = middle;

    if (cell.sight) {
        std::array<Sight, 2> seen = halves(*cell.sight, d);
        low.sight = std::move(seen[0]);
        high.sight = std::move(seen[1]);
    }

    work.push_back(std::move(high));
    work.push_back(std::move(low));

    return true;
}

/// Build initial stack of uncleared knot-span UV cells for subdivision search.
std::vector<Cell> collect_initial_cells(
    const NurbsSurface& surface,
    const Frame& frame,
    double tolerance,
    const std::array<std::vector<double>, 2>& spans,
    const nurbs_implicit::Patches& patches,
    const SeenControls& seen
) {
    std::vector<Cell> work;
    for (std::size_t i = 1; i < spans[0].size(); ++i) {
        const int u0 = nurbsknot::find_span(
            surface.order(0),
            surface.cv_count(0),
            surface.m_nurbsknot[0],
            std::midpoint(spans[0][i - 1], spans[0][i])
        );
        for (std::size_t j = 1; j < spans[1].size(); ++j) {
            const int v0 = nurbsknot::find_span(
                surface.order(1),
                surface.cv_count(1),
                surface.m_nurbsknot[1],
                std::midpoint(spans[1][j - 1], spans[1][j])
            );
            if (cleared(
                    seen,
                    tolerance,
                    u0,
                    u0 + surface.order(0),
                    v0,
                    v0 + surface.order(1)
                )) {
                continue;
            }
            const std::array<double, 4> rectangle = {spans[0][i - 1], spans[0][i], spans[1][j - 1], spans[1][j]};
            const std::array<int, 2> place = {static_cast<int>(i) - 1, static_cast<int>(j) - 1};
            work.push_back({rectangle, 0, look(patches, place, frame)});
        }
    }

    return work;
}

/// Process one subdivision cell: prune, certify Krawczyk root, or bisect onto work stack.
bool process_subdivision_cell(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& domain,
    double tolerance,
    const Options& options,
    const Cell& cell,
    std::vector<Cell>& work,
    std::vector<Chart>& charts,
    Result& result
) {
    if (charts_cover_rectangle(charts, cell.rectangle))
        return true;

    if (cell.sight && passed(*cell.sight))
        return true;

    if (cell.depth > 0 && cell.depth < options.max_depth && cell.sight && bends(*cell.sight) && split_cell(cell, domain, work))
        return true;

    Bounds cell_bounds;
    if (!bounds(
            surface,
            frame,
            cell.rectangle,
            cell_bounds
        )) {
        fail(result, "Surface ray original-source interval bounds failed");
        return false;
    }
    if (separated(cell_bounds))
        return true;

    if (cell.depth == 0) {
        if (try_seed_root(
                surface,
                frame,
                domain,
                cell.rectangle,
                tolerance,
                options.include_origin,
                charts,
                result
            )) {
            return true;
        }
        if (!result.complete)
            return false;
    }

    Krawczyk proof = krawczyk(
        surface,
        frame,
        cell.rectangle,
        &cell_bounds
    );
    if (proof.valid && proof.empty)
        return true;

    std::array<double, 4> chart = cell.rectangle;
    if (!proof.unique && (!proof.valid || proof.contraction < 2.0)) {
        chart = expand(cell.rectangle, domain);
        proof = krawczyk(surface, frame, chart);
        if (proof.valid && proof.empty)
            return true;
    }

    if (proof.unique) {
        Root root;
        if (root_value(
                surface,
                frame,
                chart,
                proof.enclosure,
                proof.crossing,
                tolerance,
                options.include_origin,
                root
            )) {
            if (!append(
                    result,
                    charts,
                    std::move(root),
                    options.include_origin
                )) {
                fail(result, "Surface ray root identity remains unresolved");
                return false;
            }
            return true;
        }
    }

    for (int d = 0; d < 2; ++d) {
        if (cell_bounds.value[d].lo == 0.0 && cell_bounds.value[d].hi == 0.0) {
            fail(result, "Surface ray is tangent, coincident or rank deficient");
            return false;
        }
    }
    if (cell.depth >= options.max_depth) {
        fail(result, "Surface ray root isolation depth exceeded");
        return false;
    }

    if (!split_cell(cell, domain, work)) {
        fail(result, "Surface ray subdivision reached parameter resolution");
        return false;
    }

    return true;
}

}

Result intersect(
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& direction,
    double tolerance,
    const Options& options
) {
    const double max_dir = std::max({
        std::abs(direction[0]),
        std::abs(direction[1]),
        std::abs(direction[2])
    });
    if (!surface.is_valid() || surface.dimension() != 3 || !finite(origin) ||
        !finite(direction) || max_dir == 0.0 || !std::isfinite(tolerance) ||
        tolerance <= 0.0 || options.max_cells == 0 || options.max_depth < 0) {
        throw std::invalid_argument(
            "Surface ray requires finite valid geometry, positive tolerance and a work budget"
        );
    }

    Result result;
    if (bilinear_roots(
            surface,
            origin,
            direction,
            tolerance,
            options,
            result
        )) {
        result.cells = 1;
        return result;
    }

    const std::array<std::vector<double>, 2> spans = {
        nurbsknot::span_vector(surface.order(0), surface.cv_count(0), surface.m_nurbsknot[0]),
        nurbsknot::span_vector(surface.order(1), surface.cv_count(1), surface.m_nurbsknot[1])
    };
    if (!validate_surface_support(
            surface,
            options,
            spans,
            result
        )) {
        return result;
    }

    const std::array<double, 4> domain = {
        spans[0].front(),
        spans[0].back(),
        spans[1].front(),
        spans[1].back()
    };
    const Frame frame = make_frame(origin, direction, spans);
    const SeenControls seen = see_controls(surface, frame, tolerance);
    if (cleared(
            seen,
            tolerance,
            0,
            surface.cv_count(0),
            0,
            surface.cv_count(1)
        )) {
        return result;
    }

    if (options.form != nullptr) {
        Result found;
        if (form_roots(
                surface,
                *options.form,
                origin,
                direction,
                tolerance,
                options,
                found
            )) {
            return found;
        }
    }

    std::optional<nurbs_implicit::Patches> own;

    if (options.form == nullptr)
        own.emplace(surface, centre(surface));

    const nurbs_implicit::Patches& patches = own ? *own : (*options.form)->patches;
    std::vector<Cell> work = collect_initial_cells(
        surface,
        frame,
        tolerance,
        spans,
        patches,
        seen
    );
    std::vector<Chart> charts;

    for (std::size_t step = 0; !work.empty() && step <= options.max_cells; ++step) {
        if (result.cells >= options.max_cells) {
            fail(result, "Surface ray subdivision work limit exceeded");
            break;
        }
        ++result.cells;
        const Cell cell = std::move(work.back());
        work.pop_back();
        if (!process_subdivision_cell(
                surface,
                frame,
                domain,
                tolerance,
                options,
                cell,
                work,
                charts,
                result
            )) {
            break;
        }
    }

    std::sort(result.roots.begin(), result.roots.end(), RootDistanceOrder{});
    return result;
}

}
