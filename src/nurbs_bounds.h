#pragma once

#include "nurbssurface.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace laika_cpp::nurbs_bounds {

/// Extents of the control points and rational weights of a surface.
struct ControlExtent {
    Point lo; // Lowest corner of the control points.
    Point hi; // Highest corner of the control points.
    double minimum_weight = std::numeric_limits<double>::infinity(); // Smallest weight.
    double maximum_weight = 0.0; // Largest weight.
};

/// Return the control extents of a surface, throwing on a coordinate or weight that is not usable.
inline ControlExtent control_extent(const NurbsSurface& surface) {

    ControlExtent extent;
    extent.lo = surface.get_cv(0, 0);
    extent.hi = extent.lo;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point p = surface.get_cv(i, j);
            const double weight = surface.weight(i, j);

            if (!std::isfinite(weight) || weight <= 0.0)
                throw std::invalid_argument(
                    "Surface metric requires finite positive rational weights"
                );

            extent.minimum_weight = std::min(extent.minimum_weight, weight);
            extent.maximum_weight = std::max(extent.maximum_weight, weight);

            for (int d = 0; d < 3; ++d) {
                if (!std::isfinite(p[d]))
                    throw std::invalid_argument("Surface metric requires finite control points");

                extent.lo[d] = std::min(extent.lo[d], p[d]);
                extent.hi[d] = std::max(extent.hi[d], p[d]);
            }
        }

    return extent;
}

/// Conservative Euclidean displacement per unit UV distance for positive rational surfaces.
inline double surface_metric(const NurbsSurface& surface) {

    const ControlExtent extent = control_extent(surface);
    const double ratio = extent.maximum_weight / extent.minimum_weight;
    const double size = extent.lo.distance(extent.hi);
    double bounds[2] = {};

    for (int direction = 0; direction < 2; ++direction) {
        const std::vector<double> knots = surface.get_span_vector(direction);
        const double rate = 2.0 * surface.degree(direction) * ratio * size;

        for (size_t i = 1; i < knots.size(); ++i)
            if (knots[i] > knots[i - 1])
                bounds[direction] = std::max(bounds[direction], rate / (knots[i] - knots[i - 1]));
    }

    const double metric = std::hypot(bounds[0], bounds[1]);

    if (!std::isfinite(metric) || metric <= 0.0)
        throw std::runtime_error("Surface metric exceeds numerical resolution or is degenerate");

    return metric;
}

}
