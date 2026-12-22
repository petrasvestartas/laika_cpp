#pragma once

#include "nurbssurface.h"
#include "nurbsknot.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace laika_cpp::nurbs_detail {

/// Evaluate an immutable validated surface through its original active control window.
class SurfaceEvaluator {
private:
    const NurbsSurface& surface; // Surface to evaluate.
    NurbsSurface local; // Copy of the active control window.
    std::array<int, 2> active{-1, -1}; // Knot spans of the active window.

    /// Return the knot span of a parameter along a direction.
    int span_of(int direction, double t) const {
        return nurbsknot::find_span(
            surface.order(direction),
            surface.cv_count(direction),
            surface.m_nurbsknot[direction],
            t
        );
    }

    /// Copy the control window of the knot spans that hold (u, v).
    void activate(double u, double v) {

        if (!std::isfinite(u) || !std::isfinite(v))
            throw std::invalid_argument("Local surface evaluation requires finite parameters");

        const std::array<int, 2> span = {span_of(0, u), span_of(1, v)};

        if (span == active)
            return;

        for (int dir = 0; dir < 2; ++dir) {
            std::vector<double>& knots = local.m_nurbsknot[dir];
            std::copy_n(surface.m_nurbsknot[dir].begin() + span[dir], knots.size(), knots.begin());
        }

        for (int i = 0; i < local.cv_count(0); ++i)
            for (int j = 0; j < local.cv_count(1); ++j)
                std::copy_n(
                    surface.cv(span[0] + i, span[1] + j),
                    surface.cv_size(),
                    local.cv(i, j)
                );

        active = span;
    }

public:

    /// Prepare the evaluation of a surface that outlives the evaluator.
    explicit SurfaceEvaluator(const NurbsSurface& source) : surface(source) {

        if (!source.is_valid() || source.dimension() != 3)
            throw std::invalid_argument(
                "Local surface evaluation requires a valid three-dimensional support"
            );

        local = NurbsSurface(
            3,
            source.is_rational(),
            source.order(0),
            source.order(1),
            source.order(0),
            source.order(1)
        );
    }

    /// Return the surface point at (u, v).
    Point point_at(double u, double v) {

        activate(u, v);

        return local.point_at(u, v);
    }

    /// Return the point and derivatives at (u, v), none for a negative order.
    std::vector<Vector> evaluate(double u, double v, int derivatives) {

        if (derivatives < 0)
            return {};

        activate(u, v);

        return local.evaluate(u, v, derivatives);
    }
};

}
