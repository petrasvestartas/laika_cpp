#pragma once

#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include "nurbssurface.h"
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace laika_cpp::surface_point_preimages {

/// A parameter rectangle mapped to one point: a point, a collapsed edge or a collapsed cell.
struct Domain {
    std::array<double, 4> uv{}; // u0, u1, v0, v1.
};

/// The preimages of a point on a surface.
struct Result {
    std::vector<Domain> domains; // Preimages; both sides of a seam are kept.
    bool complete = false; // Whether these are proved to be all.
    std::string failure; // Reason where not complete.
};

/// Whether a parameter domain lies in the trimmed face.
enum class Membership {
    Included, // Proved inside, wholly or in part.
    Excluded, // Proved outside as a whole.
    Unresolved, // Undecided.
};

namespace detail {

/// Break parameters of a clamped C0 Bezier direction; returns the failure, empty on success.
inline std::string bezier_breaks(
    const NurbsSurface& surface,
    int direction,
    std::vector<double>& breaks
) {

    const int degree = surface.degree(direction);

    if (degree < 1 || degree > 5)
        return "Unsupported preimage degree";

    const std::vector<double>& source = surface.m_nurbsknot[direction];

    for (size_t i = 0; i < source.size();) {
        size_t j = i + 1;

        while (j < source.size() && source[j] == source[i])
            ++j;

        if (j - i != static_cast<size_t>(degree) || !std::isfinite(source[i]))
            return "Preimage chart is not clamped C0 Bezier form";

        breaks.push_back(source[i]);
        i = j;
    }

    if (breaks.size() < 2 ||
        surface.cv_count(direction) != static_cast<int>((breaks.size() - 1) * degree + 1))
        return "Invalid preimage chart topology";

    return "";
}

/// Why a surface and witness cannot be examined, empty where they can; fills the breaks.
inline std::string invalid_input(
    const NurbsSurface& surface,
    const std::array<double, 4>& point,
    std::array<std::vector<double>, 2>& breaks
) {

    if (!surface.is_valid() || surface.dimension() != 3 || !(point[3] > 0))
        return "Invalid point preimage input";

    for (double value : point)
        if (!std::isfinite(value))
            return "Nonfinite projective witness";

    for (int d = 0; d < 2; ++d) {
        const std::string failure = bezier_breaks(surface, d, breaks[d]);

        if (!failure.empty())
            return failure;
    }

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j)
            if (!(surface.weight(i, j) > 0) || !std::isfinite(surface.weight(i, j)))
                return "Preimage certificate requires positive weights";

    return "";
}

/// Proved sign of a control's coordinate less the witness's: -1, 0, 1, or 2 where undecided.
inline int control_sign(
    const NurbsSurface& surface,
    int i,
    int j,
    const std::array<double, 4>& point,
    int coordinate
) {

    const double value = surface.cv(i, j)[coordinate];
    const double weight = surface.weight(i, j);

    if (nurbs_coincidence::exact_products_equal(
        value,
        point[3],
        point[coordinate],
        weight
    ))
        return 0;

    const nurbs_interval::Interval residual = nurbs_interval::Interval(value) *
        nurbs_interval::Interval(point[3]) -
        nurbs_interval::Interval(point[coordinate]) * nurbs_interval::Interval(weight);

    if (!nurbs_interval::finite(residual))
        return 2;

    if (residual.lo > 0)
        return 1;

    if (residual.hi < 0)
        return -1;

    return 2;
}

/// First and last control along a direction of a cell's start, open interior or end (side 0, 1, 2).
inline std::array<int, 2> stratum_controls(int cell, int degree, int side) {

    std::array<int, 2> range = {cell * degree, cell * degree + degree};

    if (side == 0)
        range[1] = range[0];

    if (side == 2)
        range[0] = range[1];

    return range;
}

/// First and last parameter of a cell's start, interior or end (side 0, 1, 2).
inline std::array<double, 2> stratum_range(
    const std::vector<double>& breaks,
    size_t cell,
    int side
) {

    std::array<double, 2> range = {breaks[cell], breaks[cell + 1]};

    if (side == 0)
        range[1] = range[0];

    if (side == 2)
        range[0] = range[1];

    return range;
}

/// Whether a block of controls maps to the point as a whole, not at all, or undecided.
inline Membership block_membership(
    const NurbsSurface& surface,
    const std::array<double, 4>& point,
    const std::array<int, 2>& rows,
    const std::array<int, 2>& columns
) {

    bool constant = true;
    bool excluded = false;

    for (int d = 0; d < 3; ++d) {
        bool nonnegative = true;
        bool nonpositive = true;
        bool positive = false;
        bool negative = false;

        for (int i = rows[0]; i <= rows[1]; ++i)
            for (int j = columns[0]; j <= columns[1]; ++j) {
                const int s = control_sign(
                    surface,
                    i,
                    j,
                    point,
                    d
                );
                constant = constant && s == 0;
                nonnegative = nonnegative && (s == 0 || s == 1);
                nonpositive = nonpositive && (s == 0 || s == -1);
                positive = positive || s == 1;
                negative = negative || s == -1;
            }

        excluded = excluded || (nonnegative && positive) || (nonpositive && negative);
    }

    if (constant)
        return Membership::Included;

    if (excluded)
        return Membership::Excluded;

    return Membership::Unresolved;
}

inline void append_new(std::vector<Domain>& domains, const Domain& domain) {

    for (const Domain& old : domains)
        if (old.uv[0] <= domain.uv[0] && old.uv[1] >= domain.uv[1] && old.uv[2] <= domain.uv[2] &&
            old.uv[3] >= domain.uv[3])
            return;

    domains.push_back(domain);
}

}

/// Every domain a clamped C0 Bezier surface provably maps to a homogeneous point.
inline Result enumerate(const NurbsSurface& surface, const std::array<double, 4>& point) {

    Result result;
    std::array<std::vector<double>, 2> breaks;
    result.failure = detail::invalid_input(surface, point, breaks);

    if (!result.failure.empty())
        return result;

    result.complete = true;

    for (size_t u = 0; u + 1 < breaks[0].size(); ++u)
        for (size_t v = 0; v + 1 < breaks[1].size(); ++v)
            for (int stratum = 0; stratum < 9; ++stratum) {
                const int su = stratum / 3;
                const int sv = stratum % 3;
                const Membership membership = detail::block_membership(
                    surface,
                    point,
                    detail::stratum_controls(static_cast<int>(u), surface.degree(0), su),
                    detail::stratum_controls(static_cast<int>(v), surface.degree(1), sv)
                );

                if (membership == Membership::Unresolved)
                    result.complete = false;

                if (membership != Membership::Included)
                    continue;

                const std::array<double, 2> du = detail::stratum_range(breaks[0], u, su);
                const std::array<double, 2> dv = detail::stratum_range(breaks[1], v, sv);
                detail::append_new(result.domains, {{du[0], du[1], dv[0], dv[1]}});
            }

    if (!result.complete)
        result.failure = "Some original UV strata have unproved point preimages";

    return result;
}

/// Included where some domain is, excluded where proved complete and every domain is.
template <typename Classify>
Membership trimmed_membership(const Result& result, Classify&& classify) {

    bool unresolved = !result.complete;

    for (const Domain& domain : result.domains) {
        const Membership state = classify(domain);

        if (state == Membership::Included)
            return state;

        unresolved = unresolved || state == Membership::Unresolved;
    }

    if (unresolved)
        return Membership::Unresolved;

    return Membership::Excluded;
}

}
