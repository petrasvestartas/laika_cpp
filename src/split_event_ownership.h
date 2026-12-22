#pragma once

#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include "split.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace laika_cpp::split::detail {

// ═══════════════════════════════════════════════════════════════════════════
// Boundary event ownership certificates
// ═══════════════════════════════════════════════════════════════════════════

/// Immutable UV curve and endpoint vertex descriptor for one arrangement source.
struct EventSource {
    const NurbsCurve* uv = nullptr; // 2D UV curve pointer.
    bool boundary = false; // True when source is an original face boundary edge.
    int first_vertex = -1; // Start BRep vertex index.
    int last_vertex = -1; // End BRep vertex index.
};

/// Return true when boundary source is topologically closed with exact matching clamped UV ends.
inline bool closed_boundary_endpoints(const EventSource& source) {
    if (!source.boundary || source.uv == nullptr ||
        source.first_vertex < 0 || source.first_vertex != source.last_vertex)
        return false;

    const NurbsCurve& curve = *source.uv;
    if (!curve.is_valid() || !curve.is_clamped() ||
        curve.dimension() < 2 || curve.dimension() > 3)
        return false;

    const int last = curve.cv_count() - 1;
    const double a = curve.weight(0);
    const double b = curve.weight(last);
    if (!(a > 0.0) || !(b > 0.0) || !std::isfinite(a) || !std::isfinite(b))
        return false;

    for (int d = 0; d < curve.dimension(); ++d) {
        if (!std::isfinite(curve.cv(0)[d]) || !std::isfinite(curve.cv(last)[d]))
            return false;

        const bool eq = nurbs_coincidence::exact_products_equal(
            curve.cv(0)[d],
            b,
            curve.cv(last)[d],
            a
        );
        if (!eq)
            return false;
    }

    return true;
}

/// Return true when (a, b) are the exact start and end domain parameters of closed source.
inline bool closed_endpoint_pair(
    const EventSource& source,
    double a,
    double b
) {
    if (!closed_boundary_endpoints(source))
        return false;

    const double t0 = source.uv->domain_start();
    const double t1 = source.uv->domain_end();
    return (a == t0 && b == t1) || (b == t0 && a == t1);
}

/// Return true when Bezier control polygon of curve is strictly monotone in U or V.
inline bool injective_span(const NurbsCurve& curve) {
    if (!curve.is_valid() || curve.dimension() < 2 || curve.dimension() > 3)
        return false;

    const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
        curve,
        {curve.domain_start(), curve.domain_end()},
        {0.0, 0.0, 0.0}
    );
    if (controls.size() < 2)
        return false;

    for (const nurbs_interval::Homogeneous& control : controls) {
        if (!(control[3].lo > 0.0))
            return false;
    }

    for (int d = 0; d < 2; ++d) {
        bool rising = true;
        bool falling = true;
        for (size_t i = 1; i < controls.size(); ++i) {
            const nurbs_interval::Interval a = controls[i - 1][d] / controls[i - 1][3];
            const nurbs_interval::Interval b = controls[i][d] / controls[i][3];
            const bool finite = nurbs_interval::finite(a) && nurbs_interval::finite(b);
            rising = rising && finite && a.hi < b.lo;
            falling = falling && finite && b.hi < a.lo;
        }
        if (rising || falling)
            return true;
    }

    return false;
}

/// Return canonical (source_index, parameter) key when boundary endpoint shares vertex and UV.
inline std::optional<std::pair<size_t, double>> shared_vertex_key(
    const std::vector<EventSource>& sources,
    size_t index,
    double parameter
) {
    const EventSource& source = sources[index];
    if (!source.boundary || source.uv == nullptr)
        return std::nullopt;

    int vertex = -1;
    if (parameter == source.uv->domain_start())
        vertex = source.first_vertex;
    else if (parameter == source.uv->domain_end())
        vertex = source.last_vertex;
    if (vertex < 0)
        return std::nullopt;

    const Point point = source.uv->point_at(parameter);
    for (size_t i = 0; i < sources.size(); ++i) {
        if (!sources[i].boundary || sources[i].uv == nullptr)
            continue;

        const std::array<double, 2> ends = {
            sources[i].uv->domain_start(),
            sources[i].uv->domain_end(),
        };
        for (double end : ends) {
            int visited = sources[i].last_vertex;
            if (end == sources[i].uv->domain_start())
                visited = sources[i].first_vertex;

            const Point at = sources[i].uv->point_at(end);
            if (visited == vertex && at[0] == point[0] && at[1] == point[1])
                return std::make_pair(i, end);
        }
    }

    return std::nullopt;
}

/// Extract canonical boundary-point key for incidence when uniquely owned by one boundary place.
inline std::optional<std::pair<size_t, double>> boundary_point_key(
    const ArrangementPointIncidence& incidence,
    const std::vector<EventSource>& sources
) {
    if (incidence.source >= sources.size() || incidence.other_source >= sources.size() ||
        !std::isfinite(incidence.parameter) || !std::isfinite(incidence.other_parameter))
        return std::nullopt;

    const bool first = sources[incidence.source].boundary;
    const bool second = sources[incidence.other_source].boundary;
    if (first == second) {
        if (incidence.source == incidence.other_source &&
            closed_endpoint_pair(
                sources[incidence.source],
                incidence.parameter,
                incidence.other_parameter
            )) {
            return std::make_pair(incidence.source, sources[incidence.source].uv->domain_start());
        }

        if (first && incidence.source != incidence.other_source) {
            const std::optional<std::pair<size_t, double>> key = shared_vertex_key(
                sources,
                incidence.source,
                incidence.parameter
            );
            const std::optional<std::pair<size_t, double>> other_key = shared_vertex_key(
                sources,
                incidence.other_source,
                incidence.other_parameter
            );
            if (key && key == other_key)
                return key;
        }

        return std::nullopt;
    }

    size_t index = incidence.other_source;
    double parameter = incidence.other_parameter;
    if (first) {
        index = incidence.source;
        parameter = incidence.parameter;
    }

    if (closed_boundary_endpoints(sources[index]) && parameter == sources[index].uv->domain_end())
        parameter = sources[index].uv->domain_start();

    const std::optional<std::pair<size_t, double>> shared = shared_vertex_key(
        sources,
        index,
        parameter
    );
    if (shared)
        return shared;

    return std::make_pair(index, parameter);
}

/// Certify that cutter sub-interval [lo, hi] is wholly owned by one boundary event vertex.
template <class Contains>
std::optional<std::pair<size_t, double>> boundary_vertex_key(
    const NurbsCurve& original_span,
    size_t source,
    const std::vector<EventSource>& sources,
    const std::vector<ArrangementPointIncidence>& incidence,
    const std::vector<double>& required,
    bool nonpoint,
    double lo,
    double hi,
    const Point& vertex,
    double tolerance,
    size_t& budget,
    Contains contains
) {
    if (source >= sources.size() || sources[source].uv == nullptr || sources[source].boundary ||
        nonpoint || !std::isfinite(lo) || !std::isfinite(hi) || !std::isfinite(tolerance) ||
        !(tolerance > 0.0) || !(lo < hi) || !injective_span(original_span) || incidence.empty())
        return std::nullopt;

    for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(vertex[d]))
            return std::nullopt;
    }

    const std::optional<std::pair<size_t, double>> key = boundary_point_key(
        incidence.front(),
        sources
    );
    if (!key)
        return std::nullopt;

    bool first = false;
    bool last = false;
    for (const ArrangementPointIncidence& event : incidence) {
        if (budget == 0)
            throw std::runtime_error("Boundary event ownership exceeds the bounded workload");
        --budget;

        const bool valid_ranges =
            std::isfinite(event.first) && std::isfinite(event.last) &&
            std::isfinite(event.other_first) && std::isfinite(event.other_last) &&
            event.first < event.last && event.other_first < event.other_last &&
            event.parameter >= event.first && event.parameter <= event.last &&
            event.other_parameter >= event.other_first &&
            event.other_parameter <= event.other_last;
        if (!valid_ranges || boundary_point_key(event, sources) != key)
            return std::nullopt;

        if (event.source == source && (event.parameter < lo || event.parameter > hi))
            return std::nullopt;
        if (event.other_source == source &&
            (event.other_parameter < lo || event.other_parameter > hi))
            return std::nullopt;
        if (sources[event.source].uv == nullptr || sources[event.other_source].uv == nullptr)
            return std::nullopt;

        const bool in_primary = contains(
            *sources[event.source].uv,
            event.parameter,
            event.parameter,
            vertex,
            tolerance
        );
        const bool in_other = contains(
            *sources[event.other_source].uv,
            event.other_parameter,
            event.other_parameter,
            vertex,
            tolerance
        );
        if (!in_primary || !in_other)
            return std::nullopt;

        if (event.source == source) {
            first = first || event.parameter == lo;
            last = last || event.parameter == hi;
        }
    }

    const bool span_contained = contains(
        *sources[source].uv,
        lo,
        hi,
        vertex,
        tolerance
    );
    if (!first || !last || !span_contained)
        return std::nullopt;

    for (double parameter : required) {
        if (!std::isfinite(parameter))
            return std::nullopt;
        if (parameter < lo || parameter > hi)
            continue;

        bool matched = false;
        for (const ArrangementPointIncidence& event : incidence) {
            if (event.source == source && event.parameter == parameter) {
                matched = true;
                break;
            }
        }
        if (!matched)
            return std::nullopt;
    }

    return key;
}

}
