#pragma once

#include "brep_classify.h"
#include "nurbs_bounds.h"
#include "nurbs_coincidence.h"
#include "nurbs_normal_sweep.h"

namespace laika_cpp::normal_sweep {

/// Outcome of a regularity check on a trimmed face.
struct FaceResult {
    Result proof; // Decision on the surface.
    bool original_trim_domain_proved = false; // Whether the trim was read completely.
    std::array<double, 4> rectangle{0, 0, 0, 0}; // Parameter box of the trim.
};

/// Whether a parameter pair lies strictly inside the trim of a face.
struct TrimInside {
    const brep_face_boundary::Result& boundary; // Trim of the face.
    double tolerance; // Parameter distance that counts as the boundary.

    /// Return whether (u, v) lies inside.
    bool operator()(double u, double v) const {
        return brep_classify::face_uv(boundary, {u, v, 0}, tolerance) ==
            brep_classify::State::Inside;
    }
};

/// Return a control coordinate divided by its weight, exact where it lies on an end of the domain.
inline nurbs_interval::Interval trim_coordinate(
    double raw,
    double weight,
    const std::pair<double, double>& domain
) {

    if (nurbs_coincidence::exact_products_equal(
        raw,
        1,
        domain.first,
        weight
    ))
        return nurbs_interval::Interval(domain.first);

    if (nurbs_coincidence::exact_products_equal(
        raw,
        1,
        domain.second,
        weight
    ))
        return nurbs_interval::Interval(domain.second);

    return nurbs_interval::Interval(raw) / nurbs_interval::Interval(weight);
}

/// Extend the rectangle by the controls of a trim curve; false when one leaves the surface domain.
inline bool extend_trim_bounds(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    bool& first,
    std::array<double, 4>& rectangle
) {

    for (int i = 0; i < curve.cv_count(); ++i) {
        std::array<double, 4> cv;

        if (!curve.get_cv_4d(
            i,
            cv[0],
            cv[1],
            cv[2],
            cv[3]
        ) ||
            !(cv[3] > 0) || !std::isfinite(cv[3]))
            return false;

        for (int d = 0; d < 2; ++d) {
            const std::pair<double, double> domain = surface.domain(d);
            const nurbs_interval::Interval value = trim_coordinate(cv[d], cv[3], domain);

            if (!nurbs_interval::finite(value) || value.lo < domain.first ||
                value.hi > domain.second)
                return false;

            if (first) {
                rectangle[2 * d] = value.lo;
                rectangle[2 * d + 1] = value.hi;
            } else {
                rectangle[2 * d] = std::min(rectangle[2 * d], value.lo);
                rectangle[2 * d + 1] = std::max(rectangle[2 * d + 1], value.hi);
            }
        }

        first = false;
    }

    return true;
}

/// Enclose the trim curves of a face in a parameter rectangle; false when one can not be read.
inline bool original_trim_bounds(const BRep& source, int face, std::array<double, 4>& rectangle) {

    const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
    bool first = true;

    for (const BRepRef& wire : source.m_faces[face].wires)
        for (const BRepRef& use : source.wire_edges(wire)) {
            const int index = source.pcurve_index(use.index, face, use.orientation);

            if (index < 0)
                return false;

            if (!extend_trim_bounds(
                surface,
                source.m_curves_2d[index].nurbs(),
                first,
                rectangle
            ))
                return false;
        }

    return !first && rectangle[0] < rectangle[1] && rectangle[2] < rectangle[3];
}

/// Decide whether a face offset by a signed distance along its normal folds.
inline FaceResult original_face(
    const BRep& source,
    int face,
    double signed_distance,
    double tolerance,
    size_t max_cells
) {

    FaceResult result;

    if (!source.is_valid() || face < 0 || face >= source.face_count())
        return result;

    if (!std::isfinite(tolerance) || !(tolerance > 0) ||
        !original_trim_bounds(source, face, result.rectangle))
        return result;

    const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
    const double metric = nurbs_bounds::surface_metric(surface);

    if (!(metric > 0) || !std::isfinite(metric))
        return result;

    const double trim_tolerance = tolerance / metric;

    if (!(trim_tolerance > 0) || !std::isfinite(trim_tolerance))
        return result;

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(source, face);

    if (!boundary.complete)
        return result;

    result.original_trim_domain_proved = true;
    result.proof = check(
        surface,
        result.rectangle,
        signed_distance,
        max_cells,
        TrimInside{boundary, trim_tolerance}
    );

    return result;
}

}
