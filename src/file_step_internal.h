#pragma once

#include "file_step.h"
#include <algorithm>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace laika_cpp::file_step {

enum class StepTag {
    Ref, // Entity reference.
    Num, // Real or integer.
    Str, // Quoted string.
    Enum, // Enum literal or bare identifier; a typed value TYPE(x) keeps x in list.
    List, // Parenthesised list.
    Null, // Unset or derived value.
};

/// One parameter of an entity instance.
struct StepParam {
    StepTag tag = StepTag::Null; // Which member is set.
    int ref_id = 0; // Entity id for Ref.
    double num = 0.0; // Value for Num.
    std::string str; // Text for Str and Enum.
    std::vector<StepParam> list; // Items for List.
};

/// One TYPE(params) part of an entity instance.
struct StepSubEntity {
    std::string type; // Entity type name.
    std::vector<StepParam> params; // Parameters in file order.
};

/// One entity: a single part for a simple instance, several for a complex one.
struct StepEntity {
    std::vector<StepSubEntity> parts; // Sub-entities of the instance.

    /// Return whether any sub-entity carries type t.
    bool has(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return true;

        return false;
    }

    /// Return the first sub-entity of type t, or null.
    const StepSubEntity* find(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return &p;

        return nullptr;
    }
};

/// Entities of a parsed file by id.
struct StepFile {
    std::unordered_map<int, StepEntity> entities; // Entities by id.

    /// Return the sorted ids of every entity carrying type t.
    std::vector<int> ids_of_type(const std::string& t) const {

        std::vector<int> out;

        for (const std::pair<const int, StepEntity>& kv : entities)
            if (kv.second.has(t))
                out.push_back(kv.first);

        std::sort(out.begin(), out.end());

        return out;
    }
};

inline constexpr double PI = 3.14159265358979323846; // Circle constant.
inline constexpr double PI_2 = 1.5707963267948966; // Quarter turn.
inline constexpr int MAX_DEPTH = 8; // Deepest list nesting parsed recursively.
inline constexpr int NS = 17; // Samples per side of a surface grid.

struct CurveParams {
    int degree = 0; // Polynomial degree.
    std::vector<int> pt_refs; // CARTESIAN_POINT ids.
    std::vector<int> mults; // Knot multiplicities.
    std::vector<double> knots; // Distinct knot values.
};

/// Degrees, control point id grid and knots of a B-spline surface entity.
struct SurfaceParams {
    int u_deg = 0; // Degree in u.
    int v_deg = 0; // Degree in v.
    std::vector<std::vector<int>> ctrl_pts; // CARTESIAN_POINT ids, rows along u.
    std::vector<int> u_mults; // Knot multiplicities in u.
    std::vector<int> v_mults; // Knot multiplicities in v.
    std::vector<double> u_knots; // Distinct knot values in u.
    std::vector<double> v_knots; // Distinct knot values in v.
};

StepFile parse_step_file(const std::string& filepath);
int first_ref(const std::vector<StepParam>& params);
std::vector<int> all_refs(const std::vector<StepParam>& params);
std::vector<int> list_refs(const std::vector<StepParam>& params);
std::vector<double> nums(const std::vector<StepParam>& params);
std::vector<double> dbl_list(const StepParam& p);
std::vector<std::vector<double>> dbl_list_list(const StepParam& p);
std::vector<double> coords(const std::vector<StepParam>& params);
bool last_flag(const std::vector<StepParam>& params, bool fallback);
std::optional<CurveParams> curve_params(const StepEntity& e);
std::optional<SurfaceParams> surface_params(const StepEntity& e);
std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults);
std::vector<double> internal_from_full(const std::vector<double>& full);

/// n points evenly spaced in parameter over the curve domain.
inline std::vector<Point> sample_nurbs(const NurbsCurve& nc, int n) {

    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(tmin, tmax) = nc.domain();

    std::vector<Point> pts;

    for (int i = 0; i < n; i++)
        pts.push_back(nc.point_at(n > 1 ? tmin + (tmax - tmin) * i / (n - 1) : tmin));

    return pts;
}

/// Degree-1 curve through the points with integer knots, dim 2 or 3; invalid for fewer than two points.
inline NurbsCurve polyline_nurbs(const std::vector<Point>& pts, int dim) {

    const int n = (int)pts.size();

    if (n < 2)
        return NurbsCurve();

    NurbsCurve nc(dim, false, 2, n);

    for (int i = 0; i < n; i++) {
        nc.m_nurbsknot[i] = (double)i;

        if (!nc.set_cv(i, pts[i]))
            return NurbsCurve();
    }

    return nc;
}

}
