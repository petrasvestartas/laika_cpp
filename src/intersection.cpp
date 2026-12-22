#include "intersection.h"
#include "section_fit_error.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "brep_section.h"
#include "surface_section.h"
#include "nurbs_interval.h"
#include "nurbs_implicit.h"
#include "nurbs_hermite.h"
#include "nurbs_coincidence.h"
#include "nurbs_memo.h"
#include "ssi_diagnostics.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "boolean_polyline.h"
#include "closest.h"
#include "spatial_bvh.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <string_view>
#include <tuple>

namespace laika_cpp {

/// Append the point unless one of points lies within tolerance of it.
static void push_apart(std::vector<Point>& points, const Point& point, double tolerance) {

    for (const Point& p : points)
        if (p.distance(point) <= tolerance)
            return;

    points.push_back(point);
}

SectionResult Intersection::curve_curve(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance
) {

    const curve_intersection::Result events = curve_intersection::intersect(a, b, tolerance);

    if (!events.complete)
        throw std::runtime_error(events.failure);

    SectionResult result;

    for (const curve_intersection::Hit& hit : events.points)
        push_apart(result.points, hit.point, tolerance);

    for (const curve_intersection::Overlap& overlap : events.overlaps) {
        NurbsCurve curve = a;

        if (!curve.trim(overlap.a0, overlap.a1))
            throw std::runtime_error("Native curve intersection could not extract an overlap");

        result.curves.push_back(std::move(curve));
    }

    return result;
}

SectionResult Intersection::curve_surface(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double tolerance
) {

    const curve_surface_intersection::Result events = curve_surface_intersection::intersect(
        curve,
        surface,
        tolerance
    );

    if (!events.complete)
        throw std::runtime_error(events.failure);

    SectionResult result;

    for (const curve_surface_intersection::Hit& hit : events.points)
        push_apart(result.points, hit.point, tolerance);

    for (const curve_surface_intersection::Overlap& overlap : events.overlaps) {
        NurbsCurve part = curve;

        if (!part.trim(overlap.t0, overlap.t1))
            throw std::runtime_error(
                "Native curve/surface intersection could not extract an overlap"
            );

        result.curves.push_back(std::move(part));
    }

    return result;
}

SectionResult Intersection::curve_brep(
    const NurbsCurve& curve,
    const BRep& brep,
    double tolerance
) {

    const brep_section::CurveResult events = brep_section::curve(curve, brep, tolerance);

    if (!events.complete)
        throw std::runtime_error(events.failure);

    SectionResult result;

    for (const brep_section::CurveHit& hit : events.points)
        push_apart(result.points, hit.point, tolerance);

    for (const brep_section::CurveSpan& span : events.overlaps) {
        NurbsCurve part = curve;

        if (!part.trim(span.first, span.last))
            throw std::runtime_error("Native curve/BRep intersection could not extract an overlap");

        result.curves.push_back(std::move(part));
    }

    return result;
}

SectionResult Intersection::brep_brep(const BRep& a, const BRep& b, double tolerance) {

    const brep_section::FaceResult events = brep_section::interferences(a, b, tolerance);

    if (!events.complete)
        throw std::runtime_error(events.failure);

    SectionResult result;

    for (size_t representative : events.curve_representatives)
        result.curves.push_back(events.curves[representative].world);

    for (const brep_section::PointNode& node : events.nodes)
        if (node.isolated)
            result.points.push_back(node.point);

    if (events.coverage_complete())
        result.coverage = SectionCoverage::OriginalDomainQualified;
    else
        result.coverage = SectionCoverage::LegacyLocusUnqualified;

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Lines and planes
// ═══════════════════════════════════════════════════════════════════════════
/// Largest absolute coefficient of a 3x3 system with its row and column, the first one on ties.
static double max_pivot_3x3(const double* const rows[3], int& i, int& j) {

    double temp = std::fabs(rows[0][0]);
    i = 0;
    j = 0;

    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) {
            double val = std::fabs(rows[r][c]);

            if (val > temp) {
                temp = val;
                i = r;
                j = c;
            }
        }
    }

    return temp;
}

/// Rows of a 3x3 system in a 3x4 work array, row i swapped to the top.
static void to_work_array(
    double w[12],
    const double* const rows[3],
    const double ds[3],
    int i
) {

    int src[3] = {0, 1, 2};
    std::swap(src[0], src[i]);

    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++)
            w[4 * r + c] = rows[src[r]][c];

        w[4 * r + 3] = ds[src[r]];
    }
}

/// Swap two coefficient columns in all rows of the 3x4 work array, and the unknowns they solve for.
static void swap_columns(
    double w[12],
    int slot[3],
    int c0,
    int c1
) {

    for (int r = 0; r < 3; r++)
        std::swap(w[4 * r + c0], w[4 * r + c1]);

    std::swap(slot[c0], slot[c1]);
}

/// Scale the top row to a unit pivot and clear the first column of the rows below.
static void eliminate_first_column(double w[12]) {

    double temp = 1.0 / w[0];
    w[1] *= temp;
    w[2] *= temp;
    w[3] *= temp;

    for (int r = 4; r <= 8; r += 4) {
        temp = -w[r];

        if (temp != 0.0)
            for (int c = 1; c < 4; c++)
                w[r + c] += temp * w[c];
    }
}

/// Largest absolute coefficient of the lower-right 2x2 block with its row and column.
static double max_pivot_2x2(const double w[12], int& i, int& j) {

    double temp = std::fabs(w[5]);
    i = 0;
    j = 0;

    for (int r = 0; r < 2; r++) {
        for (int c = 0; c < 2; c++) {
            double val = std::fabs(w[5 + 4 * r + c]);

            if (val > temp) {
                temp = val;
                i = r;
                j = c;
            }
        }
    }

    return temp;
}

/// Widen the [minpiv, maxpiv] pivot range by val.
static void update_pivot_range(double val, double& maxpiv, double& minpiv) {

    if (val > maxpiv)
        maxpiv = val;
    else if (val < minpiv)
        minpiv = val;
}

/// Eliminate the last two columns with the rows at pivot and other; false on a zero pivot.
static bool eliminate_last_columns(
    double w[12],
    int pivot,
    int other,
    double& maxpiv,
    double& minpiv
) {

    double temp = 1.0 / w[pivot + 1];
    w[pivot + 2] *= temp;
    w[pivot + 3] *= temp;
    temp = -w[1];

    if (temp != 0.0) {
        w[2] += temp * w[pivot + 2];
        w[3] += temp * w[pivot + 3];
    }

    temp = -w[other + 1];

    if (temp != 0.0) {
        w[other + 2] += temp * w[pivot + 2];
        w[other + 3] += temp * w[pivot + 3];
    }

    temp = w[other + 2];

    if (temp == 0.0)
        return false;

    update_pivot_range(std::fabs(temp), maxpiv, minpiv);
    w[other + 3] /= temp;
    temp = -w[pivot + 2];

    if (temp != 0.0)
        w[pivot + 3] += temp * w[other + 3];

    temp = -w[2];

    if (temp != 0.0)
        w[3] += temp * w[other + 3];

    return true;
}

/// Eliminate below the first pivot, returning the rank and the offsets of the last two rows.
static int eliminate_3x3(
    double w[12],
    int slot[3],
    int& pivot,
    int& other,
    double& maxpiv,
    double& minpiv
) {

    eliminate_first_column(w);
    int i;
    int j;
    const double temp = max_pivot_2x2(w, i, j);

    if (temp == 0.0)
        return 1;

    update_pivot_range(std::fabs(temp), maxpiv, minpiv);

    if (j != 0)
        swap_columns(
            w,
            slot,
            1,
            2
        );

    if (i != 0) {
        pivot = 8;
        other = 4;
    } else {
        pivot = 4;
        other = 8;
    }

    if (!eliminate_last_columns(
        w,
        pivot,
        other,
        maxpiv,
        minpiv
    ))
        return 2;

    return 3;
}

/// Reduce a 3x3 system into the work array w, returning the rank and at rank 3 the pivot ratio.
static int reduce_3x3(
    const double* const rows[3],
    const double ds[3],
    double w[12],
    int slot[3],
    int& pivot,
    int& other,
    double& pivot_ratio
) {

    int i;
    int j;
    const double temp = max_pivot_3x3(rows, i, j);

    if (temp == 0.0)
        return 0;

    double maxpiv = std::fabs(temp);
    double minpiv = maxpiv;
    to_work_array(
        w,
        rows,
        ds,
        i
    );

    if (j != 0)
        swap_columns(
            w,
            slot,
            0,
            j
        );

    const int rank = eliminate_3x3(
        w,
        slot,
        pivot,
        other,
        maxpiv,
        minpiv
    );

    if (rank == 3)
        pivot_ratio = minpiv / maxpiv;

    return rank;
}

int Intersection::solve_3x3(
    const double row0[3],
    const double row1[3],
    const double row2[3],
    double d0,
    double d1,
    double d2,
    double& x,
    double& y,
    double& z,
    double& pivot_ratio
) {

    const double* const rows[3] = {row0, row1, row2};
    const double ds[3] = {d0, d1, d2};
    double w[12];
    int slot[3] = {0, 1, 2};
    int pivot;
    int other;
    pivot_ratio = x = y = z = 0.0;
    const int rank = reduce_3x3(
        rows,
        ds,
        w,
        slot,
        pivot,
        other,
        pivot_ratio
    );

    if (rank != 3)
        return rank;

    double sol[3];
    sol[slot[0]] = w[3];
    sol[slot[1]] = w[pivot + 3];
    sol[slot[2]] = w[other + 3];
    x = sol[0];
    y = sol[1];
    z = sol[2];

    return rank;
}

double Intersection::plane_value_at(const Plane& plane, const Point& point) {
    return plane.a() * point[0] + plane.b() * point[1] + plane.c() * point[2] + plane.d();
}

bool Intersection::line_line(
    const Line& line0,
    const Line& line1,
    Point& output,
    double tolerance
) {

    double t0;
    double t1;
    bool rc = line_line_parameters(
        line0,
        line1,
        t0,
        t1,
        tolerance,
        true,
        false
    );

    if (rc) {
        Point p0 = line0.point_at(t0);
        Point p1 = line1.point_at(t1);
        output = Point((p0[0] + p1[0]) * 0.5, (p0[1] + p1[1]) * 0.5, (p0[2] + p1[2]) * 0.5);
    }

    return rc;
}

/// Parameters (0 or 1) of an exactly shared endpoint of two segments; false when none is shared.
static bool shared_endpoint_parameters(
    const Line& line0,
    const Line& line1,
    double& t0,
    double& t1
) {

    const std::array<Point, 2> ends0 = {line0.start(), line0.end()};
    const std::array<Point, 2> ends1 = {line1.start(), line1.end()};

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            if (ends0[i][0] == ends1[j][0] && ends0[i][1] == ends1[j][1] &&
                ends0[i][2] == ends1[j][2]) {
                t0 = i;
                t1 = j;

                return true;
            }
        }
    }

    return false;
}

/// Clamp a parameter to [0, 1].
static double clamp_unit(double t) {

    if (t < 0.0)
        return 0.0;

    if (t > 1.0)
        return 1.0;

    return t;
}

/// Closest parameters of two parallel lines, zero on a line without length.
static void parallel_parameters(
    double AA,
    double BB,
    double AB,
    double AC,
    double BC,
    double& t0,
    double& t1
) {

    t0 = 0.0;
    t1 = 0.0;

    if (AA > 0.0)
        t0 = AC / AA;

    if (BB > 0.0)
        t1 = (BC + t0 * AB) / BB;
}

bool Intersection::line_line_parameters(
    const Line& line0,
    const Line& line1,
    double& t0,
    double& t1,
    double tolerance,
    bool intersect_segments,
    bool near_parallel_as_closest
) {

    if (shared_endpoint_parameters(
        line0,
        line1,
        t0,
        t1
    ))
        return true;

    const Vector A = line0.to_vector();
    const Vector B = line1.to_vector();
    const Vector C = line1.start() - line0.start();

    const double AA = A.dot(A);
    const double BB = B.dot(B);
    const double AB = A.dot(B);
    const double AC = A.dot(C);
    const double BC = B.dot(C);

    const double det = AA * BB - AB * AB;
    const double zero_tol = std::max(AA, BB) * std::numeric_limits<double>::epsilon();
    const bool parallel = std::fabs(det) < zero_tol;

    if (parallel && !near_parallel_as_closest)
        return false;

    if (parallel) {
        parallel_parameters(
            AA,
            BB,
            AB,
            AC,
            BC,
            t0,
            t1
        );
    } else {
        const double inv_det = 1.0 / det;
        t0 = (BB * AC - AB * BC) * inv_det;
        t1 = (AB * AC - AA * BC) * inv_det;
    }

    if (intersect_segments) {
        t0 = clamp_unit(t0);
        t1 = clamp_unit(t1);
    }

    return !(tolerance > 0.0) || line0.point_at(t0).distance(line1.point_at(t1)) <= tolerance;
}

bool Intersection::plane_plane(const Plane& plane0, const Plane& plane1, Line& output) {

    Vector d = plane1.z_axis().cross(plane0.z_axis());

    Point p = Point(
        (plane0.origin()[0] + plane1.origin()[0]) * 0.5,
        (plane0.origin()[1] + plane1.origin()[1]) * 0.5,
        (plane0.origin()[2] + plane1.origin()[2]) * 0.5
    );

    Plane plane2 = Plane::from_point_normal(p, d);

    Point output_p;
    bool rc = plane_plane_plane(
        plane0,
        plane1,
        plane2,
        output_p
    );

    if (!rc)
        return false;

    output = Line::from_points(output_p, output_p + d);

    return true;
}

bool Intersection::plane_plane_to_line_canonical(
    const Plane& plane0,
    const Plane& plane1,
    Line& output
) {

    Vector n0 = plane0.z_axis();
    Vector n1 = plane1.z_axis();
    Vector d = n1.cross(n0);
    double d_sq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];

    if (d_sq < 1e-20)
        return false;

    double k0 = n0[0] * plane0.origin()[0] + n0[1] * plane0.origin()[1] +
        n0[2] * plane0.origin()[2];
    double k1 = n1[0] * plane1.origin()[0] + n1[1] * plane1.origin()[1] +
        n1[2] * plane1.origin()[2];
    double n0n0 = n0[0] * n0[0] + n0[1] * n0[1] + n0[2] * n0[2];
    double n1n1 = n1[0] * n1[0] + n1[1] * n1[1] + n1[2] * n1[2];
    double n0n1 = n0[0] * n1[0] + n0[1] * n1[1] + n0[2] * n1[2];
    double det = n0n0 * n1n1 - n0n1 * n0n1;

    if (std::abs(det) < 1e-20)
        return false;

    double c0 = (k0 * n1n1 - k1 * n0n1) / det;
    double c1 = (k1 * n0n0 - k0 * n0n1) / det;
    Point anchor(c0 * n0[0] + c1 * n1[0], c0 * n0[1] + c1 * n1[1], c0 * n0[2] + c1 * n1[2]);
    output = Line::from_points(anchor, anchor + d);

    return true;
}

/// Parameter where a value running from a to b is zero; false when it has no such parameter.
static bool zero_crossing(double a, double b, double& t) {

    double d = a - b;

    if (d == 0.0) {
        if (std::fabs(a) < std::fabs(b))
            t = 0.0;
        else if (std::fabs(b) < std::fabs(a))
            t = 1.0;
        else
            t = 0.5;

        return false;
    }

    d = 1.0 / d;
    const double fd = std::fabs(d);
    const double limit = std::numeric_limits<double>::max();

    if (fd > 1.0 && (std::fabs(a) >= limit / fd || std::fabs(b) >= limit / fd)) {
        t = 0.5;

        return false;
    }

    t = a / (a - b);

    return true;
}

/// Weighted sum of two coordinates, the coordinate itself where they are equal.
static double blend_coordinate(
    double a,
    double b,
    double s,
    double t
) {

    if (a == b)
        return a;

    return s * a + t * b;
}

bool Intersection::line_plane(
    const Line& line,
    const Plane& plane,
    Point& output,
    bool is_finite
) {

    double t;
    const bool rc = zero_crossing(
        plane_value_at(plane, line.start()),
        plane_value_at(plane, line.end()),
        t
    );
    const double s = 1.0 - t;

    output = Point(
        blend_coordinate(
            line[0],
            line[3],
            s,
            t
        ),
        blend_coordinate(
            line[1],
            line[4],
            s,
            t
        ),
        blend_coordinate(
            line[2],
            line[5],
            s,
            t
        )
    );

    if (is_finite && (t < 0.0 || t > 1.0))
        return false;

    return rc;
}

bool Intersection::plane_plane_plane(
    const Plane& plane0,
    const Plane& plane1,
    const Plane& plane2,
    Point& output
) {

    double pr = 0.0;
    double x;
    double y;
    double z;

    const double plane_0[3] = {plane0.a(), plane0.b(), plane0.c()};
    const double plane_1[3] = {plane1.a(), plane1.b(), plane1.c()};
    const double plane_2[3] = {plane2.a(), plane2.b(), plane2.c()};

    const int rank = solve_3x3(
        plane_0,
        plane_1,
        plane_2,
        -plane0.d(),
        -plane1.d(),
        -plane2.d(),
        x,
        y,
        z,
        pr
    );

    output = Point(x, y, z);

    return (rank == 3 && pr > 1e-12);
}

std::optional<Line> Intersection::plane_plane(const Plane& plane0, const Plane& plane1) {

    Line output;

    if (!plane_plane(plane0, plane1, output))
        return std::nullopt;

    return output;
}

std::optional<Point> Intersection::line_plane(
    const Line& line,
    const Plane& plane,
    bool is_finite
) {

    Point output;

    if (!line_plane(
        line,
        plane,
        output,
        is_finite
    ))
        return std::nullopt;

    return output;
}

std::optional<Point> Intersection::plane_plane_plane(
    const Plane& plane0,
    const Plane& plane1,
    const Plane& plane2
) {

    Point output;

    if (!plane_plane_plane(
        plane0,
        plane1,
        plane2,
        output
    ))
        return std::nullopt;

    return output;
}

// ═══════════════════════════════════════════════════════════════════════════
// Rays
// ═══════════════════════════════════════════════════════════════════════════
/// Reciprocal of a direction component, the largest double for zero.
static double inverse_component(double value) {

    if (value != 0.0)
        return 1.0 / value;

    return std::numeric_limits<double>::max();
}

bool Intersection::ray_box(
    const Point& origin,
    const Vector& direction,
    const OBB& box,
    double t0,
    double t1,
    double& tmin,
    double& tmax
) {

    Point box_min = box.min_point();
    Point box_max = box.max_point();

    Vector inv_dir(
        inverse_component(direction[0]),
        inverse_component(direction[1]),
        inverse_component(direction[2])
    );

    double tx1 = (box_min[0] - origin[0]) * inv_dir[0];
    double tx2 = (box_max[0] - origin[0]) * inv_dir[0];

    tmin = std::min(tx1, tx2);
    tmax = std::max(tx1, tx2);

    double ty1 = (box_min[1] - origin[1]) * inv_dir[1];
    double ty2 = (box_max[1] - origin[1]) * inv_dir[1];

    tmin = std::max(tmin, std::min(ty1, ty2));
    tmax = std::min(tmax, std::max(ty1, ty2));

    double tz1 = (box_min[2] - origin[2]) * inv_dir[2];
    double tz2 = (box_max[2] - origin[2]) * inv_dir[2];

    tmin = std::max(tmin, std::min(tz1, tz2));
    tmax = std::min(tmax, std::max(tz1, tz2));

    tmin = std::max(tmin, t0);
    tmax = std::min(tmax, t1);

    return tmax >= tmin;
}

bool Intersection::ray_box(
    const Line& line,
    const OBB& box,
    double t0,
    double t1,
    double& tmin,
    double& tmax
) {

    Point origin = line.start();
    Vector direction = line.to_vector();

    return ray_box(
        origin,
        direction,
        box,
        t0,
        t1,
        tmin,
        tmax
    );
}

bool Intersection::ray_box(
    const Line& line,
    const OBB& box,
    double t0,
    double t1,
    std::vector<Point>& intersection_points
) {

    double tmin;
    double tmax;
    Point origin = line.start();
    Vector direction = line.to_vector();

    bool hit = ray_box(
        origin,
        direction,
        box,
        t0,
        t1,
        tmin,
        tmax
    );

    if (hit) {
        intersection_points.clear();

        Point entry = origin + direction * tmin;
        intersection_points.push_back(entry);

        Point exit = origin + direction * tmax;
        intersection_points.push_back(exit);
    }

    return hit;
}

int Intersection::ray_sphere(
    const Point& origin,
    const Vector& direction,
    const Point& center,
    double radius,
    double& t0,
    double& t1
) {

    const Vector offset = origin - center;
    const double a = direction.dot(direction);
    const double b = 2.0 * direction.dot(offset);
    const double c = offset.dot(offset) - (radius * radius);
    const double disc = b * b - 4.0 * a * c;

    if (disc < 0.0)
        return 0;

    const double root = std::sqrt(disc);
    double q;

    if (b < 0.0)
        q = (-b - root) / 2.0;
    else
        q = (-b + root) / 2.0;

    t0 = q / a;
    t1 = c / q;

    if (t1 == t0)
        return 1;

    if (t0 > t1)
        std::swap(t0, t1);

    return 2;
}

bool Intersection::ray_sphere(
    const Line& line,
    const Point& center,
    double radius,
    std::vector<Point>& intersection_points
) {

    Point origin = line.start();
    Vector direction = line.to_vector();

    double t0;
    double t1;
    int hits = ray_sphere(
        origin,
        direction,
        center,
        radius,
        t0,
        t1
    );

    if (hits == 0)
        return false;

    intersection_points.clear();
    intersection_points.push_back(origin + direction * t0);

    if (hits == 2)
        intersection_points.push_back(origin + direction * t1);

    return true;
}

bool Intersection::ray_triangle(
    const Point& origin,
    const Vector& direction,
    const Point& v0,
    const Point& v1,
    const Point& v2,
    double epsilon,
    double& t,
    double& u,
    double& v,
    bool& parallel
) {

    Vector edge1 = v1 - v0;
    Vector edge2 = v2 - v0;
    Vector pvec = direction.cross(edge2);

    double det = edge1.dot(pvec);

    if (det > -epsilon && det < epsilon) {
        parallel = true;

        return false;
    }

    parallel = false;
    double inv_det = 1.0 / det;

    Vector tvec = origin - v0;
    u = tvec.dot(pvec) * inv_det;

    if (u < 0.0 - epsilon || u > 1.0 + epsilon)
        return false;

    Vector qvec = tvec.cross(edge1);
    v = direction.dot(qvec) * inv_det;

    if (v < 0.0 - epsilon || u + v > 1.0 + epsilon)
        return false;

    t = edge2.dot(qvec) * inv_det;

    return true;
}

bool Intersection::ray_triangle(
    const Line& line,
    const Point& v0,
    const Point& v1,
    const Point& v2,
    double epsilon,
    Point& output
) {

    Point origin = line.start();
    Vector direction = line.to_vector();

    double t;
    double u;
    double v;
    bool parallel;

    if (!ray_triangle(
        origin,
        direction,
        v0,
        v1,
        v2,
        epsilon,
        t,
        u,
        v,
        parallel
    ))
        return false;

    output = origin + direction * t;

    return true;
}

/// Append the hit of a ray with a triangle of the face unless it lies behind the origin.
static void push_triangle_hit(
    const Point& origin,
    const Vector& direction,
    const std::array<Point, 3>& triangle,
    double epsilon,
    int face,
    std::vector<Intersection::RayHit>& hits
) {

    double t;
    double u;
    double v;
    bool parallel;

    if (!Intersection::ray_triangle(
        origin,
        direction,
        triangle[0],
        triangle[1],
        triangle[2],
        epsilon,
        t,
        u,
        v,
        parallel
    ) ||
        t < 0.0)
        return;

    hits.emplace_back(
        t,
        origin + direction * t,
        u,
        v,
        face
    );
}

/// Whether hit a sorts before hit b: smaller t, ties within 1e-6 broken by the lower face index.
static bool ray_hit_before(const Intersection::RayHit& a, const Intersection::RayHit& b) {

    const double eps = 1e-6;
    const double dt = a.t - b.t;

    if (std::fabs(dt) <= eps)
        return a.face_index < b.face_index;

    return a.t < b.t;
}

/// Sorts hits by t and keeps only the nearest unless find_all; false when there is none.
static bool sort_ray_hits(std::vector<Intersection::RayHit>& hits, bool find_all) {

    if (hits.empty())
        return false;

    std::stable_sort(hits.begin(), hits.end(), ray_hit_before);

    if (!find_all)
        hits.resize(1);

    return true;
}

bool Intersection::ray_mesh(
    const Point& origin,
    const Vector& direction,
    const Mesh& mesh,
    std::vector<RayHit>& hits,
    bool find_all,
    double epsilon
) {

    hits.clear();

    const std::vector<size_t> face_keys = mesh.faces();

    for (size_t i = 0; i < face_keys.size(); ++i) {
        const std::optional<std::vector<std::array<size_t, 3>>> triangles = mesh.face_triangles(
            face_keys[i]
        );

        if (!triangles)
            continue;

        for (const std::array<size_t, 3>& triangle : *triangles) {
            const Point v0 = mesh.vertex.at(triangle[0]).position();
            const Point v1 = mesh.vertex.at(triangle[1]).position();
            const Point v2 = mesh.vertex.at(triangle[2]).position();
            push_triangle_hit(
                origin,
                direction,
                {v0, v1, v2},
                epsilon,
                static_cast<int>(i),
                hits
            );
        }
    }

    return sort_ray_hits(hits, find_all);
}

bool Intersection::ray_mesh_bvh(
    const Point& origin,
    const Vector& direction,
    const Mesh& mesh,
    std::vector<RayHit>& hits,
    bool find_all,
    double epsilon
) {

    hits.clear();

    std::vector<int> candidates;

    if (!mesh.triangle_bvh_ray_cast(
        origin,
        direction,
        candidates,
        find_all
    ))
        return false;

    for (int tri_id : candidates) {
        size_t face_idx;
        size_t sub_idx;
        Point v0;
        Point v1;
        Point v2;

        if (!mesh.get_triangle_by_id(
            tri_id,
            face_idx,
            sub_idx,
            v0,
            v1,
            v2
        ))
            continue;

        push_triangle_hit(
            origin,
            direction,
            {v0, v1, v2},
            epsilon,
            static_cast<int>(face_idx),
            hits
        );
    }

    return sort_ray_hits(hits, find_all);
}

std::vector<Point> Intersection::ray_mesh(
    const Line& line,
    const Mesh& mesh,
    double epsilon,
    bool find_all
) {

    std::vector<RayHit> hits;
    std::vector<Point> result;

    if (!ray_mesh(
        line.start(),
        line.to_vector(),
        mesh,
        hits,
        find_all,
        epsilon
    ))
        return result;

    for (const RayHit& hit : hits)
        result.push_back(hit.point);

    return result;
}

std::vector<Point> Intersection::ray_mesh_bvh(
    const Line& line,
    const Mesh& mesh,
    double epsilon,
    bool find_all
) {

    std::vector<RayHit> hits;
    std::vector<Point> result;

    if (!ray_mesh_bvh(
        line.start(),
        line.to_vector(),
        mesh,
        hits,
        find_all,
        epsilon
    ))
        return result;

    for (const RayHit& hit : hits)
        result.push_back(hit.point);

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS curve helpers
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Evaluate Bernstein coefficients by de Casteljau.
double bernstein_value(std::vector<double> values, double t) {

    for (size_t count = values.size(); count > 1; --count)
        for (size_t i = 0; i + 1 < count; ++i)
            values[i] = (1.0 - t) * values[i] + t * values[i + 1];

    return values[0];
}

/// Root of Bernstein coefficients between left and right by bisection, low being the value at left.
double bisect_bernstein(
    const std::vector<double>& values,
    double left,
    double right,
    double low
) {

    for (int step = 0; step < 64; ++step) {
        const double mid = left + (right - left) * 0.5;

        if (mid == left || mid == right)
            break;

        const double height = bernstein_value(values, mid);

        if (height == 0.0) {
            left = mid;
            right = mid;
            break;
        }

        if (std::signbit(height) == std::signbit(low)) {
            left = mid;
            low = height;
        } else {
            right = mid;
        }
    }

    return left + (right - left) * 0.5;
}

/// Whether the coefficients all lie on one side of zero by more than twice epsilon.
bool bernstein_clear_of_zero(const std::vector<double>& values, double epsilon) {

    const std::pair<std::vector<double>::const_iterator, std::vector<double>::const_iterator>
        range = std::minmax_element(values.begin(), values.end());

    return *range.first > 2.0 * epsilon || *range.second < -2.0 * epsilon;
}

/// Isolate roots between consecutive derivative roots, including stationary contacts.
std::vector<double> bernstein_roots(const std::vector<double>& values) {

    double scale = 0.0;

    for (double value : values)
        scale = std::max(scale, std::abs(value));

    if (scale == 0.0)
        return {0.0, 1.0};

    if (values.size() == 1)
        return {};

    const double epsilon = 16.0 * std::numeric_limits<double>::epsilon() * scale * values.size();

    if (bernstein_clear_of_zero(values, epsilon))
        return {};

    std::vector<double> derivative;

    for (size_t i = 1; i < values.size(); ++i)
        derivative.push_back(values[i] - values[i - 1]);

    std::vector<double> bounds{0.0};

    for (double root : bernstein_roots(derivative))
        if (root > 0.0 && root < 1.0)
            bounds.push_back(root);

    bounds.push_back(1.0);

    std::vector<double> roots;

    for (size_t i = 0; i < bounds.size(); ++i) {
        const double value = bernstein_value(values, bounds[i]);

        if (std::abs(value) <= epsilon)
            roots.push_back(bounds[i]);

        if (i + 1 == bounds.size())
            continue;

        const double high = bernstein_value(values, bounds[i + 1]);

        if (std::abs(value) <= epsilon || std::abs(high) <= epsilon ||
            std::signbit(value) == std::signbit(high))
            continue;

        roots.push_back(bisect_bernstein(
            values,
            bounds[i],
            bounds[i + 1],
            value
        ));
    }

    return roots;
}

/// Extract one scalar B-spline span into Bernstein form using its blossom.
std::vector<double> bernstein_span(
    const std::vector<double>& values,
    const std::vector<double>& knots,
    int span,
    int degree
) {

    std::vector<double> result;

    for (int pole = 0; pole <= degree; ++pole) {
        std::vector<double> work(values.begin() + span - degree, values.begin() + span + 1);

        for (int level = 1; level <= degree; ++level) {
            const int upper = level > degree - pole;
            const double t = knots[span + upper];

            for (int j = degree; j >= level; --j) {
                const int index = span - degree + j;
                const double width = knots[index + degree - level + 1] - knots[index];
                double alpha = 0.0;

                if (width > 0.0)
                    alpha = (t - knots[index]) / width;

                work[j] = (1.0 - alpha) * work[j - 1] + alpha * work[j];
            }
        }

        result.push_back(work[degree]);
    }

    return result;
}

/// Weighted signed distance of every control point from the plane through origin with unit normal.
std::vector<double> control_plane_distances(
    const NurbsCurve& curve,
    const Vector& normal,
    const Point& origin
) {

    std::vector<double> values;

    for (int i = 0; i < curve.cv_count(); ++i) {
        double x;
        double y;
        double z;
        double w;
        std::tie(
            x,
            y,
            z,
            w
        ) = curve.get_cv_4d(i);
        values.push_back(
            normal[0] * (x - origin[0] * w) + normal[1] * (y - origin[1] * w) +
                normal[2] * (z - origin[2] * w)
        );
    }

    return values;
}

/// Knots of the curve with the first and last one repeated.
std::vector<double> clamped_knots(const NurbsCurve& curve) {

    std::vector<double> knots{curve.nurbsknot(0)};

    for (int i = 0; i < curve.nurbsknot_count(); ++i)
        knots.push_back(curve.nurbsknot(i));

    knots.push_back(knots.back());

    return knots;
}

}

std::vector<double> Intersection::curve_plane(
    const NurbsCurve& curve,
    const Plane& plane,
    double tolerance
) {

    if (!curve.is_valid())
        return {};

    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        tolerance = 1e-12;

    Vector normal = plane.z_axis();
    const double length = normal.magnitude();

    if (!std::isfinite(length) || length == 0.0)
        return {};

    normal = normal / length;

    const Point origin = plane.origin();
    const std::vector<double> values = control_plane_distances(curve, normal, origin);
    const std::vector<double> knots = clamped_knots(curve);

    std::vector<double> roots;

    for (int span = curve.degree(); span < curve.cv_count(); ++span) {
        const double start = knots[span];
        const double end = knots[span + 1];

        if (start >= end)
            continue;

        const std::vector<double> coefficients = bernstein_span(
            values,
            knots,
            span,
            curve.degree()
        );

        for (double root : bernstein_roots(coefficients)) {
            const double t = std::lerp(start, end, root);
            const Point point = curve.point_at(t);
            const double distance = normal.dot(point - origin);

            if (std::isfinite(distance) && std::abs(distance) <= tolerance)
                roots.push_back(t);
        }
    }

    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end()), roots.end());

    return roots;
}

std::vector<Point> Intersection::curve_plane_points(
    const NurbsCurve& curve,
    const Plane& plane,
    double tolerance
) {

    std::vector<double> params = curve_plane(curve, plane, tolerance);
    std::vector<Point> points;
    points.reserve(params.size());

    for (double t : params)
        points.push_back(curve.point_at(t));

    return points;
}

std::vector<double> Intersection::curve_plane_bezier_clipping(
    const NurbsCurve& curve,
    const Plane& plane,
    double tolerance
) {

    return curve_plane(curve, plane, tolerance);
}

std::vector<double> Intersection::curve_plane_algebraic(
    const NurbsCurve& curve,
    const Plane& plane,
    double tolerance
) {

    return curve_plane(curve, plane, tolerance);
}

std::vector<double> Intersection::curve_plane_production(
    const NurbsCurve& curve,
    const Plane& plane,
    double tolerance
) {

    return curve_plane(curve, plane, tolerance);
}

std::pair<double, double> Intersection::curve_closest_point(
    const NurbsCurve& curve,
    const Point& test_point,
    double t0,
    double t1
) {
    return Closest::curve_point(
        curve,
        test_point,
        t0,
        t1
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS surface helpers
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// One traced surface-plane curve in parameter space.
struct SurfacePlaneTrace {
    std::vector<std::pair<double, double>> uv_trace; // Traced (u, v) samples.
    std::vector<std::pair<double, double>> uv_unwrapped; // Samples with seam wraps undone.
    bool is_loop; // Whether the trace closes on itself.
};

/// All traces of one surface-plane section with the scales used.
struct SurfacePlaneTraceResult {
    std::vector<SurfacePlaneTrace> traces; // Traced curves.
    double step; // uv step used.
    double uv_to_3d; // Largest uv-to-3D scale seen.
    double uv_to_3d_min; // Smallest uv-to-3D scale seen.
};

/// Grid crossing of the surface-plane distance, the start of one trace.
struct SurfacePlaneSeed {
    double u; // Seed u.
    double v; // Seed v.
    bool used; // Whether a trace already passed the seed.
};

/// Signed surface-plane distance over the surface's UV domain with the tracing scales.
class SurfacePlaneField {
public:
    const NurbsSurface& surface; // Traced surface.
    Vector pn; // Plane normal.
    Point p0; // Plane origin.
    double tolerance; // Newton tolerance.
    double u0; // Domain start in u.
    double u1; // Domain end in u.
    double v0; // Domain start in v.
    double v1; // Domain end in v.
    double range_u; // Domain length in u.
    double range_v; // Domain length in v.
    bool closed_u; // Whether u wraps around a seam.
    bool closed_v; // Whether v wraps around a seam.
    int nu; // Grid cells in u.
    int nv; // Grid cells in v.
    double du; // Grid cell size in u.
    double dv; // Grid cell size in v.
    double uv_to_3d; // Largest uv-to-3D scale.
    double uv_to_3d_min; // Smallest uv-to-3D scale.
    double step; // Marching step in uv.
    int max_steps; // Marching step cap per direction.
    double close_tol_3d; // 3D distance that closes a loop.
    double consume_tol_3d; // 3D distance that consumes a seed.
    double join_tol; // 3D distance that joins two traces.

    /// Sample the domain and derive the tracing scales.
    SurfacePlaneField(const NurbsSurface& surface_, const Plane& plane, double tolerance_);

    /// Wrap u across a closed seam or clamp it to the domain.
    double wrap_u(double u) const;

    /// Wrap v across a closed seam or clamp it to the domain.
    double wrap_v(double v) const;

    /// Signed plane distance at (u, v).
    double value(double u, double v) const;

    /// Signed plane distance and its uv gradient at (u, v).
    void value_and_gradient(
        double u,
        double v,
        double& val,
        double& gu,
        double& gv
    ) const;

    /// Newton-project (u, v) onto the zero set; false when it does not converge.
    bool newton_correct(double& u, double& v) const;

    /// Unit uv tangent of the zero set at (u, v) in direction dir.
    bool tangent(
        double u,
        double v,
        int dir,
        double& tu,
        double& tv
    ) const;

    /// Surface point at a uv sample.
    Point point(const std::pair<double, double>& q) const;

    /// Newton-slide (cu, cv) along one seam line, axis 0 moving v and axis 1 moving u.
    std::pair<double, double> seam_newton(double cu, double cv, int axis) const;

    /// Newton-project (u, v) onto the zero set to 1e-12; false on a flat gradient.
    bool polish(double& u, double& v) const;
};

SurfacePlaneField::SurfacePlaneField(
    const NurbsSurface& surface_,
    const Plane& plane,
    double tolerance_
)
    : surface(surface_),
    pn(plane.z_axis()),
    p0(plane.origin()),
    tolerance(tolerance_) {

    const std::pair<double, double> domain_u = surface.domain(0);
    u0 = domain_u.first;
    u1 = domain_u.second;
    const std::pair<double, double> domain_v = surface.domain(1);
    v0 = domain_v.first;
    v1 = domain_v.second;
    range_u = u1 - u0;
    range_v = v1 - v0;
    closed_u = surface.is_closed(0);
    closed_v = surface.is_closed(1);

    const std::vector<double> spans_u = surface.get_span_vector(0);
    const std::vector<double> spans_v = surface.get_span_vector(1);
    nu = std::max((int)spans_u.size() - 1, 1) * 4;
    nv = std::max((int)spans_v.size() - 1, 1) * 4;
    du = range_u / nu;
    dv = range_v / nv;

    const double mu = (u0 + u1) * 0.5;
    const double mv = (v0 + v1) * 0.5;
    const Point pmid = point({mu, mv});
    const double uv_to_3d_u = pmid.distance(point({wrap_u(mu + du), mv})) / du;
    const double uv_to_3d_v = pmid.distance(point({mu, wrap_v(mv + dv)})) / dv;
    uv_to_3d = std::max(uv_to_3d_u, uv_to_3d_v);
    uv_to_3d_min = std::min(uv_to_3d_u, uv_to_3d_v);

    if (uv_to_3d < 1e-10)
        uv_to_3d = 1.0;

    if (uv_to_3d_min < 1e-10)
        uv_to_3d_min = 1.0;

    step = std::min(du, dv) * 0.25;
    max_steps = nu * nv * 32;
    close_tol_3d = step * 4.0 * uv_to_3d_min;
    consume_tol_3d = step * uv_to_3d * 2.0;
    join_tol = std::max(du, dv) * uv_to_3d * 1.5;
}

double SurfacePlaneField::wrap_u(double u) const {

    if (closed_u) {
        double t = std::fmod(u - u0, range_u);

        if (t < 0)
            t += range_u;

        return u0 + t;
    }

    return std::max(u0, std::min(u, u1));
}

double SurfacePlaneField::wrap_v(double v) const {

    if (closed_v) {
        double t = std::fmod(v - v0, range_v);

        if (t < 0)
            t += range_v;

        return v0 + t;
    }

    return std::max(v0, std::min(v, v1));
}

double SurfacePlaneField::value(double u, double v) const {

    const Point p = point({wrap_u(u), wrap_v(v)});

    return (p[0] - p0[0]) * pn[0] + (p[1] - p0[1]) * pn[1] + (p[2] - p0[2]) * pn[2];
}

void SurfacePlaneField::value_and_gradient(
    double u,
    double v,
    double& val,
    double& gu,
    double& gv
) const {

    std::array<xyz, 6> derivs{};
    surface.jet(
        wrap_u(u),
        wrap_v(v),
        1,
        derivs
    );
    const xyz& S = derivs[0];
    const xyz& Su = derivs[2];
    const xyz& Sv = derivs[1];
    val = (S[0] - p0[0]) * pn[0] + (S[1] - p0[1]) * pn[1] + (S[2] - p0[2]) * pn[2];
    gu = Su[0] * pn[0] + Su[1] * pn[1] + Su[2] * pn[2];
    gv = Sv[0] * pn[0] + Sv[1] * pn[1] + Sv[2] * pn[2];
}

bool SurfacePlaneField::newton_correct(double& u, double& v) const {

    for (int iter = 0; iter < 10; iter++) {
        double val;
        double gu;
        double gv;
        value_and_gradient(
            u,
            v,
            val,
            gu,
            gv
        );

        if (std::abs(val) < tolerance)
            return true;

        const double mag2 = gu * gu + gv * gv;

        if (mag2 < 1e-28)
            return false;

        u -= val * gu / mag2;
        v -= val * gv / mag2;
        u = wrap_u(u);
        v = wrap_v(v);
    }

    return std::abs(value(u, v)) < tolerance * 10.0;
}

bool SurfacePlaneField::tangent(
    double u,
    double v,
    int dir,
    double& tu,
    double& tv
) const {

    double val;
    double gu;
    double gv;
    value_and_gradient(
        u,
        v,
        val,
        gu,
        gv
    );
    const double mag = std::hypot(gu, gv);

    if (mag < 1e-14)
        return false;

    tu = -gv / mag * dir;
    tv = gu / mag * dir;

    return true;
}

Point SurfacePlaneField::point(const std::pair<double, double>& q) const {
    return surface.point_at(q.first, q.second);
}

std::pair<double, double> SurfacePlaneField::seam_newton(double cu, double cv, int axis) const {

    for (int iter = 0; iter < 10; iter++) {
        double val;
        double gu;
        double gv;
        value_and_gradient(
            cu,
            cv,
            val,
            gu,
            gv
        );

        if (std::abs(val) < tolerance)
            break;

        if (axis == 0) {
            if (std::abs(gv) < 1e-14)
                break;

            cv = cv - val / gv;
        } else {
            if (std::abs(gu) < 1e-14)
                break;

            cu = cu - val / gu;
        }
    }

    return {cu, cv};
}

bool SurfacePlaneField::polish(double& u, double& v) const {

    for (int iter = 0; iter < 8; iter++) {
        double val;
        double gu;
        double gv;
        value_and_gradient(
            u,
            v,
            val,
            gu,
            gv
        );

        if (std::abs(val) <= std::min(1e-12, tolerance * 0.1))
            return true;

        const double mag2 = gu * gu + gv * gv;

        if (mag2 < 1e-28)
            return false;

        u -= val * gu / mag2;
        v -= val * gv / mag2;
    }

    return std::abs(value(u, v)) <= std::min(1e-12, tolerance * 0.1);
}

/// Signed plane distance on the (nu + 1) x (nv + 1) grid, exact zeros nudged negative.
std::vector<double> surface_plane_grid(const SurfacePlaneField& field) {

    const int cols = field.nv + 1;
    std::vector<double> dist((field.nu + 1) * cols);

    for (int i = 0; i <= field.nu; i++) {
        const double u = field.u0 + field.du * i;

        for (int j = 0; j <= field.nv; j++) {
            const double v = field.v0 + field.dv * j;
            double d = field.value(u, v);

            if (d == 0.0)
                d = -1e-14;

            dist[i * cols + j] = d;
        }
    }

    return dist;
}

/// Append the Newton-corrected sign changes along the grid edges that run in u.
void seed_u_edges(
    const SurfacePlaneField& field,
    const std::vector<double>& dist,
    std::vector<SurfacePlaneSeed>& seeds
) {

    const int cols = field.nv + 1;
    int h_jmax = field.nv;

    if (field.closed_v)
        h_jmax = field.nv - 1;

    for (int i = 0; i < field.nu; i++) {
        for (int j = 0; j <= h_jmax; j++) {
            const double d0 = dist[i * cols + j];
            const double d1 = dist[(i + 1) * cols + j];

            if (d0 * d1 < 0) {
                const double t = d0 / (d0 - d1);
                double su = field.u0 + field.du * (i + t);
                double sv = field.v0 + field.dv * j;

                if (field.newton_correct(su, sv))
                    seeds.push_back({su, sv, false});
            }
        }
    }
}

/// Append the Newton-corrected sign changes along the grid edges that run in v.
void seed_v_edges(
    const SurfacePlaneField& field,
    const std::vector<double>& dist,
    std::vector<SurfacePlaneSeed>& seeds
) {

    const int cols = field.nv + 1;
    int v_imax = field.nu;

    if (field.closed_u)
        v_imax = field.nu - 1;

    for (int i = 0; i <= v_imax; i++) {
        for (int j = 0; j < field.nv; j++) {
            const double d0 = dist[i * cols + j];
            const double d1 = dist[i * cols + j + 1];

            if (d0 * d1 < 0) {
                const double t = d0 / (d0 - d1);
                double su = field.u0 + field.du * i;
                double sv = field.v0 + field.dv * (j + t);

                if (field.newton_correct(su, sv))
                    seeds.push_back({su, sv, false});
            }
        }
    }
}

/// Newton-corrected sign changes along the grid edges, near duplicates marked used.
std::vector<SurfacePlaneSeed> surface_plane_seeds(
    const SurfacePlaneField& field,
    const std::vector<double>& dist
) {

    std::vector<SurfacePlaneSeed> seeds;
    seed_u_edges(field, dist, seeds);
    seed_v_edges(field, dist, seeds);
    const double seed_tol_3d = std::max(field.du, field.dv) * field.uv_to_3d;

    for (size_t i = 0; i < seeds.size(); i++) {
        if (seeds[i].used)
            continue;

        const Point pi = field.point({seeds[i].u, seeds[i].v});

        for (size_t j = i + 1; j < seeds.size(); j++) {
            if (seeds[j].used)
                continue;

            if (pi.distance(field.point({seeds[j].u, seeds[j].v})) < seed_tol_3d)
                seeds[j].used = true;
        }
    }

    return seeds;
}

/// Step (u, v) by local_step along (tu, tv), pulled back onto an open boundary; true when clamped.
bool domain_step(
    const SurfacePlaneField& field,
    double u,
    double v,
    double local_step,
    double tu,
    double tv,
    double& un,
    double& vn
) {

    un = u + local_step * tu;
    vn = v + local_step * tv;

    const bool out_u = !field.closed_u && (un < field.u0 || un > field.u1);
    const bool out_v = !field.closed_v && (vn < field.v0 || vn > field.v1);

    if (!out_u && !out_v)
        return false;

    double tc = 1.0;

    if (!field.closed_u && tu > 0 && un > field.u1)
        tc = std::min(tc, (field.u1 - u) / (local_step * tu));

    if (!field.closed_u && tu < 0 && un < field.u0)
        tc = std::min(tc, (field.u0 - u) / (local_step * tu));

    if (!field.closed_v && tv > 0 && vn > field.v1)
        tc = std::min(tc, (field.v1 - v) / (local_step * tv));

    if (!field.closed_v && tv < 0 && vn < field.v0)
        tc = std::min(tc, (field.v0 - v) / (local_step * tv));

    un = u + tc * local_step * tu;
    vn = v + tc * local_step * tv;

    return true;
}

/// Retry a failed Newton projection with the step halved up to four times.
bool newton_retry(
    const SurfacePlaneField& field,
    double u,
    double v,
    double local_step,
    double tu,
    double tv,
    double& un,
    double& vn
) {

    double ls = local_step;

    for (int rh = 0; rh < 4; ++rh) {
        ls *= 0.5;
        un = field.wrap_u(u + ls * tu);
        vn = field.wrap_v(v + ls * tv);

        if (field.newton_correct(un, vn))
            return true;
    }

    return false;
}

/// Mark every unused seed within the consume distance of p as used.
void consume_seeds(
    const SurfacePlaneField& field,
    const Point& p,
    std::vector<SurfacePlaneSeed>& seeds
) {

    for (SurfacePlaneSeed& other : seeds)
        if (!other.used && p.distance(field.point({other.u, other.v})) < field.consume_tol_3d)
            other.used = true;
}

/// Step length for the turn between two unit tangents: a quarter or half step on sharp turns.
double turn_step(
    const SurfacePlaneField& field,
    double tu,
    double tv,
    double prev_tu,
    double prev_tv
) {

    if (std::hypot(prev_tu, prev_tv) <= 1e-14)
        return field.step;

    double dot = tu * prev_tu + tv * prev_tv;
    dot = std::max(-1.0, std::min(1.0, dot));

    if (dot < 0.95)
        return field.step * 0.25;

    if (dot < 0.985)
        return field.step * 0.5;

    return field.step;
}

/// Midpoint tangent and step at (u, v), or the previous tangent; false without either.
bool march_tangent(
    const SurfacePlaneField& field,
    double u,
    double v,
    int dir,
    double prev_tu,
    double prev_tv,
    double& tu,
    double& tv,
    double& local_step
) {

    if (!field.tangent(
        u,
        v,
        dir,
        tu,
        tv
    )) {
        if (std::hypot(prev_tu, prev_tv) < 1e-14)
            return false;

        tu = prev_tu;
        tv = prev_tv;
    }

    local_step = turn_step(
        field,
        tu,
        tv,
        prev_tu,
        prev_tv
    );
    double tu2;
    double tv2;

    if (field.tangent(
        u + local_step * 0.5 * tu,
        v + local_step * 0.5 * tv,
        dir,
        tu2,
        tv2
    )) {
        tu = tu2;
        tv = tv2;
    }

    return true;
}

/// Whether the step from previous to current crosses the starting section close to start.
bool closes_plane_trace(
    const Point& start,
    const Vector& tangent,
    const Point& previous,
    const Point& current
) {

    if ((previous - start).dot(tangent) >= 0.0 || (current - start).dot(tangent) < 0.0)
        return false;

    const Vector segment = current - previous;
    const double squared = segment.dot(segment);

    if (!(squared > 0.0))
        return false;

    const double t = std::clamp((start - previous).dot(segment) / squared, 0.0, 1.0);

    return start.distance(previous + segment * t) <= std::sqrt(squared) * 0.5;
}

/// Progress of one march along the zero set.
struct PlaneMarch {
    std::pair<double, double> at; // Current sample.
    std::pair<double, double> previous; // Last tangent used.
    Point behind; // Surface point of the sample before.
    Point point; // Surface point of the current sample.
    double traveled; // Length marched so far.
    double length; // Length of the last step.
    bool hit_boundary; // Whether the last step ended on an open side.
};

/// Advance a march by one corrected sample in direction dir; false when the field gives none.
bool march_step(const SurfacePlaneField& field, int dir, PlaneMarch& march) {

    const double u = march.at.first;
    const double v = march.at.second;
    double tu;
    double tv;
    double local_step;

    if (!march_tangent(
        field,
        u,
        v,
        dir,
        march.previous.first,
        march.previous.second,
        tu,
        tv,
        local_step
    ))
        return false;

    march.previous = {tu, tv};
    double un;
    double vn;
    march.hit_boundary = domain_step(
        field,
        u,
        v,
        local_step,
        tu,
        tv,
        un,
        vn
    );
    un = field.wrap_u(un);
    vn = field.wrap_v(vn);

    if (!field.newton_correct(un, vn) &&
        !newton_retry(
            field,
            u,
            v,
            local_step,
            tu,
            tv,
            un,
            vn
        ))
        return false;

    march.at = {un, vn};
    march.behind = march.point;
    march.point = field.point(march.at);
    march.length = march.behind.distance(march.point);
    march.traveled += march.length;

    return true;
}

/// World tangent of the zero set at (u, v) in direction dir; false on a flat gradient.
bool world_tangent(
    const SurfacePlaneField& field,
    double u,
    double v,
    int dir,
    Vector& tangent
) {

    double tu = 0.0;
    double tv = 0.0;

    if (!field.tangent(
        u,
        v,
        dir,
        tu,
        tv
    ))
        return false;

    const std::vector<Vector> derivatives = field.surface.evaluate(u, v, 1);
    tangent = derivatives[2] * tu + derivatives[1] * tv;

    return true;
}

/// March the zero set from (su, sv) in direction dir; true when it crosses its starting section.
bool surface_plane_march(
    const SurfacePlaneField& field,
    double su,
    double sv,
    int dir,
    std::vector<SurfacePlaneSeed>& seeds,
    std::vector<std::pair<double, double>>& out
) {

    const Point start = field.point({su, sv});
    PlaneMarch march = {{su, sv}, {0.0, 0.0}, start, start, 0.0, 0.0, false};
    Vector start_tangent;

    if (!world_tangent(
        field,
        su,
        sv,
        dir,
        start_tangent
    ))
        return false;

    for (int steps = 0; steps < field.max_steps; ++steps) {
        if (!march_step(field, dir, march))
            return false;

        out.push_back(march.at);
        const bool far = out.size() >= 4 && march.traveled > march.length * 3.0;

        if (far &&
            closes_plane_trace(
                start,
                start_tangent,
                march.behind,
                march.point
            )) {
            out.back() = {su, sv};

            return true;
        }

        if (march.hit_boundary)
            return false;

        consume_seeds(field, march.point, seeds);
    }

    throw std::runtime_error("Surface-plane march exhausted its step budget");
}

/// Undo the seam jumps of a closed domain in the unwrapped copy of a trace.
void unwrap_trace(const SurfacePlaneField& field, std::vector<std::pair<double, double>>& uv) {

    for (size_t i = 1; i < uv.size(); i++) {
        const double du_jump = uv[i].first - uv[i - 1].first;
        const double dv_jump = uv[i].second - uv[i - 1].second;

        if (field.closed_u) {
            if (du_jump > field.range_u * 0.5)
                uv[i].first -= field.range_u;
            else if (du_jump < -field.range_u * 0.5)
                uv[i].first += field.range_u;
        }

        if (field.closed_v) {
            if (dv_jump > field.range_v * 0.5)
                uv[i].second -= field.range_v;
            else if (dv_jump < -field.range_v * 0.5)
                uv[i].second += field.range_v;
        }
    }
}

/// Whether q lies within a grid cell of an open side of the domain.
bool ends_on_open_side(const SurfacePlaneField& field, const std::pair<double, double>& q) {

    const bool near_u = std::abs(q.first - field.u0) < field.du ||
        std::abs(q.first - field.u1) < field.du;
    const bool near_v = std::abs(q.second - field.v0) < field.dv ||
        std::abs(q.second - field.v1) < field.dv;

    return (!field.closed_u && near_u) || (!field.closed_v && near_v);
}

/// Whether both ends of a trace lie within reach of each other and neither ends on an open side.
bool trace_ends_meet(
    const SurfacePlaneField& field,
    const std::vector<std::pair<double, double>>& uv,
    double reach
) {

    if (ends_on_open_side(field, uv.front()) || ends_on_open_side(field, uv.back()))
        return false;

    return field.point(uv.front()).distance(field.point(uv.back())) < reach;
}

/// Trace one seed both ways into a trace; false when it is too short to keep.
bool surface_plane_trace_seed(
    const SurfacePlaneField& field,
    std::vector<SurfacePlaneSeed>& seeds,
    size_t index,
    SurfacePlaneTrace& trace
) {

    const double seed_u = seeds[index].u;
    const double seed_v = seeds[index].v;
    std::vector<std::pair<double, double>> fwd;
    std::vector<std::pair<double, double>> bwd;
    const bool fwd_closed = surface_plane_march(
        field,
        seed_u,
        seed_v,
        +1,
        seeds,
        fwd
    );

    if (!fwd_closed)
        surface_plane_march(
            field,
            seed_u,
            seed_v,
            -1,
            seeds,
            bwd
        );

    std::vector<std::pair<double, double>> uv_trace;
    uv_trace.reserve(bwd.size() + 1 + fwd.size());

    for (int i = (int)bwd.size() - 1; i >= 0; i--)
        uv_trace.push_back(bwd[i]);

    uv_trace.push_back({seed_u, seed_v});

    for (const std::pair<double, double>& p : fwd)
        uv_trace.push_back(p);

    if (uv_trace.size() < 4)
        return false;

    const bool is_loop = fwd_closed ||
        (uv_trace.size() >= 6 && trace_ends_meet(field, uv_trace, field.close_tol_3d));

    if (is_loop)
        uv_trace.pop_back();

    if (uv_trace.size() < 4)
        return false;

    std::vector<std::pair<double, double>> uv_unwrapped = uv_trace;
    unwrap_trace(field, uv_unwrapped);
    trace = {std::move(uv_trace), std::move(uv_unwrapped), is_loop};

    return true;
}

/// Whether every eighth sample of trace a lies within the join distance of trace b.
bool trace_covered_by(
    const SurfacePlaneField& field,
    const SurfacePlaneTrace& a,
    const SurfacePlaneTrace& b
) {

    const size_t stride = std::max<size_t>(1, a.uv_trace.size() / 8);

    for (size_t k = 0; k < a.uv_trace.size(); k += stride) {
        const Point q = field.point(a.uv_trace[k]);
        double best = 1e300;

        for (const std::pair<double, double>& r : b.uv_trace)
            best = std::min(best, q.distance(field.point(r)));

        if (best > field.join_tol)
            return false;
    }

    return true;
}

/// Empty every open trace that a trace at least as long already covers.
void drop_covered_traces(const SurfacePlaneField& field, std::vector<SurfacePlaneTrace>& traces) {

    for (size_t i = 0; i < traces.size(); ++i) {
        if (traces[i].uv_trace.empty() || traces[i].is_loop)
            continue;

        for (size_t j = 0; j < traces.size(); ++j) {
            if (i == j || traces[j].uv_trace.empty())
                continue;

            if (traces[j].uv_trace.size() < traces[i].uv_trace.size())
                continue;

            if (trace_covered_by(field, traces[i], traces[j])) {
                traces[i].uv_trace.clear();
                break;
            }
        }
    }
}

/// Append trace b to the end of trace a, reversed when requested, and close a when it meets itself.
void append_trace(
    const SurfacePlaneField& field,
    SurfacePlaneTrace& a,
    SurfacePlaneTrace& b,
    bool reversed
) {

    std::vector<std::pair<double, double>> add = b.uv_trace;

    if (reversed)
        std::reverse(add.begin(), add.end());

    a.uv_trace.insert(a.uv_trace.end(), add.begin(), add.end());
    b.uv_trace.clear();

    if (trace_ends_meet(field, a.uv_trace, field.join_tol)) {
        a.is_loop = true;
        a.uv_trace.pop_back();
    }

    a.uv_unwrapped = a.uv_trace;
    unwrap_trace(field, a.uv_unwrapped);
}

/// Join the first open trace pair whose end meets a start or end; false when none does.
bool join_one_trace_pair(const SurfacePlaneField& field, std::vector<SurfacePlaneTrace>& traces) {

    for (size_t i = 0; i < traces.size(); ++i) {
        if (traces[i].uv_trace.size() < 2 || traces[i].is_loop)
            continue;

        const Point ie = field.point(traces[i].uv_trace.back());

        for (size_t j = 0; j < traces.size(); ++j) {
            if (i == j || traces[j].uv_trace.size() < 2 || traces[j].is_loop)
                continue;

            const Point ja = field.point(traces[j].uv_trace.front());
            const Point jb = field.point(traces[j].uv_trace.back());
            const bool fwd2 = ie.distance(ja) < field.join_tol;
            const bool rev2 = ie.distance(jb) < field.join_tol;

            if (!fwd2 && !rev2)
                continue;

            append_trace(
                field,
                traces[i],
                traces[j],
                rev2
            );

            return true;
        }
    }

    return false;
}

/// Drop short traces and close the open ones whose ends meet.
void close_traces(const SurfacePlaneField& field, std::vector<SurfacePlaneTrace>& traces) {

    std::vector<SurfacePlaneTrace> kept;

    for (SurfacePlaneTrace& t : traces)
        if (t.uv_trace.size() >= 4)
            kept.push_back(std::move(t));

    traces = std::move(kept);

    for (SurfacePlaneTrace& t : traces) {
        if (t.is_loop || t.uv_trace.size() < 6)
            continue;

        if (trace_ends_meet(field, t.uv_trace, field.join_tol)) {
            t.is_loop = true;
            t.uv_trace.pop_back();
            t.uv_unwrapped.pop_back();
        }
    }
}

/// Snap an open trace end within a grid cell of the boundary onto its nearest open edge and seams.
void snap_trace_end(
    const SurfacePlaneField& field,
    std::pair<double, double>& q,
    std::pair<double, double>& qu
) {

    std::array<double, 4> reach = {
        std::abs(q.first - field.u0) / field.du,
        std::abs(q.first - field.u1) / field.du,
        std::abs(q.second - field.v0) / field.dv,
        std::abs(q.second - field.v1) / field.dv
    };
    const std::array<bool, 4> closed =
        {field.closed_u, field.closed_u, field.closed_v, field.closed_v};
    const std::array<double, 4> edges = {field.u0, field.u1, field.v0, field.v1};

    for (int k = 0; k < 4; ++k)
        if (closed[k] || !(reach[k] < 1.0))
            reach[k] = std::numeric_limits<double>::infinity();

    const int nearest = static_cast<int>(
        std::min_element(reach.begin(), reach.end()) - reach.begin()
    );

    if (std::isfinite(reach[nearest]) && nearest < 2) {
        q.first = edges[nearest];
        qu.first = edges[nearest];
    } else if (std::isfinite(reach[nearest])) {
        q.second = edges[nearest];
        qu.second = edges[nearest];
    }

    if (field.closed_u) {
        if (q.first - field.u0 < field.du)
            q.first = field.u0;
        else if (field.u1 - q.first < field.du)
            q.first = field.u1;
    }

    if (field.closed_v) {
        if (q.second - field.v0 < field.dv)
            q.second = field.v0;
        else if (field.v1 - q.second < field.dv)
            q.second = field.v1;
    }
}

/// Seed and trace surface/plane intersection curves in UV space.
SurfacePlaneTraceResult surface_plane_traces(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    const SurfacePlaneField field(surface, plane, tolerance);
    const std::vector<double> dist = surface_plane_grid(field);

    double gmax = 0.0;

    for (double d : dist)
        gmax = std::max(gmax, std::abs(d));

    if (gmax < std::max(tolerance, 1e-9) * 10.0)
        return {{}, field.step, field.uv_to_3d, field.uv_to_3d_min};

    std::vector<SurfacePlaneSeed> seeds = surface_plane_seeds(field, dist);
    std::vector<SurfacePlaneTrace> traces;

    for (size_t i = 0; i < seeds.size(); ++i) {
        if (seeds[i].used)
            continue;

        seeds[i].used = true;
        SurfacePlaneTrace trace;

        if (surface_plane_trace_seed(
            field,
            seeds,
            i,
            trace
        ))
            traces.push_back(std::move(trace));
    }

    drop_covered_traces(field, traces);

    for (size_t pass = 0; pass < traces.size(); pass++)
        if (!join_one_trace_pair(field, traces))
            break;

    close_traces(field, traces);

    for (SurfacePlaneTrace& t : traces) {
        if (t.is_loop || t.uv_trace.empty())
            continue;

        snap_trace_end(field, t.uv_trace.front(), t.uv_unwrapped.front());
        snap_trace_end(field, t.uv_trace.back(), t.uv_unwrapped.back());
    }

    return {std::move(traces), field.step, field.uv_to_3d, field.uv_to_3d_min};
}

/// Points projected into the plane's 2D frame, z = 0.
std::vector<Point> plane_points_2d(const std::vector<Point>& pts, const Plane& plane) {

    const Vector ax = plane.x_axis();
    const Vector ay = plane.y_axis();
    const Point po = plane.origin();
    std::vector<Point> pts_2d(pts.size());

    for (size_t i = 0; i < pts.size(); i++) {
        const double dx = pts[i][0] - po[0];
        const double dy = pts[i][1] - po[1];
        const double dz = pts[i][2] - po[2];
        const double px = dx * ax[0] + dy * ax[1] + dz * ax[2];
        const double py = dx * ay[0] + dy * ay[1] + dz * ay[2];
        pts_2d[i] = Point(px, py, 0);
    }

    return pts_2d;
}

/// Normalized cumulative chord length of each point, the closing chord included for loops.
std::vector<double> chord_parameters(const std::vector<Point>& pts, bool is_loop) {

    const size_t m = pts.size();
    std::vector<double> chords(m, 0.0);
    double total_len = 0;

    for (size_t i = 1; i < m; i++) {
        total_len += pts[i].distance(pts[i - 1]);
        chords[i] = total_len;
    }

    if (is_loop && m > 1)
        total_len += pts[0].distance(pts[m - 1]);

    if (total_len > 1e-14)
        for (size_t i = 1; i < m; i++)
            chords[i] /= total_len;

    return chords;
}

/// Sum of the turning angles along a planar polyline.
double total_turning(const std::vector<Point>& pts) {

    double turning = 0;

    for (size_t i = 1; i + 1 < pts.size(); i++) {
        const double dx1 = pts[i][0] - pts[i - 1][0];
        const double dy1 = pts[i][1] - pts[i - 1][1];
        const double dx2 = pts[i + 1][0] - pts[i][0];
        const double dy2 = pts[i + 1][1] - pts[i][1];
        const double l1 = std::hypot(dx1, dy1);
        const double l2 = std::hypot(dx2, dy2);

        if (l1 > 1e-14 && l2 > 1e-14) {
            double c = (dx1 * dx2 + dy1 * dy2) / (l1 * l2);
            c = std::max(-1.0, std::min(1.0, c));
            turning += std::acos(c);
        }
    }

    return turning;
}

/// Largest distance from each point to the curve by ternary search around its chord parameter.
double fitted_max_deviation(
    const NurbsCurve& cand,
    const std::vector<Point>& pts,
    const std::vector<double>& chords,
    int iterations
) {

    const int m = (int)pts.size();
    const std::pair<double, double> domain_ft = cand.domain();
    const double ft0 = domain_ft.first;
    const double ft1 = domain_ft.second;
    double max_dev = 0;

    for (int i = 0; i < m; i++) {
        const double t = ft0 + (ft1 - ft0) * chords[i];
        const double w2 = (ft1 - ft0) * 2.0 / std::max(m - 1, 1);
        double lo = std::max(ft0, t - w2);
        double hi = std::min(ft1, t + w2);

        for (int it = 0; it < iterations; ++it) {
            const double m1 = lo + (hi - lo) / 3;
            const double m2 = hi - (hi - lo) / 3;

            if (cand.point_at(m1).distance(pts[i]) < cand.point_at(m2).distance(pts[i]))
                hi = m2;
            else
                lo = m1;
        }

        max_dev = std::max(max_dev, cand.point_at(0.5 * (lo + hi)).distance(pts[i]));
    }

    return max_dev;
}

/// Best cubic fitted to 2D points, CVs doubled until within fit_tol; invalid when no fit succeeds.
NurbsCurve fit_freeform_2d(
    const std::vector<Point>& pts_2d,
    const std::vector<double>& chords,
    bool is_loop,
    double fit_tol
) {

    const int m = (int)pts_2d.size();
    int target_cvs = std::max(8, (int)(total_turning(pts_2d) / 0.5) + 6);
    const int max_cvs = std::min(m - 1, 128);
    NurbsCurve crv_2d;
    double best_dev = 1e300;

    for (int attempt = 0; attempt < 6; attempt++) {
        if (target_cvs > max_cvs)
            break;

        NurbsCurve cand = NurbsCurve::create_fitted(
            pts_2d,
            target_cvs,
            3,
            is_loop
        );

        if (!cand.is_valid())
            break;

        const double max_dev = fitted_max_deviation(
            cand,
            pts_2d,
            chords,
            20
        );

        if (max_dev < best_dev) {
            best_dev = max_dev;
            crv_2d = cand;
        }

        if (max_dev < fit_tol)
            break;

        target_cvs = std::min(target_cvs * 2, max_cvs + 1);
    }

    return crv_2d;
}

/// Move the CVs of a curve drawn in the plane's 2D frame to 3D, in place.
void lift_to_plane(NurbsCurve& crv_2d, const Plane& plane) {

    const Vector ax = plane.x_axis();
    const Vector ay = plane.y_axis();
    const Point po = plane.origin();

    for (int i = 0; i < crv_2d.cv_count(); i++) {
        const Point cv2 = crv_2d.get_cv(i);
        const double cx = cv2[0];
        const double cy = cv2[1];

        crv_2d.set_cv(
            i,
            Point(
                po[0] + cx * ax[0] + cy * ay[0],
                po[1] + cx * ax[1] + cy * ay[1],
                po[2] + cx * ax[2] + cy * ay[2]
            )
        );
    }
}

/// Cubic fitted to the points in the plane frame within fit_tol, lifted back to 3D.
NurbsCurve fit_planar_freeform(
    const std::vector<Point>& all_pts,
    bool is_loop,
    const Plane& plane,
    double fit_tol
) {

    const int m = (int)all_pts.size();

    if (m < 4)
        return NurbsCurve();

    const std::vector<Point> pts_2d = plane_points_2d(all_pts, plane);
    const std::vector<double> chords = chord_parameters(pts_2d, is_loop);
    NurbsCurve crv_2d = fit_freeform_2d(
        pts_2d,
        chords,
        is_loop,
        fit_tol
    );

    if (!crv_2d.is_valid()) {
        if (is_loop)
            crv_2d = NurbsCurve::create_interpolated(pts_2d, CurveNurbsKnotStyle::ChordPeriodic);
        else
            crv_2d = NurbsCurve::create_interpolated(pts_2d);
    }

    if (!crv_2d.is_valid())
        return NurbsCurve();

    lift_to_plane(crv_2d, plane);

    return crv_2d;
}

/// Rational 9-CV circle on knots 0..4 around (cx, cy, cz) in the plane of the unit axes xa, ya.
NurbsCurve circle_nurbs(
    double cx,
    double cy,
    double cz,
    const std::array<double, 3>& xa,
    const std::array<double, 3>& ya,
    double radius
) {

    double w = std::sqrt(2.0) / 2.0;
    double px[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1};
    double py[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
    double wts[9] = {1, w, 1, w, 1, w, 1, w, 1};
    double knots[10] = {0, 0, 1, 1, 2, 2, 3, 3, 4, 4};
    NurbsCurve crv(
        3,
        true,
        3,
        9
    );

    for (int i = 0; i < 10; i++)
        crv.set_nurbsknot(i, knots[i]);

    for (int i = 0; i < 9; i++) {
        double x = cx + radius * (px[i] * xa[0] + py[i] * ya[0]);
        double y = cy + radius * (px[i] * xa[1] + py[i] * ya[1]);
        double z = cz + radius * (px[i] * xa[2] + py[i] * ya[2]);
        crv.set_cv_4d(
            i,
            x * wts[i],
            y * wts[i],
            z * wts[i],
            wts[i]
        );
    }

    return crv;
}

/// Rational 9-CV ellipse on knots 0..4 around (cx, cy, cz) with semi-axes along ea and eb.
NurbsCurve ellipse_nurbs(
    double cx,
    double cy,
    double cz,
    const std::array<double, 3>& ea,
    const std::array<double, 3>& eb,
    double semi_a,
    double semi_b
) {

    double w = std::sqrt(2.0) / 2.0;
    double px[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1};
    double py[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
    double wts[9] = {1, w, 1, w, 1, w, 1, w, 1};
    double knots[10] = {0, 0, 1, 1, 2, 2, 3, 3, 4, 4};
    NurbsCurve crv(
        3,
        true,
        3,
        9
    );

    for (int i = 0; i < 10; i++)
        crv.set_nurbsknot(i, knots[i]);

    for (int i = 0; i < 9; i++) {
        double x = cx + semi_a * px[i] * ea[0] + semi_b * py[i] * eb[0];
        double y = cy + semi_a * px[i] * ea[1] + semi_b * py[i] * eb[1];
        double z = cz + semi_a * px[i] * ea[2] + semi_b * py[i] * eb[2];
        crv.set_cv_4d(
            i,
            x * wts[i],
            y * wts[i],
            z * wts[i],
            wts[i]
        );
    }

    return crv;
}

/// Coordinates of p in the 2D frame (po, ax, ay).
std::pair<double, double> plane_coords_2d(
    const Point& p,
    const Point& po,
    const Vector& ax,
    const Vector& ay
) {

    double dx = p[0] - po[0];
    double dy = p[1] - po[1];
    double dz = p[2] - po[2];

    return {dx * ax[0] + dy * ax[1] + dz * ax[2], dx * ay[0] + dy * ay[1] + dz * ay[2]};
}

/// Center and radius of the circle through three points of a plane; false on a line.
bool circle_through(
    const std::array<std::pair<double, double>, 3>& p,
    double& ccx,
    double& ccy,
    double& radius
) {

    const double x1 = p[0].first;
    const double y1 = p[0].second;
    const double ax_ = p[1].first - x1;
    const double ay_ = p[1].second - y1;
    const double bx_ = p[2].first - x1;
    const double by_ = p[2].second - y1;
    const double dd = 2.0 * (ax_ * by_ - ay_ * bx_);

    if (std::abs(dd) <= 1e-10)
        return false;

    const double a2 = ax_ * ax_ + ay_ * ay_;
    const double b2 = bx_ * bx_ + by_ * by_;
    ccx = x1 + (by_ * a2 - ay_ * b2) / dd;
    ccy = y1 + (ax_ * b2 - bx_ * a2) / dd;
    radius = std::hypot(x1 - ccx, y1 - ccy);

    return true;
}

/// Point at (x, y) of the frame (po, ax, ay).
Point frame_point(
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    double x,
    double y
) {
    return Point(
        po[0] + x * ax[0] + y * ay[0],
        po[1] + x * ax[1] + y * ay[1],
        po[2] + x * ax[2] + y * ay[2]
    );
}

/// Exact circle of a closed planar trace when every point lies on the circle through three of them.
NurbsCurve fit_plane_circle(const std::vector<Point>& all_pts, const Plane& plane) {

    const Vector ax = plane.x_axis();
    const Vector ay = plane.y_axis();
    const Point po = plane.origin();
    const int n = (int)all_pts.size();
    std::array<std::pair<double, double>, 3> picked{};

    for (int k = 0; k < 3; ++k)
        picked[k] = plane_coords_2d(
            all_pts[k * n / 3],
            po,
            ax,
            ay
        );

    double ccx;
    double ccy;
    double radius;

    if (!circle_through(
        picked,
        ccx,
        ccy,
        radius
    ))
        return NurbsCurve();

    double max_dev = 0;

    for (const Point& p : all_pts) {
        const std::pair<double, double> q = plane_coords_2d(
            p,
            po,
            ax,
            ay
        );
        max_dev = std::max(max_dev, std::abs(std::hypot(q.first - ccx, q.second - ccy) - radius));
    }

    if (radius <= 1e-10 || max_dev >= std::max(radius * 1e-5, 1e-6))
        return NurbsCurve();

    const Point center = frame_point(
        po,
        ax,
        ay,
        ccx,
        ccy
    );

    return circle_nurbs(
        center[0],
        center[1],
        center[2],
        {ax[0], ax[1], ax[2]},
        {ay[0], ay[1], ay[2]},
        radius
    );
}

/// Augmented normal equations [AtA | Atb] of the conic fit in the frame (po, ax, ay).
void conic_normal_equations(
    const std::vector<Point>& all_pts,
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    double m[5][6]
) {

    double ata[5][5] = {};
    double atb[5] = {};

    for (const Point& p : all_pts) {
        double x;
        double y;
        std::tie(x, y) = plane_coords_2d(
            p,
            po,
            ax,
            ay
        );
        double row[5] = {x * x, x * y, y * y, x, y};

        for (int r = 0; r < 5; r++) {
            atb[r] += row[r];

            for (int c = 0; c < 5; c++)
                ata[r][c] += row[r] * row[c];
        }
    }

    for (int r = 0; r < 5; r++) {
        for (int c = 0; c < 5; c++)
            m[r][c] = ata[r][c];

        m[r][5] = atb[r];
    }
}

/// Solve an augmented 5x6 system by elimination with partial pivoting; false when singular.
bool solve_augmented_5x5(double m[5][6], double coef[5]) {

    for (int col = 0; col < 5; col++) {
        int pivot = col;

        for (int r = col + 1; r < 5; r++)
            if (std::fabs(m[r][col]) > std::fabs(m[pivot][col]))
                pivot = r;

        if (std::fabs(m[pivot][col]) < 1e-20)
            return false;

        if (pivot != col)
            for (int j = col; j <= 5; j++)
                std::swap(m[col][j], m[pivot][j]);

        for (int r = col + 1; r < 5; r++) {
            double f = m[r][col] / m[col][col];

            for (int j = col; j <= 5; j++)
                m[r][j] -= f * m[col][j];
        }
    }

    for (int i = 4; i >= 0; i--) {
        double s = m[i][5];

        for (int j = i + 1; j < 5; j++)
            s -= m[i][j] * coef[j];

        coef[i] = s / m[i][i];
    }

    return true;
}

/// Least-squares conic with constant term 1 through the points in the plane frame.
bool fit_plane_conic(
    const std::vector<Point>& all_pts,
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    double coef[5]
) {

    double m[5][6];
    conic_normal_equations(
        all_pts,
        po,
        ax,
        ay,
        m
    );

    return solve_augmented_5x5(m, coef);
}

/// Largest residual of the conic coef over the points in the frame (po, ax, ay).
double conic_max_deviation(
    const std::vector<Point>& all_pts,
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    const double coef[5]
) {

    const double ca = coef[0];
    const double cb = coef[1];
    const double cc = coef[2];
    const double cd = coef[3];
    const double ce = coef[4];
    double max_conic_dev = 0;

    for (const Point& p : all_pts) {
        double x;
        double y;
        std::tie(x, y) = plane_coords_2d(
            p,
            po,
            ax,
            ay
        );
        max_conic_dev = std::max(
            max_conic_dev,
            std::fabs(ca * x * x + cb * x * y + cc * y * y + cd * x + ce * y - 1.0)
        );
    }

    return max_conic_dev;
}

/// Ellipse in a plane frame.
struct PlaneEllipse {
    double cx; // Center x.
    double cy; // Center y.
    double semi_a; // Semi-axis along the turned x direction.
    double semi_b; // Semi-axis along the turned y direction.
    double cos_t; // Cosine of the turn.
    double sin_t; // Sine of the turn.
};

/// Largest distance from the points to the ellipse in the frame (po, ax, ay).
double plane_ellipse_deviation(
    const std::vector<Point>& all_pts,
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    const PlaneEllipse& e
) {

    double max_ell_dev = 0;

    for (const Point& p : all_pts) {
        const std::pair<double, double> q = plane_coords_2d(
            p,
            po,
            ax,
            ay
        );
        double lx = e.cos_t * (q.first - e.cx) + e.sin_t * (q.second - e.cy);
        double ly = -e.sin_t * (q.first - e.cx) + e.cos_t * (q.second - e.cy);
        double ang = std::atan2(ly / e.semi_b, lx / e.semi_a);
        double ex = e.cx + e.semi_a * std::cos(ang) * e.cos_t - e.semi_b * std::sin(ang) * e.sin_t;
        double ey = e.cy + e.semi_a * std::cos(ang) * e.sin_t + e.semi_b * std::sin(ang) * e.cos_t;
        max_ell_dev = std::max(max_ell_dev, std::hypot(q.first - ex, q.second - ey));
    }

    return max_ell_dev;
}

/// Center, semi-axes and turn of the ellipse with these conic coefficients; false when it is none.
bool conic_ellipse(const double coef[5], PlaneEllipse& e) {

    const double ca = coef[0];
    const double cb = coef[1];
    const double cc = coef[2];
    const double cd = coef[3];
    const double ce = coef[4];
    const double det = 4 * ca * cc - cb * cb;
    e.cx = (cb * ce - 2 * cc * cd) / det;
    e.cy = (cb * cd - 2 * ca * ce) / det;
    const double theta = 0.5 * std::atan2(cb, ca - cc);
    e.cos_t = std::cos(theta);
    e.sin_t = std::sin(theta);
    const double a2 = ca * e.cos_t * e.cos_t + cb * e.cos_t * e.sin_t + cc * e.sin_t * e.sin_t;
    const double c2 = ca * e.sin_t * e.sin_t - cb * e.cos_t * e.sin_t + cc * e.cos_t * e.cos_t;
    const double rhs = -(
        ca * e.cx * e.cx + cb * e.cx * e.cy + cc * e.cy * e.cy + cd * e.cx + ce * e.cy - 1.0
    );

    if (rhs <= 1e-14 || a2 <= 1e-14 || c2 <= 1e-14)
        return false;

    e.semi_a = std::sqrt(rhs / a2);
    e.semi_b = std::sqrt(rhs / c2);

    return true;
}

/// Ellipse through points of a frame from a least-squares conic; false when they deviate.
bool fit_frame_ellipse(
    const std::vector<Point>& all_pts,
    const Point& po,
    const Vector& ax,
    const Vector& ay,
    PlaneEllipse& e
) {

    double coef[5] = {};

    if (!fit_plane_conic(
        all_pts,
        po,
        ax,
        ay,
        coef
    ))
        return false;

    const double disc = coef[1] * coef[1] - 4 * coef[0] * coef[2];

    if (disc >= -1e-10 || std::fabs(coef[0]) <= 1e-14)
        return false;

    const double size = std::max(std::max(std::fabs(coef[0]), std::fabs(coef[2])), 1e-10);

    if (conic_max_deviation(
        all_pts,
        po,
        ax,
        ay,
        coef
    ) / size >=
        0.01)
        return false;

    if (!conic_ellipse(coef, e))
        return false;

    const double ell_tol = std::max(std::max(e.semi_a, e.semi_b) * 1e-5, 2e-6);

    return !(
        plane_ellipse_deviation(
            all_pts,
            po,
            ax,
            ay,
            e
        ) > ell_tol
    );
}

/// Exact ellipse of a closed planar trace from a least-squares conic, invalid when it deviates.
NurbsCurve fit_plane_ellipse(const std::vector<Point>& all_pts, const Plane& plane) {

    const Vector ax = plane.x_axis();
    const Vector ay = plane.y_axis();
    const Point po = plane.origin();
    PlaneEllipse e;

    if (!fit_frame_ellipse(
        all_pts,
        po,
        ax,
        ay,
        e
    ))
        return NurbsCurve();

    const Point center = frame_point(
        po,
        ax,
        ay,
        e.cx,
        e.cy
    );
    std::array<double, 3> ea;
    std::array<double, 3> eb;

    for (int d = 0; d < 3; d++) {
        ea[d] = e.cos_t * ax[d] + e.sin_t * ay[d];
        eb[d] = -e.sin_t * ax[d] + e.cos_t * ay[d];
    }

    return ellipse_nurbs(
        center[0],
        center[1],
        center[2],
        ea,
        eb,
        e.semi_a,
        e.semi_b
    );
}

/// Fit a 3D plane-constrained NurbsCurve to traced intersection points.
NurbsCurve surface_plane_fit_3d(
    const std::vector<Point>& all_pts,
    bool is_loop,
    const Plane& plane,
    double step,
    double uv_to_3d,
    double uv_to_3d_min,
    bool allow_conics = true
) {

    NurbsCurve crv;

    if (allow_conics && is_loop && all_pts.size() >= 6)
        crv = fit_plane_circle(all_pts, plane);

    if (!crv.is_valid() && allow_conics && is_loop && all_pts.size() >= 8)
        crv = fit_plane_ellipse(all_pts, plane);

    if (!crv.is_valid())
        crv = fit_planar_freeform(
            all_pts,
            is_loop,
            plane,
            step * (uv_to_3d + uv_to_3d_min) * 0.5 * 5e-4
        );

    return crv;
}

/// Seam-free run of uv samples cut from one trace.
struct SurfacePlanePiece {
    std::vector<std::pair<double, double>> uv; // Samples in parameter space.
    bool is_loop; // Whether the piece still closes on itself.
};

/// Whether three samples of a trace all lie within dup_tol of one kept trace.
bool is_duplicate_trace(
    const std::vector<Point>& trace_pts3,
    const std::vector<std::vector<Point>>& kept_pts3,
    double dup_tol
) {

    const int m = (int)trace_pts3.size();

    for (const std::vector<Point>& other : kept_pts3) {
        bool all_close = true;

        for (double f : {0.25, 0.5, 0.75}) {
            const Point& cp = trace_pts3[(int)((m - 1) * f)];
            double dmin = dup_tol + 1.0;

            for (size_t k = 0; k < other.size(); k += 5)
                dmin = std::min(dmin, cp.distance(other[k]));

            if (dmin > dup_tol) {
                all_close = false;
                break;
            }
        }

        if (all_close)
            return true;
    }

    return false;
}

/// Append the loop start shifted by whole periods, the shift going to closure_du and closure_dv.
void close_unwrapped_loop(
    const SurfacePlaneField& field,
    std::vector<std::pair<double, double>>& pts,
    double& closure_du,
    double& closure_dv
) {

    double du_j = pts[0].first - pts.back().first;
    double dv_j = pts[0].second - pts.back().second;

    if (field.closed_u) {
        while (du_j > field.range_u * 0.5)
            du_j -= field.range_u;

        while (du_j < -field.range_u * 0.5)
            du_j += field.range_u;
    }

    if (field.closed_v) {
        while (dv_j > field.range_v * 0.5)
            dv_j -= field.range_v;

        while (dv_j < -field.range_v * 0.5)
            dv_j += field.range_v;
    }

    closure_du = (pts.back().first + du_j) - pts[0].first;
    closure_dv = (pts.back().second + dv_j) - pts[0].second;
    pts.push_back({pts[0].first + closure_du, pts[0].second + closure_dv});
}

/// Seam crossings (t, axis, seam value) of the segment pa-pb, sorted by t.
std::vector<std::tuple<double, int, double>> seam_crossings(
    const SurfacePlaneField& field,
    const std::pair<double, double>& pa,
    const std::pair<double, double>& pb
) {

    std::vector<std::tuple<double, int, double>> crossings;

    if (field.closed_u && std::abs(pb.first - pa.first) > 1e-15) {
        const int k0 = (int)std::floor((pa.first - field.u0) / field.range_u);
        const int k1 = (int)std::floor((pb.first - field.u0) / field.range_u);

        for (int k = std::min(k0, k1) + 1; k <= std::max(k0, k1); k++) {
            const double L = field.u0 + k * field.range_u;
            const double t = (L - pa.first) / (pb.first - pa.first);

            if (0.0 < t && t < 1.0)
                crossings.push_back({t, 0, L});
        }
    }

    if (field.closed_v && std::abs(pb.second - pa.second) > 1e-15) {
        const int k0 = (int)std::floor((pa.second - field.v0) / field.range_v);
        const int k1 = (int)std::floor((pb.second - field.v0) / field.range_v);

        for (int k = std::min(k0, k1) + 1; k <= std::max(k0, k1); k++) {
            const double L = field.v0 + k * field.range_v;
            const double t = (L - pa.second) / (pb.second - pa.second);

            if (0.0 < t && t < 1.0)
                crossings.push_back({t, 1, L});
        }
    }

    std::sort(crossings.begin(), crossings.end());

    return crossings;
}

/// Snap q onto a seam within 1e-9 of the period after a real move from pa; true when snapped.
bool snap_to_seam(
    const SurfacePlaneField& field,
    const std::pair<double, double>& pa,
    std::pair<double, double>& q
) {

    bool on_seam = false;

    if (field.closed_u) {
        const double k = std::round((q.first - field.u0) / field.range_u);
        const double L = field.u0 + k * field.range_u;

        if (std::abs(q.first - L) < field.range_u * 1e-9 &&
            std::abs(q.first - pa.first) > field.range_u * 1e-9) {
            q.first = L;
            on_seam = true;
        }
    }

    if (field.closed_v) {
        const double k = std::round((q.second - field.v0) / field.range_v);
        const double L = field.v0 + k * field.range_v;

        if (std::abs(q.second - L) < field.range_v * 1e-9 &&
            std::abs(q.second - pa.second) > field.range_v * 1e-9) {
            q.second = L;
            on_seam = true;
        }
    }

    return on_seam;
}

/// Samples with the seam crossings inserted into out_pts; returns the indices of those on a seam.
std::vector<int> split_at_seams(
    const SurfacePlaneField& field,
    const std::vector<std::pair<double, double>>& pts,
    std::vector<std::pair<double, double>>& out_pts
) {

    std::vector<int> cross_idx;
    out_pts.push_back(pts[0]);

    if (pts.size() > 1 && snap_to_seam(field, pts[1], out_pts.back()))
        cross_idx.push_back(0);

    for (size_t i = 1; i < pts.size(); i++) {
        const std::pair<double, double> pa = pts[i - 1];
        const std::pair<double, double> pb = pts[i];

        for (const std::tuple<double, int, double>& crossing : seam_crossings(field, pa, pb)) {
            const double t = std::get<0>(crossing);
            const double L = std::get<2>(crossing);
            double cu = pa.first + (pb.first - pa.first) * t;
            double cv_ = pa.second + (pb.second - pa.second) * t;

            if (std::get<1>(crossing) == 0) {
                cv_ = field.seam_newton(L, cv_, 0).second;
                cu = L;
            } else {
                cu = field.seam_newton(cu, L, 1).first;
                cv_ = L;
            }

            out_pts.push_back({cu, cv_});
            cross_idx.push_back((int)out_pts.size() - 1);
        }

        out_pts.push_back({pb.first, pb.second});

        if (i < pts.size() - 1 && snap_to_seam(field, pa, out_pts.back()))
            cross_idx.push_back((int)out_pts.size() - 1);
    }

    return cross_idx;
}

/// Whether a piece spans more than a billionth of its size.
bool piece_has_extent(const std::vector<std::pair<double, double>>& piece) {

    double extent = 0.0;
    double size = 1.0;

    for (const std::pair<double, double>& p : piece) {
        extent = std::max({
            extent,
            std::abs(p.first - piece.front().first),
            std::abs(p.second - piece.front().second)
        });
        size = std::max({size, std::abs(p.first), std::abs(p.second)});
    }

    return extent > size * 1e-9;
}

/// Pieces of a loop between its seam indices, the last one wrapping around to the first seam.
std::vector<SurfacePlanePiece> loop_seam_pieces(
    const std::vector<std::pair<double, double>>& out_pts,
    const std::vector<int>& cross_idx,
    double closure_du,
    double closure_dv
) {

    std::vector<SurfacePlanePiece> pieces;

    for (size_t ci = 0; ci + 1 < cross_idx.size(); ci++) {
        std::vector<std::pair<double, double>> piece(
            out_pts.begin() + cross_idx[ci],
            out_pts.begin() + cross_idx[ci + 1] + 1
        );

        if (piece_has_extent(piece))
            pieces.push_back({std::move(piece), false});
    }

    std::vector<std::pair<double, double>> wrap_piece(
        out_pts.begin() + cross_idx.back(),
        out_pts.end()
    );

    for (int pi = 1; pi <= cross_idx[0]; pi++)
        wrap_piece.push_back({out_pts[pi].first + closure_du, out_pts[pi].second + closure_dv});

    if (piece_has_extent(wrap_piece))
        pieces.push_back({wrap_piece, false});

    return pieces;
}

/// Cut the samples at the seam indices; a loop's last piece wraps around to its first seam.
std::vector<SurfacePlanePiece> seam_pieces(
    const std::vector<std::pair<double, double>>& out_pts,
    const std::vector<int>& cross_idx,
    bool is_loop,
    bool wrap_drift,
    double closure_du,
    double closure_dv
) {

    if (cross_idx.empty())
        return {{out_pts, is_loop && !wrap_drift}};

    if (is_loop)
        return loop_seam_pieces(
            out_pts,
            cross_idx,
            closure_du,
            closure_dv
        );

    std::vector<SurfacePlanePiece> pieces;
    std::vector<int> bounds;
    bounds.push_back(0);

    for (int ci : cross_idx)
        bounds.push_back(ci);

    bounds.push_back((int)out_pts.size() - 1);

    for (size_t bi = 0; bi + 1 < bounds.size(); bi++) {
        const std::vector<std::pair<double, double>>::const_iterator first = out_pts.begin();

        if (bounds[bi + 1] > bounds[bi])
            pieces.push_back({{first + bounds[bi], first + bounds[bi + 1] + 1}, false});
    }

    return pieces;
}

/// Seam-free uv pieces of one trace.
std::vector<SurfacePlanePiece> trace_pieces(
    const SurfacePlaneField& field,
    const SurfacePlaneTrace& trace
) {

    std::vector<std::pair<double, double>> pts = trace.uv_unwrapped;
    double closure_du = 0.0;
    double closure_dv = 0.0;

    if (trace.is_loop && pts.size() >= 2)
        close_unwrapped_loop(
            field,
            pts,
            closure_du,
            closure_dv
        );

    std::vector<std::pair<double, double>> out_pts;
    const std::vector<int> cross_idx = split_at_seams(field, pts, out_pts);
    const bool wrap_drift = std::fabs(closure_du) > field.range_u * 0.5 ||
        std::fabs(closure_dv) > field.range_v * 0.5;

    return seam_pieces(
        out_pts,
        cross_idx,
        trace.is_loop,
        wrap_drift,
        closure_du,
        closure_dv
    );
}

/// Shift a piece by whole periods so the middle of its extent lies in the base domain.
void shift_piece_to_domain(
    const SurfacePlaneField& field,
    std::vector<std::pair<double, double>>& piece_pts
) {

    std::pair<double, double> lowest = piece_pts.front();
    std::pair<double, double> highest = lowest;

    for (const std::pair<double, double>& p : piece_pts) {
        lowest = {std::min(lowest.first, p.first), std::min(lowest.second, p.second)};
        highest = {std::max(highest.first, p.first), std::max(highest.second, p.second)};
    }

    const std::pair<double, double> mid = {
        std::midpoint(lowest.first, highest.first),
        std::midpoint(lowest.second, highest.second)
    };

    if (field.closed_u) {
        const int k_u = (int)std::floor((mid.first - field.u0) / field.range_u);

        if (k_u != 0)
            for (std::pair<double, double>& p : piece_pts)
                p.first -= k_u * field.range_u;
    }

    if (field.closed_v) {
        const int k_v = (int)std::floor((mid.second - field.v0) / field.range_v);

        if (k_v != 0)
            for (std::pair<double, double>& p : piece_pts)
                p.second -= k_v * field.range_v;
    }
}

/// Insert zero-set samples between a and b while the chord midpoint sags, four levels deep.
void densify_segment(
    const SurfacePlaneField& field,
    double au,
    double av,
    double bu,
    double bv,
    int depth,
    std::vector<Point>& pts_uv
) {

    const double mu = 0.5 * (au + bu);
    const double mv = 0.5 * (av + bv);
    double cu = mu;
    double cv2 = mv;

    if (!field.polish(cu, cv2))
        return;

    const double sag = std::hypot(cu - mu, cv2 - mv);

    if (sag > field.step * 1e-4 && depth < 4) {
        densify_segment(
            field,
            au,
            av,
            cu,
            cv2,
            depth + 1,
            pts_uv
        );
        pts_uv.push_back(Point(cu, cv2, 0.0));
        densify_segment(
            field,
            cu,
            cv2,
            bu,
            bv,
            depth + 1,
            pts_uv
        );
    } else {
        pts_uv.push_back(Point(cu, cv2, 0.0));
    }
}

/// Piece samples with zero-set samples inserted where a segment sags.
std::vector<Point> densify_piece(
    const SurfacePlaneField& field,
    const std::vector<std::pair<double, double>>& piece_pts
) {

    std::vector<Point> pts_uv;
    pts_uv.reserve(piece_pts.size() * 4);

    for (size_t i = 1; i < piece_pts.size(); i++) {
        pts_uv.push_back(Point(piece_pts[i - 1].first, piece_pts[i - 1].second, 0.0));

        densify_segment(
            field,
            piece_pts[i - 1].first,
            piece_pts[i - 1].second,
            piece_pts[i].first,
            piece_pts[i].second,
            0,
            pts_uv
        );
    }

    pts_uv.push_back(Point(piece_pts.back().first, piece_pts.back().second, 0.0));

    return pts_uv;
}

/// Chord-length parameters of the points from 0 to 1.
std::vector<double> track_parameters(const std::vector<Point>& points, bool is_loop) {

    std::vector<double> parameters(points.size(), 0.0);

    for (size_t i = 1; i < points.size(); ++i) {
        size_t to = i;

        if (is_loop && i + 1 == points.size())
            to = 0;

        parameters[i] = parameters[i - 1] + points[i - 1].distance(points[to]);
    }

    if (parameters.back() > 0.0)
        for (double& parameter : parameters)
            parameter /= parameters.back();

    return parameters;
}

/// World chord parameters shared by the section curve and its pcurves.
NurbsCurve fit_track(
    const std::vector<Point>& pts,
    const std::vector<double>& parameters,
    bool is_loop
) {

    std::vector<Point> samples = pts;

    if (is_loop && samples.size() > 3)
        samples.pop_back();

    NurbsCurve curve = NurbsCurve::create_interpolated(samples, parameters, is_loop);

    if (!curve.is_valid() || !curve.set_domain(0.0, 1.0))
        throw section_fit::Error(samples, parameters, is_loop);

    return curve;
}

/// Evaluate a previously validated curve without rescanning every control point.
Point evaluate_valid_curve(const NurbsCurve& curve, double t) {

    const int span = nurbsknot::find_span(
        curve.m_order,
        curve.m_cv_count,
        curve.m_nurbsknot,
        t
    );
    const std::vector<double> basis = nurbsknot::eval_basis(
        curve.m_order,
        curve.m_nurbsknot,
        span,
        t
    );
    Point point;
    double weight;

    if (curve.m_is_rat)
        weight = 0.0;
    else
        weight = 1.0;

    for (int i = 0; i < curve.m_order; ++i) {
        const double* cv = curve.cv(span + i);

        for (int d = 0; d < std::min(3, curve.m_dim); ++d)
            point[d] += basis[i] * cv[d];

        if (curve.m_is_rat)
            weight += basis[i] * cv[curve.m_dim];
    }

    if (weight == 0.0 || !std::isfinite(weight))
        throw std::runtime_error("Native section evaluation has an invalid rational denominator");

    return {point[0] / weight, point[1] / weight, point[2] / weight};
}

/// Gap a fit is refined to: a share of the tolerance over the reach, no finer than coordinates.
static double fit_gap(double tolerance, double reach) {
    return std::min(
        tolerance,
        std::max(
            tolerance * 0.02 / std::max(1.0, reach),
            reach * 64.0 * std::numeric_limits<double>::epsilon()
        )
    );
}

/// Gap for the fit of a traced section, no less than 16 times what its samples resolve.
static double traced_gap(double tolerance, double reach) {

    const double sampled = std::max(
        tolerance * 1e-4,
        reach * 64.0 * std::numeric_limits<double>::epsilon()
    );

    return std::min(tolerance, std::max(fit_gap(tolerance, reach), 16.0 * sampled));
}

/// First and second derivatives of a section and its two pcurves along the world arc.
struct SectionJet {
    Vector world_first; // Unit tangent of the section.
    Vector world_second; // Curvature vector of the section.
    Vector a_first; // First derivative of the pcurve on a.
    Vector a_second; // Second derivative of the pcurve on a.
    Vector b_first; // First derivative of the pcurve on b.
    Vector b_second; // Second derivative of the pcurve on b.
};

/// Components of a tangent vector along the first derivatives of s; false when they are parallel.
bool tangent_components(const std::vector<Vector>& s, const Vector& along, Vector& result) {

    const Vector& su = s[3];
    const Vector& sv = s[1];
    const double uu = su.dot(su);
    const double uv = su.dot(sv);
    const double vv = sv.dot(sv);
    const double determinant = uu * vv - uv * uv;

    if (!(determinant > 0.0))
        return false;

    const double p = along.dot(su);
    const double q = along.dot(sv);
    result = Vector((p * vv - q * uv) / determinant, (q * uu - p * uv) / determinant, 0.0);

    return true;
}

/// Second derivative of the surface point along a parameter line of direction first.
Vector surface_bending(const std::vector<Vector>& s, const Vector& first) {
    return s[5] * (first[0] * first[0]) + s[4] * (2.0 * first[0] * first[1]) +
        s[2] * (first[1] * first[1]);
}

/// Unit tangent of the section of two tangent planes, turned forward; false where they agree.
bool section_tangent(
    const Vector& na,
    const Vector& nb,
    const Vector& forward,
    Vector& tangent
) {

    tangent = na.cross(nb);

    if (tangent.magnitude() < 1e-3 || !tangent.normalize_self())
        return false;

    if (tangent.dot(forward) < 0.0)
        tangent *= -1.0;

    return true;
}

/// Jet of a section from the second-order derivatives of its two surfaces; false near a tangency.
bool section_jet(
    const std::vector<Vector>& a,
    const std::vector<Vector>& b,
    const Vector& forward,
    SectionJet& jet
) {

    if (a.size() != 6 || b.size() != 6)
        return false;

    Vector na = a[3].cross(a[1]);
    Vector nb = b[3].cross(b[1]);

    if (!na.normalize_self() || !nb.normalize_self())
        return false;

    Vector tangent;

    if (!section_tangent(
        na,
        nb,
        forward,
        tangent
    ))
        return false;

    Vector a_first;
    Vector b_first;

    if (!tangent_components(a, tangent, a_first) || !tangent_components(b, tangent, b_first))
        return false;

    const Vector a_bend = surface_bending(a, a_first);
    const Vector b_bend = surface_bending(b, b_first);
    const Vector across_b = nb.cross(tangent);
    const Vector across_a = tangent.cross(na);
    const double volume = na.dot(across_b);

    if (std::abs(volume) < 1e-6)
        return false;

    const Vector second = (across_b * a_bend.dot(na) + across_a * b_bend.dot(nb)) * (1.0 / volume);
    Vector a_second;
    Vector b_second;

    if (!tangent_components(a, second - a_bend, a_second) ||
        !tangent_components(b, second - b_bend, b_second))
        return false;

    jet = {tangent, second, a_first, a_second, b_first, b_second};

    return true;
}

/// Derivative control points of the quintic between two points with their jets over length h.
std::array<std::array<double, 3>, 5> quintic_hodograph(
    const Point& from,
    const Point& to,
    const SectionJet& start,
    const SectionJet& end,
    double h
) {

    std::array<std::array<double, 3>, 5> hodograph;

    for (int d = 0; d < 3; ++d) {
        const double a = start.world_first[d] * h;
        const double b = end.world_first[d] * h;
        const double p = start.world_second[d] * (h * h);
        const double q = end.world_second[d] * (h * h);
        const double control[6] = {
            from[d],
            from[d] + a / 5,
            from[d] + a * 2 / 5 + p / 20,
            to[d] - b * 2 / 5 + q / 20,
            to[d] - b / 5,
            to[d]
        };

        for (int k = 0; k < 5; ++k)
            hodograph[k][d] = 5.0 * (control[k + 1] - control[k]);
    }

    return hodograph;
}

/// Length of the quartic derivative at t by de Casteljau.
double hodograph_speed(std::array<std::array<double, 3>, 5> w, double t) {

    for (int level = 4; level > 0; --level)
        for (int k = 0; k < level; ++k)
            for (int d = 0; d < 3; ++d)
                w[k][d] += t * (w[k + 1][d] - w[k][d]);

    return std::hypot(w[0][0], w[0][1], w[0][2]);
}

/// Arc length of the quintic of a hodograph by ten Gauss nodes on each quarter.
double hodograph_length(const std::array<std::array<double, 3>, 5>& hodograph) {

    static const double nodes[10] = {
        -0.9739065285171717,
        -0.8650633666889845,
        -0.6794095682990244,
        -0.4333953941292472,
        -0.1488743389816312,
        0.1488743389816312,
        0.4333953941292472,
        0.6794095682990244,
        0.8650633666889845,
        0.9739065285171717
    };
    static const double weights[10] = {
        0.0666713443086881,
        0.1494513491505806,
        0.2190863625159820,
        0.2692667193099963,
        0.2955242247147529,
        0.2955242247147529,
        0.2692667193099963,
        0.2190863625159820,
        0.1494513491505806,
        0.0666713443086881
    };
    double total = 0.0;

    for (int part = 0; part < 4; ++part) {
        double sum = 0.0;

        for (int node = 0; node < 10; ++node)
            sum += weights[node] *
                hodograph_speed(hodograph, (part + 0.5 + 0.5 * nodes[node]) / 4.0);

        total += 0.125 * sum;
    }

    return total;
}

/// True-arc parameters from 0 to 1 of the quintic pieces between points, and the total length.
bool section_arcs(
    const std::vector<Point>& points,
    const std::vector<SectionJet>& starts,
    const std::vector<SectionJet>& ends,
    std::vector<double>& along,
    double& speed
) {

    std::vector<double> arcs(points.size(), 0.0);

    for (size_t i = 1; i < points.size(); ++i) {
        arcs[i] = points[i - 1].distance(points[i]);

        for (int pass = 0; pass < 3; ++pass) {
            const double total = hodograph_length(quintic_hodograph(
                points[i - 1],
                points[i],
                starts[i],
                ends[i],
                arcs[i]
            ));

            if (!std::isfinite(total))
                return false;

            arcs[i] = total;
        }
    }

    speed = std::accumulate(arcs.begin(), arcs.end(), 0.0);
    along.assign(points.size(), 0.0);

    for (size_t i = 1; i < points.size(); ++i) {
        if (i + 1 == points.size())
            along[i] = 1.0;
        else
            along[i] = along[i - 1] + arcs[i] / speed;
    }

    return true;
}

/// One curve of a section through its values at the arc parameters: a point with one jet joins C2.
NurbsCurve section_track(
    const std::vector<Point>& values,
    const std::vector<double>& along,
    double speed,
    const std::vector<SectionJet>& starts,
    const std::vector<SectionJet>& ends,
    Vector SectionJet::* first,
    Vector SectionJet::* second
) {

    std::vector<nurbs_hermite::QuinticSpan> spans;

    for (size_t i = 1; i < values.size(); ++i)
        spans.push_back({
            along[i - 1],
            along[i],
            values[i - 1],
            values[i],
            starts[i].*first * speed,
            ends[i].*first * speed,
            starts[i].*second * (speed * speed),
            ends[i].*second * (speed * speed)
        });

    return nurbs_hermite::quintic(spans);
}

/// Newton along the line of constant uv[axis] onto the zero set, as far as polish goes.
bool polish_on_line(const SurfacePlaneField& field, Point& uv, int axis) {

    double along = uv[1 - axis];

    for (int iteration = 0; iteration < 8; ++iteration) {
        double value;
        double gu;
        double gv;

        if (axis == 0)
            field.value_and_gradient(
                uv[0],
                along,
                value,
                gu,
                gv
            );
        else
            field.value_and_gradient(
                along,
                uv[1],
                value,
                gu,
                gv
            );

        if (std::abs(value) <= std::min(1e-12, field.tolerance * 0.1)) {
            uv[1 - axis] = along;

            return true;
        }

        double slope;

        if (axis == 0)
            slope = gv;
        else
            slope = gu;

        if (std::abs(slope) < 1e-14)
            break;

        along -= value / slope;
    }

    return false;
}

/// Largest gap of a fit at the quarters of a parameter span, infinite where it cannot be measured.
template <class Fit>
double span_gap(const Fit& fit, double first, double last) {

    double off = 0.0;

    for (double fraction : {0.25, 0.5, 0.75}) {
        const double measured = fit.gap(first + fraction * (last - first));

        if (std::isfinite(measured))
            off = std::max(off, measured);
        else
            off = std::numeric_limits<double>::infinity();
    }

    return off;
}

/// Move the plain nodes between two creases to where every piece carries the same need.
void spread_nodes(
    std::vector<int>& role,
    const std::vector<size_t>& nodes,
    const std::vector<double>& need,
    size_t first,
    size_t last,
    double total,
    size_t parts
) {

    for (size_t k = first + 1; k < last; ++k)
        role[nodes[k]] = 0;

    double before = 0.0;
    size_t k = first + 1;

    for (size_t part = 1; part < parts; ++part) {
        const double share = total * part / parts;

        for (; before + need[k] < share && k < last; ++k)
            before += need[k];

        const double within = std::min((share - before) / need[k], 1.0);
        const size_t node = nodes[k - 1] + std::llround((nodes[k] - nodes[k - 1]) * within);

        if (role[node] == 0)
            role[node] = 1;
    }
}

/// Cut every piece still off between two creases, adding samples if none is left; false on failure.
template <class Fit>
bool cut_pieces(
    std::vector<int>& role,
    const std::vector<size_t>& nodes,
    const std::vector<double>& need,
    size_t first,
    size_t last,
    Fit& fit
) {

    for (size_t k = last; k > first; --k) {
        if (!(need[k] > 1.0))
            continue;

        const size_t cuts = std::min(
            static_cast<size_t>(std::ceil(std::max(need[k], 2.0))),
            nodes[k] - nodes[k - 1]
        );

        for (size_t cut = 1; cut < cuts; ++cut)
            role[nodes[k - 1] + (nodes[k] - nodes[k - 1]) * cut / cuts] = 1;

        if (cuts > 1)
            continue;

        if (!fit.split(nodes[k]))
            return false;

        role.insert(role.begin() + nodes[k], 1);
    }

    return true;
}

/// Refine the nodes of every stretch between creases whose pieces need more; false on failure.
template <class Fit>
bool refine_nodes(
    std::vector<int>& role,
    const std::vector<size_t>& nodes,
    const std::vector<double>& need,
    bool spread,
    Fit& fit
) {

    size_t last = nodes.size() - 1;

    while (last > 0) {
        size_t first = last - 1;

        while (role[nodes[first]] == 1)
            --first;

        double total = 0.0;
        bool off = false;

        for (size_t k = first + 1; k <= last; ++k) {
            total += need[k];
            off = off || need[k] > 1.0;
        }

        const size_t parts = static_cast<size_t>(std::ceil(total * 1.1));

        if (off && spread && parts <= nodes[last] - nodes[first])
            spread_nodes(
                role,
                nodes,
                need,
                first,
                last,
                total,
                parts
            );
        else if (
            off &&
                !cut_pieces(
                    role,
                    nodes,
                    need,
                    first,
                    last,
                    fit
                )
        )
            return false;

        last = first;
    }

    return true;
}

/// Choose nodes (role 1) among samples until the gap of a sixth order fit is enough.
template <class Fit>
bool even_nodes(std::vector<int>& role, double enough, Fit& fit) {

    for (int pass = 0; pass < 24; ++pass) {
        std::vector<size_t> nodes;

        for (size_t i = 0; i < role.size(); ++i)
            if (role[i])
                nodes.push_back(i);

        std::vector<double> along;

        if (!fit.build(nodes, along))
            return false;

        std::vector<double> need(nodes.size(), 0.0);
        bool fits = true;

        for (size_t k = 1; k < nodes.size(); ++k) {
            const double off = span_gap(fit, along[k - 1], along[k]);
            fits = fits && off <= enough;
            need[k] = std::clamp(std::pow(off / enough, 1.0 / 6.0), 0.25, 8.0);
        }

        if (fits)
            return true;

        if (!refine_nodes(
            role,
            nodes,
            need,
            pass < 3,
            fit
        ))
            return false;
    }

    return false;
}

/// Whether two uv samples differ by more than a hair.
bool samples_apart(const Point& a, const Point& b) {
    return std::max(std::abs(a[0] - b[0]), std::abs(a[1] - b[1])) > 1e-9;
}

/// Sixth order fit of a plane section and its pcurve through nodes chosen among uv samples.
struct PlaneSectionFit {
    const SurfacePlaneField& field; // Section being fitted.
    std::vector<Point>& uv; // Samples on the zero set.
    const std::vector<int>& role; // Role of every sample, 2 where the pcurve has a crease.
    std::vector<Vector> flat; // Point and derivatives of the plane in the order of evaluate.
    NurbsCurve& crv3; // World curve of the last build.
    NurbsCurve& pcurve; // Parameter curve of the last build.

    /// Jet at a node towards the next (side 1) or previous (side -1) sample.
    bool jet(size_t node, int side, SectionJet& result) const;

    /// Build both curves on the nodes and give their parameters.
    bool build(const std::vector<size_t>& nodes, std::vector<double>& along);

    /// Distance between the world curve and the lifted pcurve at t.
    double gap(double t) const;

    /// Insert the chord middle of samples index - 1 and index, back on the section.
    bool split(size_t index);
};

bool PlaneSectionFit::jet(size_t node, int side, SectionJet& result) const {

    const Point& at = uv[node];
    const Point& to = uv[node + side];
    double u = at[0];
    double v = at[1];

    if (role[node] == 2) {
        u = std::nextafter(at[0], to[0]);
        v = std::nextafter(at[1], to[1]);
    }

    const std::vector<Vector> s = field.surface.evaluate(u, v, 2);

    if (s.size() != 6)
        return false;

    const Vector forward = (s[3] * (to[0] - at[0]) + s[1] * (to[1] - at[1])) * side;

    return section_jet(
        s,
        flat,
        forward,
        result
    );
}

bool PlaneSectionFit::build(const std::vector<size_t>& nodes, std::vector<double>& along) {

    const size_t count = nodes.size();
    std::vector<Point> points(count);
    std::vector<Point> values(count);
    std::vector<SectionJet> starts(count);
    std::vector<SectionJet> ends(count);

    for (size_t k = 0; k < count; ++k) {
        values[k] = uv[nodes[k]];
        points[k] = field.point({values[k][0], values[k][1]});

        if (k > 1 && role[nodes[k - 1]] == 1)
            starts[k] = ends[k - 1];
        else if (k > 0 && !jet(nodes[k - 1], 1, starts[k]))
            return false;

        if (k > 0 && !jet(nodes[k], -1, ends[k]))
            return false;
    }

    double speed;

    if (!section_arcs(
        points,
        starts,
        ends,
        along,
        speed
    ))
        return false;

    crv3 = section_track(
        points,
        along,
        speed,
        starts,
        ends,
        &SectionJet::world_first,
        &SectionJet::world_second
    );
    pcurve = section_track(
        values,
        along,
        speed,
        starts,
        ends,
        &SectionJet::a_first,
        &SectionJet::a_second
    );

    return crv3.is_valid() && pcurve.is_valid();
}

double PlaneSectionFit::gap(double t) const {

    const Point lifted = evaluate_valid_curve(pcurve, t);

    return evaluate_valid_curve(crv3, t).distance(field.point({lifted[0], lifted[1]}));
}

bool PlaneSectionFit::split(size_t index) {

    Point middle = uv[index - 1] + (uv[index] - uv[index - 1]) * 0.5;

    if (!field.polish(middle[0], middle[1]) || !samples_apart(middle, uv[index - 1]) ||
        !samples_apart(middle, uv[index]))
        return false;

    uv.insert(uv.begin() + index, middle);

    return true;
}

/// Insert where sample segment i crosses a knot line as a crease, marking a sample already on it.
void insert_knot_crossing(
    const SurfacePlaneField& field,
    int axis,
    double knot,
    size_t i,
    std::vector<Point>& uv,
    std::vector<int>& role
) {

    const double before = uv[i - 1][axis] - knot;
    const double after = uv[i][axis] - knot;

    if (after == 0.0)
        role[i] = 2;

    if (!(before * after < 0.0))
        return;

    Point crossing = uv[i - 1] + (uv[i] - uv[i - 1]) * (before / (before - after));
    const double chord = crossing[1 - axis];
    crossing[axis] = knot;

    if (!polish_on_line(field, crossing, axis))
        return;

    if (std::abs(crossing[1 - axis] - chord) >
        std::abs(uv[i][1 - axis] - uv[i - 1][1 - axis]) + std::abs(before - after))
        return;

    uv.insert(uv.begin() + i, crossing);
    role.insert(role.begin() + i, 2);
}

/// Keep one of every run of samples a hair apart, a crease or the end before the others.
void merge_close_samples(std::vector<Point>& uv, std::vector<int>& role) {

    size_t kept = 0;

    for (size_t i = 1; i < uv.size(); ++i) {
        if (samples_apart(uv[i], uv[kept]))
            ++kept;
        else if (kept == 0 || (role[i] != 2 && i + 1 != uv.size()))
            continue;

        uv[kept] = uv[i];
        role[kept] = role[i];
    }

    uv.resize(kept + 1);
    role.resize(kept + 1);
}

/// Largest absolute control coordinate of a surface.
double surface_reach(const NurbsSurface& surface) {

    double reach = 0.0;

    for (int i = 0; i < surface.cv_count(0); ++i) {
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point point = surface.get_cv(i, j);
            reach = std::max({reach, std::abs(point[0]), std::abs(point[1]), std::abs(point[2])});
        }
    }

    return reach;
}

/// Insert creases where the samples cross the inner knots of the surface, marked 2 in role.
void insert_knot_crossings(
    const SurfacePlaneField& field,
    std::vector<Point>& uv,
    std::vector<int>& role
) {

    const std::array<std::vector<double>, 2> knots = {
        field.surface.get_span_vector(0),
        field.surface.get_span_vector(1)
    };

    for (size_t i = 1; i < uv.size(); ++i)
        for (int axis = 0; axis < 2; ++axis)
            for (size_t k = 1; k + 1 < knots[axis].size(); ++k)
                insert_knot_crossing(
                    field,
                    axis,
                    knots[axis][k],
                    i,
                    uv,
                    role
                );
}

/// World curve and pcurve of a plane section as quintic pieces from jets; false near a tangency.
bool quintic_plane_piece(
    const SurfacePlaneField& field,
    std::vector<Point> uv,
    bool loop,
    NurbsCurve& crv3,
    NurbsCurve& pcurve
) {

    size_t fewest = 2;

    if (loop) {
        uv.back() = uv.front();
        fewest = 4;
    }

    std::vector<int> role(uv.size(), 0);
    insert_knot_crossings(field, uv, role);
    merge_close_samples(uv, role);

    if (uv.size() < fewest)
        return false;

    role.front() = 2;
    role.back() = 2;

    for (size_t part = 1; loop && part < 4; ++part) {
        const size_t node = (uv.size() - 1) * part / 4;

        if (role[node] == 0)
            role[node] = 1;
    }

    Vector axis(0.0, 1.0, 0.0);

    if (std::abs(field.pn[0]) < 0.5)
        axis = Vector(1.0, 0.0, 0.0);

    Vector across = field.pn.cross(axis);

    if (!across.normalize_self())
        return false;

    const std::vector<Vector> flat =
        {Vector(), field.pn.cross(across), Vector(), across, Vector(), Vector()};
    PlaneSectionFit fit{field, uv, role, flat, crv3, pcurve};

    return even_nodes(role, traced_gap(field.tolerance, surface_reach(field.surface)), fit);
}

/// Refine intervals whose world and parameter-space fits disagree.
bool refine_plane_fit(
    const SurfacePlaneField& field,
    const NurbsCurve& crv3,
    const NurbsCurve& pcurve,
    const std::vector<double>& parameters,
    std::vector<Point>& samples
) {

    std::vector<Point> refined = {samples.front()};

    for (size_t i = 1; i < samples.size(); ++i) {
        bool split = false;

        for (double fraction : {0.25, 0.5, 0.75}) {
            const double t = parameters[i - 1] + fraction * (parameters[i] - parameters[i - 1]);
            const Point uv = evaluate_valid_curve(pcurve, t);
            const Point world = evaluate_valid_curve(crv3, t);
            const Point lifted = field.point({uv[0], uv[1]});
            split = split || world.distance(lifted) > field.tolerance * 0.5 ||
                std::abs((world - field.p0).dot(field.pn)) > field.tolerance * 0.5;
        }

        if (split) {
            Point uv = evaluate_valid_curve(pcurve, (parameters[i - 1] + parameters[i]) * 0.5);

            if (!field.polish(uv[0], uv[1]))
                throw std::runtime_error("Native plane section refinement did not converge");

            refined.push_back(uv);
        }

        refined.push_back(samples[i]);
    }

    if (refined.size() == samples.size())
        return false;

    samples = std::move(refined);

    return true;
}

/// Whether two samples are the same point.
bool same_sample(const Point& a, const Point& b) {
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
}

/// Polish a sample on a domain edge along that edge, within its span; false when it lies on none.
bool polish_on_edge(const SurfacePlaneField& field, Point& uv) {

    const std::array<double, 4> bounds = {field.u0, field.u1, field.v0, field.v1};
    const std::array<bool, 2> closed = {field.closed_u, field.closed_v};

    for (int axis = 0; axis < 2; ++axis) {
        if (uv[axis] != bounds[2 * axis] && uv[axis] != bounds[2 * axis + 1])
            continue;

        Point trial = uv;

        if (!polish_on_line(field, trial, axis))
            continue;

        const double along = trial[1 - axis];

        if (closed[1 - axis] || (along >= bounds[2 - 2 * axis] && along <= bounds[3 - 2 * axis])) {
            uv = trial;

            return true;
        }
    }

    return false;
}

/// Polish every sample onto the zero set, open ends and failed samples along their edge.
void polish_samples(const SurfacePlaneField& field, bool is_loop, std::vector<Point>& pts_uv) {
    for (size_t i = 0; i < pts_uv.size(); ++i) {
        if ((i == 0 || i + 1 == pts_uv.size()) && !is_loop && polish_on_edge(field, pts_uv[i]))
            continue;

        const Point start = pts_uv[i];

        if (field.polish(pts_uv[i][0], pts_uv[i][1]))
            continue;

        pts_uv[i] = start;

        if (!polish_on_edge(field, pts_uv[i]))
            throw std::runtime_error("Native plane section point did not converge");
    }
}

/// Splines through the samples at world chord parameters; false once no interval needs a sample.
bool refine_spline_piece(
    const SurfacePlaneField& field,
    bool is_loop,
    std::vector<Point>& pts_uv,
    NurbsCurve& crv3,
    NurbsCurve& pcurve
) {

    std::vector<Point> pts3(pts_uv.size());

    for (size_t i = 0; i < pts_uv.size(); i++)
        pts3[i] = field.point({pts_uv[i][0], pts_uv[i][1]});

    const std::vector<double> parameters = track_parameters(pts3, is_loop);

    try {
        crv3 = fit_track(pts3, parameters, is_loop);
        pcurve = fit_track(pts_uv, parameters, is_loop);
    } catch (section_fit::Error& error) {
        error.pcurve_samples = pts_uv;
        error.world_samples = pts3;
        throw;
    }

    return refine_plane_fit(
        field,
        crv3,
        pcurve,
        parameters,
        pts_uv
    );
}

/// World curve and pcurve of one piece, by quintic pieces or, near a tangency, a refined spline.
bool piece_curves(
    const SurfacePlaneField& field,
    SurfacePlanePiece& piece,
    NurbsCurve& crv3,
    NurbsCurve& pcurve
) {

    shift_piece_to_domain(field, piece.uv);
    std::vector<Point> pts_uv = densify_piece(field, piece.uv);
    polish_samples(field, piece.is_loop, pts_uv);

    if (quintic_plane_piece(
        field,
        pts_uv,
        piece.is_loop,
        crv3,
        pcurve
    ))
        return true;

    size_t fewest = 2;

    if (piece.is_loop)
        fewest = 4;

    for (int iteration = 0; iteration < 20 && pts_uv.size() <= 32768; ++iteration) {
        pts_uv.erase(std::unique(pts_uv.begin(), pts_uv.end(), same_sample), pts_uv.end());

        if (pts_uv.size() < fewest)
            throw std::runtime_error("Native plane section has too few distinct parameter samples");

        if (!refine_spline_piece(
            field,
            piece.is_loop,
            pts_uv,
            crv3,
            pcurve
        ))
            return true;
    }

    throw std::runtime_error(
        "Native plane section approximation exceeded its refinement budget with " +
            std::to_string(pts_uv.size()) + " samples"
    );
}

/// Solve an n x n linear system by Gaussian elimination with partial pivoting.
bool solve_gauss(
    const std::vector<std::vector<double>>& m,
    const std::vector<double>& rhs,
    int n,
    std::vector<double>& out
) {

    std::array<std::array<double, 5>, 4> a;

    if (n > 4)
        return false;

    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++)
            a[r][c] = m[r][c];

        a[r][n] = rhs[r];
    }

    for (int col = 0; col < n; col++) {
        int pivot = col;

        for (int r = col + 1; r < n; r++)
            if (std::abs(a[r][col]) > std::abs(a[pivot][col]))
                pivot = r;

        if (std::abs(a[pivot][col]) < 1e-20)
            return false;

        if (pivot != col)
            std::swap(a[col], a[pivot]);

        for (int r = col + 1; r < n; r++) {
            double f = a[r][col] / a[col][col];

            for (int j = col; j < n + 1; j++)
                a[r][j] -= f * a[col][j];
        }
    }

    out.assign(n, 0.0);

    for (int i = n - 1; i >= 0; i--) {
        double s = a[i][n];

        for (int j = i + 1; j < n; j++)
            s -= a[i][j] * out[j];

        out[i] = s / a[i][i];
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic quadric surface intersection
// ═══════════════════════════════════════════════════════════════════════════
/// Dot product of two triples.
static double ssi_dot(const std::array<double, 3>& u, const std::array<double, 3>& v) {
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
}

/// Cross product of two triples.
static std::array<double, 3> ssi_cross(
    const std::array<double, 3>& u,
    const std::array<double, 3>& v
) {
    return std::array<double, 3>{
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0]
    };
}

/// Point at distance s from p along d.
static std::array<double, 3> ssi_along(
    const std::array<double, 3>& p,
    double s,
    const std::array<double, 3>& d
) {
    return {p[0] + s * d[0], p[1] + s * d[1], p[2] + s * d[2]};
}

/// Vector from a to b.
static std::array<double, 3> ssi_between(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b
) {
    return {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
}

/// Coordinates of a point as a triple.
static std::array<double, 3> ssi_triple(const Point& p) {
    return {p[0], p[1], p[2]};
}

/// Unit triple, or the input when degenerate.
static std::array<double, 3> ssi_unit(const std::array<double, 3>& v) {

    double length = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);

    if (length > 1e-300)
        return {v[0] / length, v[1] / length, v[2] / length};

    return v;
}

/// Normalize a triple in place; false when shorter than 1e-12.
static bool normalize_axis(std::array<double, 3>& v) {

    double length = std::sqrt(ssi_dot(v, v));

    if (length < 1e-12)
        return false;

    v[0] /= length;
    v[1] /= length;
    v[2] /= length;

    return true;
}

/// Two unit vectors spanning the plane perpendicular to unit n.
static std::pair<std::array<double, 3>, std::array<double, 3>> ortho_basis(
    const std::array<double, 3>& n
) {

    double ax = 0.0;
    double ay = 0.0;
    double az = 0.0;

    if (std::abs(n[0]) <= std::abs(n[1]) && std::abs(n[0]) <= std::abs(n[2]))
        ax = 1.0;
    else if (std::abs(n[1]) <= std::abs(n[2]))
        ay = 1.0;
    else
        az = 1.0;

    double ux = ay * n[2] - az * n[1];
    double uy = az * n[0] - ax * n[2];
    double uz = ax * n[1] - ay * n[0];
    double ul = std::sqrt(ux * ux + uy * uy + uz * uz);
    ux /= ul;
    uy /= ul;
    uz /= ul;
    double vx = n[1] * uz - n[2] * uy;
    double vy = n[2] * ux - n[0] * uz;
    double vz = n[0] * uy - n[1] * ux;

    return {std::array<double, 3>{ux, uy, uz}, std::array<double, 3>{vx, vy, vz}};
}

/// Exact 9-CV rational NURBS circle on domain [0, 1].
static NurbsCurve exact_circle(
    double cx,
    double cy,
    double cz,
    const std::array<double, 3>& xa,
    const std::array<double, 3>& ya,
    double radius
) {

    NurbsCurve crv = circle_nurbs(
        cx,
        cy,
        cz,
        xa,
        ya,
        radius
    );
    crv.set_domain(0.0, 1.0);

    return crv;
}

/// Exact 9-CV rational NURBS ellipse on domain [0, 1].
static NurbsCurve exact_ellipse(
    double cx,
    double cy,
    double cz,
    const std::array<double, 3>& ea,
    const std::array<double, 3>& eb,
    double semi_a,
    double semi_b
) {

    NurbsCurve crv = ellipse_nurbs(
        cx,
        cy,
        cz,
        ea,
        eb,
        semi_a,
        semi_b
    );
    crv.set_domain(0.0, 1.0);

    return crv;
}

/// Jacobi rotation of the symmetric a that zeroes a[p][q], accumulated into the columns of v.
static void jacobi_rotate(
    double a[3][3],
    double v[3][3],
    int p,
    int q
) {

    const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
    double sign = -1.0;

    if (theta >= 0)
        sign = 1.0;

    const double t = sign / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
    const double c = 1.0 / std::sqrt(t * t + 1.0);
    const double s = t * c;

    for (int k = 0; k < 3; k++) {
        const double akp = a[k][p];
        const double akq = a[k][q];
        a[k][p] = c * akp - s * akq;
        a[k][q] = s * akp + c * akq;
    }

    for (int k = 0; k < 3; k++) {
        const double apk = a[p][k];
        const double aqk = a[q][k];
        a[p][k] = c * apk - s * aqk;
        a[q][k] = s * apk + c * aqk;
    }

    for (int k = 0; k < 3; k++) {
        const double vkp = v[k][p];
        const double vkq = v[k][q];
        v[k][p] = c * vkp - s * vkq;
        v[k][q] = s * vkp + c * vkq;
    }
}

/// Eigenvalues/vectors of a symmetric 3x3 matrix (cyclic Jacobi).
static void jacobi_eig3(const double m[3][3], double eigvals[3], std::array<double, 3> eigvecs[3]) {

    double a[3][3];
    double v[3][3];

    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) {
            a[r][c] = m[r][c];

            if (r == c)
                v[r][c] = 1.0;
            else
                v[r][c] = 0.0;
        }
    }

    for (int it = 0; it < 50; it++) {
        double off = std::abs(a[0][1]) + std::abs(a[0][2]) + std::abs(a[1][2]);

        if (off < 1e-18)
            break;

        int pq[3][2] = {{0, 1}, {0, 2}, {1, 2}};

        for (int idx = 0; idx < 3; idx++) {
            int p = pq[idx][0];
            int q = pq[idx][1];

            if (std::abs(a[p][q]) < 1e-300)
                continue;

            jacobi_rotate(
                a,
                v,
                p,
                q
            );
        }
    }

    eigvals[0] = a[0][0];
    eigvals[1] = a[1][1];
    eigvals[2] = a[2][2];

    for (int k = 0; k < 3; k++)
        eigvecs[k] = std::array<double, 3>{v[0][k], v[1][k], v[2][k]};
}

/// Eigenvector of the smallest eigenvalue of a symmetric 3x3 matrix.
static std::array<double, 3> smallest_eigenvector(const double m[3][3]) {

    double evals[3];
    std::array<double, 3> evecs[3];
    jacobi_eig3(m, evals, evecs);
    int kmin = 0;

    for (int k = 1; k < 3; k++)
        if (evals[k] < evals[kmin])
            kmin = k;

    return evecs[kmin];
}

/// Eigenvector of the largest eigenvalue of a symmetric 3x3 matrix.
static std::array<double, 3> largest_eigenvector(const double m[3][3]) {

    double evals[3];
    std::array<double, 3> evecs[3];
    jacobi_eig3(m, evals, evecs);
    int kmax = 0;

    for (int k = 1; k < 3; k++)
        if (evals[k] > evals[kmax])
            kmax = k;

    return evecs[kmax];
}

/// Recognized-surface descriptor.
struct RecogSurface {
    enum Kind {
        NONE,
        PLANE,
        SPHERE,
        CYLINDER,
        CONE,
        TORUS
    } kind = NONE; // Recognized kind.
    std::array<double, 3> p1{}; // Origin, center or apex.
    std::array<double, 3> p2{}; // Normal or axis.
    double r = 0.0; // Radius or major radius.
    double r2 = 0.0; // Half angle or minor radius.
};

/// Points of an n x n parameter grid stepping the domain by 1 / div.
static std::vector<std::array<double, 3>> sample_grid(
    const NurbsSurface& surface,
    int n,
    double div
) {

    const std::pair<double, double> domain_u = surface.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = surface.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    std::vector<std::array<double, 3>> pts;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Point p = surface.point_at(u0 + (u1 - u0) * i / div, v0 + (v1 - v0) * j / div);
            pts.push_back(std::array<double, 3>{p[0], p[1], p[2]});
        }
    }

    return pts;
}

/// Normals of an n x n parameter grid stepping the domain by 1 / div.
static std::vector<std::array<double, 3>> sample_grid_normals(
    const NurbsSurface& surface,
    int n,
    double div
) {

    const std::pair<double, double> domain_u = surface.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = surface.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    std::vector<std::array<double, 3>> nrm;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Vector v = surface.normal_at(u0 + (u1 - u0) * i / div, v0 + (v1 - v0) * j / div);
            nrm.push_back(std::array<double, 3>{v[0], v[1], v[2]});
        }
    }

    return nrm;
}

/// Parameter bounds of a surface.
struct UvDomain {
    double u0; // Domain start in u.
    double u1; // Domain end in u.
    double v0; // Domain start in v.
    double v1; // Domain end in v.
};

/// Parameter bounds of a surface in both directions.
static UvDomain uv_domain(const NurbsSurface& surface) {

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    return {u.first, u.second, v.first, v.second};
}

/// Least-squares circle through 2D samples: center and squared radius.
static bool fit_circle_2d(
    const std::vector<std::pair<double, double>>& xy,
    double& cx,
    double& cy,
    double& r2
) {

    std::vector<std::vector<double>> ata(3, std::vector<double>(3, 0.0));
    std::vector<double> atb(3, 0.0);

    for (const std::pair<double, double>& p : xy) {
        double row[3] = {p.first, p.second, 1.0};
        double rhs = -(p.first * p.first + p.second * p.second);

        for (int r = 0; r < 3; r++) {
            atb[r] += row[r] * rhs;

            for (int c = 0; c < 3; c++)
                ata[r][c] += row[r] * row[c];
        }
    }

    std::vector<double> sol;

    if (!solve_gauss(
        ata,
        atb,
        3,
        sol
    ))
        return false;

    cx = -sol[0] / 2.0;
    cy = -sol[1] / 2.0;
    r2 = cx * cx + cy * cy - sol[2];

    return true;
}

/// Whether every 2D sample lies within tol of the circle around (cx, cy).
static bool lies_on_circle(
    const std::vector<std::pair<double, double>>& xy,
    double cx,
    double cy,
    double r,
    double tol
) {

    for (const std::pair<double, double>& p : xy)
        if (std::abs(
            std::sqrt((p.first - cx) * (p.first - cx) + (p.second - cy) * (p.second - cy)) - r
        ) > tol)
            return false;

    return true;
}

/// Coordinates of the samples in the plane frame of p0, ea and eb.
static std::vector<std::pair<double, double>> project_samples(
    const std::vector<std::array<double, 3>>& pts,
    const std::array<double, 3>& p0,
    const std::array<double, 3>& ea,
    const std::array<double, 3>& eb
) {

    std::vector<std::pair<double, double>> proj;

    for (const std::array<double, 3>& p : pts) {
        const std::array<double, 3> dp = ssi_between(p0, p);
        proj.push_back({ssi_dot(dp, ea), ssi_dot(dp, eb)});
    }

    return proj;
}

/// Direction the normals of a surface are most nearly perpendicular to; false when it vanishes.
static bool normals_axis(const std::vector<std::array<double, 3>>& nrm, std::array<double, 3>& w) {

    double m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    for (const std::array<double, 3>& n : nrm)
        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++)
                m[r][c] += n[r] * n[c];

    w = smallest_eigenvector(m);

    return normalize_axis(w);
}

/// Recognize a cylinder from surface samples: axis point, axis direction and radius.
static bool fit_cylinder(
    const NurbsSurface& surface,
    double tol,
    std::array<double, 3>& axis_pt,
    std::array<double, 3>& axis_dir,
    double& radius
) {

    std::vector<std::array<double, 3>> pts = sample_grid(surface, 5, 4.0);
    std::vector<std::array<double, 3>> nrm = sample_grid_normals(surface, 5, 4.0);
    std::array<double, 3> w;

    if (!normals_axis(nrm, w))
        return false;

    std::array<double, 3> ea;
    std::array<double, 3> eb;
    std::tie(ea, eb) = ortho_basis(w);
    std::array<double, 3> p0 = pts[0];
    const std::vector<std::pair<double, double>> proj = project_samples(
        pts,
        p0,
        ea,
        eb
    );

    double ccx;
    double ccy;
    double r2;

    if (!fit_circle_2d(
        proj,
        ccx,
        ccy,
        r2
    ) ||
        r2 <= 1e-18)
        return false;

    double r = std::sqrt(r2);

    if (!lies_on_circle(
        proj,
        ccx,
        ccy,
        r,
        tol
    ))
        return false;

    axis_pt = ssi_along(ssi_along(p0, ccx, ea), ccy, eb);

    axis_dir = w;
    radius = r;

    return true;
}

/// Cone samples on an 8 x 5 grid with the unit normals that are not degenerate.
static void sample_cone(
    const NurbsSurface& surface,
    std::vector<std::array<double, 3>>& pts,
    std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>>& nrm
) {

    const std::pair<double, double> domain_u = surface.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = surface.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;

    for (int i = 0; i < 8; i++) {
        double uu = u0 + (u1 - u0) * i / 8.0;

        for (int j = 0; j < 5; j++) {
            double vv = v0 + (v1 - v0) * j / 4.0;
            Point p = surface.point_at(uu, vv);
            pts.push_back(std::array<double, 3>{p[0], p[1], p[2]});
            Vector n = surface.normal_at(uu, vv);
            double nl = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);

            if (nl < 1e-12)
                continue;

            nrm.push_back({
                std::array<double,
                3>{n[0] / nl, n[1] / nl, n[2] / nl},
                std::array<double,
                3>{p[0], p[1], p[2]}
            });
        }
    }
}

/// Least-squares meeting point of the tangent planes through (unit normal, point) samples.
static bool cone_apex(
    const std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>>& nrm,
    std::vector<double>& apex
) {

    std::vector<std::vector<double>> ata(3, std::vector<double>(3, 0.0));
    std::vector<double> atb(3, 0.0);

    for (const std::pair<std::array<double, 3>, std::array<double, 3>>& np : nrm) {
        const std::array<double, 3>& n = np.first;
        double npd = ssi_dot(n, np.second);

        for (int r = 0; r < 3; r++) {
            atb[r] += n[r] * npd;

            for (int c = 0; c < 3; c++)
                ata[r][c] += n[r] * n[c];
        }
    }

    return solve_gauss(
        ata,
        atb,
        3,
        apex
    );
}

/// Mean generator direction of unit apex-to-sample vectors, oriented away from the apex.
static bool cone_axis(const std::vector<std::array<double, 3>>& gs, std::array<double, 3>& w) {

    double gram[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    for (const std::array<double, 3>& g : gs)
        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++)
                gram[r][c] += g[r] * g[c];

    w = largest_eigenvector(gram);
    std::array<double, 3> sx{0, 0, 0};

    for (const std::array<double, 3>& g : gs) {
        sx[0] += g[0];
        sx[1] += g[1];
        sx[2] += g[2];
    }

    if (ssi_dot(w, sx) < 0.0)
        w = std::array<double, 3>{-w[0], -w[1], -w[2]};

    return normalize_axis(w);
}

/// Recognize a cone from surface samples: apex, axis and half angle.
static bool fit_cone(
    const NurbsSurface& surface,
    double tol,
    std::array<double, 3>& apex,
    std::array<double, 3>& axis,
    double& half_angle
) {

    std::vector<std::array<double, 3>> pts;
    std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>> nrm;
    sample_cone(surface, pts, nrm);
    std::vector<double> vertex;

    if ((int)nrm.size() < 4 || !cone_apex(nrm, vertex))
        return false;

    std::vector<std::array<double, 3>> gs;

    for (std::array<double, 3>& p : pts) {
        std::array<double, 3> d{p[0] - vertex[0], p[1] - vertex[1], p[2] - vertex[2]};
        double dl = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);

        if (dl < tol)
            continue;

        gs.push_back(std::array<double, 3>{d[0] / dl, d[1] / dl, d[2] / dl});
    }

    std::array<double, 3> w;

    if ((int)gs.size() < 3 || !cone_axis(gs, w))
        return false;

    double sumang = 0.0;

    for (std::array<double, 3>& g : gs)
        sumang += std::acos(std::max(-1.0, std::min(1.0, ssi_dot(g, w))));

    double alpha = sumang / gs.size();

    if (alpha < 1e-4 || alpha > std::numbers::pi / 2 - 1e-4)
        return false;

    double ca = std::cos(alpha);

    for (std::array<double, 3>& p : pts) {
        std::array<double, 3> d{p[0] - vertex[0], p[1] - vertex[1], p[2] - vertex[2]};
        double axd = ssi_dot(d, w);
        double perp = std::sqrt(std::max(0.0, ssi_dot(d, d) - axd * axd));

        if (std::abs(perp - axd * std::tan(alpha)) * ca > tol)
            return false;
    }

    apex = std::array<double, 3>{vertex[0], vertex[1], vertex[2]};
    axis = w;
    half_angle = alpha;

    return true;
}

/// Whether every sample lies within tol of the sphere around c.
static bool lies_on_sphere(
    const std::vector<std::array<double, 3>>& pts,
    const std::array<double, 3>& c,
    double r,
    double tol
) {

    for (const std::array<double, 3>& p : pts) {
        double d = std::sqrt(
            (p[0] - c[0]) * (p[0] - c[0]) + (p[1] - c[1]) * (p[1] - c[1]) +
                (p[2] - c[2]) * (p[2] - c[2])
        );

        if (std::abs(d - r) > tol)
            return false;
    }

    return true;
}

/// Recognize a sphere from surface samples: center and radius.
static bool fit_sphere(
    const NurbsSurface& surface,
    double tol,
    std::array<double, 3>& center,
    double& radius
) {

    std::vector<std::array<double, 3>> pts = sample_grid(surface, 5, 4.0);
    std::vector<std::vector<double>> ata(4, std::vector<double>(4, 0.0));
    std::vector<double> atb(4, 0.0);

    for (std::array<double, 3>& p : pts) {
        double row[4] = {p[0], p[1], p[2], 1.0};
        double rhs = -(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);

        for (int r = 0; r < 4; r++) {
            atb[r] += row[r] * rhs;

            for (int c = 0; c < 4; c++)
                ata[r][c] += row[r] * row[c];
        }
    }

    std::vector<double> sol;

    if (!solve_gauss(
        ata,
        atb,
        4,
        sol
    ))
        return false;

    const std::array<double, 3> c{-sol[0] / 2.0, -sol[1] / 2.0, -sol[2] / 2.0};
    double r2 = c[0] * c[0] + c[1] * c[1] + c[2] * c[2] - sol[3];

    if (r2 <= 0.0)
        return false;

    double r = std::sqrt(r2);

    if (!lies_on_sphere(
        pts,
        c,
        r,
        tol
    ))
        return false;

    center = c;
    radius = r;

    return true;
}

/// Centroid of the points and the unit direction of least spread about it; false when degenerate.
static bool principal_axis(
    const std::vector<std::array<double, 3>>& pts,
    std::array<double, 3>& cen,
    std::array<double, 3>& w
) {

    int n = (int)pts.size();
    cen = std::array<double, 3>{0, 0, 0};

    for (const std::array<double, 3>& p : pts) {
        cen[0] += p[0];
        cen[1] += p[1];
        cen[2] += p[2];
    }

    cen[0] /= n;
    cen[1] /= n;
    cen[2] /= n;
    double m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    for (const std::array<double, 3>& p : pts) {
        std::array<double, 3> d{p[0] - cen[0], p[1] - cen[1], p[2] - cen[2]};

        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++)
                m[r][c] += d[r] * d[c];
    }

    w = smallest_eigenvector(m);

    return normalize_axis(w);
}

/// Recognize a torus from the smallest-variance axis and a tube cross-section circle fit.
static bool fit_torus(
    const NurbsSurface& surface,
    double tol,
    std::array<double, 3>& center,
    std::array<double, 3>& axis,
    double& rmaj_out,
    double& r_out
) {

    std::vector<std::array<double, 3>> pts = sample_grid(surface, 8, 8.0);
    std::array<double, 3> cen;
    std::array<double, 3> w;

    if (!principal_axis(pts, cen, w))
        return false;

    std::vector<std::pair<double, double>> rhoa;

    for (std::array<double, 3>& p : pts) {
        std::array<double, 3> d{p[0] - cen[0], p[1] - cen[1], p[2] - cen[2]};
        double a = ssi_dot(d, w);
        std::array<double, 3> perp{d[0] - a * w[0], d[1] - a * w[1], d[2] - a * w[2]};
        rhoa.push_back({std::sqrt(ssi_dot(perp, perp)), a});
    }

    double rmaj;
    double a0;
    double r2;

    if (!fit_circle_2d(
        rhoa,
        rmaj,
        a0,
        r2
    ) ||
        r2 <= 1e-18 || rmaj <= 0.0)
        return false;

    double r = std::sqrt(r2);

    if (rmaj <= r * 0.5)
        return false;

    if (!lies_on_circle(
        rhoa,
        rmaj,
        a0,
        r,
        tol
    ))
        return false;

    center = std::array<double, 3>{cen[0] + a0 * w[0], cen[1] + a0 * w[1], cen[2] + a0 * w[2]};
    axis = w;
    rmaj_out = rmaj;
    r_out = r;

    return true;
}

/// Point and normal at the middle of the surface domain.
static void surface_mid_frame(const NurbsSurface& srf, Point& origin, Vector& normal) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    origin = srf.point_at((u0 + u1) * 0.5, (v0 + v1) * 0.5);
    normal = srf.normal_at((u0 + u1) * 0.5, (v0 + v1) * 0.5);
}

/// Classify a curved surface as cylinder, cone or torus within tol.
static RecogSurface fit_axial_surface(const NurbsSurface& surface, double tol) {

    RecogSurface rs;
    std::array<double, 3> p1;
    std::array<double, 3> p2;
    double r1 = 0.0;
    double r2 = 0.0;

    if (fit_cylinder(
        surface,
        tol,
        p1,
        p2,
        r1
    )) {
        rs.kind = RecogSurface::CYLINDER;
    } else if (
        fit_cone(
            surface,
            tol,
            p1,
            p2,
            r1
        )
    ) {
        rs.kind = RecogSurface::CONE;
    } else if (
        fit_torus(
            surface,
            tol,
            p1,
            p2,
            r1,
            r2
        )
    ) {
        rs.kind = RecogSurface::TORUS;
        rs.r2 = r2;
    } else {
        return rs;
    }

    rs.p1 = p1;
    rs.p2 = p2;
    rs.r = r1;

    return rs;
}

/// Classify a surface as plane, cylinder, cone, sphere or torus within tol.
static RecogSurface fit_surface(const NurbsSurface& surface, double tol) {

    RecogSurface rs;

    if (surface.is_planar(nullptr, tol)) {
        Point o;
        Vector n;
        surface_mid_frame(surface, o, n);
        rs.kind = RecogSurface::PLANE;
        rs.p1 = std::array<double, 3>{o[0], o[1], o[2]};
        rs.p2 = std::array<double, 3>{n[0], n[1], n[2]};

        return rs;
    }

    std::array<double, 3> center;
    double r;

    if (fit_sphere(
        surface,
        tol,
        center,
        r
    )) {
        rs.kind = RecogSurface::SPHERE;
        rs.p1 = center;
        rs.r = r;

        return rs;
    }

    return fit_axial_surface(surface, tol);
}

/// Form of a surface within tol, recognised once per surface and tolerance in a memo scope.
static RecogSurface recognize_surface(const NurbsSurface& surface, double tol) {

    static thread_local std::
        pair<const nurbs_memo::Scope*, std::unordered_map<std::string, RecogSurface>>
        kept;

    if (!nurbs_memo::Scope::active)
        return fit_surface(surface, tol);

    if (kept.first != nurbs_memo::Scope::active)
        kept = {nurbs_memo::Scope::active, {}};

    std::string key;
    nurbs_memo::add(key, surface);
    nurbs_memo::add(key, &tol, 1);
    const auto found = kept.second.find(key);

    if (found != kept.second.end())
        return found->second;

    const RecogSurface form = fit_surface(surface, tol);
    kept.second.emplace(std::move(key), form);

    return form;
}

/// Parameters t where x0 + t d meets the double cone of an apex, axis and half angle.
static std::vector<double> line_cone(
    const std::array<double, 3>& x0,
    const std::array<double, 3>& d,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double alpha
) {

    double ca2 = std::cos(alpha) * std::cos(alpha);
    std::array<double, 3> e{x0[0] - apex[0], x0[1] - apex[1], x0[2] - apex[2]};
    double a = ssi_dot(e, w);
    double b = ssi_dot(d, w);
    double c = ssi_dot(e, e);
    double dd = ssi_dot(e, d);
    double ee = ssi_dot(d, d);
    double qa = b * b - ca2 * ee;
    double qb = 2.0 * a * b - 2.0 * ca2 * dd;
    double qc = a * a - ca2 * c;

    if (std::abs(qa) < 1e-14) {
        if (std::abs(qb) < 1e-300)
            return {};

        return {-qc / qb};
    }

    double disc = qb * qb - 4.0 * qa * qc;

    if (disc < 0.0)
        return {};

    double sq = std::sqrt(disc);

    return {(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)};
}

/// Exact plane-sphere circle.
static bool ssi_plane_sphere(const RecogSurface& plane, const RecogSurface& sph, NurbsCurve& c3) {

    std::array<double, 3> o = plane.p1;
    std::array<double, 3> nu = ssi_unit(plane.p2);
    std::array<double, 3> c = sph.p1;
    double r = sph.r;
    double d = (c[0] - o[0]) * nu[0] + (c[1] - o[1]) * nu[1] + (c[2] - o[2]) * nu[2];

    if (std::abs(d) >= r)
        return false;

    std::array<double, 3> cc{c[0] - d * nu[0], c[1] - d * nu[1], c[2] - d * nu[2]};
    double rr = std::sqrt(r * r - d * d);
    std::array<double, 3> xa;
    std::array<double, 3> ya;
    std::tie(xa, ya) = ortho_basis(nu);
    c3 = exact_circle(
        cc[0],
        cc[1],
        cc[2],
        xa,
        ya,
        rr
    );

    return true;
}

/// Exact plane-cylinder section: an ellipse or nothing.
static bool ssi_plane_cylinder(const RecogSurface& plane, const RecogSurface& cyl, NurbsCurve& c3) {

    std::array<double, 3> o = plane.p1;
    std::array<double, 3> nu = ssi_unit(plane.p2);
    std::array<double, 3> p = cyl.p1;
    std::array<double, 3> w = ssi_unit(cyl.p2);
    double r = cyl.r;
    double wn = ssi_dot(w, nu);

    if (std::abs(wn) < 1e-7)
        return false;

    double t = ((o[0] - p[0]) * nu[0] + (o[1] - p[1]) * nu[1] + (o[2] - p[2]) * nu[2]) / wn;
    std::array<double, 3> cc{p[0] + t * w[0], p[1] + t * w[1], p[2] + t * w[2]};
    std::array<double, 3> mraw = ssi_cross(w, nu);

    if (std::sqrt(ssi_dot(mraw, mraw)) < 1e-9) {
        std::array<double, 3> xa;
        std::array<double, 3> ya;
        std::tie(xa, ya) = ortho_basis(nu);
        c3 = exact_circle(
            cc[0],
            cc[1],
            cc[2],
            xa,
            ya,
            r
        );

        return true;
    }

    std::array<double, 3> minor = ssi_unit(mraw);
    std::array<double, 3> major = ssi_unit(
        std::array<double, 3>{w[0] - wn * nu[0], w[1] - wn * nu[1], w[2] - wn * nu[2]}
    );
    c3 = exact_ellipse(
        cc[0],
        cc[1],
        cc[2],
        major,
        minor,
        r / std::abs(wn),
        r
    );

    return true;
}

/// Degree-1 segment of the line through q along w between axial offsets s0 and s1.
static NurbsCurve axis_segment(
    const std::array<double, 3>& q,
    const std::array<double, 3>& w,
    double s0,
    double s1
) {

    Point e0(q[0] + s0 * w[0], q[1] + s0 * w[1], q[2] + s0 * w[2]);
    Point e1(q[0] + s1 * w[0], q[1] + s1 * w[1], q[2] + s1 * w[2]);

    return NurbsCurve::create(false, 1, {e0, e1});
}

/// Axial range of a cylinder surface over three u and both v boundaries, padded by 5%.
static void cylinder_axial_range(
    const NurbsSurface& srf,
    const std::array<double, 3>& p,
    const std::array<double, 3>& w,
    double& smin,
    double& smax
) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    smin = 1e300;
    smax = -1e300;

    for (double uu : {u0, 0.5 * (u0 + u1), u1}) {
        for (double vv : {v0, v1}) {
            Point q = srf.point_at(uu, vv);
            double s = (q[0] - p[0]) * w[0] + (q[1] - p[1]) * w[1] + (q[2] - p[2]) * w[2];
            smin = std::min(smin, s);
            smax = std::max(smax, s);
        }
    }

    double pad = 0.05 * std::max(1e-9, smax - smin);
    smin -= pad;
    smax += pad;
}

/// Feet of the rulings a plane parallel to the axis at distance ds cuts from a cylinder.
static std::vector<std::array<double, 3>> ruling_feet(
    const std::array<double, 3>& p,
    const std::array<double, 3>& w,
    const std::array<double, 3>& nu,
    double r,
    double ds
) {

    const double d = std::abs(ds);
    const double tt = r * 1e-9 + 1e-12;

    if (d > r + tt)
        return {};

    const std::array<double, 3> foot = ssi_along(p, -ds, nu);

    if (d >= r - tt)
        return {foot};

    const double h = std::sqrt(std::max(0.0, r * r - d * d));
    const std::array<double, 3> s3 = ssi_unit(ssi_cross(w, nu));

    return {ssi_along(foot, h, s3), ssi_along(foot, -h, s3)};
}

/// Ruling lines of a plane parallel to the cylinder axis.
static bool ssi_plane_cylinder_lines(
    const RecogSurface& plane,
    const RecogSurface& cyl,
    const NurbsSurface& cyl_srf,
    std::vector<NurbsCurve>& out
) {

    std::array<double, 3> nu = ssi_unit(plane.p2);
    std::array<double, 3> w = ssi_unit(cyl.p2);

    if (std::abs(ssi_dot(w, nu)) >= 1e-7)
        return false;

    const double ds = ssi_dot(ssi_between(plane.p1, cyl.p1), nu);
    const std::vector<std::array<double, 3>> feet = ruling_feet(
        cyl.p1,
        w,
        nu,
        cyl.r,
        ds
    );

    if (feet.empty())
        return true;

    double smin;
    double smax;
    cylinder_axial_range(
        cyl_srf,
        cyl.p1,
        w,
        smin,
        smax
    );

    for (const std::array<double, 3>& q : feet) {
        NurbsCurve line = axis_segment(
            q,
            w,
            smin,
            smax
        );

        if (line.is_valid())
            out.push_back(line);
    }

    return true;
}

/// Height of the surface along the cone axis from the apex.
static double cone_axial_extent(
    const NurbsSurface& srf,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& axis
) {

    std::array<double, 3> w = ssi_unit(axis);
    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    double um = 0.5 * (u0 + u1);
    double height = 0.0;

    for (double vv : {v0, v1}) {
        Point p = srf.point_at(um, vv);
        double s = (p[0] - apex[0]) * w[0] + (p[1] - apex[1]) * w[1] + (p[2] - apex[2]) * w[2];
        height = std::max(height, s);
    }

    return height;
}

/// Whether 65 samples of a conic lie within the cone height.
static bool conic_within_cone(
    const NurbsCurve& c,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double height
) {

    const std::pair<double, double> domain = c.domain();
    const double t0 = domain.first;
    const double t1 = domain.second;
    double pad = 1e-7 * std::max(1.0, height);

    for (int i = 0; i <= 64; ++i) {
        Point p = c.point_at(t0 + (t1 - t0) * i / 64);
        double s = (p[0] - apex[0]) * w[0] + (p[1] - apex[1]) * w[1] + (p[2] - apex[2]) * w[2];

        if (s < -pad || s > height + pad)
            return false;
    }

    return true;
}

/// Fit a degree-2 rational arc through sampled points.
static NurbsCurve fit_conic_arc(const std::vector<Point>& pts) {

    int m = (int)pts.size();

    if (m < 2)
        return NurbsCurve();

    if (m == 2)
        return NurbsCurve::create(false, 1, pts);

    if (m <= 4)
        return NurbsCurve::create_interpolated(pts, CurveNurbsKnotStyle::Chord);

    int num_cvs = std::min(std::max(m / 6, 8), 64);

    if (num_cvs >= m)
        num_cvs = m - 1;

    NurbsCurve c = NurbsCurve::create_fitted(pts, num_cvs, 3);

    if (!c.is_valid())
        c = NurbsCurve::create_interpolated(pts, CurveNurbsKnotStyle::Chord);

    return c;
}

/// Points where the line from p along d meets a cone; false unless there are two.
static bool cone_chord(
    const std::array<double, 3>& p,
    const std::array<double, 3>& d,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double alpha,
    std::array<double, 3>& first,
    std::array<double, 3>& last
) {

    const std::vector<double> ts = line_cone(
        p,
        d,
        apex,
        w,
        alpha
    );

    if (ts.size() != 2)
        return false;

    first = ssi_along(p, ts[0], d);
    last = ssi_along(p, ts[1], d);

    return true;
}

/// Unit vector across two directions; false when they are parallel.
static bool unit_across(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b,
    std::array<double, 3>& across
) {

    const std::array<double, 3> m = ssi_cross(a, b);
    const double length = std::sqrt(ssi_dot(m, m));
    across = {m[0] / length, m[1] / length, m[2] / length};

    return !(length < 1e-12);
}

/// Exact ellipse of a plane cutting a cone away from the apex.
static bool build_exact_plane_cone_ellipse(
    const std::array<double, 3>& o,
    const std::array<double, 3>& nu,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double alpha,
    NurbsCurve& c3
) {

    double wn = ssi_dot(w, nu);
    std::array<double, 3> m;

    if (!unit_across(w, nu, m))
        return false;

    std::array<double, 3> major = ssi_unit(ssi_along(w, -wn, nu));
    const double dv = ssi_dot(ssi_between(o, apex), nu);
    std::array<double, 3> pa;
    std::array<double, 3> pb;

    if (!cone_chord(
        ssi_along(apex, -dv, nu),
        major,
        apex,
        w,
        alpha,
        pa,
        pb
    ))
        return false;

    std::array<double, 3> cc{(pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5};
    const std::array<double, 3> ab = ssi_between(pa, pb);
    double semi_major = 0.5 * std::sqrt(ssi_dot(ab, ab));
    major = ssi_unit(ab);
    const std::vector<double> tm = line_cone(
        cc,
        m,
        apex,
        w,
        alpha
    );

    if (tm.size() != 2 || semi_major < 1e-12 || 0.5 * std::abs(tm[1] - tm[0]) < 1e-12)
        return false;

    c3 = exact_ellipse(
        cc[0],
        cc[1],
        cc[2],
        major,
        m,
        semi_major,
        0.5 * std::abs(tm[1] - tm[0])
    );

    return true;
}

/// Single rational quadratic Bezier conic arc from pa to pb with middle control point pt.
static NurbsCurve conic_bezier(
    const std::array<double, 3>& pa,
    const std::array<double, 3>& pt,
    const std::array<double, 3>& pb,
    double wmid
) {

    NurbsCurve crv(
        3,
        true,
        3,
        3
    );
    double knots[4] = {0, 0, 1, 1};

    for (int i = 0; i < 4; i++)
        crv.set_nurbsknot(i, knots[i]);

    crv.set_cv_4d(
        0,
        pa[0],
        pa[1],
        pa[2],
        1.0
    );
    crv.set_cv_4d(
        1,
        pt[0] * wmid,
        pt[1] * wmid,
        pt[2] * wmid,
        wmid
    );
    crv.set_cv_4d(
        2,
        pb[0],
        pb[1],
        pb[2],
        1.0
    );
    crv.set_domain(0.0, 1.0);

    return crv;
}

/// Frame of an open plane-cone conic: cone data and the conic's in-plane axes.
struct PlaneConeFrame {
    std::array<double, 3> o; // Plane origin.
    std::array<double, 3> nu; // Unit plane normal.
    std::array<double, 3> apex; // Cone apex.
    std::array<double, 3> w; // Unit cone axis.
    double height; // Cone height.
    double cosa; // Cosine of the half angle.
    double sina; // Sine of the half angle.
    double ta; // Tangent of the half angle.
    double na; // Plane normal along the axis.
    double cost; // Absolute na.
    double sint; // Length of nu x w.
    std::array<double, 3> axex; // In-plane axis towards the cone axis.
    std::array<double, 3> axey; // In-plane axis across the cone axis.
    double axw; // axex along the cone axis.
    double d0; // Signed apex distance to the plane.
    double tol; // On-surface tolerance.
};

/// Conic frame of a plane cutting a cone; false when it is perpendicular to or contains the axis.
static bool plane_cone_frame(
    const std::array<double, 3>& o,
    const std::array<double, 3>& nu,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double alpha,
    double height,
    PlaneConeFrame& f
) {

    f.o = o;
    f.nu = nu;
    f.apex = apex;
    f.w = w;
    f.height = height;
    f.cosa = std::cos(alpha);
    f.sina = std::sin(alpha);
    f.ta = std::tan(alpha);
    f.na = ssi_dot(nu, w);
    f.cost = std::abs(f.na);
    f.axey = ssi_cross(nu, w);
    f.sint = std::sqrt(ssi_dot(f.axey, f.axey));

    if (f.sint < 1e-12)
        return false;

    f.axey = std::array<double, 3>{f.axey[0] / f.sint, f.axey[1] / f.sint, f.axey[2] / f.sint};
    f.axex = ssi_cross(f.axey, nu);
    f.axw = ssi_dot(f.axex, w);

    if (f.axw < 0) {
        f.axex = std::array<double, 3>{-f.axex[0], -f.axex[1], -f.axex[2]};
        f.axw = -f.axw;
    }

    if (f.axw < 1e-12)
        return false;

    f.d0 = (apex[0] - o[0]) * nu[0] + (apex[1] - o[1]) * nu[1] + (apex[2] - o[2]) * nu[2];
    f.tol = 1e-6 * std::max(1.0, height);

    return true;
}

/// Whether 17 samples of the curve lie on both the plane and the cone within the frame tolerance.
static bool conic_on_plane_cone(const PlaneConeFrame& f, const NurbsCurve& c) {

    for (int i = 0; i <= 16; ++i) {
        Point q = c.point_at(i / 16.0);
        double dp = std::abs(
            (q[0] - f.o[0]) * f.nu[0] + (q[1] - f.o[1]) * f.nu[1] + (q[2] - f.o[2]) * f.nu[2]
        );
        double zz = (q[0] - f.apex[0]) * f.w[0] + (q[1] - f.apex[1]) * f.w[1] +
            (q[2] - f.apex[2]) * f.w[2];
        double wx = q[0] - f.apex[0] - zz * f.w[0];
        double wy = q[1] - f.apex[1] - zz * f.w[1];
        double wz = q[2] - f.apex[2] - zz * f.w[2];
        double rho = std::sqrt(wx * wx + wy * wy + wz * wz);

        if (dp > f.tol || std::abs(rho - f.ta * zz) > f.tol * (1.0 + f.ta))
            return false;

        if (zz < -f.tol || zz > f.height + f.tol)
            return false;
    }

    return true;
}

/// Exact plane-cone parabola cut at the cone height, tried to either side of the axis.
static bool plane_cone_parabola(const PlaneConeFrame& f, NurbsCurve& c3) {

    if (f.cost < 1e-12)
        return false;

    double sax = -f.d0 / f.na;
    const std::array<double, 3> cen = ssi_along(f.apex, sax, f.w);
    double distance = std::abs(sax);
    double dc = 0.5 * distance / f.cosa;
    double pf = dc * f.sina * f.sina;

    if (pf < 1e-15)
        return false;

    for (int cs : {-1, +1}) {
        const std::array<double, 3> c2 = ssi_along(cen, cs * dc, f.axex);
        const double zc = ssi_dot(ssi_between(f.apex, c2), f.w);
        double t1s = 4.0 * pf * (f.height - zc) / f.axw;

        if (t1s <= 0)
            continue;

        double t1 = std::sqrt(t1s);
        double xi = t1s / (4.0 * pf);
        const std::array<double, 3> middle = ssi_along(c2, xi, f.axex);
        const std::array<double, 3> pa = ssi_along(middle, -t1, f.axey);
        const std::array<double, 3> pb = ssi_along(middle, t1, f.axey);
        const std::array<double, 3> pt = ssi_along(c2, -xi, f.axex);
        NurbsCurve arc = conic_bezier(
            pa,
            pt,
            pb,
            1.0
        );

        if (arc.is_valid() && conic_on_plane_cone(f, arc)) {
            c3 = arc;

            return true;
        }
    }

    return false;
}

/// Semi-axes and centers of the plane-cone hyperbola, one center per nappe; false when degenerate.
static bool hyperbola_centers(
    const PlaneConeFrame& f,
    double& a,
    double& b,
    std::vector<std::array<double, 3>>& centers
) {

    if (f.cost < 1e-6) {
        a = std::abs(f.d0) / f.ta;
        b = std::abs(f.d0);
        centers.push_back(ssi_along(f.apex, -f.d0, f.nu));
    } else {
        double dd = f.sina * f.sina - f.cost * f.cost;

        if (dd < 1e-12)
            return false;

        double sax = -f.d0 / f.na;
        const std::array<double, 3> cen = ssi_along(f.apex, sax, f.w);
        double distance = std::abs(sax);
        double dc = f.sint * f.sina * f.sina * distance / dd;
        a = f.cost * f.sina * f.cosa * distance / dd;
        b = f.cost * f.sina * distance / std::sqrt(dd);
        centers.push_back(ssi_along(cen, -dc, f.axex));
        centers.push_back(ssi_along(cen, dc, f.axex));
    }

    return !(a < 1e-15 || b < 1e-15);
}

/// Hyperbola branch on side sg of center c2 cut at the cone height; false when out of reach.
static bool hyperbola_branch(
    const PlaneConeFrame& f,
    const std::array<double, 3>& c2,
    double a,
    double b,
    int sg,
    NurbsCurve& c3
) {

    const double zc = ssi_dot(ssi_between(f.apex, c2), f.w);
    double ch = (f.height - zc) / (sg * a * f.axw);

    if (ch <= 1.0 + 1e-12)
        return false;

    double sh = std::sqrt(ch * ch - 1.0);
    double xi = sg * a * ch;
    double xt = sg * a / ch;
    const std::array<double, 3> middle = ssi_along(c2, xi, f.axex);
    const std::array<double, 3> pa = ssi_along(middle, -(b * sh), f.axey);
    const std::array<double, 3> pb = ssi_along(middle, b * sh, f.axey);
    const std::array<double, 3> pt = ssi_along(c2, xt, f.axex);
    NurbsCurve arc = conic_bezier(
        pa,
        pt,
        pb,
        ch
    );

    if (!arc.is_valid() || !conic_on_plane_cone(f, arc))
        return false;

    c3 = arc;

    return true;
}

/// Exact plane-cone hyperbola branch cut at the cone height.
static bool plane_cone_hyperbola(const PlaneConeFrame& f, NurbsCurve& c3) {

    double a = 0;
    double b = 0;
    std::vector<std::array<double, 3>> centers;

    if (!hyperbola_centers(
        f,
        a,
        b,
        centers
    ))
        return false;

    for (const std::array<double, 3>& c2 : centers)
        for (int sg : {+1, -1})
            if (hyperbola_branch(
                f,
                c2,
                a,
                b,
                sg,
                c3
            ))
                return true;

    return false;
}

/// Exact plane-cone hyperbola or parabola arc (IntAna_QuadQuadGeo.cxx:752-953 port).
static bool build_exact_plane_cone_open(
    const std::array<double, 3>& o,
    const std::array<double, 3>& nu,
    const std::array<double, 3>& apex,
    const std::array<double, 3>& w,
    double alpha,
    double height,
    bool parabola,
    NurbsCurve& c3
) {

    PlaneConeFrame f;

    if (!plane_cone_frame(
        o,
        nu,
        apex,
        w,
        alpha,
        height,
        f
    ))
        return false;

    if (parabola)
        return plane_cone_parabola(f, c3);

    return plane_cone_hyperbola(f, c3);
}

/// Plane-cone section: the plane, the cone and the cone's polar frame.
struct PlaneConeSection {
    std::array<double, 3> o; // Plane origin.
    std::array<double, 3> nu; // Unit plane normal.
    std::array<double, 3> apex; // Cone apex.
    std::array<double, 3> w; // Unit cone axis.
    std::array<double, 3> e1; // First unit axis normal.
    std::array<double, 3> e2; // Second unit axis normal.
    double alpha; // Half angle.
    double height; // Cone height.
    double ta; // Tangent of the half angle.
    double cosa; // Cosine of the half angle.
    double sina; // Sine of the half angle.
    double na; // Plane normal along the axis.
    double pp; // Plane normal along e1.
    double qp; // Plane normal along e2.
    double cost; // Absolute na.
    double sint; // Plane normal across the axis.
    double costa; // Cosine of the plane-to-generator angle sum.
    double d0; // Signed apex distance to the plane.

    /// Plane normal along the generator at polar angle phi, scaled by cos alpha.
    double denom(double phi) const {
        return na + ta * (pp * std::cos(phi) + qp * std::sin(phi));
    }

    /// Axial height of the section point at polar angle phi.
    double height_at(double phi) const {

        double d = denom(phi);

        if (std::abs(d) < 1e-300)
            return 1e308;

        return -d0 / d;
    }

    /// Section point at polar angle phi.
    Point point(double phi) const {

        double s = height_at(phi);
        double rr = s * ta;
        double c = std::cos(phi);
        double sn = std::sin(phi);

        return Point(
            apex[0] + s * w[0] + rr * (c * e1[0] + sn * e2[0]),
            apex[1] + s * w[1] + rr * (c * e1[1] + sn * e2[1]),
            apex[2] + s * w[2] + rr * (c * e1[2] + sn * e2[2])
        );
    }

    /// Polar angle in [pa, pb] where the denominator reaches dtarget, by bisection.
    double refine_base(double pa, double pb, double dtarget) const {

        double fa = denom(pa) - dtarget;

        for (int it = 0; it < 60; ++it) {
            double pm = 0.5 * (pa + pb);
            double fm = denom(pm) - dtarget;

            if ((fm < 0) == (fa < 0)) {
                pa = pm;
                fa = fm;
            } else {
                pb = pm;
            }
        }

        return 0.5 * (pa + pb);
    }
};

/// Section of a recognized plane and cone; false when the cone is flat, a line or has no height.
static bool plane_cone_section(
    const RecogSurface& plane,
    const RecogSurface& cone,
    const NurbsSurface& cone_srf,
    PlaneConeSection& s
) {

    s.o = plane.p1;
    s.nu = ssi_unit(plane.p2);
    s.apex = cone.p1;
    s.w = ssi_unit(cone.p2);
    s.alpha = cone.r;

    if (s.alpha < 1e-7 || s.alpha > std::numbers::pi / 2 - 1e-7)
        return false;

    s.ta = std::tan(s.alpha);
    s.cosa = std::cos(s.alpha);
    s.sina = std::sin(s.alpha);
    s.height = cone_axial_extent(cone_srf, s.apex, s.w);

    if (s.height < 1e-12)
        return false;

    std::tie(s.e1, s.e2) = ortho_basis(s.w);
    s.na = ssi_dot(s.nu, s.w);
    s.pp = ssi_dot(s.nu, s.e1);
    s.qp = ssi_dot(s.nu, s.e2);
    s.cost = std::abs(s.na);
    s.sint = std::sqrt(std::max(0.0, s.pp * s.pp + s.qp * s.qp));
    s.costa = s.cost * s.cosa - s.sint * s.sina;
    s.d0 = (s.apex[0] - s.o[0]) * s.nu[0] + (s.apex[1] - s.o[1]) * s.nu[1] +
        (s.apex[2] - s.o[2]) * s.nu[2];

    return true;
}

/// Runs of consecutive in-range polar samples, closed at both ends at the cone base.
static void collect_cone_runs(
    const PlaneConeSection& s,
    const std::vector<char>& ok,
    int start,
    double dtarget,
    std::vector<std::vector<Point>>& runs
) {

    const int n = (int)ok.size();
    std::vector<Point> cur;
    bool in = false;

    for (int i = 0; i <= n; ++i) {
        int k = (start + i) % n;
        double uphi = 2.0 * std::numbers::pi * start / n + 2.0 * std::numbers::pi * i / n;
        bool v = ok[k] != 0;

        if (v && !in) {
            if (i > 0)
                cur.push_back(
                    s.point(s.refine_base(uphi - 2.0 * std::numbers::pi / n, uphi, dtarget))
                );

            cur.push_back(s.point(uphi));
            in = true;
        } else if (v && in) {
            cur.push_back(s.point(uphi));
        } else if (!v && in) {
            cur.push_back(s.point(s.refine_base(uphi - 2.0 * std::numbers::pi / n, uphi, dtarget)));

            if (cur.size() >= 2)
                runs.push_back(cur);

            cur.clear();
            in = false;
        }
    }

    if (in && cur.size() >= 2)
        runs.push_back(cur);
}

/// Sample the plane-cone section as point runs, one per branch.
static void sample_plane_cone_arcs(
    const PlaneConeSection& s,
    std::vector<std::vector<Point>>& runs,
    bool& closed
) {

    runs.clear();
    closed = false;
    const int n = 720;
    const double eps = 1e-9 * std::max(1.0, s.height);
    std::vector<char> ok(n);
    int cnt = 0;

    for (int k = 0; k < n; ++k) {
        double h = s.height_at(2.0 * std::numbers::pi * k / n);

        if (h > eps && h < s.height + eps)
            ok[k] = 1;
        else
            ok[k] = 0;

        cnt += ok[k];
    }

    if (cnt == 0)
        return;

    if (cnt == n) {
        std::vector<Point> loop;

        for (int k = 0; k <= n; ++k)
            loop.push_back(s.point(2.0 * std::numbers::pi * (k % n) / n));

        runs.push_back(loop);
        closed = true;

        return;
    }

    int start = 0;

    while (start < n && ok[start])
        ++start;

    double dtarget;

    if (s.height > 1e-300)
        dtarget = (-s.d0 / s.height);
    else
        dtarget = 0.0;

    collect_cone_runs(
        s,
        ok,
        start,
        dtarget,
        runs
    );
}

/// Degree-1 segment from q to q + len d.
static NurbsCurve ray_segment(
    const std::array<double, 3>& q,
    const std::array<double, 3>& d,
    double len
) {

    Point e0(q[0], q[1], q[2]);
    Point e1(q[0] + len * d[0], q[1] + len * d[1], q[2] + len * d[2]);

    return NurbsCurve::create(false, 1, {e0, e1});
}

/// Plane through the cone apex: one tangent generator or two generator lines.
static void plane_cone_through_apex(const PlaneConeSection& s, std::vector<NurbsCurve>& out) {

    const std::array<double, 3>& nu = s.nu;
    const std::array<double, 3>& w = s.w;

    if (std::abs(s.costa) < 1e-6) {
        std::array<double, 3> g = ssi_unit(
            std::array<double, 3>{w[0] - s.na * nu[0], w[1] - s.na * nu[1], w[2] - s.na * nu[2]}
        );
        double gw = ssi_dot(g, w);

        if (gw > 1e-9)
            out.push_back(ray_segment(s.apex, g, s.height / gw));

        return;
    }

    if (s.cost < s.sina) {
        std::array<double, 3> axey = ssi_cross(nu, w);
        std::array<double, 3> axex = ssi_cross(axey, nu);
        double dh = std::sqrt(std::max(0.0, s.sina * s.sina - s.cost * s.cost)) / s.cosa;

        for (int sgn : {+1, -1}) {
            std::array<double, 3> d{
                axex[0] + sgn * dh * axey[0],
                axex[1] + sgn * dh * axey[1],
                axex[2] + sgn * dh * axey[2]
            };
            double dw = ssi_dot(d, w);

            if (dw < 1e-12)
                continue;

            out.push_back(ray_segment(s.apex, d, s.height / dw));
        }
    }
}

/// Value of an environment variable, empty when it is not set.
static std::string environment_value(const std::string& name) {

    if (std::getenv(name.c_str()) == nullptr)
        return {};

    return std::getenv(name.c_str());
}

/// End circle of a cone support with the halfspaces it bounds.
struct ConeCap {
    NurbsCurve curve; // Boundary curve of the support.
    Point origin; // First control point, the origin of the heights.
    nurbs_interval::Interval height; // Bound of the curve along the cone axis.
    std::array<double, 3> negative_normal; // Normal of the tighter rejecting halfspace.
    nurbs_interval::Interval negative_height; // Bound of the curve along the negative normal.
};

/// Height of a homogeneous control point along a normal.
static nurbs_interval::Interval control_height(
    const nurbs_interval::Homogeneous& cv,
    const std::array<double, 3>& normal
) {

    nurbs_interval::Interval value;

    for (int d = 0; d < 3; ++d)
        value = value + nurbs_interval::Interval(normal[d]) * cv[d];

    return value / cv[3];
}

/// Widen bound by the height of one control point over the cap; false when it has none.
static bool widen_cap_bound(
    const ConeCap& cap,
    const std::array<double, 3>& normal,
    const double* control,
    double weight,
    bool first,
    nurbs_interval::Interval& bound
) {

    if (!(weight > 0) || !std::isfinite(weight))
        return false;

    nurbs_interval::Homogeneous cv;

    for (int d = 0; d < 3; ++d)
        cv[d] = nurbs_interval::Interval(control[d]) -
            nurbs_interval::Interval(cap.origin[d]) * nurbs_interval::Interval(weight);

    cv[3] = nurbs_interval::Interval(weight);
    const nurbs_interval::Interval value = control_height(cv, normal);

    if (!nurbs_interval::finite(value))
        return false;

    if (first)
        bound = value;
    else
        bound = nurbs_interval::interval_hull(bound, value);

    return true;
}

/// Bound of the heights of the cap curve over its origin; false when unresolved.
static bool cap_curve_bound(
    const ConeCap& cap,
    const std::array<double, 3>& normal,
    nurbs_interval::Interval& bound
) {

    for (int i = 0; i < cap.curve.cv_count(); ++i)
        if (!widen_cap_bound(
            cap,
            normal,
            cap.curve.cv(i),
            cap.curve.weight(i),
            i == 0,
            bound
        ))
            return false;

    return cap.curve.cv_count() > 0;
}

/// Bound of the heights of the whole support over the cap origin; false when unresolved.
static bool cap_support_bound(
    const ConeCap& cap,
    const NurbsSurface& support,
    const std::array<double, 3>& normal,
    nurbs_interval::Interval& bound
) {

    for (int u = 0; u < support.cv_count(0); ++u)
        for (int v = 0; v < support.cv_count(1); ++v)
            if (!widen_cap_bound(
                cap,
                normal,
                support.cv(u, v),
                support.weight(u, v),
                u == 0 && v == 0,
                bound
            ))
                return false;

    return support.cv_count(0) > 0 && support.cv_count(1) > 0;
}

/// Height of the origin of the last cap over the origin of the first one.
static nurbs_interval::Interval cap_separation(
    const ConeCap& first,
    const ConeCap& last,
    const std::array<double, 3>& axis
) {

    nurbs_interval::Interval value;

    for (int d = 0; d < 3; ++d)
        value = value +
            nurbs_interval::Interval(axis[d]) *
            (nurbs_interval::Interval(last.origin[d]) -
            nurbs_interval::Interval(first.origin[d]));

    return value;
}

/// Unit normal of the plane through a cap's widest control triangle; false when it has none.
static bool cap_plane_normal(const ConeCap& cap, Vector& normal) {

    Vector chord;

    for (int i = 1; i < cap.curve.cv_count(); ++i) {
        const Vector direction = cap.curve.get_cv(i) - cap.origin;

        if (direction.magnitude_squared() > chord.magnitude_squared())
            chord = direction;
    }

    normal = Vector();

    for (int i = 1; i < cap.curve.cv_count(); ++i) {
        const Vector candidate = chord.cross(cap.curve.get_cv(i) - cap.origin);

        if (candidate.magnitude_squared() > normal.magnitude_squared())
            normal = candidate;
    }

    return normal.normalize_self();
}

/// Take the plane of a cap as its rejecting halfspace where it is tighter and holds the support.
static void tighten_cap(
    ConeCap& cap,
    const NurbsSurface& support,
    const std::array<double, 3>& axis,
    bool lower
) {

    Vector normal;

    if (!cap_plane_normal(cap, normal))
        return;

    nurbs_interval::Interval alignment;

    for (int d = 0; d < 3; ++d)
        alignment = alignment +
            nurbs_interval::Interval(normal[d]) * nurbs_interval::Interval(axis[d]);

    if (alignment.hi < 0)
        normal *= -1.;
    else if (!(alignment.lo > 0))
        return;

    const std::array<double, 3> proposed = {normal[0], normal[1], normal[2]};
    nurbs_interval::Interval height;
    nurbs_interval::Interval whole;

    if (!cap_curve_bound(cap, proposed, height) ||
        !cap_support_bound(
            cap,
            support,
            proposed,
            whole
        ))
        return;

    bool proper_side = whole.hi <= height.hi;

    if (lower)
        proper_side = whole.lo >= height.lo;

    if (proper_side && height.hi - height.lo < cap.height.hi - cap.height.lo) {
        cap.negative_normal = proposed;
        cap.negative_height = height;
    }
}

/// Both caps of a cone support ordered along the axis, with their certified bounds.
static std::array<ConeCap, 2> cone_caps(
    const NurbsSurface& support,
    const std::array<double, 3>& axis
) {

    int axial_direction = -1;

    for (int d = 0; d < 2; ++d)
        if (support.degree(d) == 1 && support.cv_count(d) == 2)
            axial_direction = d;

    if (axial_direction < 0)
        throw std::runtime_error("Exact cone conic clipping needs a linear axial support chart");

    const std::pair<double, double> domain = support.domain(axial_direction);
    const std::array<double, 2> ends = {domain.first, domain.second};
    std::array<ConeCap, 2> caps;

    for (int end = 0; end < 2; ++end) {
        caps[end].curve = support.iso_curve(1 - axial_direction, ends[end]);

        if (!caps[end].curve.is_valid())
            throw std::runtime_error("Exact cone conic cap curve is invalid");

        caps[end].origin = caps[end].curve.get_cv(0);
        caps[end].negative_normal = axis;

        if (!cap_curve_bound(caps[end], axis, caps[end].height))
            throw std::runtime_error("Exact cone conic cap bound is unresolved");
    }

    if (cap_separation(caps[0], caps[1], axis).hi < 0)
        std::swap(caps[0], caps[1]);

    const nurbs_interval::Interval separation = cap_separation(caps[0], caps[1], axis);

    if (!nurbs_interval::finite(separation) ||
        !((separation + caps[1].height).lo > caps[0].height.hi))
        throw std::runtime_error("Exact cone conic support caps are not separated");

    for (int end = 0; end < 2; ++end) {
        caps[end].negative_height = caps[end].height;
        tighten_cap(
            caps[end],
            support,
            axis,
            end == 0
        );
    }

    return caps;
}

/// Closest point of a cap to the middle of a conic range and what it proves.
struct CapContact {
    double parameter; // Parameter on the cap curve.
    double gap; // Distance to the middle of the range.
    bool valid; // Whether the parameter lies on the cap curve.
    std::array<double, 3> point; // Point of the cap.
    bool singleton; // Whether the cap point is within an eighth of the tolerance.
    bool whole; // Whether the whole range is within half the tolerance of it.
};

/// Clipping of an exact conic to the finite range between the caps of its cone support.
struct ConicCapClip {
    const NurbsCurve& conic; // Conic being clipped.
    const NurbsSurface& support; // Cone support surface.
    const PlaneConeSection& section; // Plane-cone section the conic comes from.
    double tolerance; // World tolerance of a range that touches a cap.
    std::pair<double, double> domain; // Domain of the conic.
    std::array<ConeCap, 2> caps; // Caps ordered along the axis.
    std::vector<double> cuts; // Parameters the domain is cut at.
    std::vector<std::pair<double, double>> retained; // Ranges proved on the support.
    size_t work; // Ranges classified so far.

    /// Cut the domain at a proposed cap crossing and a tolerance to either side.
    void propose(double root);

    /// Cut at the crossings of span i with the cap plane from the span's quadratic heights.
    void propose_quadratic(const ConeCap& cap, const std::vector<double>& spans, size_t i);

    /// Cut the domain at every proposed cap crossing.
    void propose_all();

    /// Bound of the heights of a conic range over a cap.
    nurbs_interval::Interval range(
        double first,
        double last,
        const ConeCap& cap,
        const std::array<double, 3>& normal
    ) const;

    /// Keep a range, joined to the last one where they meet.
    void retain(double first, double last);

    /// Whether a rejecting halfspace of a cap excludes the whole range with these cap heights.
    bool rejected(
        double first,
        double last,
        const std::array<nurbs_interval::Interval, 2>& heights
    ) const;

    /// Proof that a whole range lies within tolerance of one point of a cap.
    CapContact contact(int end, double first, double last) const;

    /// Append the state of an unresolved range with its cap heights to the capture file.
    void observe(
        double first,
        double last,
        int depth,
        const std::array<nurbs_interval::Interval, 2>& heights
    ) const;

    /// Keep, drop or halve a range.
    void classify(double first, double last, int depth);

    /// Join the first and last range of a closed conic across its seam.
    void join_seam();

    /// Append the conic trimmed to one retained range.
    void trim_range(const std::pair<double, double>& interval, std::vector<NurbsCurve>& out) const;
};

void ConicCapClip::propose(double root) {

    if (!(root > domain.first && root < domain.second))
        return;

    cuts.push_back(root);
    const std::vector<Vector> derivatives = conic.evaluate(root, 1);

    if (derivatives.size() < 2)
        return;

    const double speed = derivatives[1].magnitude();

    if (!(speed > 0) || !std::isfinite(speed))
        return;

    const double width = tolerance / (8 * speed);
    cuts.push_back(
        std::max(domain.first, std::min(root - width, std::nextafter(root, domain.first)))
    );
    cuts.push_back(
        std::min(domain.second, std::max(root + width, std::nextafter(root, domain.second)))
    );
}

void ConicCapClip::propose_quadratic(
    const ConeCap& cap,
    const std::vector<double>& spans,
    size_t i
) {

    const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
        conic,
        {spans[i - 1], spans[i]},
        {cap.origin[0], cap.origin[1], cap.origin[2]}
    );

    if (controls.size() != 3)
        return;

    const bool stored = conic.degree() == 2 &&
        conic.cv_count() == 2 * static_cast<int>(spans.size() - 1) + 1;
    std::array<double, 3> h;

    for (int j = 0; j < 3; ++j) {
        nurbs_interval::Interval numerator;

        for (int d = 0; d < 3; ++d)
            numerator = numerator + nurbs_interval::Interval(section.w[d]) * controls[j][d];

        h[j] = std::midpoint(numerator.lo, numerator.hi);

        if (stored) {
            const int index = 2 * static_cast<int>(i - 1) + j;
            const double* cv = conic.cv(index);
            const double weight = conic.weight(index);
            h[j] = 0;

            for (int d = 0; d < 3; ++d)
                h[j] += section.w[d] * (cv[d] - cap.origin[d] * weight);
        }
    }

    const double product = h[0] * h[2];
    const double discriminant = std::fma(h[1], h[1], -product) + std::fma(-h[0], h[2], product);
    const double a = h[0] - 2 * h[1] + h[2];

    if (!(discriminant >= 0) || a == 0)
        return;

    const double delta = std::sqrt(discriminant);

    for (double fraction : {(h[0] - h[1] - delta) / a, (h[0] - h[1] + delta) / a})
        if (fraction > 0 && fraction < 1)
            propose(std::lerp(spans[i - 1], spans[i], fraction));
}

void ConicCapClip::propose_all() {

    cuts = {domain.first, domain.second};

    for (const ConeCap& cap : caps) {
        const Plane plane = Plane::from_point_normal(
            cap.origin,
            Vector(section.w[0], section.w[1], section.w[2])
        );

        for (double root : Intersection::curve_plane(conic, plane, tolerance))
            propose(root);

        const std::vector<double> spans = conic.get_span_vector();

        for (size_t i = 1; i < spans.size(); ++i)
            propose_quadratic(cap, spans, i);
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
}

nurbs_interval::Interval ConicCapClip::range(
    double first,
    double last,
    const ConeCap& cap,
    const std::array<double, 3>& normal
) const {

    std::vector<double> pieces = {first};

    for (double knot : conic.get_span_vector())
        if (knot > first && knot < last)
            pieces.push_back(knot);

    pieces.push_back(last);
    nurbs_interval::Interval bound;
    bool initial = true;

    for (size_t i = 1; i < pieces.size(); ++i) {
        const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
            conic,
            {pieces[i - 1], pieces[i]},
            {cap.origin[0], cap.origin[1], cap.origin[2]}
        );

        if (controls.empty())
            throw std::runtime_error("Exact cone conic cap range is unresolved");

        for (const nurbs_interval::Homogeneous& cv : controls) {
            if (!(cv[3].lo > 0))
                throw std::runtime_error("Exact cone conic range requires positive weights");

            const nurbs_interval::Interval value = control_height(cv, normal);

            if (!nurbs_interval::finite(value))
                throw std::runtime_error("Exact cone conic cap range is nonfinite");

            if (initial)
                bound = value;
            else
                bound = nurbs_interval::interval_hull(bound, value);

            initial = false;
        }
    }

    return bound;
}

void ConicCapClip::retain(double first, double last) {
    if (!retained.empty() && retained.back().second == first)
        retained.back().second = last;
    else
        retained.push_back({first, last});
}

bool ConicCapClip::rejected(
    double first,
    double last,
    const std::array<nurbs_interval::Interval, 2>& heights
) const {

    std::array<nurbs_interval::Interval, 2> negative = heights;

    for (int end = 0; end < 2; ++end)
        if (caps[end].negative_normal != section.w)
            negative[end] = range(
                first,
                last,
                caps[end],
                caps[end].negative_normal
            );

    return negative[0].hi < caps[0].negative_height.lo ||
        negative[1].lo > caps[1].negative_height.hi;
}

/// Retry a closest point clamped at the seam of a closed cap on the span across it.
static void retry_across_seam(
    const NurbsCurve& curve,
    const Point& target,
    double& parameter,
    double& gap
) {

    if (!curve.is_closed() || !std::isfinite(parameter) || !std::isfinite(gap))
        return;

    const std::pair<double, double> domain = curve.domain();
    const std::vector<double> spans = curve.get_span_vector();

    if (spans.size() < 2 || (parameter != domain.first && parameter != domain.second))
        return;

    std::pair<double, double> adjacent = {spans.front(), spans[1]};

    if (parameter == domain.first)
        adjacent = {spans[spans.size() - 2], spans.back()};

    NurbsCurve proposal_span = curve;

    if (!proposal_span.trim(adjacent.first, adjacent.second) || proposal_span.domain() != adjacent)
        return;

    const double candidate = Closest::curve_point(proposal_span, target).first;

    if (!std::isfinite(candidate) || !(candidate >= adjacent.first && candidate <= adjacent.second))
        return;

    const double candidate_gap = curve.point_at(candidate).distance(target);

    if (std::isfinite(candidate_gap) && candidate_gap < gap) {
        parameter = candidate;
        gap = candidate_gap;
    }
}

CapContact ConicCapClip::contact(int end, double first, double last) const {

    const NurbsCurve& curve = caps[end].curve;
    const Point target = conic.point_at(std::midpoint(first, last));
    CapContact found{};
    std::tie(found.parameter, found.gap) = Closest::curve_point(curve, target);
    retry_across_seam(
        curve,
        target,
        found.parameter,
        found.gap
    );
    const bool finite = std::isfinite(found.parameter) && std::isfinite(found.gap);

    if (!finite || found.parameter < curve.domain_start() || found.parameter > curve.domain_end())
        return found;

    found.valid = true;
    found.point = ssi_triple(curve.point_at(found.parameter));
    found.singleton = nurbs_interval::curve_within_ball(
        curve,
        {found.parameter, found.parameter},
        found.point,
        tolerance * .125
    );
    found.whole = found.singleton &&
        nurbs_interval::curve_within_ball(
            conic,
            {first, last},
            found.point,
            tolerance * .5
        );

    return found;
}

/// Observation of one attempt to prove a range on a cap.
static nlohmann::ordered_json contact_observation(int end, const CapContact& found) {

    nlohmann::ordered_json row = {
        {"cap", end},
        {"parameter", found.parameter},
        {"gap_diagnostic_only", found.gap},
        {"valid_raw_parameter", found.valid}
    };

    if (found.valid) {
        row["point"] = found.point;
        row["cap_singleton_ball"] = found.singleton;
        row["world_whole_ball"] = found.whole;
    }

    return row;
}

/// Append one line to a capture file, throwing when it cannot be written.
static void append_observation(
    const std::string& path,
    const std::string& line,
    const std::string& what
) {

    std::ofstream output(path, std::ios::app | std::ios::binary);

    if (!output || !(output << line << '\n'))
        throw std::runtime_error("Cannot append " + what);

    output.flush();

    if (!output)
        throw std::runtime_error("Cannot flush " + what);

    output.close();

    if (!output)
        throw std::runtime_error("Cannot close " + what);
}

/// Observation of a cap with its bounds.
static nlohmann::ordered_json cap_observation(const ConeCap& cap) {
    return {
        {"curve", cap.curve.jsondump()},
        {"origin", {cap.origin[0], cap.origin[1], cap.origin[2]}},
        {"height", {cap.height.lo, cap.height.hi}},
        {"negative_normal", cap.negative_normal},
        {"negative_height", {cap.negative_height.lo, cap.negative_height.hi}}
    };
}

void ConicCapClip::observe(
    double first,
    double last,
    int depth,
    const std::array<nurbs_interval::Interval, 2>& heights
) const {
    try {
        nlohmann::ordered_json cap_rows = nlohmann::ordered_json::array();
        nlohmann::ordered_json attempts = nlohmann::ordered_json::array();

        for (int end = 0; end < 2; ++end) {
            cap_rows.push_back(cap_observation(caps[end]));
            attempts.push_back(contact_observation(end, contact(end, first, last)));
        }

        const nlohmann::ordered_json row = {
            {"schema", "native_conic_cap_proof_failure_v1"},
            {"tolerance", tolerance},
            {"interval", {first, last}},
            {"depth", depth},
            {"work", work},
            {"axis", section.w},
            {"cuts", cuts},
            {"retained_before_failure", retained},
            {"low", {heights[0].lo, heights[0].hi}},
            {"high", {heights[1].lo, heights[1].hi}},
            {"conic", conic.jsondump()},
            {"support", support.jsondump()},
            {"caps", cap_rows},
            {"cap_attempts", attempts}
        };
        append_observation(
            environment_value("LAIKA_CONIC_CAP_FAILURE"),
            row.dump(),
            "conic cap proof observation"
        );
    } catch (const std::exception& error) {
        std::cerr << "Conic cap observation failed: " << error.what() << std::endl;
    } catch (...) {
        std::cerr << "Conic cap observation failed with unknown error" << std::endl;
    }
}

void ConicCapClip::classify(double first, double last, int depth) {

    if (++work > 4096)
        throw std::runtime_error("Exact cone conic cap partition exceeded its proof budget");

    std::array<nurbs_interval::Interval, 2> heights;

    for (int end = 0; end < 2; ++end)
        heights[end] = range(
            first,
            last,
            caps[end],
            section.w
        );

    if (heights[0].lo >= caps[0].height.hi && heights[1].hi <= caps[1].height.lo) {
        retain(first, last);

        return;
    }

    if (heights[0].hi < caps[0].height.lo || heights[1].lo > caps[1].height.hi)
        return;

    if (rejected(first, last, heights))
        return;

    if (contact(0, first, last).whole || contact(1, first, last).whole) {
        retain(first, last);

        return;
    }

    const double middle = std::midpoint(first, last);

    if (depth >= 22 || middle == first || middle == last) {
        if (!environment_value("LAIKA_CONIC_CAP_FAILURE").empty())
            observe(
                first,
                last,
                depth,
                heights
            );

        throw std::runtime_error("Exact cone conic cap partition is unresolved");
    }

    classify(first, middle, depth + 1);
    classify(middle, last, depth + 1);
}

void ConicCapClip::join_seam() {

    if (!conic.is_closed() || retained.size() < 2)
        return;

    if (retained.front().first != domain.first || retained.back().second != domain.second)
        return;

    const std::pair<double, double> wrapped = {
        retained.back().first,
        retained.front().second + domain.second - domain.first
    };
    retained.erase(retained.begin());
    retained.pop_back();
    retained.push_back(wrapped);
}

void ConicCapClip::trim_range(
    const std::pair<double, double>& interval,
    std::vector<NurbsCurve>& out
) const {

    NurbsCurve piece = conic;

    if (interval.second > domain.second) {
        if (!piece.change_closed_curve_seam(interval.first) ||
            piece.domain_start() != interval.first || piece.domain_end() < interval.second)
            throw std::runtime_error(
                "Exact cone conic cap seam did not cover its wrapped raw interval"
            );
    }

    if (!piece.trim(interval.first, interval.second) || piece.domain() != interval)
        throw std::runtime_error("Exact cone conic cap trim changed its requested raw interval");

    out.push_back(std::move(piece));
}

/// Append the parts of an exact conic proved to lie between the caps of its cone support.
static void clip_exact_conic_to_cone(
    const NurbsCurve& conic,
    const NurbsSurface& support,
    const PlaneConeSection& section,
    double tolerance,
    std::vector<NurbsCurve>& out
) {

    ConicCapClip clip{
        conic,
        support,
        section,
        tolerance,
        conic.domain(),
        cone_caps(support, section.w),
        {},
        {},
        0
    };
    clip.propose_all();

    for (size_t i = 1; i < clip.cuts.size(); ++i)
        clip.classify(clip.cuts[i - 1], clip.cuts[i], 0);

    clip.join_seam();

    for (const std::pair<double, double>& interval : clip.retained)
        clip.trim_range(interval, out);
}

/// Axial height of p above the cone apex.
static double cone_height(const PlaneConeSection& s, const Point& p) {
    return (p[0] - s.apex[0]) * s.w[0] + (p[1] - s.apex[1]) * s.w[1] + (p[2] - s.apex[2]) * s.w[2];
}

/// Axial height above the apex of the support's cap nearer to it, zero where it reaches the apex.
static double near_cap_height(const NurbsSurface& support, const PlaneConeSection& s) {

    const double um = std::midpoint(support.domain(0).first, support.domain(0).second);
    double height = std::numeric_limits<double>::infinity();

    for (const double v : {support.domain(1).first, support.domain(1).second})
        height = std::min(height, cone_height(s, support.point_at(um, v)));

    return std::max(height, 0.0);
}

/// Append the parts of an open section curve above the near cap of a frustum.
static void clip_to_near_cap(
    const NurbsCurve& curve,
    const NurbsSurface& support,
    const PlaneConeSection& s,
    double tolerance,
    std::vector<NurbsCurve>& out
) {

    const double near = near_cap_height(support, s);

    if (!(near > tolerance)) {
        out.push_back(curve);

        return;
    }

    const Point base(
        s.apex[0] + near * s.w[0],
        s.apex[1] + near * s.w[1],
        s.apex[2] + near * s.w[2]
    );
    const Plane plane = Plane::from_point_normal(base, Vector(s.w[0], s.w[1], s.w[2]));
    std::vector<double> cuts = {curve.domain_start(), curve.domain_end()};

    for (const double root : Intersection::curve_plane(curve, plane, tolerance))
        if (root > cuts.front() && root < cuts.back())
            cuts.push_back(root);

    std::sort(cuts.begin(), cuts.end());

    for (size_t i = 1; i < cuts.size(); ++i) {
        if (!(cone_height(s, curve.point_at(std::midpoint(cuts[i - 1], cuts[i]))) >= near))
            continue;

        NurbsCurve piece = curve;

        if (cuts[i - 1] == curve.domain_start() && cuts[i] == curve.domain_end())
            out.push_back(piece);
        else if (piece.trim(cuts[i - 1], cuts[i]))
            out.push_back(std::move(piece));
    }
}

/// Kind of conic a plane cuts from a cone.
enum class ConicKind {
    Circle,
    Ellipse,
    Parabola,
    Hyperbola
};

/// Kind of the conic from the angle between the plane and the cone.
static ConicKind plane_cone_kind(const PlaneConeSection& s) {

    const double ang = 1e-6;

    if (s.cost < ang)
        return ConicKind::Hyperbola;

    if (std::abs(s.costa) < ang)
        return ConicKind::Parabola;

    if (s.sint < ang)
        return ConicKind::Circle;

    if (s.cost < s.sina)
        return ConicKind::Hyperbola;

    return ConicKind::Ellipse;
}

/// Append the circle of a plane perpendicular to the cone axis where it lies on the support.
static void plane_cone_circle(
    const PlaneConeSection& s,
    const NurbsSurface& support,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    const double dax = (s.o[0] - s.apex[0]) * s.w[0] + (s.o[1] - s.apex[1]) * s.w[1] +
        (s.o[2] - s.apex[2]) * s.w[2];
    const double rr = std::abs(dax) * s.ta;

    if (!(rr > 1e-12))
        return;

    const std::array<double, 3> cc = ssi_along(s.apex, dax, s.w);
    NurbsCurve circ = exact_circle(
        cc[0],
        cc[1],
        cc[2],
        s.e1,
        s.e2,
        rr
    );

    if (conic_within_cone(
        circ,
        s.apex,
        s.w,
        s.height
    ) &&
        dax >= near_cap_height(support, s) - tolerance)
        out.push_back(circ);
}

/// Append the open or closed conic of a tilted plane clipped to the support; false when none fits.
static bool plane_cone_open_conic(
    const PlaneConeSection& s,
    const NurbsSurface& support,
    ConicKind kind,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    NurbsCurve c3;

    if (kind == ConicKind::Ellipse) {
        if (!build_exact_plane_cone_ellipse(
            s.o,
            s.nu,
            s.apex,
            s.w,
            s.alpha,
            c3
        ))
            return false;

        clip_exact_conic_to_cone(
            c3,
            support,
            s,
            tolerance,
            out
        );

        return true;
    }

    if (!build_exact_plane_cone_open(
        s.o,
        s.nu,
        s.apex,
        s.w,
        s.alpha,
        s.height,
        kind == ConicKind::Parabola,
        c3
    ))
        return false;

    clip_to_near_cap(
        c3,
        support,
        s,
        tolerance,
        out
    );

    return true;
}

/// Exact plane-cone conic: circle, ellipse, parabola or hyperbola; false when none fits the cone.
static bool plane_cone_exact(
    const PlaneConeSection& s,
    const NurbsSurface& support,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    const ConicKind kind = plane_cone_kind(s);

    if (kind == ConicKind::Circle) {
        plane_cone_circle(
            s,
            support,
            out,
            tolerance
        );

        return true;
    }

    return plane_cone_open_conic(
        s,
        support,
        kind,
        out,
        tolerance
    );
}

/// Plane-cone section: exact lines or conic when possible, fitted arcs otherwise.
static bool ssi_plane_cone(
    const RecogSurface& plane,
    const RecogSurface& cone,
    const NurbsSurface& cone_srf,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    PlaneConeSection s;

    if (!plane_cone_section(
        plane,
        cone,
        cone_srf,
        s
    ))
        return false;

    if (std::abs(s.d0) < 1e-6 * std::max(1.0, s.height)) {
        std::vector<NurbsCurve> rays;
        plane_cone_through_apex(s, rays);

        for (const NurbsCurve& ray : rays)
            clip_to_near_cap(
                ray,
                cone_srf,
                s,
                tolerance,
                out
            );

        return true;
    }

    if (plane_cone_exact(
        s,
        cone_srf,
        out,
        tolerance
    ))
        return true;

    std::vector<std::vector<Point>> runs;
    bool closed = false;
    sample_plane_cone_arcs(s, runs, closed);

    for (std::vector<Point>& r : runs) {
        NurbsCurve c = fit_conic_arc(r);

        if (c.is_valid())
            out.push_back(c);
    }

    return true;
}

/// Exact plane-torus circles for a plane perpendicular to the axis.
static bool ssi_plane_torus(
    const RecogSurface& plane,
    const RecogSurface& tor,
    std::vector<NurbsCurve>& out
) {

    std::array<double, 3> o = plane.p1;
    std::array<double, 3> nu = ssi_unit(plane.p2);
    std::array<double, 3> center = tor.p1;
    std::array<double, 3> w = ssi_unit(tor.p2);
    double rmaj = tor.r;
    double r = tor.r2;
    double wn = ssi_dot(w, nu);

    if (std::abs(std::abs(wn) - 1.0) > 1e-7)
        return false;

    double d = (o[0] - center[0]) * w[0] + (o[1] - center[1]) * w[1] + (o[2] - center[2]) * w[2];

    if (std::abs(d) > r)
        return true;

    double h = std::sqrt(std::max(0.0, r * r - d * d));
    std::array<double, 3> cc{center[0] + d * w[0], center[1] + d * w[1], center[2] + d * w[2]};
    std::array<double, 3> xa;
    std::array<double, 3> ya;
    std::tie(xa, ya) = ortho_basis(w);

    for (double rr : {rmaj + h, rmaj - h})
        if (rr > 1e-12)
            out.push_back(exact_circle(
                cc[0],
                cc[1],
                cc[2],
                xa,
                ya,
                rr
            ));

    return true;
}

/// Corner frame of a bilinear face: origin, edge vectors and their Gram matrix.
struct FaceFrame {
    std::array<double, 3> o; // Corner at (u0, v0).
    std::array<double, 3> eu; // Edge to (u1, v0).
    std::array<double, 3> ev; // Edge to (u0, v1).
    double exx; // eu . eu
    double eyy; // ev . ev
    double exy; // eu . ev
    double det; // Gram determinant.

    /// Face fractions (al, be) of the offset r from the corner.
    void fraction(const std::array<double, 3>& r, double& al, double& be) const {

        double rx = ssi_dot(r, eu);
        double ry = ssi_dot(r, ev);
        al = (eyy * rx - exy * ry) / det;
        be = (exx * ry - exy * rx) / det;
    }
};

/// Corner frame of a surface from its corners (u0, v0), (u1, v0) and (u0, v1).
static FaceFrame face_frame(const NurbsSurface& s) {

    const std::pair<double, double> domain_u = s.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = s.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    Point o = s.point_at(u0, v0);
    Point pu = s.point_at(u1, v0);
    Point pv = s.point_at(u0, v1);
    FaceFrame f;
    f.o = std::array<double, 3>{o[0], o[1], o[2]};
    f.eu = std::array<double, 3>{pu[0] - o[0], pu[1] - o[1], pu[2] - o[2]};
    f.ev = std::array<double, 3>{pv[0] - o[0], pv[1] - o[1], pv[2] - o[2]};
    f.exx = ssi_dot(f.eu, f.eu);
    f.eyy = ssi_dot(f.ev, f.ev);
    f.exy = ssi_dot(f.eu, f.ev);
    f.det = f.exx * f.eyy - f.exy * f.exy;

    return f;
}

/// Boundary samples per side in one direction: cv_count - 1 when linear, else 4 * cv_count.
static int boundary_steps(const NurbsSurface& s, int dir) {

    if (s.degree(dir) == 1)
        return s.cv_count(dir) - 1;

    return 4 * s.cv_count(dir);
}

/// Surface boundary in loop order, each side split into boundary_steps pieces.
static std::vector<Point> cutter_boundary(const NurbsSurface& cutter) {

    const std::pair<double, double> cu = cutter.domain(0);
    const std::pair<double, double> cv = cutter.domain(1);
    const int nu = boundary_steps(cutter, 0);
    const int nv = boundary_steps(cutter, 1);
    std::vector<Point> points;

    for (int i = 0; i < nu; ++i)
        points.push_back(cutter.point_at(cu.first + (cu.second - cu.first) * i / nu, cv.first));

    for (int i = 0; i < nv; ++i)
        points.push_back(cutter.point_at(cu.second, cv.first + (cv.second - cv.first) * i / nv));

    for (int i = nu; i > 0; --i)
        points.push_back(cutter.point_at(cu.first + (cu.second - cu.first) * i / nu, cv.second));

    for (int i = nv; i > 0; --i)
        points.push_back(cutter.point_at(cu.first, cv.first + (cv.second - cv.first) * i / nv));

    return points;
}

/// Boundary polygon of a surface in the plane through it, empty without area.
static Polyline boundary_outline(const NurbsSurface& s, Plane& frame) {

    const std::vector<Point> boundary = cutter_boundary(s);
    Vector normal;

    for (size_t i = 1; i + 1 < boundary.size(); ++i)
        normal += (boundary[i] - boundary[0]).cross(boundary[i + 1] - boundary[0]);

    if (normal.magnitude() < 1e-14)
        return Polyline();

    frame = Plane::from_point_normal(boundary[0], normal);
    Polyline outline;

    for (const Point& p : boundary) {
        const Vector d = p - frame.origin();
        outline.add_point(Point(d.dot(frame.x_axis()), d.dot(frame.y_axis()), 0.0));
    }

    return outline;
}

/// Whether the surface is the parallelogram of its corner frame, mapped affinely.
static bool is_parallelogram_face(const NurbsSurface& s, const FaceFrame& f) {

    if (std::abs(f.det) < 1e-18)
        return false;

    const std::pair<double, double> cu = s.domain(0);
    const std::pair<double, double> cv = s.domain(1);
    const int nu = boundary_steps(s, 0);
    const int nv = boundary_steps(s, 1);
    const double tol = 1e-9 * std::sqrt(f.exx + f.eyy);

    for (int i = 0; i <= nu; ++i) {
        const double a = static_cast<double>(i) / nu;

        for (int j = 0; j <= nv; ++j) {
            const double b = static_cast<double>(j) / nv;
            const Point p = s.point_at(
                cu.first + (cu.second - cu.first) * a,
                cv.first + (cv.second - cv.first) * b
            );
            const Point q(
                f.o[0] + a * f.eu[0] + b * f.ev[0],
                f.o[1] + a * f.eu[1] + b * f.ev[1],
                f.o[2] + a * f.eu[2] + b * f.ev[2]
            );

            if (p.distance(q) > tol)
                return false;
        }
    }

    return true;
}

/// Narrow [t0, t1] to where c + t d lies in [0, 1]; false when that is nowhere.
static bool clip_axis(
    double c,
    double d,
    double& t0,
    double& t1
) {

    if (std::abs(d) < 1e-15)
        return (c >= -1e-9 && c <= 1.0 + 1e-9);

    double ta = (0.0 - c) / d;
    double tb = (1.0 - c) / d;

    if (ta > tb)
        std::swap(ta, tb);

    t0 = std::max(t0, ta);
    t1 = std::min(t1, tb);

    return true;
}

/// Narrow [tmin, tmax] to the line inside the parallelogram of the frame; empty when it misses.
static bool clip_line_to_face(
    const FaceFrame& f,
    const std::array<double, 3>& anchor,
    const std::array<double, 3>& dir,
    double& tmin,
    double& tmax,
    bool& empty
) {

    double a0;
    double b0;
    double da;
    double db;
    f.fraction(
        std::array<double, 3>{anchor[0] - f.o[0], anchor[1] - f.o[1], anchor[2] - f.o[2]},
        a0,
        b0
    );
    f.fraction(dir, da, db);
    double t0 = -1e300;
    double t1 = 1e300;

    if (!clip_axis(
        a0,
        da,
        t0,
        t1
    ) ||
        !clip_axis(
            b0,
            db,
            t0,
            t1
        ) ||
        t0 > t1) {
        empty = true;

        return false;
    }

    tmin = std::max(tmin, t0);
    tmax = std::min(tmax, t1);

    return true;
}

/// Spans of the line inside the boundary polygon of the face; false when it has none.
static bool clip_line_to_outline(
    const NurbsSurface& s,
    const std::array<double, 3>& anchor,
    const std::array<double, 3>& dir,
    std::vector<std::pair<double, double>>& spans
) {

    Plane frame;
    const Polyline outline = boundary_outline(s, frame);

    if (outline.point_count() == 0)
        return false;

    const Vector offset = Point(anchor[0], anchor[1], anchor[2]) - frame.origin();
    const Vector direction(dir[0], dir[1], dir[2]);
    const double ax = offset.dot(frame.x_axis());
    const double ay = offset.dot(frame.y_axis());
    const double dx = direction.dot(frame.x_axis());
    const double dy = direction.dot(frame.y_axis());
    const size_t n = outline.point_count();
    std::vector<double> ts;

    for (size_t i = 0; i < n; ++i) {
        const Point a = outline[i];
        const Point b = outline[(i + 1) % n];
        const double ex = b[0] - a[0];
        const double ey = b[1] - a[1];
        const double denom = dx * ey - dy * ex;

        if (std::abs(denom) < 1e-15)
            continue;

        const double wx = a[0] - ax;
        const double wy = a[1] - ay;
        const double along = (wx * dy - wy * dx) / denom;

        if (along >= -1e-12 && along <= 1.0 + 1e-12)
            ts.push_back((wx * ey - wy * ex) / denom);
    }

    std::sort(ts.begin(), ts.end());

    for (size_t i = 0; i + 1 < ts.size(); ++i) {
        const double mid = 0.5 * (ts[i] + ts[i + 1]);

        if (ts[i + 1] - ts[i] <= 1e-9 ||
            !outline.point_in_polygon_2d(Point(ax + mid * dx, ay + mid * dy, 0.0)))
            continue;

        if (!spans.empty() && ts[i] - spans.back().second <= 1e-9)
            spans.back().second = ts[i + 1];
        else
            spans.push_back({ts[i], ts[i + 1]});
    }

    return true;
}

/// Append where the line meets the four sides of a face; false when one is unresolved.
static bool side_cuts(
    const NurbsSurface& s,
    const NurbsCurve& line,
    double tolerance,
    std::vector<double>& cuts
) {

    for (int side = 0; side < 2; ++side) {
        const std::pair<double, double> across = s.domain(1 - side);

        for (double bound : {across.first, across.second}) {
            const curve_intersection::Result events = curve_intersection::intersect(
                line,
                s.iso_curve(side, bound),
                tolerance
            );

            if (!events.complete)
                return false;

            for (const curve_intersection::Hit& hit : events.points)
                cuts.push_back(hit.a);

            for (const curve_intersection::Overlap& overlap : events.overlaps) {
                cuts.push_back(overlap.a0);
                cuts.push_back(overlap.a1);
            }
        }
    }

    return true;
}

/// Parameter spans of the line inside a planar face with curved sides, ended on those sides.
static bool clip_line_to_curved_sides(
    const NurbsSurface& s,
    const std::array<double, 3>& anchor,
    const std::array<double, 3>& dir,
    std::vector<std::pair<double, double>>& spans
) {

    const double tolerance = 1e-9;
    const Point origin(anchor[0], anchor[1], anchor[2]);
    const Vector direction(dir[0], dir[1], dir[2]);
    double reach = 1.0;

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            reach = std::max(reach, 2.0 * s.get_cv(i, j).distance(origin));

    NurbsCurve line = NurbsCurve::create(
        false,
        1,
        {origin + direction * -reach, origin + direction * reach}
    );

    if (!line.set_domain(-reach, reach))
        return false;

    std::vector<double> cuts;

    if (!side_cuts(
        s,
        line,
        tolerance,
        cuts
    ))
        return false;

    std::sort(cuts.begin(), cuts.end());

    for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        if (cuts[i + 1] - cuts[i] <= tolerance)
            continue;

        const Point middle = origin + direction * (0.5 * (cuts[i] + cuts[i + 1]));
        const std::pair<double, double> uv = s.closest_parameters(middle);

        if (s.point_at(uv.first, uv.second).distance(middle) <= tolerance * 16.0)
            spans.push_back({cuts[i], cuts[i + 1]});
    }

    return true;
}

/// Parameter spans of the line inside the face; empty when it misses.
static bool clip_line_to_face_spans(
    const NurbsSurface& s,
    const std::array<double, 3>& anchor,
    const std::array<double, 3>& dir,
    std::vector<std::pair<double, double>>& spans,
    bool& empty
) {

    const FaceFrame f = face_frame(s);

    if (!is_parallelogram_face(s, f)) {
        if (s.degree(0) > 1 || s.degree(1) > 1)
            return clip_line_to_curved_sides(
                s,
                anchor,
                dir,
                spans
            );

        return clip_line_to_outline(
            s,
            anchor,
            dir,
            spans
        );
    }

    double tmin = -1e300;
    double tmax = 1e300;

    if (!clip_line_to_face(
        f,
        anchor,
        dir,
        tmin,
        tmax,
        empty
    ))
        return false;

    spans.push_back({tmin, tmax});

    return true;
}

/// Anchor and unit direction of the line of two planes; false when they are parallel.
static bool plane_plane_line(
    const RecogSurface& pa,
    const RecogSurface& pb,
    std::array<double, 3>& anchor,
    std::array<double, 3>& dir
) {

    std::array<double, 3> na = ssi_unit(pa.p2);
    std::array<double, 3> nb = ssi_unit(pb.p2);
    std::array<double, 3> v = ssi_cross(na, nb);
    double vl = std::sqrt(ssi_dot(v, v));

    if (vl < 1e-9)
        return false;

    double da = ssi_dot(na, pa.p1);
    double db = ssi_dot(nb, pb.p1);
    std::array<double, 3> nb_x_v = ssi_cross(nb, v);
    std::array<double, 3> v_x_na = ssi_cross(v, na);
    double inv = 1.0 / (vl * vl);

    for (int d = 0; d < 3; ++d) {
        anchor[d] = (da * nb_x_v[d] + db * v_x_na[d]) * inv;
        dir[d] = v[d] / vl;
    }

    return true;
}

/// Common parts of two lists of parameter spans.
static std::vector<std::pair<double, double>> common_spans(
    const std::vector<std::pair<double, double>>& spans_a,
    const std::vector<std::pair<double, double>>& spans_b
) {

    std::vector<std::pair<double, double>> common;

    for (const std::pair<double, double>& span_a : spans_a) {
        for (const std::pair<double, double>& span_b : spans_b) {
            const double tmin = std::max(span_a.first, span_b.first);
            const double tmax = std::min(span_a.second, span_b.second);

            if (tmax > tmin)
                common.push_back({tmin, tmax});
        }
    }

    return common;
}

/// Exact plane-plane line clipped to both finite faces.
static bool ssi_plane_plane(
    const NurbsSurface& sa,
    const RecogSurface& pa,
    const NurbsSurface& sb,
    const RecogSurface& pb,
    std::vector<NurbsCurve>& out,
    bool& empty
) {

    empty = false;
    std::array<double, 3> anchor;
    std::array<double, 3> dir;

    if (!plane_plane_line(
        pa,
        pb,
        anchor,
        dir
    ))
        return false;

    std::vector<std::pair<double, double>> spans_a;
    std::vector<std::pair<double, double>> spans_b;

    if (!clip_line_to_face_spans(
        sa,
        anchor,
        dir,
        spans_a,
        empty
    ))
        return false;

    if (!clip_line_to_face_spans(
        sb,
        anchor,
        dir,
        spans_b,
        empty
    ))
        return false;

    for (const std::pair<double, double>& span : common_spans(spans_a, spans_b)) {
        NurbsCurve c3 = axis_segment(
            anchor,
            dir,
            span.first,
            span.second
        );
        c3.set_domain(0.0, 1.0);
        out.push_back(c3);
    }

    empty = out.empty();

    return !empty;
}

/// Tri-state analytic result: not analytic, recognised empty, or curve triples.
struct AnalyticResult {
    enum {
        NOT_ANALYTIC,
        NO_HIT,
        HIT
    } status = NOT_ANALYTIC; // Whether both surfaces were recognized and whether they meet.
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>
        triples; // 3D curve with both pullbacks.
};

/// Angle shifted by whole turns to within half a turn of prev.
static double unwrap_angle(double a, double prev) {

    while (a - prev > std::numbers::pi)
        a -= 2.0 * std::numbers::pi;

    while (a - prev < -std::numbers::pi)
        a += 2.0 * std::numbers::pi;

    return a;
}

/// Angle shifted by whole turns into [-pi, pi].
static double wrap_angle(double a) {

    while (a > std::numbers::pi)
        a -= 2.0 * std::numbers::pi;

    while (a < -std::numbers::pi)
        a += 2.0 * std::numbers::pi;

    return a;
}

/// Angle shifted by whole turns into [lo - 1e-9, hi + 1e-9] when the range allows.
static double wrap_to_range(double a, double lo, double hi) {

    while (a < lo - 1e-9)
        a += 2.0 * std::numbers::pi;

    while (a > hi + 1e-9)
        a -= 2.0 * std::numbers::pi;

    return a;
}

/// Value shifted by whole periods to within half a period of prev.
static double unwrap_period(double x, double prev, double period) {

    while (x - prev > period * 0.5)
        x -= period;

    while (x - prev < -period * 0.5)
        x += period;

    return x;
}

/// Index of the period cell of x counted from x0.
static int period_index(double x, double x0, double period) {
    return (int)std::floor((x - x0) / period + 1e-9);
}

/// Height of p along the unit axis through origin.
static double axis_height(
    const Point& p,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& axis
) {

    std::array<double, 3> r{p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]};

    return ssi_dot(r, axis);
}

/// Squared distance of p from the unit axis through origin.
static double axis_radial_sq(
    const Point& p,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& axis
) {

    std::array<double, 3> r{p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]};
    double h = ssi_dot(r, axis);
    double px = r[0] - h * axis[0];
    double py = r[1] - h * axis[1];
    double pz = r[2] - h * axis[2];

    return px * px + py * py + pz * pz;
}

/// Distance between the curve's end points.
static double curve_gap(const NurbsCurve& c) {

    const std::pair<double, double> domain = c.domain();

    return c.point_at(domain.first).distance(c.point_at(domain.second));
}

/// Constant-v UV line from u0 to u1.
static NurbsCurve iso_v_line(double u0, double u1, double vc) {
    return NurbsCurve::create(false, 1, {Point(u0, vc, 0.0), Point(u1, vc, 0.0)});
}

/// Height range and mean of 33 curve samples along the unit axis through origin.
static void curve_height_stats(
    const NurbsCurve& c3d,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& axis,
    double& hmin,
    double& hmax,
    double& hmean
) {

    const std::pair<double, double> domain = c3d.domain();
    const double t0 = domain.first;
    const double t1 = domain.second;
    const int ns = 33;
    double hsum = 0;
    hmin = 1e300;
    hmax = -1e300;

    for (int i = 0; i < ns; ++i) {
        double h = axis_height(c3d.point_at(t0 + (t1 - t0) * i / 32), origin, axis);
        hmin = std::min(hmin, h);
        hmax = std::max(hmax, h);
        hsum += h;
    }

    hmean = hsum / ns;
}

/// v on the line u = um where the axial height reaches hc, by bisection; false when hc is outside.
static bool bisect_height_v(
    const NurbsSurface& srf,
    double um,
    double v0,
    double v1,
    double hc,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& axis,
    double& vc
) {

    double va = v0;
    double vb = v1;
    double ha = axis_height(srf.point_at(um, va), origin, axis);
    double hb = axis_height(srf.point_at(um, vb), origin, axis);

    if ((hc - ha) * (hc - hb) > 0)
        return false;

    for (int it = 0; it < 60; ++it) {
        double vm = 0.5 * (va + vb);
        double hm = axis_height(srf.point_at(um, vm), origin, axis);

        if ((hm - hc) * (ha - hc) <= 0) {
            vb = vm;
        } else {
            va = vm;
            ha = hm;
        }
    }

    vc = 0.5 * (va + vb);

    return true;
}

/// Whether the surface is one non-rational bilinear patch.
static bool is_bilinear_patch(const NurbsSurface& srf) {
    return srf.degree(0) == 1 && srf.degree(1) == 1 && srf.cv_count(0) == 2 &&
        srf.cv_count(1) == 2 && !srf.is_rational();
}

/// Real roots of a v^2 + b v + c, a rounded-off leading term taken as zero; gives their number.
static int quadratic_roots(
    double a,
    double b,
    double c,
    std::array<double, 2>& roots
) {

    const double scale = std::max({std::abs(a), std::abs(b), std::abs(c)});
    int count = 0;

    if (std::abs(a) <= 1e-14 * scale) {
        if (std::abs(b) > 1e-14 * scale)
            roots[count++] = -c / b;

        return count;
    }

    const double disc = b * b - 4 * a * c;

    if (!(disc >= 0))
        return count;

    const double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
    roots[count++] = q / a;

    if (q != 0)
        roots[count++] = c / q;

    return count;
}

/// Parameters of p on a planar bilinear patch, continued past its edges; false where it collapses.
static bool bilinear_plane_inverse(
    const NurbsSurface& srf,
    const Point& p,
    double tol,
    Point& uv
) {

    const Point p00 = srf.get_cv(0, 0);
    const Vector e = srf.get_cv(1, 0) - p00;
    const Vector f = srf.get_cv(0, 1) - p00;
    const Vector g = (srf.get_cv(1, 1) - srf.get_cv(0, 1)) - e;
    const Vector h = p - p00;
    Vector n = (srf.get_cv(1, 1) - p00).cross(srf.get_cv(0, 1) - srf.get_cv(1, 0));

    if (!n.normalize_self())
        return false;

    const double a = -f.cross(g).dot(n);
    const double b = h.cross(g).dot(n) - f.cross(e).dot(n);
    std::array<double, 2> roots{};
    const int count = quadratic_roots(
        a,
        b,
        h.cross(e).dot(n),
        roots
    );
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    double best = std::numeric_limits<double>::infinity();

    for (int k = 0; k < count; ++k) {
        const double v = roots[k];
        const Vector d = e + g * v;
        const Vector r = h - f * v;
        const double dd = d.dot(d);

        if (!std::isfinite(v) || dd <= 1e-20 * (e.dot(e) + f.dot(f)))
            continue;

        const double u = r.dot(d) / dd;
        const Point q = p00 + e * u + f * v + g * (u * v);

        if (q.distance(p) > tol)
            continue;

        const double outside = std::max({-u, u - 1, -v, v - 1, 0.0});

        if (outside < best) {
            best = outside;
            uv = Point(
                du.first + u * (du.second - du.first),
                dv.first + v * (dv.second - dv.first),
                0.0
            );
        }
    }

    return std::isfinite(best);
}

/// Parameters of p on a planar face; false when p lies further than tol from it.
static bool plane_face_inverse(
    const NurbsSurface& srf,
    const Point& p,
    double tol,
    Point& uv
) {

    if (is_bilinear_patch(srf))
        return bilinear_plane_inverse(
            srf,
            p,
            tol,
            uv
        );

    const std::tuple<double, double, double> closest = Closest::surface_point(
        srf,
        p,
        0.0,
        0.0,
        0.0,
        0.0
    );

    if (std::get<2>(closest) > tol)
        return false;

    uv = Point(std::get<0>(closest), std::get<1>(closest), 0.0);

    return true;
}

/// Pcurve through 65 inverted points at their world parameters, invalid off the face.
static NurbsCurve inverted_plane_pcurve(
    const NurbsSurface& srf,
    const FaceFrame& f,
    const NurbsCurve& c3d
) {

    const std::pair<double, double> domain = c3d.domain();
    const double tol = 1e-6 * std::sqrt(f.exx + f.eyy);
    std::vector<Point> uvs;

    for (int i = 0; i <= 64; ++i) {
        Point uv;

        if (!plane_face_inverse(
            srf,
            c3d.point_at(domain.first + (domain.second - domain.first) * i / 64.0),
            tol,
            uv
        ))
            return NurbsCurve();

        uvs.push_back(uv);
    }

    NurbsCurve pc(
        3,
        false,
        2,
        static_cast<int>(uvs.size())
    );

    for (size_t i = 0; i < uvs.size(); ++i) {
        pc.m_nurbsknot[i] = domain.first + (domain.second - domain.first) * i / 64.0;

        if (!pc.set_cv(static_cast<int>(i), uvs[i]))
            return {};
    }

    if (!pc.is_valid())
        return {};

    return pc;
}

/// Triangle a planar bilinear patch with one collapsed edge covers.
struct PatchTriangle {
    Point base_a; // First end of the base.
    Point base_b; // Second end of the base.
    Point apex; // Collapsed edge.
    bool along_u; // Whether the base runs in u.
    bool flipped; // Whether the apex lies at the start of its parameter.
};

/// Triangle of a bilinear patch with one collapsed edge; false when no edge collapses.
static bool patch_triangle(const NurbsSurface& srf, double same, PatchTriangle& triangle) {

    const Point p00 = srf.get_cv(0, 0);
    const Point p10 = srf.get_cv(1, 0);
    const Point p01 = srf.get_cv(0, 1);
    const Point p11 = srf.get_cv(1, 1);

    if (p01.distance(p11) <= same)
        triangle = {p00, p10, p01, true, false};
    else if (p00.distance(p10) <= same)
        triangle = {p01, p11, p00, true, true};
    else if (p10.distance(p11) <= same)
        triangle = {p00, p01, p10, false, false};
    else if (p00.distance(p01) <= same)
        triangle = {p10, p11, p00, false, true};
    else
        return false;

    return true;
}

/// Homogeneous barycentric curve (b, c, w) of c3d in the triangle of a patch; false on none.
static bool triangle_barycentric_curve(
    const NurbsSurface& srf,
    const NurbsCurve& c3d,
    NurbsCurve& bary,
    PatchTriangle& triangle
) {

    if (!is_bilinear_patch(srf))
        return false;

    const double size = srf.get_cv(0, 0).distance(srf.get_cv(1, 1)) +
        srf.get_cv(1, 0).distance(srf.get_cv(0, 1));

    if (!patch_triangle(srf, 1e-14 * size, triangle))
        return false;

    const Point& base = triangle.base_a;
    const Vector eb = triangle.base_b - base;
    const Vector ec = triangle.apex - base;
    const double bb = eb.dot(eb);
    const double bc = eb.dot(ec);
    const double cc = ec.dot(ec);
    const double det = bb * cc - bc * bc;

    if (!(det > 1e-24 * size * size * size * size))
        return false;

    bary = NurbsCurve(
        3,
        false,
        c3d.order(),
        c3d.cv_count()
    );
    bary.m_nurbsknot = c3d.m_nurbsknot;

    for (int i = 0; i < c3d.cv_count(); ++i) {
        double x;
        double y;
        double z;
        double w;

        if (!c3d.get_cv_4d(
            i,
            x,
            y,
            z,
            w
        ))
            return false;

        const Vector r(x - w * base[0], y - w * base[1], z - w * base[2]);
        const double rb = r.dot(eb);
        const double rc = r.dot(ec);

        if (!bary.set_cv(i, Point((cc * rb - bc * rc) / det, (bb * rc - bc * rb) / det, w)))
            return false;
    }

    return true;
}

/// Parameter between lo and hi where coordinate c of the region changes sign, by bisection.
template <class Region>
static double sign_change(
    const Region& region,
    size_t c,
    double lo,
    double hi
) {

    const bool negative = region.coordinates(lo)[c] < 0;

    for (int step = 0; step < 80 && std::nextafter(lo, hi) < hi; ++step) {
        const double m = std::midpoint(lo, hi);

        if ((region.coordinates(m)[c] < 0) == negative)
            lo = m;
        else
            hi = m;
    }

    return std::midpoint(lo, hi);
}

/// Whether some coordinate of the region is negative at t.
template <class Region>
static bool any_negative(const Region& region, double t) {

    for (const double x : region.coordinates(t))
        if (x < 0)
            return true;

    return false;
}

/// Ends of c3d and its parameters where a region coordinate changes sign between samples.
template <class Region>
static std::vector<double> region_cuts(const NurbsCurve& c3d, const Region& region) {

    const std::vector<double> spans = c3d.get_span_vector();
    std::vector<double> cuts{spans.front(), spans.back()};

    for (size_t k = 0; k + 1 < spans.size(); ++k) {
        for (int i = 0; i < 64; ++i) {
            const double lo = std::lerp(spans[k], spans[k + 1], i / 64.0);
            const double hi = std::lerp(spans[k], spans[k + 1], (i + 1) / 64.0);
            const std::array<double, Region::sides> a = region.coordinates(lo);
            const std::array<double, Region::sides> b = region.coordinates(hi);

            for (size_t c = 0; c < Region::sides; ++c)
                if ((a[c] < 0 && b[c] > 0) || (a[c] > 0 && b[c] < 0))
                    cuts.push_back(sign_change(
                        region,
                        c,
                        lo,
                        hi
                    ));
        }
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    return cuts;
}

/// Parameter ranges of c3d where every coordinate is positive or nothing proves it outside.
template <class Region>
static std::vector<std::pair<double, double>> positive_ranges(
    const NurbsCurve& c3d,
    const Region& region
) {

    const std::vector<double> cuts = region_cuts(c3d, region);
    std::vector<std::pair<double, double>> ranges;

    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        if (any_negative(region, std::midpoint(cuts[k], cuts[k + 1])) &&
            region.outside(cuts[k], cuts[k + 1]))
            continue;

        if (!ranges.empty() && ranges.back().second == cuts[k])
            ranges.back().second = cuts[k + 1];
        else
            ranges.push_back({cuts[k], cuts[k + 1]});
    }

    return ranges;
}

/// Side coordinates of a barycentric curve in a triangle a thousandth wider than its patch.
struct TriangleRegion {
    static constexpr size_t sides = 3; // Number of side coordinates.
    const NurbsCurve& bary; // Homogeneous barycentric curve.

    /// Homogeneous side coordinates at t, positive inside.
    std::array<double, 3> coordinates(double t) const;

    /// Every range with a negative coordinate is outside.
    bool outside(double, double) const;
};

std::array<double, 3> TriangleRegion::coordinates(double t) const {

    const double margin = 1e-3;
    const Point h = bary.point_at(t);
    const double rest = h[2] - h[1];

    return {rest - h[0] + margin * rest, h[0] + margin * rest, h[1] + margin * h[2]};
}

bool TriangleRegion::outside(double, double) const {
    return true;
}

/// Parameter ranges of c3d inside the triangle of a patch; false when it is no triangle.
static bool triangle_clip_ranges(
    const NurbsSurface& srf,
    const NurbsCurve& c3d,
    std::vector<std::pair<double, double>>& ranges
) {

    NurbsCurve bary;
    PatchTriangle triangle;

    if (!triangle_barycentric_curve(
        srf,
        c3d,
        bary,
        triangle
    ))
        return false;

    ranges = positive_ranges(c3d, TriangleRegion{bary});

    return true;
}

/// Side coordinates of a curve in a parallelogram a thousandth wider than its face.
struct ParallelogramRegion {
    static constexpr size_t sides = 4; // Number of side coordinates.
    const FaceFrame& frame; // Corner frame of the face.
    const NurbsCurve& curve; // Curve in the plane of the face.

    /// Fractions of p along the two sides of the face.
    std::array<double, 2> fraction(const Point& p) const;

    /// Side coordinates at t, positive inside.
    std::array<double, 4> coordinates(double t) const;

    /// Whether the control points of a range all lie past one side.
    bool outside(double lo, double hi) const;
};

std::array<double, 2> ParallelogramRegion::fraction(const Point& p) const {

    std::array<double, 2> ab;
    frame.fraction(
        std::array<double, 3>{p[0] - frame.o[0], p[1] - frame.o[1], p[2] - frame.o[2]},
        ab[0],
        ab[1]
    );

    return ab;
}

std::array<double, 4> ParallelogramRegion::coordinates(double t) const {

    const double margin = 1e-3;
    const std::array<double, 2> ab = fraction(curve.point_at(t));

    return {ab[0] + margin, 1 + margin - ab[0], ab[1] + margin, 1 + margin - ab[1]};
}

bool ParallelogramRegion::outside(double lo, double hi) const {

    NurbsCurve piece = curve;

    if (!piece.trim(lo, hi))
        return false;

    std::array<int, 4> past{};

    for (int i = 0; i < piece.cv_count(); ++i) {
        if (piece.is_rational() && !(piece.weight(i) > 0))
            return false;

        const std::array<double, 2> ab = fraction(piece.get_cv(i));
        past[0] += ab[0] < 0;
        past[1] += ab[0] > 1;
        past[2] += ab[1] < 0;
        past[3] += ab[1] > 1;
    }

    return std::find(past.begin(), past.end(), piece.cv_count()) != past.end();
}

/// Parameter ranges of a curved c3d inside a parallelogram patch; false when either is not one.
static bool parallelogram_clip_ranges(
    const NurbsSurface& srf,
    const NurbsCurve& c3d,
    std::vector<std::pair<double, double>>& ranges
) {

    if (c3d.degree() < 2 || !is_bilinear_patch(srf))
        return false;

    const FaceFrame f = face_frame(srf);

    if (!is_parallelogram_face(srf, f) || std::abs(f.det) < 1e-18)
        return false;

    ranges = positive_ranges(c3d, ParallelogramRegion{f, c3d});

    return true;
}

/// Pieces of c3d inside a triangle or parallelogram patch, c3d itself on any other patch.
static std::vector<NurbsCurve> clip_curve_to_patch(const NurbsSurface& srf, const NurbsCurve& c3d) {

    std::vector<std::pair<double, double>> ranges;

    if (!(triangle_clip_ranges(srf, c3d, ranges) || parallelogram_clip_ranges(srf, c3d, ranges)) ||
        (ranges.size() == 1 && ranges[0] == c3d.domain()))
        return {c3d};

    std::vector<NurbsCurve> pieces;

    for (const std::pair<double, double>& range : ranges) {
        NurbsCurve piece = c3d;

        if (piece.trim(range.first, range.second))
            pieces.push_back(std::move(piece));
    }

    return pieces;
}

/// Binomial coefficients of a degree.
static std::vector<double> binomial_row(int degree) {

    std::vector<double> binomial(degree + 1, 1.0);

    for (int k = 1; k <= degree; ++k)
        binomial[k] = binomial[k - 1] * (degree - k + 1) / k;

    return binomial;
}

/// Bernstein interpolation rows of the three pcurve products at uniform nodes of a span.
static std::vector<std::array<double, 16>> triangle_product_rows(
    const NurbsCurve& bary,
    bool flipped,
    int product,
    double first,
    double last
) {

    const int nodes = product + 1;
    const std::vector<double> binomial = binomial_row(product);
    std::vector<std::array<double, 16>> rows(nodes);

    for (int i = 0; i < nodes; ++i) {
        const double s = static_cast<double>(i) / product;
        const Point h = bary.point_at(std::lerp(first, last, s));
        const double w = h[2];
        const double rest = w - h[1];

        for (int j = 0; j < nodes; ++j)
            rows[i][j] = binomial[j] * std::pow(s, j) * std::pow(1 - s, product - j);

        rows[i][nodes] = h[0] * w;
        rows[i][nodes + 1] = h[1] * rest;

        if (flipped)
            rows[i][nodes + 1] = rest * rest;

        rows[i][nodes + 2] = w * rest;
    }

    return rows;
}

/// Reduce the rows to a diagonal with three right-hand sides; false when singular.
static bool reduce_product_rows(std::vector<std::array<double, 16>>& rows) {

    const int nodes = static_cast<int>(rows.size());

    for (int col = 0; col < nodes; ++col) {
        int pivot = col;

        for (int i = col + 1; i < nodes; ++i)
            if (std::abs(rows[i][col]) > std::abs(rows[pivot][col]))
                pivot = i;

        if (rows[pivot][col] == 0)
            return false;

        std::swap(rows[col], rows[pivot]);

        for (int i = 0; i < nodes; ++i) {
            if (i == col)
                continue;

            const double factor = rows[i][col] / rows[col][col];

            for (int j = col; j < nodes + 3; ++j)
                rows[i][j] -= factor * rows[col][j];
        }
    }

    return true;
}

/// Set the control points of one span of a triangle pcurve; false on a bad weight.
static bool set_triangle_span(
    const NurbsSurface& srf,
    const std::vector<std::array<double, 16>>& rows,
    bool along_u,
    int start,
    NurbsCurve& pc
) {

    const int nodes = static_cast<int>(rows.size());
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);

    for (int j = std::min(start, 1); j < nodes; ++j) {
        double u = rows[j][nodes] / rows[j][j];
        double v = rows[j][nodes + 1] / rows[j][j];
        const double weight = rows[j][nodes + 2] / rows[j][j];

        if (!(weight > 0) || !std::isfinite(u) || !std::isfinite(v))
            return false;

        if (!along_u)
            std::swap(u, v);

        const double x = du.first * weight + (du.second - du.first) * u;
        const double y = dv.first * weight + (dv.second - dv.first) * v;

        if (!pc.set_cv_4d(
            start + j,
            x,
            y,
            0.0,
            weight
        ))
            return false;
    }

    return true;
}

/// Exact rational pcurve of twice the degree on a triangle patch, invalid when the patch is none.
static NurbsCurve triangle_plane_pcurve(const NurbsSurface& srf, const NurbsCurve& c3d) {

    NurbsCurve bary;
    PatchTriangle triangle;

    if (!triangle_barycentric_curve(
        srf,
        c3d,
        bary,
        triangle
    ))
        return NurbsCurve();

    const std::vector<double> spans = c3d.get_span_vector();
    const int product = 2 * (c3d.order() - 1);

    if (spans.size() < 2 || product < 2 || product > 12)
        return NurbsCurve();

    const int pieces = static_cast<int>(spans.size()) - 1;
    NurbsCurve pc(
        3,
        true,
        product + 1,
        pieces * product + 1
    );
    pc.m_nurbsknot.clear();

    for (int k = 0; k < pieces; ++k) {
        std::vector<std::array<double, 16>> rows = triangle_product_rows(
            bary,
            triangle.flipped,
            product,
            spans[k],
            spans[k + 1]
        );

        if (!reduce_product_rows(rows) ||
            !set_triangle_span(
                srf,
                rows,
                triangle.along_u,
                k * product,
                pc
            ))
            return NurbsCurve();

        pc.m_nurbsknot.insert(pc.m_nurbsknot.end(), product, spans[k]);
    }

    pc.m_nurbsknot.insert(pc.m_nurbsknot.end(), product, spans.back());

    if (!pc.is_valid())
        return NurbsCurve();

    return pc;
}

/// Plane pcurve: inverted points on a general face, control points mapped on a parallelogram.
static NurbsCurve plane_pcurve(const NurbsSurface& srf, const NurbsCurve& c3d) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    FaceFrame f = face_frame(srf);

    if (!is_parallelogram_face(srf, f)) {
        NurbsCurve triangle = triangle_plane_pcurve(srf, c3d);

        if (triangle.is_valid())
            return triangle;

        NurbsCurve inverted = inverted_plane_pcurve(srf, f, c3d);

        if (inverted.is_valid())
            return inverted;
    }

    if (std::abs(f.det) < 1e-18)
        return NurbsCurve();

    NurbsCurve pc = c3d;

    for (int i = 0; i < c3d.cv_count(); ++i) {
        Point cv = c3d.get_cv(i);
        double a;
        double b;
        f.fraction(std::array<double, 3>{cv[0] - f.o[0], cv[1] - f.o[1], cv[2] - f.o[2]}, a, b);
        double u = u0 + a * (u1 - u0);
        double v = v0 + b * (v1 - v0);

        if (c3d.is_rational()) {
            double w = c3d.weight(i);
            pc.set_cv_4d(
                i,
                u * w,
                v * w,
                0.0,
                w
            );
        } else {
            pc.set_cv(i, Point(u, v, 0.0));
        }
    }

    return pc;
}

/// Cylinder pcurve of a circle perpendicular to the axis: a constant-v line.
static NurbsCurve cylinder_pcurve(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    std::array<double, 3> ax = recog.p2;

    if (!normalize_axis(ax))
        return NurbsCurve();

    double um = 0.5 * (u0 + u1);
    double h0 = axis_height(srf.point_at(um, v0), recog.p1, ax);
    double h1 = axis_height(srf.point_at(um, v1), recog.p1, ax);

    if (std::abs(h1 - h0) < 1e-12)
        return NurbsCurve();

    double hmin;
    double hmax;
    double hc;
    curve_height_stats(
        c3d,
        recog.p1,
        ax,
        hmin,
        hmax,
        hc
    );

    if (hmax - hmin > 1e-5 * std::abs(h1 - h0))
        return NurbsCurve();

    if (curve_gap(c3d) > 1e-6 * (std::abs(h1 - h0) + 1.0))
        return NurbsCurve();

    double vc = v0 + (hc - h0) / (h1 - h0) * (v1 - v0);

    if (vc < std::min(v0, v1) - 1e-9 || vc > std::max(v0, v1) + 1e-9)
        return NurbsCurve();

    return iso_v_line(u0, u1, vc);
}

/// Sphere pcurve of a latitude circle: a constant-v line.
static NurbsCurve sphere_pcurve(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    double um = 0.5 * (u0 + u1);
    Point sp = srf.point_at(um, v0);
    Point np = srf.point_at(um, v1);
    std::array<double, 3> ax{np[0] - sp[0], np[1] - sp[1], np[2] - sp[2]};

    if (!normalize_axis(ax))
        return NurbsCurve();

    double hmin;
    double hmax;
    double hc;
    curve_height_stats(
        c3d,
        recog.p1,
        ax,
        hmin,
        hmax,
        hc
    );

    if (hmax - hmin > recog.r * 1e-4)
        return NurbsCurve();

    if (curve_gap(c3d) > recog.r * 1e-3)
        return NurbsCurve();

    double vc;

    if (!bisect_height_v(
        srf,
        um,
        v0,
        v1,
        hc,
        recog.p1,
        ax,
        vc
    ))
        return NurbsCurve();

    return iso_v_line(u0, u1, vc);
}

/// Cone pcurve of a circle perpendicular to the axis: a constant-v line.
static NurbsCurve cone_pcurve(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    std::array<double, 3> ax = recog.p2;

    if (!normalize_axis(ax))
        return NurbsCurve();

    const std::pair<double, double> domain = c3d.domain();
    const double t0 = domain.first;
    const double t1 = domain.second;
    double clen = c3d.point_at(t0).distance(c3d.point_at(0.5 * (t0 + t1)));
    double hscale = std::max(clen, 1e-9);
    double hmin;
    double hmax;
    double hc;
    curve_height_stats(
        c3d,
        recog.p1,
        ax,
        hmin,
        hmax,
        hc
    );

    if (hmax - hmin > hscale * 1e-4)
        return NurbsCurve();

    if (curve_gap(c3d) > hscale * 1e-3)
        return NurbsCurve();

    double vc;

    if (!bisect_height_v(
        srf,
        0.5 * (u0 + u1),
        v0,
        v1,
        hc,
        recog.p1,
        ax,
        vc
    ))
        return NurbsCurve();

    return iso_v_line(u0, u1, vc);
}

/// Tube angle of p about the circle of radius rmaj around the unit axis w through center.
static double torus_minor_angle(
    const Point& p,
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double rmaj
) {

    std::array<double, 3> d{p[0] - center[0], p[1] - center[1], p[2] - center[2]};
    double z = ssi_dot(d, w);
    double hx = d[0] - z * w[0];
    double hy = d[1] - z * w[1];
    double hz = d[2] - z * w[2];
    double rho = std::sqrt(hx * hx + hy * hy + hz * hz);

    return std::atan2(z, rho - rmaj);
}

/// Range and mean of the unwrapped tube angle over 33 curve samples.
static void torus_angle_stats(
    const NurbsCurve& c3d,
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double rmaj,
    double& amin,
    double& amax,
    double& amean
) {

    const std::pair<double, double> domain = c3d.domain();
    const double t0 = domain.first;
    const double t1 = domain.second;
    const int ns = 33;
    double aprev = 0.0;
    double asum = 0.0;
    amin = 1e300;
    amax = -1e300;

    for (int i = 0; i < ns; ++i) {
        double a = torus_minor_angle(
            c3d.point_at(t0 + (t1 - t0) * i / 32),
            center,
            w,
            rmaj
        );

        if (i > 0)
            a = unwrap_angle(a, aprev);

        aprev = a;
        amin = std::min(amin, a);
        amax = std::max(amax, a);
        asum += a;
    }

    amean = asum / ns;
}

/// Unwrapped tube angle at 257 samples of the line u = um.
static void torus_angle_table(
    const NurbsSurface& srf,
    double um,
    double v0,
    double v1,
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double rmaj,
    std::vector<double>& tv,
    std::vector<double>& ta
) {

    const int nv = 256;
    tv.assign(nv + 1, 0.0);
    ta.assign(nv + 1, 0.0);
    double ap = 0.0;

    for (int k = 0; k <= nv; ++k) {
        double v = v0 + (v1 - v0) * k / nv;
        double a = torus_minor_angle(
            srf.point_at(um, v),
            center,
            w,
            rmaj
        );

        if (k > 0)
            a = unwrap_angle(a, ap);

        ap = a;
        tv[k] = v;
        ta[k] = a;
    }
}

/// Interpolated x in a table where the tabulated y, rising or falling, reaches y.
static double table_parameter(
    const std::vector<double>& xs,
    const std::vector<double>& ys,
    double y
) {

    const bool incr = ys.back() >= ys.front();
    int lo = 0;
    int hi = (int)ys.size() - 1;

    while (hi - lo > 1) {
        const int mid = (lo + hi) / 2;

        if ((incr && ys[mid] < y) || (!incr && ys[mid] > y))
            lo = mid;
        else
            hi = mid;
    }

    const double denom = ys[hi] - ys[lo];
    double f = 0.0;

    if (std::abs(denom) > 1e-15)
        f = (y - ys[lo]) / denom;

    return xs[lo] + (xs[hi] - xs[lo]) * f;
}

/// The x where the tabulated angle reaches y, y first shifted by whole turns into the table.
static double inverse_table(
    const std::vector<double>& xs,
    const std::vector<double>& ys,
    double y
) {
    return table_parameter(
        xs,
        ys,
        wrap_to_range(y, std::min(ys.front(), ys.back()), std::max(ys.front(), ys.back()))
    );
}

/// Newton-refine v on the line u = um so the tube angle reaches a_target.
static double torus_refine_v(
    const NurbsSurface& srf,
    double um,
    double vc,
    double a_target,
    double v0,
    double v1,
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double rmaj
) {

    const double dv = (v1 - v0) * 1e-7;
    const double vlo = std::min(v0, v1);
    const double vhi = std::max(v0, v1);

    for (int np = 0; np < 3; ++np) {
        double g0 = wrap_angle(
            torus_minor_angle(
                srf.point_at(um, std::min(std::max(vc, vlo), vhi)),
                center,
                w,
                rmaj
            ) -
                a_target
        );
        double vd = std::min(vc + dv, vhi);
        double g1 = wrap_angle(
            torus_minor_angle(
                srf.point_at(um, std::min(std::max(vd, vlo), vhi)),
                center,
                w,
                rmaj
            ) -
                a_target
        );
        double dg = (g1 - g0) / dv;

        if (std::abs(dg) < 1e-12)
            break;

        double vn = std::min(std::max(vc - g0 / dg, vlo), vhi);

        if (std::abs(vn - vc) <= 1e-15 * std::max(1.0, std::abs(vc))) {
            vc = vn;
            break;
        }

        vc = vn;
    }

    return vc;
}

/// v on the line u = um of a torus where its tube angle reaches a_target; false outside the domain.
static bool torus_angle_v(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const std::array<double, 3>& w,
    double um,
    double a_target,
    double& vc
) {

    const UvDomain d = uv_domain(srf);
    std::vector<double> tv;
    std::vector<double> ta;
    torus_angle_table(
        srf,
        um,
        d.v0,
        d.v1,
        recog.p1,
        w,
        recog.r,
        tv,
        ta
    );
    const double alo = std::min(ta.front(), ta.back());
    const double ahi = std::max(ta.front(), ta.back());
    a_target = wrap_to_range(a_target, alo, ahi);

    if (a_target < alo - 1e-9 || a_target > ahi + 1e-9)
        return false;

    vc = torus_refine_v(
        srf,
        um,
        inverse_table(tv, ta, a_target),
        a_target,
        d.v0,
        d.v1,
        recog.p1,
        w,
        recog.r
    );

    return true;
}

/// Torus pcurve of a circle of constant tube angle: a constant-v line.
static NurbsCurve torus_pcurve(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    std::array<double, 3> w = recog.p2;

    if (!normalize_axis(w))
        return NurbsCurve();

    if (recog.r2 < 1e-12 || recog.r <= recog.r2)
        return NurbsCurve();

    double amin;
    double amax;
    double a_target;
    torus_angle_stats(
        c3d,
        recog.p1,
        w,
        recog.r,
        amin,
        amax,
        a_target
    );

    if (amax - amin > 1e-4)
        return NurbsCurve();

    if (curve_gap(c3d) > recog.r2 * 1e-3)
        return NurbsCurve();

    const UvDomain d = uv_domain(srf);
    double vc;

    if (!torus_angle_v(
        srf,
        recog,
        w,
        0.5 * (d.u0 + d.u1),
        a_target,
        vc
    ))
        return NurbsCurve();

    return iso_v_line(d.u0, d.u1, vc);
}

/// Analytic pcurve of an exact 3D intersection conic on a recognized quadric surface.
static NurbsCurve analytic_pcurve(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    if (recog.kind == RecogSurface::PLANE)
        return plane_pcurve(srf, c3d);

    if (recog.kind == RecogSurface::CYLINDER)
        return cylinder_pcurve(srf, recog, c3d);

    if (recog.kind == RecogSurface::SPHERE)
        return sphere_pcurve(srf, recog, c3d);

    if (recog.kind == RecogSurface::CONE)
        return cone_pcurve(srf, recog, c3d);

    if (recog.kind == RecogSurface::TORUS)
        return torus_pcurve(srf, recog, c3d);

    return NurbsCurve();
}

/// Orthonormal frame about a surface axis.
struct AxisFrame {
    std::array<double, 3> o; // Origin on the axis.
    std::array<double, 3> x; // First radial direction.
    std::array<double, 3> y; // Second radial direction.
    std::array<double, 3> z; // Unit axis.
};

/// Frame about the unit axis z through origin with x towards p; false when p lies on the axis.
static bool axis_frame(
    const std::array<double, 3>& origin,
    const std::array<double, 3>& z,
    const Point& p,
    AxisFrame& f
) {

    std::array<double, 3> r{p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]};
    double h = ssi_dot(r, z);
    std::array<double, 3> x{r[0] - h * z[0], r[1] - h * z[1], r[2] - h * z[2]};

    if (!normalize_axis(x))
        return false;

    f.o = origin;
    f.x = x;
    f.y = ssi_cross(z, x);
    f.z = z;

    return true;
}

/// Longitude of q about the frame axis.
static double frame_longitude(const AxisFrame& f, const Point& q) {

    std::array<double, 3> r{q[0] - f.o[0], q[1] - f.o[1], q[2] - f.o[2]};

    return std::atan2(ssi_dot(r, f.y), ssi_dot(r, f.x));
}

/// Torus tube angle of q for major radius rmaj and minor radius rmin.
static double frame_tube_angle(
    const AxisFrame& f,
    double rmaj,
    double rmin,
    const Point& q
) {

    double rho = std::sqrt(axis_radial_sq(q, f.o, f.z));

    return std::atan2(axis_height(q, f.o, f.z) / rmin, (rho - rmaj) / rmin);
}

/// Angle of surface points along one parameter line: longitude, or the torus tube angle.
struct AngleProbe {
    const NurbsSurface& srf; // Sampled surface.
    AxisFrame frame{}; // Frame about the surface axis.
    double fixed; // The parameter held fixed.
    bool x_is_u; // Whether the free parameter is u.
    bool tube; // Tube angle instead of longitude.
    double rmaj; // Torus major radius.
    double rmin; // Torus minor radius.

    /// Surface point at free parameter x.
    Point point(double x) const {

        if (x_is_u)
            return Point(srf.point(x, fixed));

        return Point(srf.point(fixed, x));
    }

    /// Angle at free parameter x.
    double angle(double x) const {

        Point q = point(x);

        if (tube)
            return frame_tube_angle(
                frame,
                rmaj,
                rmin,
                q
            );

        return frame_longitude(frame, q);
    }
};

/// Tabulated angle along one parameter line.
struct AngleMap {
    AngleProbe probe; // Angle along the parameter line.
    double lo; // Parameter start.
    double hi; // Parameter end.
    std::vector<double> xs; // Tabulated parameters.
    std::vector<double> ys; // Unwrapped angles at xs.
};

/// Tabulate 129 unwrapped angles of the probe over [lo, hi].
static AngleMap angle_map(const AngleProbe& probe, double lo, double hi) {

    const int nt = 128;
    const double range = hi - lo;
    AngleMap m{probe, lo, hi, std::vector<double>(nt + 1), std::vector<double>(nt + 1)};

    for (int k = 0; k <= nt; ++k) {
        double x = lo + range * k / nt;
        double y = probe.angle(x);

        if (k > 0)
            y = unwrap_angle(y, m.ys[k - 1]);

        m.xs[k] = x;
        m.ys[k] = y;
    }

    return m;
}

/// Two Newton steps moving x in [lo, hi] until the probe angle reaches y.
static double polish_angle(
    const AngleProbe& probe,
    double x,
    double y,
    double lo,
    double hi
) {

    const double dx = (hi - lo) * 1e-7;

    for (int np = 0; np < 2; ++np) {
        double xc = std::min(std::max(x, lo), hi);
        double g0 = wrap_angle(probe.angle(xc) - y);
        double g1 = wrap_angle(probe.angle(std::min(xc + dx, hi)) - y);
        double dg = (g1 - g0) / dx;

        if (std::abs(dg) < 1e-12)
            break;

        x = std::min(std::max(xc - g0 / dg, lo), hi);
    }

    return x;
}

/// Parameter where the tabulated angle reaches y, Newton-polished.
static double map_parameter(const AngleMap& m, double y) {
    return polish_angle(
        m.probe,
        inverse_table(m.xs, m.ys, y),
        y,
        m.lo,
        m.hi
    );
}

/// Height along the frame axis at 129 samples of the line u = um.
static void height_table(
    const NurbsSurface& srf,
    const AxisFrame& f,
    double um,
    double v0,
    double v1,
    std::vector<double>& tv,
    std::vector<double>& th
) {

    const int nt = 128;
    tv.assign(nt + 1, 0.0);
    th.assign(nt + 1, 0.0);

    for (int k = 0; k <= nt; ++k) {
        double v = v0 + (v1 - v0) * k / nt;
        tv[k] = v;
        th[k] = axis_height(Point(srf.point(um, v)), f.o, f.z);
    }
}

/// The x where the tabulated y reaches y, clamped to the table ends.
static double clamped_table(
    const std::vector<double>& xs,
    const std::vector<double>& ys,
    double y
) {

    const bool incr = ys.back() >= ys.front();

    if ((incr && y <= ys.front()) || (!incr && y >= ys.front()))
        return xs.front();

    if ((incr && y >= ys.back()) || (!incr && y <= ys.back()))
        return xs.back();

    return table_parameter(xs, ys, y);
}

/// Two Newton steps moving v on the line u = um until the axial height reaches h.
static double sphere_refine_v(
    const NurbsSurface& srf,
    const AxisFrame& f,
    double um,
    double v,
    double h,
    double v0,
    double v1
) {

    const double vlo = std::min(v0, v1);
    const double vhi = std::max(v0, v1);

    for (int np = 0; np < 2; ++np) {
        double dv = (v1 - v0) * 1e-7;
        double vc = std::min(std::max(v, vlo), vhi);
        double g0 = axis_height(Point(srf.point(um, vc)), f.o, f.z) - h;
        double g1 = axis_height(Point(srf.point(um, std::min(vc + dv, vhi))), f.o, f.z) - h;
        double dg = (g1 - g0) / dv;

        if (std::abs(dg) < 1e-12)
            break;

        v = std::min(std::max(vc - g0 / dg, vlo), vhi);
    }

    return v;
}

/// Seam-free run of pull-back samples with the 3D curve parameter of each.
struct PullbackRun {
    std::vector<Point> uv; // Samples in surface parameters.
    std::vector<double> ts; // 3D curve parameter of each sample.
};

/// Append the sample (u, v) at 3D curve parameter t to the run.
static void push_run_sample(
    PullbackRun& run,
    double u,
    double v,
    double t
) {

    run.uv.push_back(Point(u, v, 0.0));
    run.ts.push_back(t);
}

/// Drop an end run shorter than a hundredth of the sample step.
static void drop_seam_slivers(std::vector<PullbackRun>& runs, double step) {

    if (runs.size() > 1 && runs.back().ts.back() - runs.back().ts.front() < step * 0.01)
        runs.pop_back();

    if (runs.size() > 1 && runs.front().ts.back() - runs.front().ts.front() < step * 0.01)
        runs.erase(runs.begin());
}

/// Append an observation to the file a variable names, reporting on stderr when it cannot.
static void report_observation(
    const std::string& variable,
    const nlohmann::ordered_json& row,
    const std::string& what,
    const std::string& title
) {
    try {
        append_observation(environment_value(variable), row.dump(), what);
    } catch (const std::exception& error) {
        std::cerr << title << " observation failed: " << error.what() << std::endl;
    } catch (...) {
        std::cerr << title << " observation failed with unknown error" << std::endl;
    }
}

/// Whether failures of the analytic route are recorded.
static bool observing_analytic_route() {
    return !environment_value("LAIKA_ANALYTIC_ROUTE_FAILURE").empty();
}

/// Append a failure of the analytic route to the capture file, at most 8 MiB.
static void observe_analytic_route_failure(const nlohmann::ordered_json& row) {

    if (row.dump().size() > 8 * 1024 * 1024) {
        std::cerr
            << "Analytic route observation failed: Analytic route observation exceeds size bound"
            << std::endl;

        return;
    }

    report_observation(
        "LAIKA_ANALYTIC_ROUTE_FAILURE",
        row,
        "analytic route observation",
        "Analytic route"
    );
}

/// Observation of points as rows of coordinates.
static nlohmann::ordered_json points_observation(const std::vector<Point>& points) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const Point& p : points)
        rows.push_back({p[0], p[1], p[2]});

    return rows;
}

/// Observation of a pull-back run.
static nlohmann::ordered_json raw_run_observation(const PullbackRun& run) {
    return {{"parameters", run.ts}, {"uv", points_observation(run.uv)}};
}

/// Pull-back samples (u, v, t) unwrapped in u, cut where the curve crosses the seam.
struct SeamSplit {
    const std::vector<std::array<double, 3>>& samples; // Samples as pulled back.
    double u0; // Seam in u.
    double range_u; // Period in u.
    const NurbsSurface& surface; // Surface with the seam.
    const NurbsCurve& world; // 3D curve pulled back.
    double tolerance; // Section tolerance.
    std::vector<std::array<double, 3>> uv; // Samples with the seam events added.
    std::map<double, double> events; // Seam parameter by curve parameter of each crossing.
    NurbsCurve seam; // Seam curve, extended over the samples.
    std::vector<double> boundaries; // Curve parameters that end the regions between crossings.
    std::vector<int> aliases; // Period cell of each region.
    std::vector<bool> anchored; // Whether a sample inside the region fixes its cell.

    /// Period cell of u.
    int cell(double u) const;

    /// Nearest seam image of u.
    double nearest_seam(double u) const;

    /// Whether two neighbouring samples lie in different cells.
    bool crosses() const;

    /// Take the seam curve, extended to the v range of the samples.
    void take_seam();

    /// Curve parameters where the curve meets the seam, added to the samples.
    void add_events();

    /// Add one crossing to the samples.
    void add_event(const curve_intersection::Hit& hit);

    /// Record that the samples cross the seam where the curve has no event.
    void observe_no_event(const curve_intersection::Result& found) const;

    /// End the regions at the events and the ends.
    void take_boundaries();

    /// Take the cell of each region from its samples off the seam.
    void anchor_regions();

    /// Nearest anchored region to region k, or the number of regions.
    size_t anchored_neighbor(size_t k) const;

    /// Give regions within tolerance of a seam point the cell of their neighbour.
    void join_regions();

    /// Region of the interval before sample i.
    size_t region(size_t i) const;

    /// Record that the cell changes at sample i without an event.
    void observe_missing_event(size_t i, int current, int next) const;

    /// Runs of samples shifted into the domain, one per change of cell.
    std::vector<PullbackRun> runs() const;
};

int SeamSplit::cell(double u) const {

    const double value = std::floor((u - u0) / range_u);

    if (!std::isfinite(value) || value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max())
        throw std::runtime_error("Analytic raw seam chart phase is unresolved");

    return static_cast<int>(value);
}

double SeamSplit::nearest_seam(double u) const {
    return u0 + std::round((u - u0) / range_u) * range_u;
}

bool SeamSplit::crosses() const {

    bool crossing = false;

    for (size_t i = 1; i < samples.size(); ++i)
        crossing |= cell(samples[i - 1][0]) != cell(samples[i][0]);

    return crossing;
}

void SeamSplit::take_seam() {

    seam = surface.iso_curve(1, u0);

    if (!seam.is_valid())
        throw std::runtime_error("Analytic raw seam is invalid");

    double first = seam.domain_start();
    double last = seam.domain_end();

    for (const std::array<double, 3>& sample : samples) {
        if (!std::isfinite(sample[1]))
            throw std::runtime_error("Analytic raw seam V is nonfinite");

        first = std::min(first, sample[1]);
        last = std::max(last, sample[1]);
    }

    if (!(first < seam.domain_start() || last > seam.domain_end()))
        return;

    if (seam.degree() != 1 || !seam.extend(first, last) || seam.domain_start() != first ||
        seam.domain_end() != last || !seam.is_valid())
        throw std::runtime_error("Analytic raw seam endspan query is unresolved");
}

/// Whether a pull-back sample lies before curve parameter t.
static bool sample_before(const std::array<double, 3>& sample, double t) {
    return sample[2] < t;
}

void SeamSplit::add_event(const curve_intersection::Hit& hit) {

    if (!std::isfinite(hit.a) || !std::isfinite(hit.b) || hit.a < samples.front()[2] ||
        hit.a > samples.back()[2] || hit.b < seam.domain_start() || hit.b > seam.domain_end())
        throw std::runtime_error("Analytic raw seam event lost its source range");

    const std::map<double, double>::const_iterator known = events.find(hit.a);

    if (known != events.end()) {
        if (known->second != hit.b)
            throw std::runtime_error("Conflicting exact raw seam events");

        return;
    }

    events.emplace(hit.a, hit.b);
    const std::vector<std::array<double, 3>>::iterator at = std::lower_bound(
        uv.begin(),
        uv.end(),
        hit.a,
        sample_before
    );
    const size_t i = static_cast<size_t>(at - uv.begin());
    double seed;

    if (i == 0)
        seed = uv.front()[0];
    else if (i == uv.size())
        seed = uv.back()[0];
    else
        seed = std::lerp(
            uv[i - 1][0],
            uv[i][0],
            (hit.a - uv[i - 1][2]) / (uv[i][2] - uv[i - 1][2])
        );

    const double boundary = nearest_seam(seed);

    if (!std::isfinite(boundary))
        throw std::runtime_error("Analytic raw seam phase is nonfinite");

    const std::array<double, 3> value{boundary, hit.b, hit.a};

    if (at != uv.end() && (*at)[2] == hit.a)
        *at = value;
    else
        uv.insert(at, value);
}

void SeamSplit::observe_no_event(const curve_intersection::Result& found) const {
    observe_analytic_route_failure({
        {"schema", "analytic_route_failure_v1"},
        {"stage", "seam_no_event"},
        {"world", world.jsondump()},
        {"surface", surface.jsondump()},
        {"queried_seam", seam.jsondump()},
        {"tolerance", tolerance},
        {"u0", u0},
        {"range_u", range_u},
        {"samples", samples},
        {"augmented", uv},
        {"cc_complete", found.complete},
        {"cc_point_count", found.points.size()},
        {"cc_overlap_count", found.overlaps.size()}
    });
}

void SeamSplit::add_events() {

    take_seam();
    const curve_intersection::Result found = curve_intersection::intersect(world, seam, tolerance);

    if (!found.complete || !found.overlaps.empty())
        throw std::runtime_error("Analytic raw seam intersection is unresolved");

    for (const curve_intersection::Hit& hit : found.points)
        add_event(hit);

    if (!events.empty())
        return;

    if (observing_analytic_route())
        observe_no_event(found);

    throw std::runtime_error("Analytic raw seam crossing has no geometric event");
}

void SeamSplit::take_boundaries() {

    boundaries = {uv.front()[2], uv.back()[2]};

    for (const std::pair<const double, double>& event : events)
        if (event.first > boundaries.front() && event.first < uv.back()[2])
            boundaries.push_back(event.first);

    std::sort(boundaries.begin(), boundaries.end());
    boundaries.erase(std::unique(boundaries.begin(), boundaries.end()), boundaries.end());
}

void SeamSplit::anchor_regions() {

    aliases.assign(boundaries.size() - 1, 0);
    anchored.assign(aliases.size(), false);

    for (size_t k = 0; k < aliases.size(); ++k) {
        for (const std::array<double, 3>& point : uv) {
            if (point[2] < boundaries[k] || point[2] > boundaries[k + 1])
                continue;

            aliases[k] = cell(point[0]);

            if (point[0] != nearest_seam(point[0]) && !events.count(point[2])) {
                anchored[k] = true;
                break;
            }
        }
    }
}

size_t SeamSplit::anchored_neighbor(size_t k) const {

    for (size_t distance = 1; distance < aliases.size(); ++distance) {
        if (k >= distance && anchored[k - distance])
            return k - distance;

        if (k + distance < aliases.size() && anchored[k + distance])
            return k + distance;
    }

    return aliases.size();
}

void SeamSplit::join_regions() {
    for (size_t k = 0; k < aliases.size(); ++k) {
        if (anchored[k])
            continue;

        const size_t neighbor = anchored_neighbor(k);
        std::map<double, double>::const_iterator event = events.find(boundaries[k]);

        if (event == events.end())
            event = events.find(boundaries[k + 1]);

        if (neighbor == aliases.size() || event == events.end())
            continue;

        const std::array<double, 3> origin = ssi_triple(seam.point_at(event->second));

        if (nurbs_interval::curve_within_ball(
            seam,
            {event->second, event->second},
            origin,
            tolerance * .125
        ) &&
            nurbs_interval::curve_within_ball(
                world,
                {boundaries[k], boundaries[k + 1]},
                origin,
                tolerance * .5
            ))
            aliases[k] = aliases[neighbor];
    }
}

size_t SeamSplit::region(size_t i) const {

    if (!(uv[i][2] > uv[i - 1][2]))
        throw std::runtime_error("Analytic raw seam parameters are not ordered");

    const size_t after = static_cast<size_t>(
        std::upper_bound(boundaries.begin(), boundaries.end(), uv[i - 1][2]) - boundaries.begin() -
            1
    );
    const size_t found = std::min(after, aliases.size() - 1);

    if (uv[i][2] > boundaries[found + 1])
        throw std::runtime_error("Analytic seam region lost a raw event");

    return found;
}

void SeamSplit::observe_missing_event(size_t i, int current, int next) const {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const std::pair<const double, double>& event : events)
        rows.push_back({event.first, event.second});

    observe_analytic_route_failure({
        {"schema", "analytic_route_failure_v1"},
        {"stage", "seam_cell_without_event"},
        {"world", world.jsondump()},
        {"surface", surface.jsondump()},
        {"tolerance", tolerance},
        {"samples", samples},
        {"augmented", uv},
        {"events", rows},
        {"interval_index", i},
        {"u0", u0},
        {"range_u", range_u},
        {"current_cell", current},
        {"next_cell", next}
    });
}

std::vector<PullbackRun> SeamSplit::runs() const {

    std::vector<PullbackRun> out;
    PullbackRun run;
    int current = 0;

    for (size_t i = 1; i < uv.size(); ++i) {
        const int next = aliases[region(i)];

        if (!run.ts.empty() && next != current) {
            if (!events.count(uv[i - 1][2])) {
                if (observing_analytic_route())
                    observe_missing_event(i, current, next);

                throw std::runtime_error("Analytic raw seam split is not a geometric event");
            }

            out.push_back(std::move(run));
            run = {};
        }

        if (run.ts.empty()) {
            current = next;
            push_run_sample(
                run,
                uv[i - 1][0] - current * range_u,
                uv[i - 1][1],
                uv[i - 1][2]
            );
        }

        push_run_sample(
            run,
            uv[i][0] - current * range_u,
            uv[i][1],
            uv[i][2]
        );
    }

    if (!run.ts.empty())
        out.push_back(std::move(run));

    return out;
}

/// Runs of (u, v, t) samples with u unwrapped, split where u crosses the seam.
static std::vector<PullbackRun> split_pullback_u(
    const std::vector<std::array<double, 3>>& samples,
    double u0,
    double range_u,
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double tolerance
) {

    if (samples.size() < 2 || !(range_u > 0) || !std::isfinite(range_u))
        throw std::runtime_error("Analytic raw seam samples are invalid");

    SeamSplit split{samples, u0, range_u, surface, world, tolerance, samples, {}, {}, {}, {}, {}};

    if (split.crosses())
        split.add_events();

    split.take_boundaries();
    split.anchor_regions();
    split.join_regions();

    return split.runs();
}

/// Axis frame of a sphere and its height table along the middle meridian; false when degenerate.
static bool sphere_chart(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    AxisFrame& frame,
    std::vector<double>& tv,
    std::vector<double>& th
) {

    const UvDomain d = uv_domain(srf);
    const double um = 0.5 * (d.u0 + d.u1);
    const double vm = 0.5 * (d.v0 + d.v1);
    std::array<double, 3> axis = ssi_between(
        ssi_triple(Point(srf.point(um, d.v0))),
        ssi_triple(Point(srf.point(um, d.v1)))
    );

    if (!normalize_axis(axis) ||
        !axis_frame(
            recog.p1,
            axis,
            Point(srf.point(d.u0, vm)),
            frame
        ))
        return false;

    height_table(
        srf,
        frame,
        um,
        d.v0,
        d.v1,
        tv,
        th
    );

    return !(std::abs(th.back() - th.front()) < 1e-12);
}

/// Samples (u, v, t) of a curve in the longitude and latitude of a sphere, u unwrapped.
static std::vector<std::array<double, 3>> sphere_samples(
    const NurbsSurface& srf,
    const NurbsCurve& c3d,
    const AngleMap& lon_map,
    const std::vector<double>& tv,
    const std::vector<double>& th
) {

    const UvDomain d = uv_domain(srf);
    const AxisFrame& frame = lon_map.probe.frame;
    const double um = 0.5 * (d.u0 + d.u1);
    int n = std::max(c3d.cv_count() * 8, 120);
    std::vector<std::array<double, 3>> uv;

    for (int i = 0; i <= n; ++i) {
        double t = c3d.domain_start() + (c3d.domain_end() - c3d.domain_start()) * i / n;
        Point p = c3d.point_at(t);
        double h = axis_height(p, frame.o, frame.z);
        double u = map_parameter(lon_map, frame_longitude(frame, p));
        double v = sphere_refine_v(
            srf,
            frame,
            um,
            clamped_table(tv, th, h),
            h,
            d.v0,
            d.v1
        );

        if (i > 0)
            u = unwrap_period(u, uv.back()[0], d.u1 - d.u0);

        uv.push_back({u, v, t});
    }

    return uv;
}

/// Pull a 3D curve back to sphere parameters through longitude and latitude.
static std::vector<PullbackRun> analytic_sphere_pullback(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d,
    double tolerance
) {

    const UvDomain d = uv_domain(srf);
    const double range_u = d.u1 - d.u0;

    if (recog.kind != RecogSurface::SPHERE || range_u < 1e-9)
        return {};

    AxisFrame frame{};
    std::vector<double> tv;
    std::vector<double> th;

    if (!sphere_chart(
        srf,
        recog,
        frame,
        tv,
        th
    ))
        return {};

    const AngleMap lon_map = angle_map(
        AngleProbe{srf, frame, 0.5 * (d.v0 + d.v1), true, false, 0.0, 0.0},
        d.u0,
        d.u1
    );

    return split_pullback_u(
        sphere_samples(
            srf,
            c3d,
            lon_map,
            tv,
            th
        ),
        d.u0,
        range_u,
        srf,
        c3d,
        tolerance
    );
}

/// Samples (u, v, t) with u unwrapped; an apex sample takes the u of the generator it lies on.
static std::vector<std::array<double, 3>> fill_apex_samples(
    const std::vector<std::array<double, 3>>& raw,
    double u0,
    double range_u
) {

    std::vector<std::array<double, 3>> uv;

    for (size_t i = 0; i < raw.size(); ++i) {
        const std::array<double, 3>& s = raw[i];

        if (!std::isnan(s[0])) {
            double u = s[0];

            if (!uv.empty())
                u = unwrap_period(s[0], uv.back()[0], range_u);

            uv.push_back({u, s[1], s[2]});
            continue;
        }

        size_t j = i + 1;

        while (j < raw.size() && std::isnan(raw[j][0]))
            ++j;

        if (uv.empty()) {
            double u = u0;

            if (j < raw.size())
                u = raw[j][0];

            uv.push_back({u, s[1], s[2]});
            continue;
        }

        double u_prev = uv.back()[0];
        uv.push_back({u_prev, s[1], s[2]});

        if (j != i + 1 || j == raw.size())
            continue;

        double u_next = raw[j][0] +
            (period_index(u_prev, u0, range_u) - period_index(raw[j][0], u0, range_u)) * range_u;

        if (std::abs(u_next - u_prev) > range_u * 1e-12)
            uv.push_back({u_next, s[1], s[2]});
    }

    return uv;
}

/// Samples (u, v, t) of a curve on a cone or cylinder, u unwrapped, v linear in the axial height.
static std::vector<std::array<double, 3>> cone_pullback_samples(
    const NurbsCurve& c3d,
    const AxisFrame& frame,
    const AngleMap& lon_map,
    double h0,
    double h1,
    double v0,
    double v1
) {

    const std::pair<double, double> domain = c3d.domain();
    const double t0 = domain.first;
    const double t1 = domain.second;
    const double apex_tol = std::abs(h1 - h0) * 1e-9;
    int n = std::max(c3d.cv_count() * 8, 120);
    std::vector<std::array<double, 3>> raw;

    for (int i = 0; i <= n; ++i) {
        double t = t0 + (t1 - t0) * i / n;
        Point p = c3d.point_at(t);
        std::array<double, 3> r{p[0] - frame.o[0], p[1] - frame.o[1], p[2] - frame.o[2]};
        double rx = ssi_dot(r, frame.x);
        double ry = ssi_dot(r, frame.y);
        double rad = std::sqrt(rx * rx + ry * ry);
        double u;

        if (rad > apex_tol)
            u = map_parameter(lon_map, std::atan2(ry, rx));
        else
            u = std::nan("");

        double v = v0 + (ssi_dot(r, frame.z) - h0) / (h1 - h0) * (v1 - v0);
        raw.push_back({u, v, t});
    }

    return fill_apex_samples(raw, lon_map.lo, lon_map.hi - lon_map.lo);
}

/// Analytic pull-back of a 3D curve onto a recognized cone or cylinder.
static std::vector<PullbackRun> analytic_cone_pullback(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d,
    double tolerance
) {

    const UvDomain d = uv_domain(srf);
    const double range_u = d.u1 - d.u0;
    std::array<double, 3> axis = recog.p2;

    if ((recog.kind != RecogSurface::CONE && recog.kind != RecogSurface::CYLINDER) ||
        range_u < 1e-9 || !normalize_axis(axis))
        return {};

    double um = 0.5 * (d.u0 + d.u1);
    double h0 = axis_height(srf.point_at(um, d.v0), recog.p1, axis);
    double h1 = axis_height(srf.point_at(um, d.v1), recog.p1, axis);

    if (std::abs(h1 - h0) < 1e-12)
        return {};

    double v_ref = d.v1;

    if (std::abs(h0) >= std::abs(h1))
        v_ref = d.v0;

    AxisFrame frame{};

    if (!axis_frame(
        recog.p1,
        axis,
        srf.point_at(d.u0, v_ref),
        frame
    ))
        return {};

    AngleMap lon_map = angle_map(AngleProbe{srf, frame, v_ref, true, false, 0.0, 0.0}, d.u0, d.u1);
    std::vector<std::array<double, 3>> uv = cone_pullback_samples(
        c3d,
        frame,
        lon_map,
        h0,
        h1,
        d.v0,
        d.v1
    );

    return split_pullback_u(
        uv,
        d.u0,
        range_u,
        srf,
        c3d,
        tolerance
    );
}

/// Period cells of a torus pull-back in (a, b), swapped when a is the surface v.
struct PeriodGrid {
    double a0; // Start of a.
    double range_a; // Period of a.
    double b0; // Start of b.
    double range_b; // Period of b.
    bool swapped; // Whether a is the surface v.
};

/// First cell boundary along one axis of a step between two samples.
struct PeriodStep {
    int direction = 0; // Change of cell, zero within one cell.
    double bound = 0.0; // Boundary towards the next cell.
    double fraction = 2.0; // Fraction of the step at the boundary, over one within one cell.
};

/// Runs of a torus pull-back cut at the boundaries of its period cells.
struct PeriodWalk {
    const PeriodGrid& grid; // Period cells.
    std::array<int, 2> cell; // Current cell in a and b.
    PullbackRun run; // Run in progress.
    std::vector<PullbackRun> out; // Finished runs.

    /// Append the sample (a, b, t) shifted into the current cell, in surface (u, v) order.
    void push(const std::array<double, 3>& p);

    /// First boundary the step from p to q meets along an axis.
    PeriodStep step(int axis, const std::array<double, 3>& p, const std::array<double, 3>& q) const;

    /// Finish the run in progress when it has two samples.
    void finish();

    /// Cut the step from p to q at its first boundary, advancing p; false within one cell.
    bool cross(std::array<double, 3>& p, const std::array<double, 3>& q);
};

void PeriodWalk::push(const std::array<double, 3>& p) {

    const double a = p[0] - cell[0] * grid.range_a;
    const double b = p[1] - cell[1] * grid.range_b;

    if (grid.swapped)
        push_run_sample(
            run,
            b,
            a,
            p[2]
        );
    else
        push_run_sample(
            run,
            a,
            b,
            p[2]
        );
}

PeriodStep PeriodWalk::step(
    int axis,
    const std::array<double, 3>& p,
    const std::array<double, 3>& q
) const {

    double start = grid.a0;
    double period = grid.range_a;

    if (axis == 1) {
        start = grid.b0;
        period = grid.range_b;
    }

    const int next = period_index(q[axis], start, period);
    PeriodStep found;

    if (next == cell[axis])
        return found;

    found.direction = -1;

    if (next > cell[axis])
        found.direction = 1;

    found.bound = start + (cell[axis] + std::max(found.direction, 0)) * period;
    const double den = q[axis] - p[axis];
    found.fraction = 0.0;

    if (std::abs(den) > 1e-15)
        found.fraction = (found.bound - p[axis]) / den;

    return found;
}

void PeriodWalk::finish() {
    if (run.uv.size() >= 2)
        out.push_back(run);
}

bool PeriodWalk::cross(std::array<double, 3>& p, const std::array<double, 3>& q) {

    const PeriodStep along_a = step(0, p, q);
    const PeriodStep along_b = step(1, p, q);

    if (along_a.direction == 0 && along_b.direction == 0)
        return false;

    const double f = std::min(std::max(std::min(along_a.fraction, along_b.fraction), 0.0), 1.0);
    std::array<double, 3> c{
        p[0] + (q[0] - p[0]) * f,
        p[1] + (q[1] - p[1]) * f,
        p[2] + (q[2] - p[2]) * f
    };
    int axis = 1;
    PeriodStep taken = along_b;

    if (along_a.fraction <= along_b.fraction) {
        axis = 0;
        taken = along_a;
    }

    c[axis] = taken.bound;
    push(c);
    finish();
    run = PullbackRun();
    cell[axis] += taken.direction;
    push(c);
    p = c;

    return true;
}

/// Runs of (a, b, t) samples with a and b unwrapped, split at both seams.
static std::vector<PullbackRun> split_pullback_ab(
    const std::vector<std::array<double, 3>>& ab,
    const PeriodGrid& g
) {

    PeriodWalk walk{
        g,
        {period_index(ab[0][0], g.a0, g.range_a), period_index(ab[0][1], g.b0, g.range_b)},
        {},
        {}
    };
    walk.push(ab[0]);

    for (size_t i = 1; i < ab.size(); ++i) {
        std::array<double, 3> p = ab[i - 1];

        for (int guard = 0; guard < 8; ++guard)
            if (!walk.cross(p, ab[i]))
                break;

        walk.push(ab[i]);
    }

    walk.finish();
    drop_seam_slivers(walk.out, (ab.back()[2] - ab.front()[2]) / (ab.size() - 1));

    return walk.out;
}

/// Sample of a 5 x 5 grid farthest from the unit axis through center.
static Point farthest_from_axis(
    const NurbsSurface& srf,
    const std::array<double, 3>& center,
    const std::array<double, 3>& axis
) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    Point pf = srf.point_at(u0, v0);
    double best = -1.0;

    for (int i = 0; i <= 4; ++i) {
        for (int j = 0; j <= 4; ++j) {
            Point q = srf.point_at(u0 + (u1 - u0) * i / 4.0, v0 + (v1 - v0) * j / 4.0);
            double d = axis_radial_sq(q, center, axis);

            if (d > best) {
                best = d;
                pf = q;
            }
        }
    }

    return pf;
}

/// Whether the torus's longitude runs along v rather than u.
static bool torus_swapped(const NurbsSurface& srf, const AxisFrame& frame) {

    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    double um = 0.5 * (u0 + u1);
    double vm = 0.5 * (v0 + v1);
    double lu1 = frame_longitude(frame, srf.point_at(u0 + 0.6 * (u1 - u0), vm));
    double lu0 = frame_longitude(frame, srf.point_at(u0 + 0.3 * (u1 - u0), vm));
    double lv1 = frame_longitude(frame, srf.point_at(um, v0 + 0.6 * (v1 - v0)));
    double lv0 = frame_longitude(frame, srf.point_at(um, v0 + 0.3 * (v1 - v0)));

    return std::abs(wrap_angle(lv1 - lv0)) > std::abs(wrap_angle(lu1 - lu0));
}

/// Free parameter of 17 samples along the probe line farthest from the axis.
static double farthest_on_line(const AngleProbe& probe, double lo, double hi) {

    const double range = hi - lo;
    double x_ref = lo;
    double best = -1.0;

    for (int j = 0; j <= 16; ++j) {
        double x = lo + range * j / 16.0;
        double d = axis_radial_sq(probe.point(x), probe.frame.o, probe.frame.z);

        if (d > best) {
            best = d;
            x_ref = x;
        }
    }

    return x_ref;
}

/// Samples (a, b, t) of a curve in the longitude and tube angle of a torus, both unwrapped.
static std::vector<std::array<double, 3>> torus_samples(
    const NurbsCurve& c3d,
    const AxisFrame& frame,
    const AngleMap& lon_map,
    const AngleMap& tube_map
) {

    const std::pair<double, double> domain = c3d.domain();
    const double rmaj = tube_map.probe.rmaj;
    const double rmin = tube_map.probe.rmin;
    int n = std::max(c3d.cv_count() * 8, 4000);
    std::vector<std::array<double, 3>> ab;

    for (int i = 0; i <= n; ++i) {
        double t = domain.first + (domain.second - domain.first) * i / n;
        Point q = c3d.point_at(t);
        double a = map_parameter(lon_map, frame_longitude(frame, q));
        double b = map_parameter(
            tube_map,
            frame_tube_angle(
                frame,
                rmaj,
                rmin,
                q
            )
        );

        if (i > 0) {
            a = unwrap_period(a, ab.back()[0], lon_map.hi - lon_map.lo);
            b = unwrap_period(b, ab.back()[1], tube_map.hi - tube_map.lo);
        }

        ab.push_back({a, b, t});
    }

    return ab;
}

/// Analytic pull-back of a 3D curve onto a recognized torus.
static std::vector<PullbackRun> analytic_torus_pullback(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d
) {

    std::pair<double, double> domain_a = srf.domain(0);
    std::pair<double, double> domain_b = srf.domain(1);
    std::array<double, 3> axis = recog.p2;
    double rmaj = recog.r;
    double rmin = recog.r2;

    if (recog.kind != RecogSurface::TORUS || domain_a.second - domain_a.first < 1e-9 ||
        domain_b.second - domain_b.first < 1e-9)
        return {};

    if (!normalize_axis(axis) || rmaj < 1e-12 || rmin < 1e-12)
        return {};

    AxisFrame frame{};

    if (!axis_frame(
        recog.p1,
        axis,
        farthest_from_axis(srf, recog.p1, axis),
        frame
    ))
        return {};

    bool swapped = torus_swapped(srf, frame);

    if (swapped)
        std::swap(domain_a, domain_b);

    const double a0 = domain_a.first;
    const double a1 = domain_a.second;
    const double b0 = domain_b.first;
    const double b1 = domain_b.second;
    AngleProbe tube_probe{srf, frame, 0.5 * (a0 + a1), swapped, true, rmaj, rmin};
    double b_ref = farthest_on_line(tube_probe, b0, b1);
    AngleMap lon_map = angle_map(AngleProbe{srf, frame, b_ref, !swapped, false, 0.0, 0.0}, a0, a1);
    AngleMap tube_map = angle_map(tube_probe, b0, b1);

    return split_pullback_ab(
        torus_samples(
            c3d,
            frame,
            lon_map,
            tube_map
        ),
        PeriodGrid{a0, a1 - a0, b0, b1 - b0, swapped}
    );
}

/// Analytic pull-back matching the recognized kind: sphere, cone or cylinder, torus.
static std::vector<PullbackRun> analytic_pullback(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3d,
    double tolerance
) {

    if (recog.kind == RecogSurface::TORUS)
        return analytic_torus_pullback(srf, recog, c3d);

    if (recog.kind == RecogSurface::SPHERE)
        return analytic_sphere_pullback(
            srf,
            recog,
            c3d,
            tolerance
        );

    if (recog.kind == RecogSurface::CONE || recog.kind == RecogSurface::CYLINDER)
        return analytic_cone_pullback(
            srf,
            recog,
            c3d,
            tolerance
        );

    return {};
}

/// Degree-1 pcurves of the pull-back runs.
static std::vector<NurbsCurve> run_curves(const std::vector<PullbackRun>& runs) {

    std::vector<NurbsCurve> out;

    for (const PullbackRun& run : runs)
        out.push_back(NurbsCurve::create(false, 1, run.uv));

    return out;
}

/// Run sample interpolated at 3D curve parameter t.
static Point run_point(const PullbackRun& run, double t) {

    for (size_t i = 0; i + 1 < run.ts.size(); ++i) {
        if (t > run.ts[i + 1])
            continue;

        double dt = run.ts[i + 1] - run.ts[i];
        double f = 0.0;

        if (dt > 0.0)
            f = std::min(std::max((t - run.ts[i]) / dt, 0.0), 1.0);

        return Point(
            run.uv[i][0] + (run.uv[i + 1][0] - run.uv[i][0]) * f,
            run.uv[i][1] + (run.uv[i + 1][1] - run.uv[i][1]) * f,
            0.0
        );
    }

    return run.uv.back();
}

/// Samples of the run holding [lo, hi] within rounding, with its ends added; empty when none does.
static PullbackRun run_span_samples(const std::vector<PullbackRun>& runs, double lo, double hi) {

    for (const PullbackRun& run : runs) {
        if (run.ts.empty() || run.ts.size() != run.uv.size())
            continue;

        const double slack = (run.ts.back() - run.ts.front()) * 1e-12;

        if (lo < run.ts.front() - slack || hi > run.ts.back() + slack)
            continue;

        PullbackRun result;
        result.ts.push_back(lo);
        result.uv.push_back(run_point(run, std::max(lo, run.ts.front())));

        for (size_t i = 0; i < run.ts.size(); ++i)
            if (run.ts[i] > lo && run.ts[i] < hi) {
                result.ts.push_back(run.ts[i]);
                result.uv.push_back(run.uv[i]);
            }

        result.ts.push_back(hi);
        result.uv.push_back(run_point(run, std::min(hi, run.ts.back())));

        return result;
    }

    return {};
}

/// The two world coordinates that solve a tangent step best: the largest minor of (su, sv).
struct TangentMinor {
    std::array<double, 3> su; // Derivative in u.
    std::array<double, 3> sv; // Derivative in v.
    int a = 0; // First coordinate.
    int b = 1; // Second coordinate.
    double determinant = 0; // Minor of the two coordinates, zero when all vanish.

    /// Take the derivatives and choose their largest finite minor.
    TangentMinor(const std::array<double, 3>& along_u, const std::array<double, 3>& along_v);

    /// Parameter step (du, dv) whose tangent step matches r in the two coordinates.
    std::array<double, 2> solve(const std::array<double, 3>& r) const;
};

TangentMinor::TangentMinor(
    const std::array<double, 3>& along_u,
    const std::array<double, 3>& along_v
)
    : su(along_u),
    sv(along_v) {
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            const double value = su[i] * sv[j] - su[j] * sv[i];

            if (std::isfinite(value) && std::abs(value) > std::abs(determinant)) {
                determinant = value;
                a = i;
                b = j;
            }
        }
    }
}

std::array<double, 2> TangentMinor::solve(const std::array<double, 3>& r) const {
    return {
        (r[a] * sv[b] - r[b] * sv[a]) / determinant,
        (su[a] * r[b] - su[b] * r[a]) / determinant
    };
}

/// Projection of one curve point into a parameter window around a seed.
struct PullbackProjection {
    const NurbsSurface& surface; // Surface projected onto.
    const NurbsSurface&
        proposal; // The surface with both domains [1, 2], where every window bound is positive.
    Point target; // World point.
    Point seed; // Parameters the search starts from.
    std::array<double, 2> pad; // Half width of the window in each parameter.
    std::array<bool, 2> closed; // Whether each parameter wraps.
    std::array<double, 4> window; // Window in the parameters of the proposal.
    Point result; // Best parameters found.
    double best_gap = 0.0; // Their distance to the target.

    /// Set up the window from the neighbours of the seed.
    PullbackProjection(
        const NurbsSurface& original,
        const NurbsSurface& conditioned,
        const Point& world,
        const Point& start,
        const Point& before,
        const Point& after
    );

    /// Distance of the surface at uv to the target.
    double gap(const Point& uv) const;

    /// Closest point inside the window.
    void project();

    /// Try the window mirrored across the seam of parameter d.
    void project_across_seam(int d);

    /// One Newton step on the surface, kept when it stays near the seed and closer.
    void step();
};

PullbackProjection::PullbackProjection(
    const NurbsSurface& original,
    const NurbsSurface& conditioned,
    const Point& world,
    const Point& start,
    const Point& before,
    const Point& after
)
    : surface(original),
    proposal(conditioned),
    target(world),
    seed(start) {
    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        const double width = domain.second - domain.first;
        pad[d] = std::max(std::abs(after[d] - before[d]) * 2, width * .01);
        closed[d] = surface.is_closed(d);
        const double lower = std::max(domain.first, seed[d] - pad[d]);
        const double upper = std::min(domain.second, seed[d] + pad[d]);
        window[2 * d] = std::clamp(1 + (lower - domain.first) / width, 1., 2.);
        window[2 * d + 1] = std::clamp(1 + (upper - domain.first) / width, 1., 2.);
    }
}

double PullbackProjection::gap(const Point& uv) const {
    return Point(surface.point(uv[0], uv[1])).distance(target);
}

void PullbackProjection::project() {

    const std::tuple<double, double, double> closest = Closest::surface_point(
        proposal,
        target,
        window[0],
        window[1],
        window[2],
        window[3]
    );
    const std::array<double, 2> normalized = {std::get<0>(closest), std::get<1>(closest)};

    if (!std::isfinite(normalized[0]) || !std::isfinite(normalized[1]) ||
        !std::isfinite(std::get<2>(closest)))
        throw std::runtime_error("Analytic pullback projection proposal is nonfinite");

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);

        if (normalized[d] == 1)
            result[d] = domain.first;
        else if (normalized[d] == 2)
            result[d] = domain.second;
        else
            result[d] = domain.first + (normalized[d] - 1) * (domain.second - domain.first);
    }

    best_gap = gap(result);
}

void PullbackProjection::project_across_seam(int d) {

    const double width = window[2 * d + 1] - window[2 * d];

    if (!closed[d] || !(width > 0 && width < 1))
        return;

    std::array<double, 4> opposite = window;

    if (window[2 * d] == 1) {
        opposite[2 * d] = 2 - width;
        opposite[2 * d + 1] = 2;
    } else if (window[2 * d + 1] == 2) {
        opposite[2 * d] = 1;
        opposite[2 * d + 1] = 1 + width;
    } else {
        return;
    }

    const std::tuple<double, double, double> closest = Closest::surface_point(
        proposal,
        target,
        opposite[0],
        opposite[1],
        opposite[2],
        opposite[3]
    );
    const std::array<double, 2> coordinates{std::get<0>(closest), std::get<1>(closest)};
    Point candidate;

    for (int axis = 0; axis < 2; ++axis) {
        if (!std::isfinite(coordinates[axis]) || coordinates[axis] < opposite[2 * axis] ||
            coordinates[axis] > opposite[2 * axis + 1])
            return;

        const std::pair<double, double> domain = surface.domain(axis);
        candidate[axis] = std::lerp(domain.first, domain.second, coordinates[axis] - 1);

        if (closed[axis])
            candidate[axis] = unwrap_period(
                candidate[axis],
                seed[axis],
                domain.second - domain.first
            );

        if (!std::isfinite(candidate[axis]))
            return;
    }

    const double candidate_gap = gap(candidate);

    if (std::isfinite(candidate_gap) && candidate_gap < best_gap) {
        result = candidate;
        best_gap = candidate_gap;
    }
}

void PullbackProjection::step() {

    std::array<xyz, 6> jet;

    if (!std::isfinite(best_gap) ||
        !surface.jet(
            result[0],
            result[1],
            1,
            jet
        ))
        return;

    const Vector residual = target - Point(surface.point(result[0], result[1]));
    const TangentMinor minor({jet[2].x, jet[2].y, jet[2].z}, {jet[1].x, jet[1].y, jet[1].z});

    if (minor.determinant == 0)
        return;

    const std::array<double, 2> change = minor.solve({residual[0], residual[1], residual[2]});
    Point candidate = result;

    for (int d = 0; d < 2; ++d) {
        candidate[d] += change[d];
        const std::pair<double, double> domain = surface.domain(d);

        if (!std::isfinite(candidate[d]) ||
            !(candidate[d] >= seed[d] - pad[d] && candidate[d] <= seed[d] + pad[d]))
            return;

        if (!closed[d] && !(candidate[d] >= domain.first && candidate[d] <= domain.second))
            return;
    }

    const double improved_gap = gap(candidate);

    if (std::isfinite(improved_gap) && improved_gap < best_gap)
        result = candidate;
}

/// The surface with both domains moved to [1, 2], so that no window bound means the whole domain.
static NurbsSurface conditioned_surface(const NurbsSurface& surface) {

    NurbsSurface copy = surface;

    if (!copy.set_domain(0, 1, 2) || !copy.set_domain(1, 1, 2))
        throw std::runtime_error("Analytic pullback could not condition a projection proposal");

    return copy;
}

/// Parameters of a curve point near a seed between neighbours, on a conditioned surface.
static Point conditioned_proposal(
    const NurbsSurface& surface,
    const NurbsSurface& conditioned,
    const NurbsCurve& world,
    double parameter,
    const Point& seed,
    const Point& before,
    const Point& after
) {

    PullbackProjection projection(
        surface,
        conditioned,
        world.point_at(parameter),
        seed,
        before,
        after
    );
    projection.project();

    for (int d = 0; d < 2; ++d)
        projection.project_across_seam(d);

    projection.step();

    return projection.result;
}

/// Parameters of the world curve's point near a seed between two neighbours.
static Point pullback_proposal(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double parameter,
    const Point& seed,
    const Point& before,
    const Point& after
) {
    return conditioned_proposal(
        surface,
        conditioned_surface(surface),
        world,
        parameter,
        seed,
        before,
        after
    );
}

/// Parameters at t between samples i - 1 and i of a run, projected from the point between them.
static Point pullback_between(
    const NurbsSurface& surface,
    const NurbsSurface& conditioned,
    const NurbsCurve& world,
    const PullbackRun& run,
    size_t i,
    double t
) {

    const double f = (t - run.ts[i - 1]) / (run.ts[i] - run.ts[i - 1]);
    const Point seed = run.uv[i - 1] + (run.uv[i] - run.uv[i - 1]) * f;

    return conditioned_proposal(
        surface,
        conditioned,
        world,
        t,
        seed,
        run.uv[i - 1],
        run.uv[i]
    );
}

/// Section piece whose pcurve is being pulled back, kept for the failure observation.
struct PullbackObservationContext {
    const NurbsCurve* source; // Whole section curve.
    double lo; // Start of the piece.
    double hi; // End of the piece.
    int side; // Surface of the pcurve, 0 or 1.
};

/// Piece in progress on this thread, or null.
thread_local const PullbackObservationContext* pullback_observation_context = nullptr;

/// Restores the piece in progress when a section piece is done.
struct PullbackObservationScope {
    const PullbackObservationContext* previous = pullback_observation_context; // Earlier piece.

    /// Put the earlier piece back.
    ~PullbackObservationScope() {
        pullback_observation_context = previous;
    }
};

/// Whether an isocurve is collapsed to one point.
static bool collapsed_isocurve(const NurbsCurve& iso) {

    bool constant = true;

    for (int i = 1; i < iso.cv_count(); ++i)
        for (int c = 0; c < iso.dimension(); ++c)
            constant = constant &&
                nurbs_coincidence::exact_products_equal(
                    iso.cv(i)[c],
                    iso.weight(0),
                    iso.cv(0)[c],
                    iso.weight(i)
                );

    return constant;
}

/// Append the parameters where the world curve crosses an interior knot line of the surface.
static void knot_line_cuts(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    int d,
    double knot,
    double tolerance,
    std::vector<double>& cuts
) {

    const NurbsCurve iso = surface.iso_curve(1 - d, knot);

    if (!iso.is_valid())
        throw std::runtime_error("Analytic pullback chart boundary is invalid");

    if (collapsed_isocurve(iso))
        return;

    const curve_intersection::Result events = curve_intersection::intersect(world, iso, tolerance);

    if (!events.complete)
        throw std::runtime_error("Analytic pullback chart crossings unresolved: " + events.failure);

    for (const curve_intersection::Hit& point : events.points)
        cuts.push_back(point.a);

    for (const curve_intersection::Overlap& common : events.overlaps) {
        cuts.push_back(common.a0);
        cuts.push_back(common.a1);
    }
}

/// Span ends of the curve and its crossings of the interior knot lines of the surface.
static std::vector<double> pullback_breaks(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double tolerance
) {

    std::vector<double> cuts = world.get_span_vector();
    const std::pair<double, double> domain = world.domain();

    for (int d = 0; d < 2; ++d) {
        const std::vector<double> knots = surface.get_span_vector(d);

        for (size_t k = 1; k + 1 < knots.size(); ++k)
            knot_line_cuts(
                surface,
                world,
                d,
                knots[k],
                tolerance,
                cuts
            );
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    if (cuts.empty() || cuts.front() != domain.first || cuts.back() != domain.second ||
        cuts.size() > 4096)
        throw std::runtime_error(
            "Analytic pullback chart partition exceeds its existing proof range or budget"
        );

    return cuts;
}

/// First derivative of the pull-back at an end from the two tangents; false when singular.
static bool pullback_endpoint_jet(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double t,
    const Point& uv,
    Vector& jet
) {

    const std::vector<Vector> w = world.evaluate(t, 1);
    const std::vector<Vector> s = surface.evaluate(uv[0], uv[1], 1);

    if (w.size() < 2 || s.size() < 3)
        return false;

    const TangentMinor minor({s[2][0], s[2][1], s[2][2]}, {s[1][0], s[1][1], s[1][2]});

    if (minor.determinant == 0)
        return false;

    const std::array<double, 2> candidate = minor.solve({w[1][0], w[1][1], w[1][2]});

    if (!std::isfinite(candidate[0]) || !std::isfinite(candidate[1]))
        return false;

    jet = Vector(candidate[0], candidate[1], 0);

    return true;
}

/// Samples of a run in parameters shifted to an origin, with what they are a pull-back of.
struct LocalRun {
    const std::vector<Point>& local; // Parameters relative to the origin.
    const std::vector<double>& ts; // Curve parameter of each sample.
    const Point& origin; // Parameters of the origin.
    const NurbsSurface& surface; // Surface of the parameters.
    const NurbsCurve& world; // Curve pulled back.
    const NurbsCurve* denominator; // Weight function the samples are multiplied by, or null.

    /// The samples multiplied by the weight function; false on a bad weight.
    bool weighted(std::vector<Point>& numerator) const;

    /// Derivative at sample i, of the weighted samples when there is a weight; false when singular.
    bool derivative(size_t i, Vector& result) const;

    /// Interpolating curve with the end derivatives of the curve's own ends.
    NurbsCurve interpolate() const;
};

bool LocalRun::weighted(std::vector<Point>& numerator) const {

    numerator = local;

    for (size_t i = 0; i < numerator.size() && denominator; ++i) {
        const double weight = denominator->point_at(ts[i])[0];

        if (!(weight > 0) || !std::isfinite(weight))
            return false;

        for (int d = 0; d < 3; ++d) {
            numerator[i][d] *= weight;

            if (!std::isfinite(numerator[i][d]))
                return false;
        }
    }

    return true;
}

bool LocalRun::derivative(size_t i, Vector& result) const {

    Vector uv;

    if (!pullback_endpoint_jet(
        surface,
        world,
        ts[i],
        local[i] + (origin - Point()),
        uv
    ))
        return false;

    if (!denominator) {
        result = uv;

        return true;
    }

    const std::vector<Vector> weight = denominator->evaluate(ts[i], 1);

    if (weight.size() < 2 || !(weight[0][0] > 0) || !std::isfinite(weight[0][0]) ||
        !std::isfinite(weight[1][0]))
        return false;

    result = uv * weight[0][0] + Vector(local[i][0], local[i][1], local[i][2]) * weight[1][0];

    return std::isfinite(result[0]) && std::isfinite(result[1]) && std::isfinite(result[2]);
}

NurbsCurve LocalRun::interpolate() const {

    std::vector<Point> data;

    if (!weighted(data))
        return {};

    NurbsCurve plain = NurbsCurve::create_interpolated(data, ts, false);

    if (!plain.is_valid() || local.size() < 3)
        return plain;

    Vector first = plain.evaluate(ts.front(), 1)[1];
    Vector last = plain.evaluate(ts.back(), 1)[1];
    bool changed = false;

    if (ts.front() == world.domain_start())
        changed |= derivative(0, first);

    if (ts.back() == world.domain_end())
        changed |= derivative(local.size() - 1, last);

    if (!changed)
        return plain;

    NurbsCurve proposed = NurbsCurve::create_interpolated_with_end_derivatives(
        data,
        ts,
        first,
        last
    );

    if (proposed.is_valid() && proposed.domain() == plain.domain())
        return proposed;

    return plain;
}

/// Cubic interpolant of a run in pieces that end at the chart cuts.
struct RunPieces {
    const LocalRun& run; // Samples of the whole run.
    const std::vector<double>& cuts; // Parameters where the pieces end.
    std::vector<Point> cut_uv; // Samples at the cuts.
    std::vector<Point> controls; // Control points so far.
    std::vector<double> knots; // Knots so far.

    /// Sample of the run at a cut, projected where the run has none.
    Point cut_point(double t) const;

    /// Samples of piece k between its cuts, those crowding a neighbour left out.
    PullbackRun samples(size_t k) const;

    /// Record a piece the interpolation gave no curve for.
    void observe_short(size_t k, const PullbackRun& samples, const NurbsCurve& piece) const;

    /// Record a piece whose domain changed.
    void observe_domain(size_t k, const PullbackRun& samples, const NurbsCurve& piece) const;

    /// Cubic interpolant of piece k.
    NurbsCurve piece(size_t k) const;

    /// Join a piece onto the controls and knots so far.
    void append(const NurbsCurve& piece);

    /// Interpolant of the whole run.
    NurbsCurve curve();
};

Point RunPieces::cut_point(double t) const {

    const std::vector<double>::const_iterator at = std::lower_bound(
        run.ts.begin(),
        run.ts.end(),
        t
    );
    const size_t i = static_cast<size_t>(at - run.ts.begin());

    if (at != run.ts.end() && *at == t)
        return run.local[i];

    if (at == run.ts.begin() || at == run.ts.end())
        throw std::runtime_error("Analytic pullback chart split lost its raw sample bracket");

    const double fraction = (t - run.ts[i - 1]) / (run.ts[i] - run.ts[i - 1]);
    const Point before = run.local[i - 1] + (run.origin - Point());
    const Point after = run.local[i] + (run.origin - Point());
    const Point seed = before + (after - before) * fraction;
    const Point projected = pullback_proposal(
        run.surface,
        run.world,
        t,
        seed,
        before,
        after
    );

    return projected - (run.origin - Point());
}

PullbackRun RunPieces::samples(size_t k) const {

    PullbackRun result;
    result.ts.push_back(cuts[k - 1]);
    result.uv.push_back(cut_uv[k - 1]);
    const double minimum_step = (cuts[k] - cuts[k - 1]) * 1.490116119385e-8;

    for (size_t i = 0; i < run.ts.size(); ++i) {
        const double t = run.ts[i];

        if (t > cuts[k - 1] && t < cuts[k] && t - result.ts.back() > minimum_step &&
            cuts[k] - t > minimum_step) {
            result.ts.push_back(t);
            result.uv.push_back(run.local[i]);
        }
    }

    result.ts.push_back(cuts[k]);
    result.uv.push_back(cut_uv[k]);

    return result;
}

void RunPieces::observe_short(size_t k, const PullbackRun& samples, const NurbsCurve& piece) const {

    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0;

    for (size_t i = 1; i < samples.ts.size(); ++i) {
        minimum = std::min(minimum, samples.ts[i] - samples.ts[i - 1]);
        maximum = std::max(maximum, samples.ts[i] - samples.ts[i - 1]);
    }

    const nlohmann::ordered_json row = {
        {"schema", "native_analytic_pullback_short_piece_failure_v1"},
        {"stage", "interpolated_run_pieces_constructor_invalid"},
        {"piece_index", k - 1},
        {"piece_range", {cuts[k - 1], cuts[k]}},
        {"parameters", samples.ts},
        {"local_uv", points_observation(samples.uv)},
        {"chart_cuts", cuts},
        {"origin", {run.origin[0], run.origin[1], run.origin[2]}},
        {"minimum_parameter_step", minimum},
        {"maximum_parameter_step", maximum},
        {"constructor_step_factor", 1.490116119385e-8},
        {"constructor_scaled_maximum_step", maximum * 1.490116119385e-8},
        {"returned_order", piece.order()},
        {"returned_cv_count", piece.cv_count()},
        {"world", run.world.jsondump()},
        {"surface", run.surface.jsondump()}
    };
    report_observation(
        "LAIKA_ANALYTIC_PULLBACK_FAILURE",
        row,
        "analytic short-piece failure observation",
        "Analytic short-piece"
    );
}

void RunPieces::observe_domain(
    size_t k,
    const PullbackRun& samples,
    const NurbsCurve& piece
) const {

    const nlohmann::ordered_json row = {
        {"schema", "native_analytic_pullback_piece_domain_failure_v1"},
        {"piece_index", k - 1},
        {"requested_domain", {cuts[k - 1], cuts[k]}},
        {"parameters", samples.ts},
        {"local_uv", points_observation(samples.uv)},
        {"chart_cuts", cuts},
        {"origin", {run.origin[0], run.origin[1], run.origin[2]}},
        {"piece", piece.jsondump()},
        {"world", run.world.jsondump()},
        {"surface", run.surface.jsondump()}
    };
    report_observation(
        "LAIKA_ANALYTIC_PULLBACK_FAILURE",
        row,
        "analytic piece-domain observation",
        "Analytic piece-domain"
    );
}

NurbsCurve RunPieces::piece(size_t k) const {

    const PullbackRun between = samples(k);
    const bool observing = !environment_value("LAIKA_ANALYTIC_PULLBACK_FAILURE").empty();
    NurbsCurve result =
        LocalRun{between.uv, between.ts, run.origin, run.surface, run.world, run.denominator}
        .interpolate();

    if (!result.is_valid() && observing)
        observe_short(k, between, result);

    if (result.degree() < 3 && !result.increase_degree(3))
        throw std::runtime_error("Analytic pullback could not promote a short raw chart piece");

    if (result.is_valid() && result.domain() == std::pair<double, double>(cuts[k - 1], cuts[k]))
        return result;

    if (observing)
        observe_domain(k, between, result);

    throw std::runtime_error("Analytic pullback interpolation changed a raw chart piece");
}

void RunPieces::append(const NurbsCurve& piece) {

    int shared = 0;

    if (!controls.empty()) {
        shared = 1;

        for (int d = 0; d < 3; ++d)
            if (controls.back()[d] != piece.get_cv(0)[d])
                throw std::runtime_error(
                    "Analytic pullback chart pieces lost their exact shared endpoint"
                );
    }

    for (int i = shared; i < piece.cv_count(); ++i)
        controls.push_back(piece.get_cv(i));

    knots.insert(knots.end(), piece.m_nurbsknot.begin() + 3 * shared, piece.m_nurbsknot.end());

    if (controls.size() > 32770)
        throw std::runtime_error("Analytic pullback piece control budget exceeded");
}

NurbsCurve RunPieces::curve() {

    for (double t : cuts)
        cut_uv.push_back(cut_point(t));

    for (size_t k = 1; k < cuts.size(); ++k)
        append(piece(k));

    NurbsCurve result(
        3,
        false,
        4,
        static_cast<int>(controls.size())
    );
    result.m_nurbsknot = std::move(knots);

    for (size_t i = 0; i < controls.size(); ++i)
        if (!result.set_cv(static_cast<int>(i), controls[i]))
            throw std::runtime_error("Analytic pullback could not store its piece controls");

    return result;
}

/// Interpolant of a run, in pieces where there are chart cuts.
static NurbsCurve interpolated_run(const LocalRun& run, const std::vector<double>& cuts) {

    if (cuts.empty())
        return run.interpolate();

    return RunPieces{run, cuts, {}, {}, {}}.curve();
}

/// Three parameters a quarter apart between a and b.
static std::array<double, 3> quarter_probes(double a, double b) {

    const double middle = std::midpoint(a, b);

    return {std::midpoint(a, middle), middle, std::midpoint(middle, b)};
}

/// Distance between the world curve and its lifted pcurve at t.
static double lift_gap(
    const NurbsCurve& candidate,
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double t
) {

    const Point uv = candidate.point_at(t);

    return world.point_at(t).distance(surface.point_at(uv[0], uv[1]));
}

/// The run with a projected sample in the middle of each selected interval.
static PullbackRun halved_run(
    const PullbackRun& samples,
    const std::vector<bool>& selected,
    const NurbsSurface& surface,
    const NurbsCurve& world
) {

    const NurbsSurface conditioned = conditioned_surface(surface);
    PullbackRun refined;
    refined.ts.push_back(samples.ts.front());
    refined.uv.push_back(samples.uv.front());

    for (size_t i = 1; i < samples.ts.size(); ++i) {
        if (selected[i]) {
            const double middle = std::midpoint(samples.ts[i - 1], samples.ts[i]);

            if (middle == samples.ts[i - 1] || middle == samples.ts[i])
                throw std::runtime_error(
                    "Analytic pullback refinement is below raw parameter resolution"
                );

            const Point seed = samples.uv[i - 1] + (samples.uv[i] - samples.uv[i - 1]) * .5;
            refined.ts.push_back(middle);
            refined.uv.push_back(conditioned_proposal(
                surface,
                conditioned,
                world,
                middle,
                seed,
                samples.uv[i - 1],
                samples.uv[i]
            ));
        }

        refined.ts.push_back(samples.ts[i]);
        refined.uv.push_back(samples.uv[i]);
    }

    return refined;
}

/// Intervals of the run where the candidate leaves the curve by a quarter of the tolerance.
static std::vector<bool> loose_intervals(
    const PullbackRun& samples,
    const NurbsSurface& surface,
    const NurbsCurve& world,
    const NurbsCurve& candidate,
    double tolerance
) {

    std::vector<bool> selected(samples.ts.size(), false);

    for (size_t i = 1; i < samples.ts.size(); ++i) {
        for (double t : quarter_probes(samples.ts[i - 1], samples.ts[i])) {
            if (!(t > samples.ts[i - 1] && t < samples.ts[i]))
                continue;

            const double gap = lift_gap(
                candidate,
                surface,
                world,
                t
            );

            if (!std::isfinite(gap) || gap > tolerance * .25) {
                selected[i] = true;
                break;
            }
        }
    }

    return selected;
}

/// Halve the intervals around a certificate failure and the loose ones; false when no help.
static bool refine_pullback_failure(
    PullbackRun& samples,
    const curve_surface_intersection::ParameterFailure& failure,
    const NurbsSurface& surface,
    const NurbsCurve& world,
    const NurbsCurve& candidate,
    double tolerance
) {

    if (!failure.has_interval || samples.ts.size() < 2 ||
        (failure.kind != curve_surface_intersection::ParameterFailure::Kind::PointResidual &&
        failure.kind != curve_surface_intersection::ParameterFailure::Kind::RefinementLimit))
        return false;

    double target = std::midpoint(failure.curve_interval.first, failure.curve_interval.second);

    if (failure.has_point)
        target = failure.curve_point;

    if (!std::isfinite(target) || target < samples.ts.front() || target > samples.ts.back())
        return false;

    const size_t after = static_cast<size_t>(
        std::upper_bound(samples.ts.begin(), samples.ts.end(), target) - samples.ts.begin()
    );
    const size_t bracket = std::clamp(after, size_t{1}, samples.ts.size() - 1);
    std::vector<bool> selected = loose_intervals(
        samples,
        surface,
        world,
        candidate,
        tolerance
    );

    for (size_t i = std::max(bracket, size_t{2}) - 1;
        i <= std::min(bracket + 1, samples.ts.size() - 1);
        ++i)
        selected[i] = true;

    const size_t count = static_cast<size_t>(std::count(selected.begin(), selected.end(), true));

    if (samples.ts.size() + count > 32768)
        return false;

    for (size_t i = 1; i < samples.ts.size(); ++i) {
        const double middle = std::midpoint(samples.ts[i - 1], samples.ts[i]);

        if (selected[i] && !(middle > samples.ts[i - 1] && middle < samples.ts[i]))
            return false;
    }

    samples = halved_run(
        samples,
        selected,
        surface,
        world
    );

    return true;
}

/// Jets of the pull-back already computed.
struct PullbackJets {
    std::map<std::array<double, 6>, std::array<Vector, 2>>
        jets; // Two derivatives by node and the neighbour it is taken toward.
};

/// Quintic Hermite pull-back through the samples, the chart cuts and the knots of the curve.
struct QuinticPullback {
    const PullbackRun& samples; // Samples of the run.
    const std::vector<double>& cuts; // Chart cuts, where the pull-back has a crease.
    const NurbsSurface& surface; // Surface pulled back to.
    const NurbsCurve& world; // Curve pulled back.
    PullbackJets& known; // Jets by node.
    PullbackRun nodes; // Parameters and values of the nodes.

    /// Take the nodes, projecting those between samples; false when there are none or too many.
    bool take_nodes();

    /// Whether the pull-back may lose smoothness at node i.
    bool crease(size_t i) const;

    /// Two derivatives at node i, at a crease from a neighbour's side; false when singular.
    bool jets(
        size_t i,
        size_t toward,
        Vector& first,
        Vector& second
    ) const;

    /// Derivatives from the known jets, computed when missing; false when singular.
    bool known_jets(
        size_t i,
        size_t toward,
        Vector& first,
        Vector& second
    );

    /// The curve through the nodes, invalid when a jet is singular.
    NurbsCurve curve();
};

bool QuinticPullback::take_nodes() {

    nodes.ts = samples.ts;
    const double first = samples.ts.front();
    const double last = samples.ts.back();

    for (const std::vector<double>* extra : {&cuts, &world.m_nurbsknot})
        for (double t : *extra)
            if (t > first && t < last)
                nodes.ts.push_back(t);

    std::sort(nodes.ts.begin(), nodes.ts.end());
    nodes.ts.erase(std::unique(nodes.ts.begin(), nodes.ts.end()), nodes.ts.end());

    if (nodes.ts.size() < 2 || nodes.ts.size() - 1 > 4096)
        return false;

    for (double t : nodes.ts) {
        const size_t i = static_cast<size_t>(
            std::lower_bound(samples.ts.begin(), samples.ts.end(), t) - samples.ts.begin()
        );

        if (i < samples.ts.size() && samples.ts[i] == t) {
            nodes.uv.push_back(samples.uv[i]);
            continue;
        }

        if (i == 0 || i == samples.ts.size())
            return false;

        nodes.uv.push_back(pullback_between(
            surface,
            conditioned_surface(surface),
            world,
            samples,
            i,
            t
        ));
    }

    return true;
}

bool QuinticPullback::crease(size_t i) const {
    return i == 0 || i + 1 == nodes.ts.size() ||
        std::find(cuts.begin(), cuts.end(), nodes.ts[i]) != cuts.end() ||
        std::find(world.m_nurbsknot.begin(), world.m_nurbsknot.end(), nodes.ts[i]) !=
        world.m_nurbsknot.end();
}

bool QuinticPullback::jets(
    size_t i,
    size_t toward,
    Vector& first,
    Vector& second
) const {

    double inside = 0.0;

    if (crease(i))
        inside = 1e-10;

    const double t = nodes.ts[i] + (nodes.ts[toward] - nodes.ts[i]) * inside;
    const double u = nodes.uv[i][0] + (nodes.uv[toward][0] - nodes.uv[i][0]) * inside;
    const double v = nodes.uv[i][1] + (nodes.uv[toward][1] - nodes.uv[i][1]) * inside;
    const std::vector<Vector> w = world.evaluate(t, 2);
    const std::vector<Vector> s = surface.evaluate(u, v, 2);

    if (w.size() < 3 || s.size() < 6)
        return false;

    const TangentMinor minor({s[3][0], s[3][1], s[3][2]}, {s[1][0], s[1][1], s[1][2]});

    if (minor.determinant == 0)
        return false;

    const std::array<double, 2> d = minor.solve({w[1][0], w[1][1], w[1][2]});
    const Vector rest = w[2] - s[5] * (d[0] * d[0]) - s[4] * (2 * d[0] * d[1]) -
        s[2] * (d[1] * d[1]);
    const std::array<double, 2> dd = minor.solve({rest[0], rest[1], rest[2]});
    first = Vector(d[0], d[1], 0);
    second = Vector(dd[0], dd[1], 0);

    return std::isfinite(d[0]) && std::isfinite(d[1]) && std::isfinite(dd[0]) &&
        std::isfinite(dd[1]);
}

bool QuinticPullback::known_jets(
    size_t i,
    size_t toward,
    Vector& first,
    Vector& second
) {

    size_t from = i;

    if (crease(i))
        from = toward;

    const std::array<double, 6> key = {
        nodes.ts[i],
        nodes.uv[i][0],
        nodes.uv[i][1],
        nodes.ts[from],
        nodes.uv[from][0],
        nodes.uv[from][1]
    };
    const std::map<std::array<double, 6>, std::array<Vector, 2>>::const_iterator found =
        known.jets.find(key);

    if (found != known.jets.end()) {
        first = found->second[0];
        second = found->second[1];

        return true;
    }

    if (!jets(
        i,
        toward,
        first,
        second
    ))
        return false;

    known.jets.emplace(key, std::array<Vector, 2>{first, second});

    return true;
}

NurbsCurve QuinticPullback::curve() {

    if (!take_nodes())
        return {};

    std::vector<nurbs_hermite::QuinticSpan> spans;

    for (size_t i = 1; i < nodes.ts.size(); ++i) {
        Vector da;
        Vector db;
        Vector dda;
        Vector ddb;

        if (!known_jets(
            i - 1,
            i,
            da,
            dda
        ) ||
            !known_jets(
                i,
                i - 1,
                db,
                ddb
            ))
            return {};

        const Point& start = nodes.uv[i - 1];
        spans.push_back({nodes.ts[i - 1], nodes.ts[i], start, nodes.uv[i], da, db, dda, ddb});
    }

    return nurbs_hermite::quintic(spans);
}

/// Quintic pull-back through a run, invalid when it is singular.
static NurbsCurve quintic_run_proposal(
    const PullbackRun& samples,
    const std::vector<double>& cuts,
    const NurbsSurface& surface,
    const NurbsCurve& world
) {

    PullbackJets known;

    return QuinticPullback{samples, cuts, surface, world, known, {}}.curve();
}

/// Largest gap of a candidate at three probes an interval, infinite when it is not finite.
static double pullback_proposal_score(
    const NurbsCurve& candidate,
    const PullbackRun& samples,
    const NurbsSurface& surface,
    const NurbsCurve& world
) {

    double score = 0;

    for (size_t i = 1; i < samples.ts.size(); ++i) {
        for (double t : quarter_probes(samples.ts[i - 1], samples.ts[i])) {
            const double gap = lift_gap(
                candidate,
                surface,
                world,
                t
            );

            if (!std::isfinite(gap))
                return std::numeric_limits<double>::infinity();

            score = std::max(score, gap);
        }
    }

    return score;
}

/// Next sample from an end of a run off the row it lies on, else the far end.
static size_t off_row_sample(const PullbackRun& samples, bool last, int fixed) {

    size_t neighbor = 0;
    size_t left = samples.ts.size() - 1;

    if (last)
        neighbor = left;

    const double boundary = samples.uv[neighbor][fixed];

    for (; left > 0; --left) {
        if (last)
            --neighbor;
        else
            ++neighbor;

        if (samples.uv[neighbor][fixed] != boundary)
            break;
    }

    return neighbor;
}

/// Whether a row of the surface is within a quarter of the tolerance of a point all along.
static bool row_collapses(
    const NurbsSurface& surface,
    int varying,
    double row,
    const Point& endpoint,
    double tolerance
) {

    const std::pair<double, double> along = surface.domain(varying);
    std::array<double, 4> rectangle{along.first, along.second, row, row};

    if (varying == 1)
        rectangle = {row, row, along.first, along.second};

    nurbs_interval::SurfaceBounds bounds;

    if (!nurbs_interval::surface_bounds(
        surface,
        rectangle,
        ssi_triple(endpoint),
        bounds,
        false
    ))
        return false;

    nurbs_interval::Interval squared;
    bool finite = true;

    for (const nurbs_interval::Interval coordinate : bounds.point) {
        finite = finite && nurbs_interval::finite(coordinate);
        const nurbs_interval::Interval magnitude(nurbs_interval::magnitude(coordinate));
        squared = squared + magnitude * magnitude;
    }

    const nurbs_interval::Interval radius(tolerance * .25);
    const nurbs_interval::Interval allowed = radius * radius;

    return finite && nurbs_interval::finite(squared) && nurbs_interval::finite(allowed) &&
        squared.hi <= allowed.lo;
}

/// Whether a finite value lies in a domain.
static bool in_domain(double value, const std::pair<double, double>& domain) {
    return std::isfinite(value) && !(value < domain.first) && !(value > domain.second);
}

/// Give an end sample on a collapsed boundary the free parameter of the first sample off it.
static void collapsed_boundary_endpoint_proposal(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    PullbackRun& samples,
    double tolerance
) {

    if (samples.ts.size() < 2 || samples.ts.size() != samples.uv.size())
        return;

    for (const bool last : {false, true}) {
        size_t index = 0;

        if (last)
            index = samples.ts.size() - 1;

        const Point endpoint = world.point_at(samples.ts[index]);

        for (int varying = 0; varying < 2; ++varying) {
            const int fixed = 1 - varying;
            const std::pair<double, double> across = surface.domain(fixed);
            const double boundary = samples.uv[index][fixed];
            const Point neighbor = samples.uv[off_row_sample(samples, last, fixed)];

            if ((boundary != across.first && boundary != across.second) ||
                neighbor[fixed] == boundary)
                continue;

            if (!in_domain(neighbor[fixed], across) ||
                !in_domain(neighbor[varying], surface.domain(varying)))
                continue;

            if (row_collapses(
                surface,
                varying,
                boundary,
                endpoint,
                tolerance
            ))
                samples.uv[index][varying] = neighbor[varying];
        }
    }
}

/// Quintic pull-back whose spans are halved only where its measured gap is too large.
struct MeasuredPullback {
    const NurbsSurface& surface; // Surface pulled back to.
    const NurbsCurve& world; // Curve pulled back.
    const PullbackRun& samples; // Samples the nodes are projected from.
    double tolerance; // Tolerance of the certificate.
    double enough; // Gap that needs no halving.
    double hair; // Parameter distance under which two breaks are one.
    NurbsSurface conditioned; // The surface with both domains [1, 2].
    std::vector<double> breaks; // Interior parameters where the pull-back may have a crease.
    PullbackRun run; // Nodes so far.
    std::map<double, double> parents; // Gap of each span halved in the last pass by its middle.
    std::unordered_map<std::string, double>
        gaps; // Measured gap by the bytes of a span's polynomial.
    PullbackJets jets; // Jets by node.

    /// Projected node at t.
    Point at(double t) const;

    /// Largest gap at eight parameters between two of a candidate.
    double gap(const NurbsCurve& candidate, double from, double to) const;

    /// The gap of a span, measured once for the same polynomial.
    double span_gap(const NurbsCurve& candidate, double from, double to);

    /// Take the knots of the curve and its crossings of the surface's knot lines as breaks.
    void take_breaks();

    /// Middles of the spans whose gap is too large and still shrinks.
    std::vector<double> loose_middles(
        const NurbsCurve& candidate,
        const std::vector<double>& spans
    );

    /// Add nodes at these parameters; false where one falls within a hair of another.
    bool insert(const std::vector<double>& halved);

    /// The certified curve, invalid when the halving does not reach one.
    NurbsCurve fit();
};

Point MeasuredPullback::at(double t) const {

    const size_t i = static_cast<size_t>(
        std::lower_bound(samples.ts.begin(), samples.ts.end(), t) - samples.ts.begin()
    );

    if (samples.ts[i] != t)
        return pullback_between(
            surface,
            conditioned,
            world,
            samples,
            i,
            t
        );

    const Point& before = samples.uv[std::max(i, size_t{1}) - 1];
    const Point& after = samples.uv[std::min(i + 1, samples.uv.size() - 1)];

    return conditioned_proposal(
        surface,
        conditioned,
        world,
        t,
        samples.uv[i],
        before,
        after
    );
}

double MeasuredPullback::gap(const NurbsCurve& candidate, double from, double to) const {

    double worst = 0.0;

    for (int k = 0; k < 8; ++k) {
        const double t = from + (to - from) * (k + 0.5) / 8.0;
        const xyz uv = candidate.point(t);
        worst = std::max(worst, surface.point(uv[0], uv[1]).distance(world.point(t)));
    }

    return worst;
}

double MeasuredPullback::span_gap(const NurbsCurve& candidate, double from, double to) {

    std::string key;
    nurbs_memo::add_span(key, candidate, std::midpoint(from, to));
    const std::unordered_map<std::string, double>::const_iterator known = gaps.find(key);

    if (known != gaps.end())
        return known->second;

    const double measured = gap(candidate, from, to);
    gaps[key] = measured;

    return measured;
}

void MeasuredPullback::take_breaks() {

    const std::vector<double>& world_knots = world.m_nurbsknot;
    std::vector<double> candidates = pullback_breaks(surface, world, tolerance);
    candidates.insert(candidates.end(), world_knots.begin(), world_knots.end());
    std::sort(candidates.begin(), candidates.end());

    for (double t : candidates) {
        if (std::abs(t - world.domain_start()) <= hair || std::abs(t - world.domain_end()) <= hair)
            continue;

        if (breaks.empty() || t - breaks.back() > hair)
            breaks.push_back(t);
        else if (std::find(world_knots.begin(), world_knots.end(), t) != world_knots.end())
            breaks.back() = t;
    }
}

std::vector<double> MeasuredPullback::loose_middles(
    const NurbsCurve& candidate,
    const std::vector<double>& spans
) {

    std::vector<double> halved;
    std::map<double, double> halves;

    for (size_t i = 1; i < spans.size(); ++i) {
        const double measured = span_gap(candidate, spans[i - 1], spans[i]);

        if (!(measured > enough))
            continue;

        std::map<double, double>::const_iterator parent = parents.find(spans[i - 1]);

        if (parent == parents.end())
            parent = parents.find(spans[i]);

        if (parent != parents.end() && measured >= 0.5 * parent->second)
            continue;

        halved.push_back(std::midpoint(spans[i - 1], spans[i]));
        halves[halved.back()] = measured;
    }

    parents = std::move(halves);

    return halved;
}

bool MeasuredPullback::insert(const std::vector<double>& halved) {

    for (double t : halved) {
        const size_t i = static_cast<size_t>(
            std::lower_bound(run.ts.begin(), run.ts.end(), t) - run.ts.begin()
        );

        if (!(i > 0 && i < run.ts.size() && t - run.ts[i - 1] > hair && run.ts[i] - t > hair))
            return false;

        run.uv.insert(run.uv.begin() + i, at(t));
        run.ts.insert(run.ts.begin() + i, t);
    }

    return true;
}

NurbsCurve MeasuredPullback::fit() {

    take_breaks();
    run.ts.push_back(samples.ts.front());
    run.ts.insert(run.ts.end(), breaks.begin(), breaks.end());
    run.ts.push_back(samples.ts.back());

    for (double t : run.ts)
        run.uv.push_back(at(t));

    for (int pass = 0; pass < 16 && run.ts.size() <= 129; ++pass) {
        const NurbsCurve proposal = QuinticPullback{run, breaks, surface, world, jets, {}}.curve();

        if (!proposal.is_valid() || proposal.domain() != world.domain())
            return {};

        const std::vector<double> spans = proposal.get_span_vector();
        std::vector<double> halved = loose_middles(proposal, spans);

        if (halved.empty()) {
            if (curve_surface_intersection::same_parameter(
                world,
                proposal,
                surface,
                tolerance
            ) == curve_surface_intersection::ParameterMatch::Matched)
                return proposal;

            for (size_t i = 1; i < spans.size(); ++i)
                halved.push_back(std::midpoint(spans[i - 1], spans[i]));
        }

        if (!insert(halved))
            return {};
    }

    return {};
}

/// Largest coordinate of a curve's control points.
static double curve_reach(const NurbsCurve& curve) {

    double reach = 0.0;

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point point = curve.get_cv(i);
        reach = std::max({reach, std::abs(point[0]), std::abs(point[1]), std::abs(point[2])});
    }

    return reach;
}

/// Records the partition work of a certificate while it lives.
struct PartitionScope {
    curve_surface_intersection::parameter_diagnostics::Partition* previous =
        curve_surface_intersection::parameter_diagnostics::active; // Record before.

    /// Put the earlier record back.
    ~PartitionScope() {
        curve_surface_intersection::parameter_diagnostics::active = previous;
    }
};

/// Weights of a rational curve as a curve of the same basis; false on a bad weight.
static bool weight_function(const NurbsCurve& world, NurbsCurve& weight) {

    weight = NurbsCurve(
        3,
        false,
        world.order(),
        world.cv_count()
    );
    weight.m_nurbsknot = world.m_nurbsknot;

    for (int i = 0; i < world.cv_count(); ++i) {
        const double value = world.weight(i);

        if (!(value > 0) || !std::isfinite(value) || !weight.set_cv(i, {value, 0, 0}))
            return false;
    }

    return true;
}

/// Insert knots until both curves have the same knot vector; false when they cannot.
static bool share_knots(NurbsCurve& first, NurbsCurve& second) {

    std::vector<double> knots = first.m_nurbsknot;
    knots.insert(knots.end(), second.m_nurbsknot.begin(), second.m_nurbsknot.end());
    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end()), knots.end());

    for (double knot : knots) {
        const int a = static_cast<int>(
            std::count(first.m_nurbsknot.begin(), first.m_nurbsknot.end(), knot)
        );
        const int b = static_cast<int>(
            std::count(second.m_nurbsknot.begin(), second.m_nurbsknot.end(), knot)
        );
        const int multiplicity = std::max(a, b);

        if (a < multiplicity && !first.insert_nurbsknot(knot, multiplicity))
            return false;

        if (b < multiplicity && !second.insert_nurbsknot(knot, multiplicity))
            return false;

        if (first.cv_count() > 32770 || second.cv_count() > 32770)
            return false;
    }

    return first.m_nurbsknot == second.m_nurbsknot && first.cv_count() == second.cv_count();
}

/// Rational cubic with this numerator and denominator, invalid on a bad control point.
static NurbsCurve rational_quotient(const NurbsCurve& numerator, const NurbsCurve& weight) {

    NurbsCurve result(
        3,
        true,
        4,
        numerator.cv_count()
    );
    result.m_nurbsknot = numerator.m_nurbsknot;

    for (int i = 0; i < result.cv_count(); ++i) {
        const double w = weight.cv(i)[0];
        const Point point = numerator.get_cv(i);

        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(point[d]))
                return {};

        if (!(w > 0) || !std::isfinite(w) ||
            !result.set_cv_4d(
                i,
                point[0],
                point[1],
                point[2],
                w
            ))
            return {};
    }

    return result;
}

/// Rational interpolant of a run over the denominator of the world curve, invalid when it has none.
static NurbsCurve world_denominator_run_proposal(
    const LocalRun& run,
    const std::vector<double>& cuts
) {

    const NurbsCurve& world = run.world;

    if (!world.is_rational() || world.degree() > 3 || world.degree() < 1)
        return {};

    try {
        NurbsCurve weight;

        if (!weight_function(world, weight))
            return {};

        NurbsCurve numerator = interpolated_run(
            LocalRun{run.local, run.ts, run.origin, run.surface, world, &weight},
            cuts
        );

        if (!numerator.is_valid() || numerator.is_rational() || numerator.degree() > 3 ||
            numerator.domain() != world.domain())
            return {};

        if (numerator.degree() < 3 && !numerator.increase_degree(3))
            return {};

        if (weight.degree() < 3 && !weight.increase_degree(3))
            return {};

        if (!weight.is_valid() || weight.domain() != world.domain() ||
            !share_knots(numerator, weight))
            return {};

        const NurbsCurve result = rational_quotient(numerator, weight);

        if (result.is_valid() && result.domain() == world.domain())
            return result;
    } catch (const std::exception&) {
        return {};
    }

    return {};
}

/// Pcurve of a world curve from pull-back samples, refined until the certificate accepts it.
struct CertifiedPullback {
    const NurbsSurface& surface; // Surface pulled back to.
    const NurbsCurve& world; // Curve pulled back.
    PullbackRun samples; // Samples so far.
    double tolerance; // Tolerance of the certificate.
    bool observing; // Whether a failure is recorded.
    curve_surface_intersection::ParameterMatch affine_match =
        curve_surface_intersection::ParameterMatch::Mismatched; // Verdict on the straight pcurve.
    std::string affine_diagnostic; // Its diagnostic.
    PullbackRun original_samples; // Samples as given, when observing.
    PullbackRun projected_samples; // Samples after projection, when observing.
    NurbsCurve first_fit; // First fit, when observing.
    NurbsCurve final_fit; // Last fit, when observing.
    std::vector<nlohmann::ordered_json> history; // One row per fit, when observing.
    std::vector<double> chart_cuts; // Chart breaks, taken after the first failure.
    std::string diagnostic; // Diagnostic of the last certificate.
    curve_surface_intersection::ParameterFailure failure; // Failure of the last certificate.

    /// Take the curve and its samples.
    CertifiedPullback(
        const NurbsSurface& onto,
        const NurbsCurve& source,
        PullbackRun run,
        double tol
    );

    /// Throw unless the samples cover the curve in strictly rising parameters.
    void check_samples() const;

    /// Drop samples one rounding from a neighbour, the ends kept.
    void drop_crowded_samples();

    /// Straight pcurve between the end samples; the verdict goes to affine_match.
    NurbsCurve affine_seed();

    /// Project every sample onto the surface.
    void project_samples();

    /// Interpolant of the samples in this iteration.
    NurbsCurve propose(int iteration) const;

    /// Quintic proposal for samples the interpolation fails on; throws when it loses the range too.
    NurbsCurve range_proposal(int iteration) const;

    /// Record a proposal that lost the range of the curve.
    void observe_range(int iteration, const NurbsCurve& result) const;

    /// Whether the certificate accepts a fit.
    bool certify(const NurbsCurve& result, int iteration);

    /// Add samples after a failure; false when the budget is spent.
    bool refine(const NurbsCurve& result);

    /// Gaps of the first fit at the ends.
    nlohmann::ordered_json endpoints_observation() const;

    /// Record that no fit was accepted.
    void observe() const;

    /// The certified pcurve; throws when none is found.
    NurbsCurve curve();
};

CertifiedPullback::CertifiedPullback(
    const NurbsSurface& onto,
    const NurbsCurve& source,
    PullbackRun run,
    double tol
)
    : surface(onto),
    world(source),
    samples(std::move(run)),
    tolerance(tol),
    observing(!environment_value("LAIKA_ANALYTIC_PULLBACK_FAILURE").empty()) {
}

void CertifiedPullback::check_samples() const {

    if (samples.ts.size() > 32768)
        throw std::runtime_error("Analytic pullback initial sample budget exceeded");

    if (samples.ts.size() < 2 || samples.ts.size() != samples.uv.size() ||
        samples.ts.front() != world.domain_start() || samples.ts.back() != world.domain_end())
        throw std::runtime_error(
            "Analytic pullback samples lost their original world parameter range"
        );

    for (size_t i = 0; i < samples.ts.size(); ++i)
        if (!std::isfinite(samples.ts[i]) || (i && samples.ts[i] <= samples.ts[i - 1]))
            throw std::runtime_error("Analytic pullback raw parameters are not strictly ordered");
}

void CertifiedPullback::drop_crowded_samples() {
    for (size_t i = 1; i < samples.ts.size() && samples.ts.size() > 2;) {
        const double inside = std::midpoint(samples.ts[i - 1], samples.ts[i]);

        if (inside > samples.ts[i - 1] && inside < samples.ts[i]) {
            ++i;
            continue;
        }

        size_t drop = i;

        if (i + 1 == samples.ts.size())
            drop = i - 1;

        samples.ts.erase(samples.ts.begin() + drop);
        samples.uv.erase(samples.uv.begin() + drop);

        if (drop < i)
            --i;
    }
}

NurbsCurve CertifiedPullback::affine_seed() {

    NurbsCurve seed(
        3,
        false,
        2,
        2
    );
    seed.m_nurbsknot = {world.domain_start(), world.domain_end()};
    seed.set_cv(0, samples.uv.front());
    seed.set_cv(1, samples.uv.back());
    const double middle = std::midpoint(world.domain_start(), world.domain_end());
    const xyz seed_middle = seed.point(middle);
    const xyz world_middle = world.point(middle);
    const xyz lifted = surface.point(seed_middle[0], seed_middle[1]);
    const double size = std::max({
        std::abs(world_middle[0]),
        std::abs(world_middle[1]),
        std::abs(world_middle[2]),
        std::abs(lifted[0]),
        std::abs(lifted[1]),
        std::abs(lifted[2])
    });

    if (observing || !(lifted.distance(world_middle) > tolerance + 1e-9 * size))
        affine_match = curve_surface_intersection::same_parameter(
            world,
            seed,
            surface,
            tolerance,
            &affine_diagnostic
        );

    return seed;
}

void CertifiedPullback::project_samples() {

    const NurbsSurface conditioned = conditioned_surface(surface);

    for (size_t i = 0; i < samples.ts.size(); ++i) {
        const Point before = samples.uv[std::max(i, size_t{1}) - 1];
        const Point after = samples.uv[std::min(i + 1, samples.uv.size() - 1)];
        samples.uv[i] = conditioned_proposal(
            surface,
            conditioned,
            world,
            samples.ts[i],
            samples.uv[i],
            before,
            after
        );
    }
}

void CertifiedPullback::observe_range(int iteration, const NurbsCurve& result) const {

    const Point origin = samples.uv.front();
    observe_analytic_route_failure({
        {"schema", "analytic_route_failure_v1"},
        {"stage", "constructor_raw_range"},
        {"world", world.jsondump()},
        {"surface", surface.jsondump()},
        {"tolerance", tolerance},
        {"iteration", iteration},
        {"samples", raw_run_observation(samples)},
        {"chart_cuts", chart_cuts},
        {"local_origin", {origin[0], origin[1], origin[2]}},
        {"candidate", result.jsondump()}
    });
}

/// Translate a curve, rational or not.
static void shift_curve(NurbsCurve& curve, const Point& offset) {
    for (int i = 0; i < curve.cv_count(); ++i) {
        for (int d = 0; d < 3; ++d) {
            if (curve.is_rational())
                curve.cv(i)[d] += offset[d] * curve.weight(i);
            else
                curve.cv(i)[d] += offset[d];
        }
    }
}

NurbsCurve CertifiedPullback::range_proposal(int iteration) const {

    const NurbsCurve result = quintic_run_proposal(
        samples,
        chart_cuts,
        surface,
        world
    );

    if (result.is_valid() && result.domain() == world.domain())
        return result;

    if (observing_analytic_route())
        observe_range(iteration, result);

    throw std::runtime_error(
        "Analytic pullback interpolation changed the original raw parameter range"
    );
}

NurbsCurve CertifiedPullback::propose(int iteration) const {

    const Point origin = samples.uv.front();
    std::vector<Point> local = samples.uv;

    for (Point& point : local)
        for (int d = 0; d < 3; ++d)
            point[d] -= origin[d];

    const LocalRun run{local, samples.ts, origin, surface, world, nullptr};
    NurbsCurve result;

    if (iteration > 0)
        result = world_denominator_run_proposal(run, chart_cuts);

    if (!result.is_valid())
        result = interpolated_run(run, chart_cuts);

    if (!result.is_valid() || result.domain() != world.domain())
        return range_proposal(iteration);

    shift_curve(result, origin);

    if (iteration == 0)
        return result;

    NurbsCurve higher = quintic_run_proposal(
        samples,
        chart_cuts,
        surface,
        world
    );

    if (higher.is_valid() && higher.domain() == world.domain() &&
        pullback_proposal_score(
            higher,
            samples,
            surface,
            world
        ) <
        pullback_proposal_score(
            result,
            samples,
            surface,
            world
        ))
        return higher;

    return result;
}

bool CertifiedPullback::certify(const NurbsCurve& result, int iteration) {

    failure = {};

    if (!observing)
        return curve_surface_intersection::same_parameter(
            world,
            result,
            surface,
            tolerance,
            &diagnostic,
            &failure
        ) == curve_surface_intersection::ParameterMatch::Matched;

    if (history.empty())
        first_fit = result;

    final_fit = result;
    curve_surface_intersection::parameter_diagnostics::Partition partition;
    const PartitionScope scope;
    curve_surface_intersection::parameter_diagnostics::active = &partition;
    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            world,
            result,
            surface,
            tolerance,
            &diagnostic,
            &failure
        );
    history.push_back({
        {"iteration", iteration},
        {"samples", samples.ts.size()},
        {"pcurve_cv_count", result.cv_count()},
        {"rational_pcurve_proposal", result.is_rational()},
        {"match", static_cast<int>(match)},
        {"diagnostic", diagnostic},
        {"failure_kind", static_cast<int>(failure.kind)},
        {"has_interval", failure.has_interval},
        {"has_point", failure.has_point},
        {"raw_curve_interval", failure.curve_interval},
        {"raw_pcurve_interval", failure.pcurve_interval},
        {"raw_curve_point", failure.curve_point},
        {"partition_calls", partition.calls},
        {"normalized", partition.normalized},
        {"cuts", partition.cuts},
        {"world_spans", partition.world_spans},
        {"pcurve_spans", partition.pcurve_spans}
    });

    return match == curve_surface_intersection::ParameterMatch::Matched;
}

bool CertifiedPullback::refine(const NurbsCurve& result) {

    if (chart_cuts.empty()) {
        chart_cuts = pullback_breaks(surface, world, tolerance);

        if (chart_cuts.size() > 2)
            return true;
    }

    if (refine_pullback_failure(
        samples,
        failure,
        surface,
        world,
        result,
        tolerance
    ))
        return true;

    if (samples.ts.size() * 2 - 1 > 32768)
        return false;

    samples = halved_run(
        samples,
        std::vector<bool>(samples.ts.size(), true),
        surface,
        world
    );

    return true;
}

nlohmann::ordered_json CertifiedPullback::endpoints_observation() const {

    nlohmann::ordered_json endpoints = nlohmann::ordered_json::array();

    if (history.empty())
        return endpoints;

    for (double t : {world.domain_start(), world.domain_end()}) {
        const Point uv = first_fit.point_at(t);
        const Point w = world.point_at(t);
        const Point lift = surface.point_at(uv[0], uv[1]);
        endpoints.push_back({
            {"parameter", t},
            {"world", {w[0], w[1], w[2]}},
            {"uv", {uv[0], uv[1]}},
            {"lift", {lift[0], lift[1], lift[2]}},
            {"sampled_gap_not_certificate", w.distance(lift)}
        });
    }

    return endpoints;
}

void CertifiedPullback::observe() const {

    nlohmann::ordered_json source = nullptr;
    nlohmann::ordered_json requested = nullptr;
    nlohmann::ordered_json first = nullptr;
    nlohmann::ordered_json last = nullptr;
    int side = -1;

    if (pullback_observation_context) {
        source = pullback_observation_context->source->jsondump();
        requested = {pullback_observation_context->lo, pullback_observation_context->hi};
        side = pullback_observation_context->side;
    }

    if (!history.empty()) {
        first = first_fit.jsondump();
        last = final_fit.jsondump();
    }

    const nlohmann::ordered_json row = {
        {"schema", "native_analytic_pullback_failure_v1"},
        {"tolerance", tolerance},
        {"failure", diagnostic},
        {"history", history},
        {"affine_seed_match", static_cast<int>(affine_match)},
        {"affine_seed_diagnostic", affine_diagnostic},
        {"world", world.jsondump()},
        {"surface", surface.jsondump()},
        {"source_world", source},
        {"source_requested", requested},
        {"source_side", side},
        {"first_pcurve", first},
        {"final_pcurve", last},
        {"original_parameters", original_samples.ts},
        {"original_uv", points_observation(original_samples.uv)},
        {"projected_parameters", projected_samples.ts},
        {"projected_uv", points_observation(projected_samples.uv)},
        {"first_endpoints_diagnostic_only", endpoints_observation()},
        {"final_samples", samples.ts.size()},
        {"geometry_contract", "FIRST and FINAL fitted PC; intermediate iterations metadata only"}
    };
    report_observation(
        "LAIKA_ANALYTIC_PULLBACK_FAILURE",
        row,
        "analytic pullback failure observation",
        "Analytic pullback"
    );
}

NurbsCurve CertifiedPullback::curve() {

    check_samples();
    drop_crowded_samples();
    collapsed_boundary_endpoint_proposal(
        surface,
        world,
        samples,
        tolerance
    );
    const NurbsCurve seed = affine_seed();

    if (affine_match == curve_surface_intersection::ParameterMatch::Matched)
        return seed;

    if (observing)
        original_samples = samples;

    const double enough = fit_gap(tolerance, curve_reach(world));
    const double hair = 1e-9 * (world.domain_end() - world.domain_start());
    const NurbsCurve measured = MeasuredPullback{
        surface,
        world,
        samples,
        tolerance,
        enough,
        hair,
        conditioned_surface(surface),
        {},
        {},
        {},
        {},
        {}
    }.fit();

    if (measured.is_valid())
        return measured;

    project_samples();

    if (observing)
        projected_samples = samples;

    for (int iteration = 0; iteration < 19 && samples.ts.size() <= 32768; ++iteration) {
        const NurbsCurve result = propose(iteration);

        if (certify(result, iteration))
            return result;

        if (!refine(result))
            break;
    }

    if (observing)
        observe();

    throw std::runtime_error(
        "Analytic pullback did not obtain a complete paired-parameter certificate: " + diagnostic
    );
}

/// Certified pcurve of a world curve from pull-back samples; throws when none is found.
static NurbsCurve certified_run_curve(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    PullbackRun samples,
    double tolerance
) {
    return CertifiedPullback(
        surface,
        world,
        std::move(samples),
        tolerance
    )
        .curve();
}

/// Append the wrapped start of a closed curve, shifted by its period, to the samples up to hi.
static void append_wrapped(
    const PullbackRun& head,
    double period,
    double hi,
    PullbackRun& samples
) {
    for (size_t i = 1; i < head.ts.size(); ++i) {
        const bool last = i + 1 == head.ts.size();
        double t = head.ts[i] + period;

        if (last)
            t = hi;

        if (t <= samples.ts.back() || (!last && t >= hi))
            continue;

        samples.ts.push_back(t);
        samples.uv.push_back(head.uv[i]);
    }
}

/// Observation of a list of pull-back runs.
static nlohmann::ordered_json runs_observation(const std::vector<PullbackRun>& runs) {

    nlohmann::ordered_json all = nlohmann::ordered_json::array();

    for (const PullbackRun& run : runs)
        all.push_back(raw_run_observation(run));

    return all;
}

/// Certified pcurve of a section piece from its pull-back runs; past the domain end it wraps.
static NurbsCurve run_span(
    const std::vector<PullbackRun>& runs,
    const std::pair<double, double>& domain,
    const NurbsSurface& surface,
    const NurbsCurve& world,
    double tolerance
) {

    const double lo = world.domain_start();
    const double hi = world.domain_end();
    const double period = domain.second - domain.first;
    PullbackRun samples = run_span_samples(runs, lo, std::min(hi, domain.second));

    if (!(hi > domain.second))
        return certified_run_curve(
            surface,
            world,
            std::move(samples),
            tolerance
        );

    const PullbackRun head = run_span_samples(runs, domain.first, hi - period);

    if (samples.ts.empty() || head.ts.empty()) {
        if (observing_analytic_route())
            observe_analytic_route_failure({
                {"schema", "analytic_route_failure_v1"},
                {"stage", "wrapped_raw_range"},
                {"world", world.jsondump()},
                {"surface", surface.jsondump()},
                {"tolerance", tolerance},
                {"source_domain", domain},
                {"requested", {lo, hi}},
                {"period", period},
                {"runs", runs_observation(runs)},
                {"tail", raw_run_observation(samples)},
                {"head", raw_run_observation(head)}
            });

        throw std::runtime_error(
            "Analytic pullback could not preserve a wrapped raw parameter range"
        );
    }

    append_wrapped(
        head,
        period,
        hi,
        samples
    );

    return certified_run_curve(
        surface,
        world,
        std::move(samples),
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Coaxial quadric pairs
// ═══════════════════════════════════════════════════════════════════════════
/// Distance of p from the axis through apt along adir.
static double point_axis_dist(
    const std::array<double, 3>& apt,
    const std::array<double, 3>& adir,
    const std::array<double, 3>& p
) {

    std::array<double, 3> u = ssi_unit(adir);
    std::array<double, 3> dp{p[0] - apt[0], p[1] - apt[1], p[2] - apt[2]};
    double t = ssi_dot(dp, u);
    std::array<double, 3> perp{dp[0] - t * u[0], dp[1] - t * u[1], dp[2] - t * u[2]};

    return std::sqrt(ssi_dot(perp, perp));
}

/// Coordinate of p along the axis through apt along adir.
static double axial_coord(
    const std::array<double, 3>& apt,
    const std::array<double, 3>& adir,
    const std::array<double, 3>& p
) {

    std::array<double, 3> u = ssi_unit(adir);

    return (p[0] - apt[0]) * u[0] + (p[1] - apt[1]) * u[1] + (p[2] - apt[2]) * u[2];
}

/// Whether two axes coincide within tol.
static bool axes_coaxial(
    const std::array<double, 3>& p1,
    const std::array<double, 3>& d1,
    const std::array<double, 3>& p2,
    const std::array<double, 3>& d2,
    double tol
) {

    std::array<double, 3> u1 = ssi_unit(d1);
    std::array<double, 3> u2 = ssi_unit(d2);
    std::array<double, 3> cx = ssi_cross(u1, u2);

    if (std::sqrt(ssi_dot(cx, cx)) > tol)
        return false;

    return point_axis_dist(p1, u1, p2) <= tol;
}

/// Axial extent of the surface along the cylinder axis.
static void cyl_span(
    const NurbsSurface& srf,
    const std::array<double, 3>& apt,
    const std::array<double, 3>& adir,
    double& smin,
    double& smax
) {

    std::array<double, 3> u = ssi_unit(adir);
    const std::pair<double, double> domain_u = srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    double um = 0.5 * (u0 + u1);
    smin = 1e300;
    smax = -1e300;

    for (double vv : {v0, v1}) {
        Point p = srf.point_at(um, vv);
        double s = (p[0] - apt[0]) * u[0] + (p[1] - apt[1]) * u[1] + (p[2] - apt[2]) * u[2];
        smin = std::min(smin, s);
        smax = std::max(smax, s);
    }
}

/// Closest point of two lines, false when parallel.
static bool lines_closest_point(
    const std::array<double, 3>& p1,
    const std::array<double, 3>& d1,
    const std::array<double, 3>& p2,
    const std::array<double, 3>& d2,
    double tol,
    std::array<double, 3>& pout
) {

    std::array<double, 3> u = ssi_unit(d1);
    std::array<double, 3> v = ssi_unit(d2);
    std::array<double, 3> w0{p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]};
    double a = ssi_dot(u, u);
    double b = ssi_dot(u, v);
    double c = ssi_dot(v, v);
    double d = ssi_dot(u, w0);
    double e = ssi_dot(v, w0);
    double den = a * c - b * b;

    if (std::abs(den) < 1e-12)
        return false;

    double sc = (b * e - c * d) / den;
    double tc = (a * e - b * d) / den;
    std::array<double, 3> q1{p1[0] + sc * u[0], p1[1] + sc * u[1], p1[2] + sc * u[2]};
    std::array<double, 3> q2{p2[0] + tc * v[0], p2[1] + tc * v[1], p2[2] + tc * v[2]};
    std::array<double, 3> diff{q1[0] - q2[0], q1[1] - q2[1], q1[2] - q2[2]};

    if (std::sqrt(ssi_dot(diff, diff)) > tol)
        return false;

    pout = std::array<double, 3>{
        0.5 * (q1[0] + q2[0]),
        0.5 * (q1[1] + q2[1]),
        0.5 * (q1[2] + q2[2])
    };

    return true;
}

/// Circles of radius rad around the unit axis w through center at axial offsets zs.
static void axis_circles(
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    const std::vector<double>& zs,
    double rad,
    std::vector<NurbsCurve>& out
) {

    std::array<double, 3> xa;
    std::array<double, 3> ya;
    std::tie(xa, ya) = ortho_basis(w);

    for (double z : zs) {
        std::array<double, 3> cc{center[0] + z * w[0], center[1] + z * w[1], center[2] + z * w[2]};
        out.push_back(exact_circle(
            cc[0],
            cc[1],
            cc[2],
            xa,
            ya,
            rad
        ));
    }
}

/// Coaxial cylinder-sphere section: circles.
static bool ssi_cylinder_sphere(
    const RecogSurface& cyl,
    const RecogSurface& sph,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> p = cyl.p1;
    std::array<double, 3> w = ssi_unit(cyl.p2);
    double rc = cyl.r;
    std::array<double, 3> center = sph.p1;
    double rsph = sph.r;

    if (point_axis_dist(p, w, center) > ktol)
        return false;

    if (rsph < rc - ktol)
        return true;

    double dist = std::sqrt(std::max(0.0, rsph * rsph - rc * rc));

    if (dist <= ktol) {
        std::array<double, 3> xa;
        std::array<double, 3> ya;
        std::tie(xa, ya) = ortho_basis(w);
        out.push_back(exact_circle(
            center[0],
            center[1],
            center[2],
            xa,
            ya,
            rc
        ));

        return true;
    }

    axis_circles(
        center,
        w,
        {dist, -dist},
        rc,
        out
    );

    return true;
}

/// Coaxial cylinder-cone section: circles.
static bool ssi_cylinder_cone(
    const RecogSurface& cyl,
    const RecogSurface& cone,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> pc = cyl.p1;
    std::array<double, 3> w = ssi_unit(cyl.p2);
    double rc = cyl.r;
    std::array<double, 3> apex = cone.p1;
    std::array<double, 3> a = ssi_unit(cone.p2);
    double alpha = cone.r;

    if (!axes_coaxial(
        pc,
        w,
        apex,
        a,
        ktol
    ))
        return false;

    double ta = std::tan(alpha);

    if (ta < 1e-9)
        return false;

    double s = rc / ta;

    if (s < ktol)
        return true;

    axis_circles(
        apex,
        a,
        {s},
        rc,
        out
    );

    return true;
}

/// Real roots of a x^2 + b x + c, one where they agree within tol, none below -tol.
static std::vector<double> close_roots(
    double a,
    double b,
    double c,
    double tol
) {

    const double disc = b * b - 4.0 * a * c;

    if (disc < -tol)
        return {};

    const double sq = std::sqrt(std::max(0.0, disc));

    if (sq <= tol)
        return {-b / (2.0 * a)};

    return {(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)};
}

/// Coaxial cone-sphere section: circles.
static bool ssi_cone_sphere(
    const RecogSurface& cone,
    const RecogSurface& sph,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> apex = cone.p1;
    std::array<double, 3> a = ssi_unit(cone.p2);

    if (point_axis_dist(apex, a, sph.p1) > ktol)
        return false;

    double dsign = axial_coord(apex, a, sph.p1);
    double d = std::abs(dsign);
    std::array<double, 3> dir = a;

    if (d > ktol && dsign < 0.0)
        dir = {-a[0], -a[1], -a[2]};

    double t = std::tan(cone.r);
    double t2 = t * t;
    std::array<double, 3> xa;
    std::array<double, 3> ya;
    std::tie(xa, ya) = ortho_basis(a);

    for (double x : close_roots(
        1.0 + t2,
        2.0 * t2 * d,
        t2 * d * d - sph.r * sph.r,
        ktol
    )) {
        double sAx = d + x;
        double rr = t * sAx;

        if (sAx < ktol || rr < ktol)
            continue;

        const std::array<double, 3> cc = ssi_along(apex, sAx, dir);
        out.push_back(exact_circle(
            cc[0],
            cc[1],
            cc[2],
            xa,
            ya,
            rr
        ));
    }

    return true;
}

/// Points where the section circles of two parallel cylinders at axis distance d meet.
static std::vector<std::array<double, 3>> parallel_cylinder_feet(
    const std::array<double, 3>& p1,
    const std::array<double, 3>& w1,
    double r1,
    const std::array<double, 3>& p2,
    double r2,
    double d,
    double ktol
) {

    double off = ssi_dot(std::array<double, 3>{p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]}, w1);
    std::array<double, 3> p2p{p2[0] - off * w1[0], p2[1] - off * w1[1], p2[2] - off * w1[2]};
    std::array<double, 3> xdir = ssi_unit(
        std::array<double, 3>{p2p[0] - p1[0], p2p[1] - p1[1], p2p[2] - p1[2]}
    );
    std::array<double, 3> ydir = ssi_unit(ssi_cross(w1, xdir));
    double aa = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
    double h = std::sqrt(std::max(0.0, r1 * r1 - aa * aa));
    std::array<double, 3> foot{p1[0] + aa * xdir[0], p1[1] + aa * xdir[1], p1[2] + aa * xdir[2]};
    std::vector<std::array<double, 3>> feet;

    if (h <= ktol) {
        feet.push_back(foot);
    } else {
        feet.push_back(
            std::array<double, 3>{
                foot[0] + h * ydir[0],
                foot[1] + h * ydir[1],
                foot[2] + h * ydir[2]
            }
        );
        feet.push_back(
            std::array<double, 3>{
                foot[0] - h * ydir[0],
                foot[1] - h * ydir[1],
                foot[2] - h * ydir[2]
            }
        );
    }

    return feet;
}

/// Common extent of two surfaces along the axis w through p.
static std::pair<double, double> common_span(
    const NurbsSurface& sa,
    const NurbsSurface& sb,
    const std::array<double, 3>& p,
    const std::array<double, 3>& w
) {

    double s0a;
    double s1a;
    double s0b;
    double s1b;
    cyl_span(
        sa,
        p,
        w,
        s0a,
        s1a
    );
    cyl_span(
        sb,
        p,
        w,
        s0b,
        s1b
    );

    return {std::max(s0a, s0b), std::min(s1a, s1b)};
}

/// Parallel cylinders: shared ruling lines, false when coaxial with equal radii.
static bool ssi_parallel_cylinders(
    const NurbsSurface& sa,
    const RecogSurface& ra,
    const NurbsSurface& sb,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> p1 = ra.p1;
    std::array<double, 3> w1 = ssi_unit(ra.p2);
    double d = point_axis_dist(p1, w1, rb.p1);

    if (d <= ktol)
        return std::abs(ra.r - rb.r) > ktol;

    if (d > ra.r + rb.r + ktol || d < std::abs(ra.r - rb.r) - ktol)
        return true;

    const std::pair<double, double> span = common_span(
        sa,
        sb,
        p1,
        w1
    );

    if (span.second - span.first <= ktol)
        return true;

    for (const std::array<double, 3>& bp : parallel_cylinder_feet(
        p1,
        w1,
        ra.r,
        rb.p1,
        rb.r,
        d,
        ktol
    )) {
        NurbsCurve line = axis_segment(
            bp,
            w1,
            span.first,
            span.second
        );
        line.set_domain(0.0, 1.0);
        out.push_back(line);
    }

    return true;
}

/// The two ellipses of equal cylinders whose axes meet in p; false when nearly parallel.
static bool steinmetz_ellipses(
    const std::array<double, 3>& p,
    const std::array<double, 3>& w1,
    const std::array<double, 3>& w2,
    double r,
    std::vector<NurbsCurve>& out
) {

    double ang = std::acos(std::max(-1.0, std::min(1.0, ssi_dot(w1, w2))));
    double sh = std::sin(0.5 * ang);
    double ch = std::cos(0.5 * ang);

    if (sh < 1e-9 || ch < 1e-9)
        return false;

    std::array<double, 3> minor = ssi_unit(ssi_cross(w1, w2));
    std::array<double, 3> maj1 = ssi_unit(
        std::array<double, 3>{w1[0] + w2[0], w1[1] + w2[1], w1[2] + w2[2]}
    );
    std::array<double, 3> maj2 = ssi_unit(ssi_between(w2, w1));
    out.push_back(exact_ellipse(
        p[0],
        p[1],
        p[2],
        maj1,
        minor,
        r / sh,
        r
    ));
    out.push_back(exact_ellipse(
        p[0],
        p[1],
        p[2],
        maj2,
        minor,
        r / ch,
        r
    ));

    return true;
}

/// Cylinder-cylinder section: lines when parallel, Steinmetz ellipses when equal axes meet.
static bool ssi_cylinder_cylinder(
    const NurbsSurface& sa,
    const RecogSurface& ra,
    const NurbsSurface& sb,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> w1 = ssi_unit(ra.p2);
    std::array<double, 3> w2 = ssi_unit(rb.p2);
    std::array<double, 3> cx = ssi_cross(w1, w2);

    if (std::sqrt(ssi_dot(cx, cx)) <= ktol)
        return ssi_parallel_cylinders(
            sa,
            ra,
            sb,
            rb,
            out
        );

    double rmax = std::max(ra.r, rb.r);

    if (rmax < 1e-12 || std::abs(ra.r - rb.r) / rmax > 1e-6)
        return false;

    std::array<double, 3> pint;

    if (!lines_closest_point(
        ra.p1,
        w1,
        rb.p1,
        w2,
        ktol,
        pint
    ))
        return false;

    return steinmetz_ellipses(
        pint,
        w1,
        w2,
        0.5 * (ra.r + rb.r),
        out
    );
}

/// Exact circles of a coaxial cylinder-torus pair.
static bool ssi_cylinder_torus(
    const RecogSurface& cyl,
    const RecogSurface& tor,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> p = cyl.p1;
    std::array<double, 3> wc = ssi_unit(cyl.p2);
    double rc = cyl.r;
    std::array<double, 3> center = tor.p1;
    std::array<double, 3> w = ssi_unit(tor.p2);
    double rmaj = tor.r;
    double r = tor.r2;

    if (r >= rmaj - ktol)
        return false;

    if (!axes_coaxial(
        p,
        wc,
        center,
        w,
        ktol
    ))
        return false;

    double dr = rc - rmaj;
    double h2 = r * r - dr * dr;

    if (h2 < -ktol)
        return true;

    double h = std::sqrt(std::max(0.0, h2));

    if (h <= ktol)
        axis_circles(
            center,
            w,
            {0.0},
            rc,
            out
        );
    else
        axis_circles(
            center,
            w,
            {h, -h},
            rc,
            out
        );

    return true;
}

/// Circles of a coaxial cone and one side (rsign = +rmaj or -rmaj) of the torus tube.
static void cone_torus_circles(
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double t,
    double za,
    double r,
    double rsign,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    const double qc = (t * za + rsign) * (t * za + rsign) - r * r;

    for (double z : close_roots(
        t * t + 1.0,
        -2.0 * t * (t * za + rsign),
        qc,
        ktol
    )) {
        double rad = t * std::abs(z - za);

        if (rad < ktol)
            continue;

        axis_circles(
            center,
            w,
            {z},
            rad,
            out
        );
    }
}

/// Coaxial cone-torus section: circles.
static bool ssi_cone_torus(
    const RecogSurface& cone,
    const RecogSurface& tor,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> apex = cone.p1;
    std::array<double, 3> a = ssi_unit(cone.p2);
    double alpha = cone.r;
    std::array<double, 3> center = tor.p1;
    std::array<double, 3> w = ssi_unit(tor.p2);
    double rmaj = tor.r;
    double r = tor.r2;

    if (r >= rmaj - ktol)
        return false;

    if (!axes_coaxial(
        apex,
        a,
        center,
        w,
        ktol
    ))
        return false;

    double t = std::tan(alpha);

    if (t < 1e-9)
        return false;

    double za = axial_coord(center, w, apex);
    cone_torus_circles(
        center,
        w,
        t,
        za,
        r,
        +rmaj,
        out
    );
    cone_torus_circles(
        center,
        w,
        t,
        za,
        r,
        -rmaj,
        out
    );

    return true;
}

/// Circles where the tube circle of radius r meets the circle of radius r2 offset by (dx, dz).
static void meridian_circles(
    const std::array<double, 3>& center,
    const std::array<double, 3>& w,
    double rmaj,
    double r,
    double dx,
    double dz,
    double r2,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    double d = std::sqrt(dx * dx + dz * dz);
    double aa = 0.5 * (r * r - r2 * r2 + d * d) / d;
    double h = std::sqrt(std::max(0.0, r * r - aa * aa));
    double dirx = dx / d;
    double dirz = dz / d;
    double phx = rmaj + aa * dirx;
    double phz = aa * dirz;
    double perpx = -dirz;
    double perpz = dirx;
    std::vector<int> signs;

    if (h <= ktol)
        signs = std::vector<int>{0};
    else
        signs = std::vector<int>{+1, -1};

    for (int s : signs) {
        double xi = phx + s * h * perpx;
        double z = phz + s * h * perpz;
        double rad = std::abs(xi);

        if (rad < ktol)
            continue;

        axis_circles(
            center,
            w,
            {z},
            rad,
            out
        );
    }
}

/// Coaxial sphere-torus section: circles.
static bool ssi_sphere_torus(
    const RecogSurface& sph,
    const RecogSurface& tor,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> sc = sph.p1;
    double rsph = sph.r;
    std::array<double, 3> center = tor.p1;
    std::array<double, 3> w = ssi_unit(tor.p2);
    double rmaj = tor.r;
    double r = tor.r2;

    if (r >= rmaj - ktol)
        return false;

    if (point_axis_dist(center, w, sc) > ktol)
        return false;

    double zs = axial_coord(center, w, sc);
    double d = std::sqrt(rmaj * rmaj + zs * zs);

    if (d < ktol)
        return true;

    if (d - ktol > r + rsph || d + ktol < std::abs(r - rsph))
        return true;

    meridian_circles(
        center,
        w,
        rmaj,
        r,
        0.0 - rmaj,
        zs - 0.0,
        rsph,
        out
    );

    return true;
}

/// Spiric loop frame of two equal parallel-axis tori.
struct SpiricFrame {
    std::array<double, 3> c1; // First torus center.
    std::array<double, 3> ex; // Unit direction between the centers.
    std::array<double, 3> ey; // Unit axis cross ex.
    std::array<double, 3> w; // Unit common axis.
    double rmaj; // Major radius.
    double r; // Minor radius.
    double c; // Half the center distance.
    double be; // Semi-axis of the inner loops.
};

/// In-plane point (x, y) of a spiric loop at tube offset t; false when the loop does not reach t.
static bool spiric_xy(
    const SpiricFrame& f,
    bool inner,
    double t,
    double& x,
    double& y
) {

    if (inner) {
        double g = t / f.c;

        if (std::abs(g) >= 1.0)
            return false;

        x = f.c + f.rmaj * g;
        y = f.be * std::sqrt(1.0 - g * g);

        return true;
    }

    double rho = f.rmaj + t;
    double y2 = rho * rho - f.c * f.c;

    if (y2 <= 0.0)
        return false;

    x = f.c;
    y = std::sqrt(y2);

    return true;
}

/// Both mirrored spiric loops as periodic interpolants, none when either misses a sample.
static void emit_spiric_loops(const SpiricFrame& f, bool inner, std::vector<NurbsCurve>& out) {

    const int n = 512;

    for (int sgn : {+1, -1}) {
        std::vector<Point> pts;
        pts.reserve(n);

        for (int k = 0; k < n; ++k) {
            double phi = 2.0 * std::numbers::pi * k / n;
            double t = f.r * std::cos(phi);
            double z = f.r * std::sin(phi);
            double x;
            double y;

            if (!spiric_xy(
                f,
                inner,
                t,
                x,
                y
            ))
                return;

            double yy = sgn * y;

            pts.push_back(Point(
                f.c1[0] + x * f.ex[0] + yy * f.ey[0] + z * f.w[0],
                f.c1[1] + x * f.ex[1] + yy * f.ey[1] + z * f.w[1],
                f.c1[2] + x * f.ex[2] + yy * f.ey[2] + z * f.w[2]
            ));
        }

        NurbsCurve loop = NurbsCurve::create_interpolated(pts, CurveNurbsKnotStyle::ChordPeriodic);

        if (loop.is_valid()) {
            loop.set_domain(0.0, 1.0);
            out.push_back(loop);
        }
    }
}

/// Exact spiric loops of two equal parallel-axis tori.
static bool ssi_torus_torus_spiric(
    const RecogSurface& ta,
    const RecogSurface& tb,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> c1 = ta.p1;
    std::array<double, 3> w = ssi_unit(ta.p2);
    std::array<double, 3> c2 = tb.p1;
    std::array<double, 3> cxw = ssi_cross(w, ssi_unit(tb.p2));

    if (std::sqrt(ssi_dot(cxw, cxw)) > ktol || std::abs(ta.r2 - tb.r2) > ktol ||
        std::abs(ta.r - tb.r) > ktol)
        return false;

    if (std::abs(axial_coord(c1, w, c2)) > ktol)
        return false;

    std::array<double, 3> dp{c2[0] - c1[0], c2[1] - c1[1], c2[2] - c1[2]};
    double hax = ssi_dot(dp, w);
    std::array<double, 3> ex{dp[0] - hax * w[0], dp[1] - hax * w[1], dp[2] - hax * w[2]};
    double d = std::sqrt(ssi_dot(ex, ex));

    if (d <= ktol)
        return false;

    ex = std::array<double, 3>{ex[0] / d, ex[1] / d, ex[2] / d};
    SpiricFrame
        f{c1, ex, ssi_cross(w, ex), w, 0.5 * (ta.r + tb.r), 0.5 * (ta.r2 + tb.r2), 0.5 * d, 0.0};

    if (std::abs(f.rmaj - f.c) <= ktol)
        return false;

    double lo2 = (f.rmaj - f.r) * (f.rmaj - f.r) - f.c * f.c;
    double hi2 = (f.rmaj + f.r) * (f.rmaj + f.r) - f.c * f.c;

    if (hi2 > ktol && lo2 <= ktol)
        return false;

    if (f.rmaj > f.c && f.r >= f.c - ktol)
        return false;

    if (lo2 > ktol)
        emit_spiric_loops(f, false, out);

    if (f.rmaj > f.c + ktol) {
        f.be = std::sqrt(f.rmaj * f.rmaj - f.c * f.c);
        emit_spiric_loops(f, true, out);
    }

    return true;
}

/// Coaxial torus-torus section: circles.
static bool ssi_torus_torus(
    const RecogSurface& ta,
    const RecogSurface& tb,
    std::vector<NurbsCurve>& out
) {

    const double ktol = 1e-6;
    std::array<double, 3> c1 = ta.p1;
    std::array<double, 3> w = ssi_unit(ta.p2);
    double rmaj1 = ta.r;
    double r1 = ta.r2;
    std::array<double, 3> c2 = tb.p1;
    std::array<double, 3> w2 = ssi_unit(tb.p2);
    double rmaj2 = tb.r;
    double r2 = tb.r2;

    if (r1 >= rmaj1 - ktol || r2 >= rmaj2 - ktol)
        return false;

    if (!axes_coaxial(
        c1,
        w,
        c2,
        w2,
        ktol
    ))
        return ssi_torus_torus_spiric(ta, tb, out);

    double z2 = axial_coord(c1, w, c2);
    double dxR = rmaj2 - rmaj1;
    double d = std::sqrt(dxR * dxR + z2 * z2);

    if (d < ktol)
        return false;

    if (d - ktol > r1 + r2 || d + ktol < std::abs(r1 - r2))
        return true;

    meridian_circles(
        c1,
        w,
        rmaj1,
        r1,
        dxR,
        z2,
        r2,
        out
    );

    return true;
}

/// Exact sphere-sphere circle.
static void ssi_sphere_sphere(
    const RecogSurface& ra,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out
) {

    std::array<double, 3> c1 = ra.p1;
    double r1 = ra.r;
    std::array<double, 3> c2 = rb.p1;
    double r2 = rb.r;
    std::array<double, 3> dv{c2[0] - c1[0], c2[1] - c1[1], c2[2] - c1[2]};
    double dist = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
    double tan_tol = (r1 + r2) * 1e-9;

    if (dist <= 1e-12 || dist >= r1 + r2 - tan_tol || dist <= std::abs(r1 - r2) + tan_tol)
        return;

    std::array<double, 3> nu{dv[0] / dist, dv[1] / dist, dv[2] / dist};
    double aa = (dist * dist + r1 * r1 - r2 * r2) / (2.0 * dist);
    double rr2 = r1 * r1 - aa * aa;

    if (rr2 > 0.0)
        axis_circles(
            c1,
            nu,
            {aa},
            std::sqrt(rr2),
            out
        );
}

/// Exact sections of a plane with a recognized surface; false when the case is not analytic.
static bool plane_section_curves(
    const RecogSurface& plane,
    const NurbsSurface& srf,
    const RecogSurface& rs,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    NurbsCurve c3;

    if (rs.kind == RecogSurface::SPHERE) {
        if (ssi_plane_sphere(plane, rs, c3))
            out.push_back(c3);

        return true;
    }

    if (rs.kind == RecogSurface::CYLINDER) {
        if (!ssi_plane_cylinder_lines(
            plane,
            rs,
            srf,
            out
        ) &&
            ssi_plane_cylinder(plane, rs, c3))
            out.push_back(c3);

        return true;
    }

    if (rs.kind == RecogSurface::CONE)
        return ssi_plane_cone(
            plane,
            rs,
            srf,
            out,
            tolerance
        );

    return ssi_plane_torus(plane, rs, out);
}

/// Exact sections of two recognized curved surfaces in one order of their kinds; false for others.
static bool ordered_section_curves(
    const NurbsSurface& a,
    const RecogSurface& ra,
    const NurbsSurface& b,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out
) {

    const RecogSurface::Kind kb = rb.kind;

    if (ra.kind == RecogSurface::CYLINDER && kb == RecogSurface::SPHERE)
        return ssi_cylinder_sphere(ra, rb, out);

    if (ra.kind == RecogSurface::CYLINDER && kb == RecogSurface::CONE)
        return ssi_cylinder_cone(ra, rb, out);

    if (ra.kind == RecogSurface::CYLINDER && kb == RecogSurface::CYLINDER)
        return ssi_cylinder_cylinder(
            a,
            ra,
            b,
            rb,
            out
        );

    if (ra.kind == RecogSurface::CYLINDER && kb == RecogSurface::TORUS)
        return ssi_cylinder_torus(ra, rb, out);

    if (ra.kind == RecogSurface::CONE && kb == RecogSurface::SPHERE)
        return ssi_cone_sphere(ra, rb, out);

    if (ra.kind == RecogSurface::CONE && kb == RecogSurface::TORUS)
        return ssi_cone_torus(ra, rb, out);

    if (ra.kind == RecogSurface::SPHERE && kb == RecogSurface::TORUS)
        return ssi_sphere_torus(ra, rb, out);

    if (ra.kind == RecogSurface::TORUS && kb == RecogSurface::TORUS)
        return ssi_torus_torus(ra, rb, out);

    return false;
}

/// Exact sections of two recognized curved surfaces; false when the case is not analytic.
static bool quadric_section_curves(
    const NurbsSurface& a,
    const RecogSurface& ra,
    const NurbsSurface& b,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out
) {

    if (ra.kind == RecogSurface::SPHERE && rb.kind == RecogSurface::SPHERE) {
        ssi_sphere_sphere(ra, rb, out);

        return true;
    }

    if (ordered_section_curves(
        a,
        ra,
        b,
        rb,
        out
    ))
        return true;

    if (ra.kind == rb.kind)
        return false;

    return ordered_section_curves(
        b,
        rb,
        a,
        ra,
        out
    );
}

/// Exact 3D sections of two recognized surfaces; false when the pair is not analytic.
static bool analytic_curves(
    const NurbsSurface& a,
    const RecogSurface& ra,
    const NurbsSurface& b,
    const RecogSurface& rb,
    std::vector<NurbsCurve>& out,
    double tolerance
) {

    if (ra.kind == RecogSurface::PLANE && rb.kind == RecogSurface::PLANE) {
        bool empty = false;

        if (ssi_plane_plane(
            a,
            ra,
            b,
            rb,
            out,
            empty
        ))
            return true;

        return empty;
    }

    if (ra.kind == RecogSurface::PLANE)
        return plane_section_curves(
            ra,
            b,
            rb,
            out,
            tolerance
        );

    if (rb.kind == RecogSurface::PLANE)
        return plane_section_curves(
            rb,
            a,
            ra,
            out,
            tolerance
        );

    return quadric_section_curves(
        a,
        ra,
        b,
        rb,
        out
    );
}

/// Pull-back runs of an exact section on one surface, empty when the analytic pcurve applies.
static std::vector<PullbackRun> analytic_side_runs(
    const NurbsSurface& srf,
    const RecogSurface& recog,
    const NurbsCurve& c3,
    double tolerance
) {

    if (analytic_pcurve(srf, recog, c3).is_valid())
        return {};

    return analytic_pullback(
        srf,
        recog,
        c3,
        tolerance
    );
}

/// One recognized surface of an exact section with the pull-back runs of the section curve.
struct SectionSide {
    const NurbsSurface& srf; // Recognized surface.
    const RecogSurface& recog; // Its recognized kind and parameters.
    std::vector<PullbackRun> runs; // Pull-back runs, empty when the analytic pcurve applies.
};

/// Constant-speed trace of a section along one closed parameter of a surface.
struct LatitudeLaw {
    int varying; // The closed parameter.
    std::pair<double, double> domain; // Its domain.
    double start; // Curve parameter at the phase.
    double period; // Curve parameters of one turn.
    double phase = 0; // Surface parameter at the start.
    double rate = 0; // Surface parameter per curve parameter.

    /// Length of the domain.
    double width() const;

    /// The parameter moved into the domain by whole periods.
    double wrapped(double value) const;

    /// Largest gap at four parameters of the trace from a corner in one direction.
    double score(
        const NurbsCurve& source,
        const NurbsSurface& surface,
        Point uv,
        double corner,
        int direction
    ) const;

    /// Take the knot corner and the direction that follow the source best; false when none does.
    bool fit(const NurbsCurve& source, const NurbsSurface& surface, const Point& uv);
};

double LatitudeLaw::width() const {
    return domain.second - domain.first;
}

double LatitudeLaw::wrapped(double value) const {
    return value - width() * std::floor((value - domain.first) / width());
}

double LatitudeLaw::score(
    const NurbsCurve& source,
    const NurbsSurface& surface,
    Point uv,
    double corner,
    int direction
) const {

    double worst = 0;

    for (int i = 0; i < 4; ++i) {
        const double fraction = i / 4.;
        uv[varying] = wrapped(corner + direction * width() * fraction);
        const double t = std::lerp(source.domain_start(), source.domain_end(), fraction);
        const double gap = source.point_at(t).distance(surface.point_at(uv[0], uv[1]));

        if (!std::isfinite(gap))
            return std::numeric_limits<double>::infinity();

        worst = std::max(worst, gap);
    }

    return worst;
}

bool LatitudeLaw::fit(const NurbsCurve& source, const NurbsSurface& surface, const Point& uv) {

    double best = std::numeric_limits<double>::infinity();

    for (double corner : surface.get_span_vector(varying)) {
        for (int direction : {-1, 1}) {
            const double gap = score(
                source,
                surface,
                uv,
                corner,
                direction
            );

            if (gap < best) {
                best = gap;
                phase = corner;
                rate = direction * width() / period;
            }
        }
    }

    return std::isfinite(best) && std::isfinite(rate) && rate != 0;
}

/// The one parameter a straight pcurve varies in, or -1.
static int varying_parameter(const Point& a, const Point& b) {

    if (a[0] != b[0] && a[1] == b[1])
        return 0;

    if (a[1] != b[1] && a[0] == b[0])
        return 1;

    return -1;
}

/// Trace of a law over [lo, hi] at the constant of uv, cut where it crosses the seam.
static NurbsCurve latitude_trace(
    const LatitudeLaw& law,
    Point uv,
    double lo,
    double hi
) {

    std::vector<double> cuts{lo, hi};
    double edge = law.domain.first;

    if (law.rate > 0)
        edge = law.domain.second;

    const double seam = law.start + (edge - law.phase) / law.rate;

    for (double t : {seam, seam + law.period})
        if (t > lo && t < hi)
            cuts.push_back(t);

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    NurbsCurve result(
        3,
        false,
        2,
        static_cast<int>(2 * (cuts.size() - 1))
    );
    result.m_nurbsknot.clear();

    for (size_t k = 1; k < cuts.size(); ++k) {
        const double middle = std::midpoint(cuts[k - 1], cuts[k]);
        const double turns = std::floor(
            (law.phase + law.rate * (middle - law.start) - law.domain.first) / law.width()
        );
        const double shift = law.width() * turns;

        for (int end = 0; end < 2; ++end) {
            const double t = cuts[k - 1 + end];
            uv[law.varying] = law.phase + law.rate * (t - law.start) - shift;

            if (!std::isfinite(uv[law.varying]) ||
                !result.set_cv(static_cast<int>(2 * (k - 1) + end), uv))
                return {};

            result.m_nurbsknot.push_back(t);
        }
    }

    if (result.is_valid() && result.domain() == std::pair<double, double>(lo, hi))
        return result;

    return {};
}

/// Pcurve over [lo, hi] of a section along a closed parameter line, in the phase of its source.
static NurbsCurve latitude_raw_proposal(
    const NurbsCurve& pc,
    const NurbsCurve& source,
    const NurbsSurface& surface,
    double lo,
    double hi
) {

    if (!pc.is_valid() || pc.is_rational() || pc.degree() != 1 || pc.cv_count() != 2)
        return {};

    const Point a = pc.get_cv(0);
    const Point b = pc.get_cv(1);
    const int varying = varying_parameter(a, b);

    if (varying < 0 || !surface.is_closed(varying))
        return {};

    const std::pair<double, double> domain = surface.domain(varying);

    if (a[varying] != domain.first || b[varying] != domain.second)
        return {};

    LatitudeLaw
        law{varying, domain, source.domain_start(), source.domain_end() - source.domain_start()};

    if (!(law.width() > 0 && law.period > 0) || !law.fit(source, surface, a))
        return {};

    return latitude_trace(
        law,
        a,
        lo,
        hi
    );
}

/// Section piece over a parameter range of its source curve.
struct SectionPiece {
    const NurbsCurve& source; // Whole section curve.
    NurbsCurve world; // The piece.
    double lo; // Start on the source.
    double hi; // End on the source, past its domain where the piece wraps.
};

/// Record an analytic pcurve that does not follow its curve parameter by parameter.
static void observe_raw_law(
    const SectionSide& side,
    const SectionPiece& piece,
    const NurbsCurve& pc,
    bool aligned,
    double tolerance
) {

    std::string diagnostic;
    curve_surface_intersection::ParameterFailure failure;
    curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::ParameterMatch::Unresolved;

    if (aligned)
        match = curve_surface_intersection::same_parameter(
            piece.world,
            pc,
            side.srf,
            tolerance,
            &diagnostic,
            &failure
        );

    const nlohmann::ordered_json row = {
        {"stage", "analytic_side_raw_law_failure"},
        {"aligned", aligned},
        {"match", static_cast<int>(match)},
        {"diagnostic", diagnostic},
        {"failure_kind", static_cast<int>(failure.kind)},
        {"has_point", failure.has_point},
        {"raw_point", failure.curve_point},
        {"raw_interval", failure.curve_interval},
        {"tolerance", tolerance},
        {"kind", static_cast<int>(side.recog.kind)},
        {"requested", {piece.lo, piece.hi}},
        {"source_world", piece.source.jsondump()},
        {"world", piece.world.jsondump()},
        {"pcurve", pc.jsondump()},
        {"support", side.srf.jsondump()}
    };
    report_observation(
        "LAIKA_SECTION_PARAMETER_FAILURE",
        row,
        "analytic raw-law observation",
        "Analytic raw-law"
    );
}

/// Whether the certificate accepts a pcurve of a world curve on a surface.
static bool matched_pcurve(
    const NurbsCurve& world,
    const NurbsCurve& pc,
    const NurbsSurface& surface,
    double tolerance
) {
    return curve_surface_intersection::same_parameter(
        world,
        pc,
        surface,
        tolerance
    ) == curve_surface_intersection::ParameterMatch::Matched;
}

/// Pcurve of a section piece from the recognized surface, else the first projected one.
static NurbsCurve unaligned_pcurve(const SectionSide& side, const NurbsCurve& world) {

    const NurbsCurve pc = analytic_pcurve(side.srf, side.recog, world);

    if (pc.is_valid())
        return pc;

    const std::vector<NurbsCurve> projected = Closest::surface_curve(side.srf, world);

    if (projected.empty())
        return pc;

    return projected.front();
}

/// Certified pcurve refined from the control points of a polyline pcurve.
static NurbsCurve polyline_run_curve(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    const NurbsCurve& pc,
    double tolerance
) {

    PullbackRun samples;

    for (int i = 0; i < pc.cv_count(); ++i) {
        samples.ts.push_back(pc.m_nurbsknot[i]);
        samples.uv.push_back(pc.get_cv(i));
    }

    return certified_run_curve(
        surface,
        world,
        std::move(samples),
        tolerance
    );
}

/// The analytic pcurve carried over to the domain of a section piece; false when it cannot be.
static bool align_pcurve(NurbsCurve& pc, const NurbsCurve& world) {
    return pc.is_valid() && pc.set_domain(world.domain_start(), world.domain_end()) &&
        pc.domain() == world.domain();
}

/// Throw for a section piece no pcurve is certified for, observed where asked for.
[[noreturn]] static void refuse_side_pcurve(
    const SectionSide& side,
    const SectionPiece& piece,
    const NurbsCurve& pc,
    bool aligned,
    double tolerance
) {

    if (!environment_value("LAIKA_SECTION_PARAMETER_FAILURE").empty())
        observe_raw_law(
            side,
            piece,
            pc,
            aligned,
            tolerance
        );

    throw std::runtime_error("Analytic section pcurve has no certified original raw parameter law");
}

/// Pcurve of a section piece cut from the pull-back runs of one side.
static NurbsCurve run_pcurve(const SectionSide& side, const SectionPiece& piece, double tolerance) {
    return run_span(
        side.runs,
        piece.source.domain(),
        side.srf,
        piece.world,
        tolerance
    );
}

/// Pcurve of a section piece on one side from its pull-back runs, else analytic, else projected.
static NurbsCurve analytic_side_pcurve(
    const SectionSide& side,
    const SectionPiece& piece,
    double tolerance
) {

    const NurbsCurve& world = piece.world;

    if (!side.runs.empty())
        return run_pcurve(side, piece, tolerance);

    NurbsCurve pc = unaligned_pcurve(side, world);
    const NurbsCurve latitude = latitude_raw_proposal(
        pc,
        piece.source,
        side.srf,
        piece.lo,
        piece.hi
    );

    if (latitude.is_valid() && latitude.domain() == world.domain() &&
        matched_pcurve(
            world,
            latitude,
            side.srf,
            tolerance
        ))
        return latitude;

    const bool aligned = align_pcurve(pc, world);

    if (aligned &&
        matched_pcurve(
            world,
            pc,
            side.srf,
            tolerance
        ))
        return pc;

    if (aligned && side.recog.kind == RecogSurface::PLANE && !pc.is_rational() && pc.degree() == 1)
        return polyline_run_curve(
            side.srf,
            world,
            pc,
            tolerance
        );

    refuse_side_pcurve(
        side,
        piece,
        pc,
        aligned,
        tolerance
    );
}

/// Domain ends of c3 and its seam crossings from both sides' runs, sorted.
static std::vector<double> seam_cuts(
    const NurbsCurve& c3,
    const std::vector<PullbackRun>& runs_a,
    const std::vector<PullbackRun>& runs_b
) {

    const std::pair<double, double> domain = c3.domain();
    std::vector<double> ts{domain.first, domain.second};

    for (const std::vector<PullbackRun>* runs : {&runs_a, &runs_b})
        for (size_t k = 1; k < runs->size(); ++k)
            ts.push_back((*runs)[k].ts.front());

    std::sort(ts.begin(), ts.end());
    ts.erase(std::unique(ts.begin(), ts.end()), ts.end());

    return ts;
}

/// Whether the runs end where they start, so a closed curve goes on across its ends.
static bool runs_close(const std::vector<PullbackRun>& runs) {
    return runs.empty() || runs.front().uv.front().distance(runs.back().uv.back()) < 1e-9;
}

/// Record a section piece whose pcurves have other domains than the curve.
static void observe_piece_domains(
    const SectionSide& sa,
    const SectionSide& sb,
    const SectionPiece& piece,
    const NurbsCurve& pa,
    const NurbsCurve& pb
) {

    const NurbsCurve& world = piece.world;
    const std::pair<double, double> domain = piece.source.domain();
    const nlohmann::ordered_json row = {
        {"stage", "analytic_push_section_piece"},
        {"source_domain", {domain.first, domain.second}},
        {"requested", {piece.lo, piece.hi}},
        {"world_domain", {world.domain_start(), world.domain_end()}},
        {"first_domain", {pa.domain_start(), pa.domain_end()}},
        {"second_domain", {pb.domain_start(), pb.domain_end()}},
        {"first_kind", int(sa.recog.kind)},
        {"second_kind", int(sb.recog.kind)},
        {"source_world", piece.source.jsondump()},
        {"world", world.jsondump()},
        {"first_pcurve", pa.jsondump()},
        {"second_pcurve", pb.jsondump()},
        {"first_support", sa.srf.jsondump()},
        {"second_support", sb.srf.jsondump()},
        {"first_runs", runs_observation(sa.runs)},
        {"second_runs", runs_observation(sb.runs)}
    };
    report_observation(
        "LAIKA_SECTION_PARAMETER_FAILURE",
        row,
        "analytic section parameter failure observation",
        "Analytic section parameter"
    );
}

/// Push the piece of c3 over [lo, hi] with both pcurves; hi past the domain end wraps.
static void push_section_piece(
    const SectionSide& sa,
    const SectionSide& sb,
    const NurbsCurve& c3,
    double lo,
    double hi,
    double tolerance,
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>& triples
) {

    SectionPiece piece{c3, c3, lo, hi};

    if (hi > c3.domain_end() && !piece.world.change_closed_curve_seam(lo))
        return;

    if (!piece.world.trim(lo, hi))
        return;

    PullbackObservationContext context{&c3, lo, hi, 0};
    const PullbackObservationScope scope;

    if (!environment_value("LAIKA_ANALYTIC_PULLBACK_FAILURE").empty())
        pullback_observation_context = &context;

    NurbsCurve pa = analytic_side_pcurve(sa, piece, tolerance);
    context.side = 1;
    NurbsCurve pb = analytic_side_pcurve(sb, piece, tolerance);

    if (!pa.is_valid() || !pb.is_valid())
        return;

    const bool aligned = piece.world.domain() == pa.domain() && piece.world.domain() == pb.domain();

    if (!aligned && !environment_value("LAIKA_SECTION_PARAMETER_FAILURE").empty())
        observe_piece_domains(
            sa,
            sb,
            piece,
            pa,
            pb
        );

    triples.push_back(std::make_tuple(piece.world, pa, pb));
}

/// Replace the curves by their pieces inside a planar patch.
static void clip_curves_to_patch(const NurbsSurface& plane, std::vector<NurbsCurve>& curves) {

    std::vector<NurbsCurve> clipped;

    for (const NurbsCurve& curve : curves)
        for (NurbsCurve& piece : clip_curve_to_patch(plane, curve))
            clipped.push_back(std::move(piece));

    curves = std::move(clipped);
}

/// Push the pieces of one exact section curve between the seam crossings of both surfaces.
static void push_section_pieces(
    const SectionSide& sa,
    const SectionSide& sb,
    const NurbsCurve& c3,
    double tolerance,
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>& triples
) {

    const std::vector<double> cuts = seam_cuts(c3, sa.runs, sb.runs);
    double wrapped_upper = cuts.back();

    if (cuts.size() > 2)
        wrapped_upper = cuts[1] + cuts.back() - cuts.front();

    const bool wrap = cuts.size() > 2 && c3.is_closed() && runs_close(sa.runs) &&
        runs_close(sb.runs) && std::isfinite(wrapped_upper) && wrapped_upper > cuts.back();
    size_t first = 0;
    size_t last = cuts.size() - 1;

    if (wrap) {
        first = 1;
        last = cuts.size() - 2;
    }

    for (size_t k = first; k < last; ++k)
        push_section_piece(
            sa,
            sb,
            c3,
            cuts[k],
            cuts[k + 1],
            tolerance,
            triples
        );

    if (wrap)
        push_section_piece(
            sa,
            sb,
            c3,
            cuts[last],
            wrapped_upper,
            tolerance,
            triples
        );
}

/// Exact section of two recognized analytic surfaces, empty when no case applies.
static AnalyticResult analytic_ssi(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    AnalyticResult res;
    RecogSurface ra = recognize_surface(a, tolerance);
    RecogSurface rb = recognize_surface(b, tolerance);
    std::vector<NurbsCurve> curves;

    if (ra.kind == RecogSurface::NONE || rb.kind == RecogSurface::NONE ||
        !analytic_curves(
            a,
            ra,
            b,
            rb,
            curves,
            tolerance
        ))
        return res;

    if (ra.kind == RecogSurface::PLANE)
        clip_curves_to_patch(a, curves);

    if (rb.kind == RecogSurface::PLANE)
        clip_curves_to_patch(b, curves);

    for (const NurbsCurve& c3 : curves) {
        const SectionSide sa{
            a,
            ra,
            analytic_side_runs(
                a,
                ra,
                c3,
                tolerance
            )
        };
        const SectionSide sb{
            b,
            rb,
            analytic_side_runs(
                b,
                rb,
                c3,
                tolerance
            )
        };
        push_section_pieces(
            sa,
            sb,
            c3,
            tolerance,
            res.triples
        );
    }

    res.status = AnalyticResult::HIT;

    return res;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS surfaces
// ═══════════════════════════════════════════════════════════════════════════
/// Whether crv runs within tolerance of a curve at three quarters of its domain.
static bool is_duplicate_curve(
    const NurbsCurve& crv,
    const std::vector<NurbsCurve>& curves,
    double tolerance
) {

    const std::pair<double, double> domain_ct = crv.domain();
    const double ct0 = domain_ct.first;
    const double ct1 = domain_ct.second;

    for (const NurbsCurve& existing : curves) {
        const std::pair<double, double> domain_et = existing.domain();
        const double et0 = domain_et.first;
        const double et1 = domain_et.second;
        bool all_close = true;

        for (double f : {0.25, 0.5, 0.75}) {
            Point cp = crv.point_at(ct0 + (ct1 - ct0) * f);
            Point ep = existing.point_at(et0 + (et1 - et0) * f);
            Point em = existing.point_at((et0 + et1) * 0.5);
            double d = std::min(cp.distance(ep), cp.distance(em));

            if (d > tolerance) {
                all_close = false;
                break;
            }
        }

        if (all_close)
            return true;
    }

    return false;
}

std::vector<NurbsCurve> Intersection::surface_plane(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    if (!surface.is_valid())
        return {};

    if (tolerance <= 0.0)
        tolerance = 1e-12;

    NurbsSurface normalized = surface;

    if (!normalized.set_domain(0, 0.0, 1.0) || !normalized.set_domain(1, 0.0, 1.0))
        throw std::runtime_error("Surface-plane trace could not normalize the support domains");

    const SurfacePlaneTraceResult traced = surface_plane_traces(normalized, plane, tolerance);
    const double step = traced.step;
    const double uv_to_3d = traced.uv_to_3d;
    const double uv_to_3d_min = traced.uv_to_3d_min;

    std::vector<NurbsCurve> result;

    for (const SurfacePlaneTrace& trace : traced.traces) {
        const std::vector<std::pair<double, double>>& uv_trace = trace.uv_trace;
        const bool is_loop = trace.is_loop;
        std::vector<Point> all_pts(uv_trace.size());

        for (size_t i = 0; i < uv_trace.size(); i++)
            all_pts[i] = normalized.point_at(uv_trace[i].first, uv_trace[i].second);

        NurbsCurve crv = surface_plane_fit_3d(
            all_pts,
            is_loop,
            plane,
            step,
            uv_to_3d,
            uv_to_3d_min
        );

        if (!crv.is_valid())
            continue;

        const double dup_tol = step * uv_to_3d * 3.0;

        if (!is_duplicate_curve(crv, result, dup_tol))
            result.push_back(std::move(crv));
    }

    return result;
}

/// Control net of a surface read with one chosen parameter first.
struct TurnedNet {
    const NurbsSurface& surface; // Surface read.
    int varying; // Parameter of the first index.

    /// Control point i along the chosen parameter and j across it.
    Point cv(int i, int j) const;

    /// Its weight.
    double weight(int i, int j) const;

    /// Whether the plane distance varies with the other parameter alone, past the tolerance.
    bool constant_distance(const Plane& plane, double tolerance) const;
};

Point TurnedNet::cv(int i, int j) const {

    if (varying == 0)
        return surface.get_cv(i, j);

    return surface.get_cv(j, i);
}

double TurnedNet::weight(int i, int j) const {

    if (varying == 0)
        return surface.weight(i, j);

    return surface.weight(j, i);
}

bool TurnedNet::constant_distance(const Plane& plane, double tolerance) const {

    const Vector normal = plane.z_axis().normalized();
    bool independent = true;
    double extent = 0.0;

    for (int j = 0; j < surface.cv_count(1 - varying); ++j) {
        const double height = (cv(0, j) - plane.origin()).dot(normal);
        extent = std::max(extent, std::abs(height));

        for (int i = 0; i < surface.cv_count(varying); ++i) {
            const double ratio = weight(i, j) / weight(0, j);
            const double reference = weight(i, 0) / weight(0, 0);
            independent = independent && weight(i, j) > 0.0 &&
                std::abs((cv(i, j) - plane.origin()).dot(normal) - height) <= tolerance * 0.0625 &&
                std::abs(ratio - reference) <=
                32 * std::numeric_limits<double>::epsilon() * std::abs(reference);
        }
    }

    return independent && !(extent <= tolerance);
}

/// Isocurve of a surface along one parameter with its pcurve, both on [0, 1].
static std::pair<NurbsCurve, NurbsCurve> iso_section(
    const NurbsSurface& surface,
    int varying,
    double root
) {

    const std::pair<double, double> variable = surface.domain(varying);
    NurbsCurve world = surface.iso_curve(varying, root);
    Point first;
    Point last;
    first[varying] = variable.first;
    last[varying] = variable.second;
    first[1 - varying] = root;
    last[1 - varying] = root;
    NurbsCurve pcurve = NurbsCurve::create(false, 1, {first, last});

    if (!world.set_domain(0, 1) || !pcurve.set_domain(0, 1))
        throw std::runtime_error("Native iso section could not normalize shared parameters");

    return {std::move(world), std::move(pcurve)};
}

/// Isocurve sections where the control net proves the plane distance constant along them.
static std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> iso_plane_sections(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    for (int varying = 0; varying < 2; ++varying) {
        if (!TurnedNet{surface, varying}.constant_distance(plane, tolerance))
            continue;

        const std::pair<double, double> fixed = surface.domain(1 - varying);
        const NurbsCurve transverse = surface.iso_curve(1 - varying, surface.domain(varying).first);
        std::vector<double> roots = Intersection::curve_plane(transverse, plane, tolerance * 0.125);

        if (surface.is_closed(1 - varying) && roots.size() >= 2 && roots.front() == fixed.first &&
            roots.back() == fixed.second)
            roots.pop_back();

        std::vector<std::pair<NurbsCurve, NurbsCurve>> result;

        for (double root : roots)
            result.push_back(iso_section(surface, varying, root));

        return result;
    }

    return std::nullopt;
}

/// Move a pcurve on the unit square onto the domain of a surface.
static void scale_pcurve(const NurbsSurface& surface, NurbsCurve& pcurve) {

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    for (int i = 0; i < pcurve.cv_count(); ++i) {
        double* cv = pcurve.cv(i);
        const double weight = pcurve.weight(i);
        cv[0] = (u.second - u.first) * cv[0] + u.first * weight;
        cv[1] = (v.second - v.first) * cv[1] + v.first * weight;
    }
}

/// Sections of a surface on the unit square with a plane, traced and fitted.
static std::vector<std::pair<NurbsCurve, NurbsCurve>> traced_plane_sections(
    const NurbsSurface& normalized,
    const Plane& plane,
    double tolerance
) {

    const SurfacePlaneField field(normalized, plane, tolerance);
    const SurfacePlaneTraceResult traced = surface_plane_traces(normalized, plane, tolerance);
    const double dup_tol = traced.step * traced.uv_to_3d * 3.0;
    std::vector<std::pair<NurbsCurve, NurbsCurve>> result;
    std::vector<std::vector<Point>> kept_pts3;

    for (const SurfacePlaneTrace& trace : traced.traces) {
        std::vector<Point> trace_pts3(trace.uv_trace.size());

        for (size_t i = 0; i < trace.uv_trace.size(); i++)
            trace_pts3[i] = field.point(trace.uv_trace[i]);

        if (is_duplicate_trace(trace_pts3, kept_pts3, dup_tol))
            continue;

        kept_pts3.push_back(trace_pts3);

        for (SurfacePlanePiece& piece : trace_pieces(field, trace)) {
            if (piece.uv.size() < 2)
                continue;

            NurbsCurve crv3;
            NurbsCurve pcurve;

            if (piece_curves(
                field,
                piece,
                crv3,
                pcurve
            ))
                result.push_back({std::move(crv3), std::move(pcurve)});
        }
    }

    return result;
}

std::vector<std::pair<NurbsCurve, NurbsCurve>> Intersection::surface_plane_uv(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    if (!surface.is_valid())
        return {};

    if (tolerance <= 0.0)
        tolerance = 1e-12;

    if (const std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> exact =
        iso_plane_sections(surface, plane, tolerance))
        return *exact;

    if (const std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> exact =
        surface_section::extrusion_plane(surface, plane, tolerance))
        return *exact;

    NurbsSurface normalized = surface;

    if (!normalized.set_domain(0, 0.0, 1.0) || !normalized.set_domain(1, 0.0, 1.0))
        throw std::runtime_error("Surface-plane trace could not normalize the support domains");

    std::vector<std::pair<NurbsCurve, NurbsCurve>> result = traced_plane_sections(
        normalized,
        plane,
        tolerance
    );

    for (std::pair<NurbsCurve, NurbsCurve>& section : result)
        scale_pcurve(surface, section.second);

    return result;
}

/// Legacy curve-only output omits only proved constant images; contacts need a richer result.
static void drop_point_sections(
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>& trs,
    double
) {

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> kept;

    for (std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& section : trs)
        if (!nurbs_coincidence::curve_constant_image(std::get<0>(section)))
            kept.push_back(std::move(section));

    trs = std::move(kept);
}

namespace {

/// Plane through the middle of the surface domain.
Plane surface_mid_plane(const NurbsSurface& srf) {

    Point po;
    Vector nn;
    surface_mid_frame(srf, po, nn);

    return Plane::from_point_normal(po, Vector(nn[0], nn[1], nn[2]));
}

/// Section triple in the order the two surfaces were given.
std::tuple<NurbsCurve, NurbsCurve, NurbsCurve> ordered_triple(
    NurbsCurve world,
    NurbsCurve planar_uv,
    NurbsCurve other_uv,
    bool planar_first
) {

    if (planar_first)
        return {std::move(world), std::move(planar_uv), std::move(other_uv)};

    return {std::move(world), std::move(other_uv), std::move(planar_uv)};
}

/// Plane-surface section triples, the plane's pcurve found by projection.
std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> planar_section_triples(
    const NurbsSurface& planar,
    const NurbsSurface& other,
    bool planar_first,
    double tolerance
) {

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> result;

    for (const std::pair<NurbsCurve, NurbsCurve>& section :
        Intersection::surface_plane_uv(other, surface_mid_plane(planar), tolerance)) {
        const NurbsCurve& c3 = section.first;
        std::vector<std::pair<double, double>> ranges;

        if (!triangle_clip_ranges(planar, c3, ranges)) {
            const NurbsCurve pp = plane_pcurve(planar, c3);

            if (pp.is_valid())
                result.push_back(ordered_triple(
                    c3,
                    pp,
                    section.second,
                    planar_first
                ));

            continue;
        }

        for (const std::pair<double, double>& range : ranges) {
            NurbsCurve world = c3;
            NurbsCurve other_uv = section.second;

            if (!world.trim(range.first, range.second) || !other_uv.trim(range.first, range.second))
                continue;

            NurbsCurve triangle_uv = triangle_plane_pcurve(planar, world);

            if (triangle_uv.is_valid())
                result.push_back(ordered_triple(
                    std::move(world),
                    std::move(triangle_uv),
                    std::move(other_uv),
                    planar_first
                ));
        }
    }

    drop_point_sections(result, tolerance);

    return result;
}

/// Positive rational control-hull bounds and the exact parameter rectangle.
std::array<double, 12> cell_box(const NurbsSurface& surface, double tolerance) {

    const double infinity = std::numeric_limits<double>::infinity();
    std::array<double, 12> box = {infinity, infinity, infinity, -infinity, -infinity, -infinity};
    double error = 0.0;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point point = surface.get_cv(i, j);
            const double weight = surface.weight(i, j);

            if (!(weight > 0.0) || !std::isfinite(weight))
                throw std::runtime_error("Native SSI requires positive finite rational weights");

            for (int d = 0; d < 3; ++d) {
                if (!std::isfinite(point[d]))
                    throw std::runtime_error("Native SSI encountered a nonfinite control point");

                box[d] = std::min(box[d], point[d]);
                box[d + 3] = std::max(box[d + 3], point[d]);
                error = std::max(
                    error,
                    std::abs(point[d]) * 32.0 * std::numeric_limits<double>::epsilon()
                );
            }
        }

    if (error > tolerance * 0.25)
        throw std::runtime_error("Native SSI tolerance is below coordinate resolution");

    for (int d = 0; d < 3; ++d) {
        box[d] -= error;
        box[d + 3] += error;
    }

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        box[6 + d] = std::midpoint(domain.first, domain.second);
        box[8 + 2 * d] = domain.first;
        box[9 + 2 * d] = domain.second;
    }

    return box;
}

/// Quarter each actual knot span before bounding its trimmed NURBS control hull.
std::vector<std::array<double, 12>> surface_cell_boxes(
    const NurbsSurface& surface,
    double tolerance
) {

    std::array<std::vector<double>, 2> cuts;

    for (int d = 0; d < 2; ++d) {
        const std::vector<double> spans = surface.get_span_vector(d);

        for (size_t i = 1; i < spans.size(); ++i)
            for (int j = 0; j < 4; ++j)
                cuts[d].push_back(spans[i - 1] + (spans[i] - spans[i - 1]) * j / 4.0);

        cuts[d].push_back(spans.back());
    }

    std::vector<std::array<double, 12>> boxes;

    for (size_t i = 1; i < cuts[0].size(); ++i) {
        NurbsSurface strip = surface;

        if (!strip.trim(0, {cuts[0][i - 1], cuts[0][i]}))
            throw std::runtime_error("Native SSI knot-span subdivision failed");

        for (size_t j = 1; j < cuts[1].size(); ++j) {
            NurbsSurface patch = strip;

            if (!patch.trim(1, {cuts[1][j - 1], cuts[1][j]}))
                throw std::runtime_error("Native SSI knot-span subdivision failed");

            boxes.push_back(cell_box(patch, tolerance));
        }
    }

    return boxes;
}

/// Diagonal of the world box of a cell.
double cell_size(const std::array<double, 12>& box) {
    return std::hypot(box[3] - box[0], box[4] - box[1], box[5] - box[2]);
}

/// Median nonzero cell diagonal for the initial world-space marching step.
double cell_diagonal(const std::vector<std::array<double, 12>>& boxes) {

    std::vector<double> sizes;

    for (const std::array<double, 12>& box : boxes)
        if (cell_size(box) > 0.0)
            sizes.push_back(cell_size(box));

    if (sizes.empty())
        throw std::runtime_error("Native SSI cannot trace a collapsed surface");

    std::sort(sizes.begin(), sizes.end());

    return sizes[sizes.size() / 2];
}

struct ImplicitCell;

/// Box of the joint parameters proved to hold one section arc, a graph over one of them.
struct SurfaceSurfaceGraph {
    std::shared_ptr<const ImplicitCell>
        cell; // Set where the graph was proved in the two parameters of one surface.
    int fixed = -1; // Parameter the arc is a graph over.
    std::array<int, 3> free{}; // The other three parameters.
    std::array<double, 4> lower{}; // Start of the box.
    std::array<double, 4> upper{}; // End of the box.
    std::array<double, 4> center{}; // Root the proof started from.
    std::array<double, 3> scale{}; // Width of the box in the free parameters.
    std::array<std::array<double, 3>, 3>
        inverse{}; // Approximate inverse of the scaled Jacobian at the center.
    double contraction = 0.0; // Contraction bound of the Krawczyk operator.
    std::array<nurbs_interval::Interval, 4> image{}; // Enclosure of the arc.
    std::array<nurbs_interval::Interval, 4> anchor{}; // Enclosure of one root on the arc.
    bool boundary_anchor_certified =
        false; // Whether the anchor lies on a boundary of both surfaces.
    double boundary_fixed_width = 0.0; // Width of the fixed parameter in the boundary proof.
    std::array<nurbs_interval::Interval, 3>
        boundary_derivative{}; // Scaled slopes of the free parameters.
};

/// Grid seed with retained unique parameter-graph certificates.
struct SurfaceSurfaceSeed {
    double u; // Seed u on a.
    double v; // Seed v on a.
    double s; // Seed u on b.
    double t; // Seed v on b.
    bool used; // Whether a trace already passed the seed.
    std::vector<SurfaceSurfaceGraph> graphs; // Boxes proved to hold the arc through the seed.
};

/// Points and first derivatives of two surfaces.
struct PairJet {
    Vector sa; // Point of a.
    Vector sau; // u-derivative of a.
    Vector sav; // v-derivative of a.
    Vector sb; // Point of b.
    Vector sbu; // u-derivative of b.
    Vector sbv; // v-derivative of b.

    /// Distance between the two points.
    double gap() const;

    /// Jacobian columns of a - b in the joint parameters.
    std::array<Vector, 4> columns() const;

    /// Lengths of the four derivatives.
    std::array<double, 4> speeds() const;
};

double PairJet::gap() const {
    return std::sqrt(
        (sa[0] - sb[0]) * (sa[0] - sb[0]) + (sa[1] - sb[1]) * (sa[1] - sb[1]) +
            (sa[2] - sb[2]) * (sa[2] - sb[2])
    );
}

std::array<Vector, 4> PairJet::columns() const {
    return {sau, sav, -sbu, -sbv};
}

std::array<double, 4> PairJet::speeds() const {
    return {
        std::hypot(sau[0], sau[1], sau[2]),
        std::hypot(sav[0], sav[1], sav[2]),
        std::hypot(sbu[0], sbu[1], sbu[2]),
        std::hypot(sbv[0], sbv[1], sbv[2])
    };
}

/// The three joint parameters other than one.
std::array<int, 3> free_parameters(int fixed) {

    std::array<int, 3> free{};

    for (int k = 0, n = 0; k < 4; ++k)
        if (k != fixed)
            free[n++] = k;

    return free;
}

/// Joint parameter space (au, av, bu, bv) of two surfaces with the marching scales.
class SurfaceSurfaceField {
public:
    const NurbsSurface& a; // First surface.
    const NurbsSurface& b; // Second surface.
    double tolerance; // Section tolerance.
    std::array<double, 4> lo; // Domain starts.
    std::array<double, 4> hi; // Domain ends.
    std::array<double, 4> range; // Domain lengths.
    std::array<bool, 4> closed; // Whether each parameter wraps around a seam.
    std::array<double, 4> step; // Grid cell size per parameter.
    std::array<std::vector<double>, 4> knots; // Distinct parameter spans.
    std::array<std::vector<double>, 4>
        creases; // Interior knots of full multiplicity, where a parameter loses smoothness.
    std::vector<std::array<double, 12>> boxes_a; // Cell boxes of a.
    std::vector<std::array<double, 12>> boxes_b; // Cell boxes of b.
    double h_init; // Initial 3D marching step.
    double conv_tol; // Corrector convergence tolerance.
    bool chart_pieces = false; // Whether sections are cut at creases and fitted from exact jets.
    int max_steps; // Marching step cap per direction.
    double close_tol; // 3D distance that closes a loop.
    mutable std::array<std::shared_ptr<nurbs_implicit::Patches>, 2>
        bezier; // Bezier forms of a and b.

    /// Sample both domains into cell boxes and derive the marching scales.
    SurfaceSurfaceField(const NurbsSurface& a_, const NurbsSurface& b_, double tolerance_);

    /// Wrap parameter k across a closed seam or clamp it to the domain.
    double wrap(int k, double t) const;

    /// Width of the knot span of parameter k at t.
    double parameter_width(int k, double t) const;

    /// Point and first derivatives of a at (u, v).
    void eval_a(
        double u,
        double v,
        Vector& s,
        Vector& su,
        Vector& sv
    ) const;

    /// Point and first derivatives of b at (u, v).
    void eval_b(
        double u,
        double v,
        Vector& s,
        Vector& su,
        Vector& sv
    ) const;

    /// Surface of one side, 0 or 1.
    const NurbsSurface& surface(int side) const;

    /// Cell boxes of the surface of one side.
    const std::vector<std::array<double, 12>>& boxes(int side) const;

    /// Points and first derivatives of both surfaces at the joint parameters x.
    PairJet jets(const std::array<double, 4>& x) const;

    /// Point of a at the joint parameters q.
    std::array<double, 3> point(const std::array<double, 4>& q) const;

    /// Clamp the open parameters of x to their domains.
    void clamp_open(std::array<double, 4>& x) const;

    /// Newton-project x onto the section, optionally pinned to the plane through pp normal to pd.
    bool correct(
        std::array<double, 4>& x,
        bool has_pin,
        const std::array<double, 3>& pd,
        const std::array<double, 3>& pp
    ) const;

    /// Newton-project x onto the section with parameter k held fixed; x is kept when it fails.
    bool correct_on_seam(
        std::array<double, 4>& x,
        int k,
        const SurfaceSurfaceGraph* chart = nullptr
    ) const;

    /// Unit 3D section tangent at x in direction dir_sign, with both surfaces' derivatives.
    bool tangent(
        const std::array<double, 4>& x,
        double dir_sign,
        std::array<double, 3>& dir,
        Vector& sa,
        Vector& sau,
        Vector& sav,
        Vector& sbu,
        Vector& sbv
    ) const;
};

SurfaceSurfaceField::SurfaceSurfaceField(
    const NurbsSurface& a_,
    const NurbsSurface& b_,
    double tolerance_
)
    : a(a_),
    b(b_),
    tolerance(tolerance_) {

    const NurbsSurface* srfs[2] = {&a, &b};
    std::array<int, 4> cells;

    for (int k = 0; k < 4; k++) {
        const NurbsSurface& srf = *srfs[k / 2];
        const std::pair<double, double> domain = srf.domain(k % 2);
        lo[k] = domain.first;
        hi[k] = domain.second;
        range[k] = hi[k] - lo[k];
        closed[k] = srf.is_closed(k % 2);
        knots[k] = srf.get_span_vector(k % 2);

        for (double knot : knots[k]) {
            const std::vector<double>& all = srf.m_nurbsknot[k % 2];

            if (knot > lo[k] && knot < hi[k] &&
                std::count(all.begin(), all.end(), knot) >= srf.degree(k % 2))
                creases[k].push_back(knot);
        }

        cells[k] = std::max(static_cast<int>(knots[k].size()) - 1, 1) * 4;
        step[k] = range[k] / cells[k];
    }

    boxes_a = surface_cell_boxes(a, tolerance);
    boxes_b = surface_cell_boxes(b, tolerance);
    h_init = std::min(cell_diagonal(boxes_a), cell_diagonal(boxes_b)) * 0.25;
    conv_tol = tolerance * 0.1;
    max_steps = std::min(100000, std::max(4096, (cells[0] * cells[1] + cells[2] * cells[3]) * 128));
    close_tol = h_init * 3.0;
}

double SurfaceSurfaceField::parameter_width(int k, double t) const {

    const double parameter = wrap(k, t);
    const std::vector<double>& spans = knots[k];
    const auto found = std::upper_bound(spans.begin(), spans.end(), parameter);
    const size_t index = std::clamp(
        static_cast<size_t>(found - spans.begin()),
        size_t(1),
        spans.size() - 1
    );

    return spans[index] - spans[index - 1];
}

double SurfaceSurfaceField::wrap(int k, double t) const {

    if (closed[k]) {
        double f = std::fmod(t - lo[k], range[k]);

        if (f < 0)
            f += range[k];

        return lo[k] + f;
    }

    return std::max(lo[k], std::min(t, hi[k]));
}

void SurfaceSurfaceField::eval_a(
    double u,
    double v,
    Vector& s,
    Vector& su,
    Vector& sv
) const {

    std::array<xyz, 6> d{};
    a.jet(
        wrap(0, u),
        wrap(1, v),
        1,
        d
    );
    s = Vector(d[0]);
    su = Vector(d[2]);
    sv = Vector(d[1]);
}

void SurfaceSurfaceField::eval_b(
    double u,
    double v,
    Vector& s,
    Vector& su,
    Vector& sv
) const {

    std::array<xyz, 6> d{};
    b.jet(
        wrap(2, u),
        wrap(3, v),
        1,
        d
    );
    s = Vector(d[0]);
    su = Vector(d[2]);
    sv = Vector(d[1]);
}

PairJet SurfaceSurfaceField::jets(const std::array<double, 4>& x) const {

    PairJet j;
    eval_a(
        x[0],
        x[1],
        j.sa,
        j.sau,
        j.sav
    );
    eval_b(
        x[2],
        x[3],
        j.sb,
        j.sbu,
        j.sbv
    );

    return j;
}

const NurbsSurface& SurfaceSurfaceField::surface(int side) const {

    if (side)
        return b;

    return a;
}

const std::vector<std::array<double, 12>>& SurfaceSurfaceField::boxes(int side) const {

    if (side)
        return boxes_b;

    return boxes_a;
}

std::array<double, 3> SurfaceSurfaceField::point(const std::array<double, 4>& q) const {

    Vector sa;
    Vector sau;
    Vector sav;
    eval_a(
        q[0],
        q[1],
        sa,
        sau,
        sav
    );

    return {sa[0], sa[1], sa[2]};
}

void SurfaceSurfaceField::clamp_open(std::array<double, 4>& x) const {

    for (int k = 0; k < 4; k++)
        if (!closed[k])
            x[k] = std::max(lo[k], std::min(x[k], hi[k]));
}

/// Minimum-norm Newton step x -= jac^T (jac jac^T)^-1 res.
bool newton_step_free(const double jac[3][4], const double res[3], std::array<double, 4>& x) {

    std::vector<std::vector<double>> jjt(3, std::vector<double>(3));

    for (int r = 0; r < 3; r++) {
        for (int q = 0; q < 3; q++) {
            double s = 0.0;

            for (int c = 0; c < 4; c++)
                s += jac[r][c] * jac[q][c];

            jjt[r][q] = s;
        }
    }

    std::vector<double> y;

    if (!solve_gauss(
        jjt,
        {res[0], res[1], res[2]},
        3,
        y
    ))
        return false;

    for (int c = 0; c < 4; c++) {
        double s = 0.0;

        for (int r = 0; r < 3; r++)
            s += jac[r][c] * y[r];

        x[c] -= s;
    }

    return true;
}

/// Newton step with a fourth row pinning a's point to the plane through pp normal to pd.
bool newton_step_pinned(
    const double jac[3][4],
    const double res[3],
    const Vector& sa,
    const Vector& sau,
    const Vector& sav,
    const std::array<double, 3>& pd,
    const std::array<double, 3>& pp,
    std::array<double, 4>& x
) {

    std::vector<std::vector<double>> m = {
        {jac[0][0], jac[0][1], jac[0][2], jac[0][3]},
        {jac[1][0], jac[1][1], jac[1][2], jac[1][3]},
        {jac[2][0], jac[2][1], jac[2][2], jac[2][3]},
        {
            pd[0] * sau[0] + pd[1] * sau[1] + pd[2] * sau[2],
            pd[0] * sav[0] + pd[1] * sav[1] + pd[2] * sav[2],
            0.0,
            0.0
        }
    };

    std::vector<double> rhs = {
        res[0],
        res[1],
        res[2],
        pd[0] * (sa[0] - pp[0]) + pd[1] * (sa[1] - pp[1]) + pd[2] * (sa[2] - pp[2])
    };
    std::vector<double> dx;

    if (!solve_gauss(
        m,
        rhs,
        4,
        dx
    ))
        return false;

    for (int c = 0; c < 4; c++)
        x[c] -= dx[c];

    return true;
}

/// Newton step of a joint point in span-scaled parameters, maybe pinned; false when singular.
bool newton_move(
    const SurfaceSurfaceField& field,
    const PairJet& j,
    bool has_pin,
    const std::array<double, 3>& pd,
    const std::array<double, 3>& pp,
    std::array<double, 4>& x
) {

    const double res[3] = {j.sa[0] - j.sb[0], j.sa[1] - j.sb[1], j.sa[2] - j.sb[2]};
    double jac[3][4];
    std::array<double, 4> scale;

    for (int k = 0; k < 4; ++k)
        scale[k] = field.parameter_width(k, x[k]);

    for (int k = 0; k < 3; k++) {
        jac[k][0] = j.sau[k] * scale[0];
        jac[k][1] = j.sav[k] * scale[1];
        jac[k][2] = -j.sbu[k] * scale[2];
        jac[k][3] = -j.sbv[k] * scale[3];
    }

    std::array<double, 4> change = {};
    bool ok;

    if (has_pin)
        ok = newton_step_pinned(
            jac,
            res,
            j.sa,
            j.sau * scale[0],
            j.sav * scale[1],
            pd,
            pp,
            change
        );
    else
        ok = newton_step_free(jac, res, change);

    if (!ok)
        return false;

    for (int k = 0; k < 4; ++k)
        x[k] += change[k] * scale[k];

    field.clamp_open(x);

    return true;
}

/// Distance of a point from the plane through pp normal to pd, zero without a pin.
double pin_distance(
    const Vector& sa,
    bool has_pin,
    const std::array<double, 3>& pd,
    const std::array<double, 3>& pp
) {

    if (!has_pin)
        return 0.0;

    return std::abs(pd[0] * (sa[0] - pp[0]) + pd[1] * (sa[1] - pp[1]) + pd[2] * (sa[2] - pp[2]));
}

bool SurfaceSurfaceField::correct(
    std::array<double, 4>& x,
    bool has_pin,
    const std::array<double, 3>& pd,
    const std::array<double, 3>& pp
) const {

    for (int it = 0; it < 24; it++) {
        const PairJet j = jets(x);
        const double gap = std::hypot(j.sa[0] - j.sb[0], j.sa[1] - j.sb[1], j.sa[2] - j.sb[2]);

        if (gap <= conv_tol &&
            pin_distance(
                j.sa,
                has_pin,
                pd,
                pp
            ) <= conv_tol)
            return true;

        if (!newton_move(
            *this,
            j,
            has_pin,
            pd,
            pp,
            x
        ))
            return false;
    }

    const PairJet j = jets(x);

    return j.gap() <= conv_tol * 2.0 &&
        pin_distance(
            j.sa,
            has_pin,
            pd,
            pp
        ) <= conv_tol * 2.0;
}

/// Whether x is finite and lies in the box of a chart.
bool in_chart(const SurfaceSurfaceGraph& chart, const std::array<double, 4>& x) {

    for (int c = 0; c < 4; ++c)
        if (!std::isfinite(x[c]) || x[c] < chart.lower[c] || x[c] > chart.upper[c])
            return false;

    return true;
}

/// Span-scaled Newton step of a joint point with parameter k held; false when singular.
bool newton_move_locked(
    const SurfaceSurfaceField& field,
    const PairJet& j,
    int k,
    std::array<double, 4>& x
) {

    const std::vector<double> res = {j.sa[0] - j.sb[0], j.sa[1] - j.sb[1], j.sa[2] - j.sb[2]};
    const std::array<Vector, 4> cols = j.columns();
    const std::array<int, 3> free = free_parameters(k);
    std::array<double, 3> scale;

    for (int c = 0; c < 3; ++c)
        scale[c] = field.parameter_width(free[c], x[free[c]]);

    std::vector<std::vector<double>> jac(3, std::vector<double>(3));

    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++)
            jac[r][c] = cols[free[c]][r] * scale[c];

    std::vector<double> dx;

    if (!solve_gauss(
        jac,
        res,
        3,
        dx
    ))
        return false;

    for (int c = 0; c < 3; c++)
        x[free[c]] -= dx[c] * scale[c];

    field.clamp_open(x);

    return true;
}

bool SurfaceSurfaceField::correct_on_seam(
    std::array<double, 4>& x,
    int k,
    const SurfaceSurfaceGraph* chart
) const {

    std::array<double, 4> y = x;
    double accepted = std::numeric_limits<double>::infinity();

    for (int it = 0; it < 24; it++) {
        if (chart && !in_chart(*chart, y))
            return false;

        const PairJet j = jets(y);
        const double gap = j.gap();

        if (gap < conv_tol) {
            if (!(gap < accepted))
                return true;

            accepted = gap;
            x = y;
        }

        if (!newton_move_locked(
            *this,
            j,
            k,
            y
        ))
            return false;
    }

    if (std::isfinite(accepted))
        return true;

    if (chart && !in_chart(*chart, y))
        return false;

    const double gap = jets(y).gap();

    if (!std::isfinite(gap) || gap > conv_tol * 2.0)
        return false;

    x = y;

    return true;
}

bool SurfaceSurfaceField::tangent(
    const std::array<double, 4>& x,
    double dir_sign,
    std::array<double, 3>& dir,
    Vector& sa,
    Vector& sau,
    Vector& sav,
    Vector& sbu,
    Vector& sbv
) const {

    Vector sb;
    eval_a(
        x[0],
        x[1],
        sa,
        sau,
        sav
    );
    eval_b(
        x[2],
        x[3],
        sb,
        sbu,
        sbv
    );
    double na[3] = {
        sau[1] * sav[2] - sau[2] * sav[1],
        sau[2] * sav[0] - sau[0] * sav[2],
        sau[0] * sav[1] - sau[1] * sav[0]
    };
    double nb[3] = {
        sbu[1] * sbv[2] - sbu[2] * sbv[1],
        sbu[2] * sbv[0] - sbu[0] * sbv[2],
        sbu[0] * sbv[1] - sbu[1] * sbv[0]
    };
    double d[3] = {
        na[1] * nb[2] - na[2] * nb[1],
        na[2] * nb[0] - na[0] * nb[2],
        na[0] * nb[1] - na[1] * nb[0]
    };
    double dl = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    double nal = std::sqrt(na[0] * na[0] + na[1] * na[1] + na[2] * na[2]);
    double nbl = std::sqrt(nb[0] * nb[0] + nb[1] * nb[1] + nb[2] * nb[2]);

    if (dl < 1e-4 * nal * nbl || dl < 1e-30)
        return false;

    dir = {d[0] / dl * dir_sign, d[1] / dl * dir_sign, d[2] / dl * dir_sign};

    return true;
}

/// Distance between two 3D triples.
double triple_distance(const std::array<double, 3>& p, const std::array<double, 3>& q) {
    return std::sqrt(
        (p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) +
            (p[2] - q[2]) * (p[2] - q[2])
    );
}

/// Distance between two values of parameter k, across the seam where it wraps.
double parameter_difference(
    const SurfaceSurfaceField& field,
    int k,
    double a,
    double b
) {

    double difference = std::abs(a - b);

    if (field.closed[k]) {
        difference = std::fmod(difference, field.range[k]);
        difference = std::min(difference, field.range[k] - difference);
    }

    return difference;
}

/// Whether an enclosure of a root lies in the box of a graph.
bool graph_contains(
    const SurfaceSurfaceGraph& graph,
    const std::array<nurbs_interval::Interval, 4>& root
) {

    for (int k = 0; k < 4; ++k) {
        if (!nurbs_interval::finite(root[k]))
            return false;

        if (root[k].lo < graph.lower[k] || root[k].hi > graph.upper[k])
            return false;
    }

    return true;
}

/// Whether two graphs hold the same arc, as the anchor of one lies in the other.
bool same_graph(const SurfaceSurfaceGraph& a, const SurfaceSurfaceGraph& b) {
    return graph_contains(a, b.anchor) || graph_contains(b, a.anchor);
}

/// Whether one of the graphs of a seed holds the same arc.
bool seed_holds_graph(const SurfaceSurfaceSeed& seed, const SurfaceSurfaceGraph& graph) {

    for (const SurfaceSurfaceGraph& other : seed.graphs)
        if (same_graph(graph, other))
            return true;

    return false;
}

/// Whether a seed lies on the arc of the graph already, which it then also keeps.
bool seed_is_duplicate(
    const std::array<double, 4>& x,
    const SurfaceSurfaceGraph& graph,
    std::vector<SurfaceSurfaceSeed>& seeds
) {

    for (SurfaceSurfaceSeed& seed : seeds) {
        if (ssi_diagnostics::active)
            ++ssi_diagnostics::active->seed_comparisons;

        if (!seed_holds_graph(seed, graph))
            continue;

        const std::array<double, 4> known = {seed.u, seed.v, seed.s, seed.t};

        if (ssi_diagnostics::active)
            ssi_diagnostics::active->duplicate_seeds.push_back({x, known});

        seed.graphs.push_back(graph);

        return true;
    }

    return false;
}

/// Whether the world boxes of two cells meet.
bool cell_overlap(const std::array<double, 12>& a, const std::array<double, 12>& b) {

    for (int d = 0; d < 3; ++d)
        if (a[d] > b[d + 3] || b[d] > a[d + 3])
            return false;

    return true;
}

/// The cell of the surface a joint parameter belongs to.
const std::array<double, 12>& parameter_cell(
    int k,
    const std::array<double, 12>& a,
    const std::array<double, 12>& b
) {

    if (k < 2)
        return a;

    return b;
}

/// Whether x lies in a pair of cells within the corrector's tolerance, then clamped into them.
bool in_seed_cell(
    const SurfaceSurfaceField& field,
    std::array<double, 4>& x,
    const std::array<double, 12>& a,
    const std::array<double, 12>& b
) {

    const std::array<double, 4> speeds = field.jets(x).speeds();

    for (int k = 0; k < 4; ++k) {
        const std::array<double, 12>& box = parameter_cell(k, a, b);
        const int d = k % 2;
        const double rounding = 64.0 * std::numeric_limits<double>::epsilon() *
            std::max(std::abs(box[8 + 2 * d]), std::abs(box[9 + 2 * d]));
        double error = rounding;

        if (speeds[k] > 0.0)
            error = rounding + field.conv_tol * 4.0 / speeds[k];

        if (x[k] < box[8 + 2 * d] - error || x[k] > box[9 + 2 * d] + error)
            return false;

        x[k] = std::clamp(x[k], box[8 + 2 * d], box[9 + 2 * d]);
    }

    return true;
}

/// Two halves of a cell, cut across its longer control polygon.
std::pair<std::array<double, 12>, std::array<double, 12>> split_seed_cell(
    const NurbsSurface& surface,
    const std::array<double, 12>& box,
    double tolerance
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Subdivision);
    NurbsSurface patch = surface;

    if (!patch.trim(0, {box[8], box[9]}) || !patch.trim(1, {box[10], box[11]}))
        throw std::runtime_error("Native SSI candidate trim failed");

    std::array<double, 2> extent = {};

    for (int i = 0; i < patch.cv_count(0); ++i)
        for (int j = 0; j < patch.cv_count(1); ++j) {
            const Point point = patch.get_cv(i, j);

            if (i > 0)
                extent[0] = std::max(extent[0], point.distance(patch.get_cv(i - 1, j)));

            if (j > 0)
                extent[1] = std::max(extent[1], point.distance(patch.get_cv(i, j - 1)));
        }

    int direction;

    if (extent[0] >= extent[1])
        direction = 0;
    else
        direction = 1;

    const std::pair<NurbsSurface, NurbsSurface> halves = patch.split(direction, box[6 + direction]);

    if (!halves.first.is_valid() || !halves.second.is_valid())
        throw std::runtime_error("Native SSI candidate subdivision failed");

    return {cell_box(halves.first, tolerance), cell_box(halves.second, tolerance)};
}

/// Cell of each surface that may hold a section root.
struct SeedCellPair {
    std::array<double, 12> a; // Cell of the first surface.
    std::array<double, 12> b; // Cell of the second surface.
    int depth = 0; // Number of halvings so far.
};

/// Orders indices by falling score.
struct ScoreOrder {
    const std::array<double, 4>& scores; // Score of each index.

    /// Whether index a comes before index b.
    bool operator()(int a, int b) const {
        return scores[a] > scores[b];
    }
};

/// Joint parameters ordered by how well a root is resolved with each of them held.
std::array<int, 4> seed_isoparameters(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x
) {

    std::array<Vector, 4> columns = field.jets(x).columns();

    for (int k = 0; k < 4; ++k)
        columns[k] *= field.parameter_width(k, x[k]);

    std::array<double, 4> scores;

    for (int fixed = 0; fixed < 4; ++fixed) {
        const std::array<int, 3> free = free_parameters(fixed);
        scores[fixed] = std::abs(columns[free[0]].dot(columns[free[1]].cross(columns[free[2]])));
    }

    std::array<int, 4> order = {0, 1, 2, 3};
    std::sort(order.begin(), order.end(), ScoreOrder{scores});

    return order;
}

/// Try ranked locked isoparameters, including candidate boundaries, before subdividing.
bool seed_cell_root(
    const SurfaceSurfaceField& field,
    const SeedCellPair& pair,
    std::array<double, 4>& x
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Root);

    if (ssi_diagnostics::active) {
        ++ssi_diagnostics::active->root_searches;
        ++ssi_diagnostics::active->corrections;
    }

    const std::array<double, 4> middle = {pair.a[6], pair.a[7], pair.b[6], pair.b[7]};
    const std::array<double, 3> dummy = {};
    x = middle;

    if (field.correct(
        x,
        false,
        dummy,
        dummy
    ) &&
        in_seed_cell(
            field,
            x,
            pair.a,
            pair.b
        ))
        return true;

    for (int fixed : seed_isoparameters(field, middle)) {
        const std::array<double, 12>& box = parameter_cell(fixed, pair.a, pair.b);
        const int d = fixed % 2;

        for (double parameter : {middle[fixed], box[8 + 2 * d], box[9 + 2 * d]}) {
            x = middle;
            x[fixed] = parameter;

            if (ssi_diagnostics::active)
                ++ssi_diagnostics::active->corrections;

            if (field.correct_on_seam(x, fixed) &&
                in_seed_cell(
                    field,
                    x,
                    pair.a,
                    pair.b
                ))
                return true;
        }
    }

    return false;
}

/// Enclosure of a - b at one point of the joint parameters, about a's value there.
bool point_gap(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x,
    std::array<nurbs_interval::Interval, 3>& gap
) {

    const std::array<double, 3> origin = field.point(x);
    nurbs_interval::SurfaceBounds a;
    nurbs_interval::SurfaceBounds b;

    if (!surface_point_bounds(
        field.a,
        x[0],
        x[1],
        origin,
        a
    ) ||
        !surface_point_bounds(
            field.b,
            x[2],
            x[3],
            origin,
            b
        ))
        return false;

    for (int d = 0; d < 3; ++d)
        gap[d] = a.point[d] - b.point[d];

    return true;
}

/// A cell with its world box proved to hold the surface over it.
std::array<double, 12> bound_seed_cell(const NurbsSurface& surface, std::array<double, 12> box) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Bounds);
    const Point point = surface.get_cv(0, 0);
    const std::array<double, 3> origin = {point[0], point[1], point[2]};
    nurbs_interval::SurfaceBounds bounds;

    if (!nurbs_interval::surface_bounds(
        surface,
        {box[8], box[9], box[10], box[11]},
        origin,
        bounds,
        false
    ))
        throw std::runtime_error("Native SSI could not bound a rational candidate");

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval world = bounds.point[d] +
            nurbs_interval::Interval(origin[d]);

        if (!std::isfinite(world.lo) || !std::isfinite(world.hi))
            throw std::runtime_error("Native SSI rational candidate bound overflowed");

        box[d] = world.lo;
        box[d + 3] = world.hi;
    }

    return box;
}

/// Extent of a rational control net along an axis.
nurbs_interval::Interval project_seed_controls(
    const std::vector<nurbs_interval::Homogeneous>& controls,
    const Vector& axis
) {

    nurbs_interval::Interval result;
    bool first = true;

    for (const std::array<nurbs_interval::Interval, 4>& cv : controls) {
        nurbs_interval::Interval projection;

        for (int d = 0; d < 3; ++d)
            projection = projection + nurbs_interval::Interval(axis[d]) * cv[d];

        projection = projection / cv[3];

        if (first)
            result = projection;
        else
            result = nurbs_interval::interval_hull(result, projection);

        first = false;
    }

    return result;
}

/// Whether one of ten axes built on the derivatives keeps two control nets more than gap apart.
bool hulls_separated(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    Vector au,
    Vector av,
    Vector bu,
    Vector bv,
    double gap
) {

    for (Vector* derivative : {&au, &av, &bu, &bv}) {
        const Vector& v = *derivative;
        const double scale = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});

        if (std::isfinite(scale) && scale > 0.0)
            *derivative /= scale;
        else
            *derivative = Vector(0, 0, 0);
    }

    const Vector na = au.cross(av);
    const Vector nb = bu.cross(bv);
    const std::array<Vector, 10> axes = {
        na,
        nb,
        au.cross(bu),
        au.cross(bv),
        av.cross(bu),
        av.cross(bv),
        au.cross(na),
        av.cross(na),
        bu.cross(nb),
        bv.cross(nb)
    };

    for (Vector axis : axes) {
        const double scale = std::max({std::abs(axis[0]), std::abs(axis[1]), std::abs(axis[2])});

        if (!(scale > 0.0) || !std::isfinite(scale))
            continue;

        axis /= scale;
        const nurbs_interval::Interval first = project_seed_controls(a, axis);
        const nurbs_interval::Interval second = project_seed_controls(b, axis);

        if (nurbs_interval::finite(first) && nurbs_interval::finite(second) &&
            (first.hi + gap < second.lo || second.hi + gap < first.lo))
            return true;
    }

    return false;
}

/// Separating axes reject disjoint positive-rational control hulls despite overlapping AABBs.
bool seed_cell_separated(const SurfaceSurfaceField& field, const SeedCellPair& pair) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Separation);
    const std::array<double, 3> origin = field.point({pair.a[6], pair.a[7], pair.b[6], pair.b[7]});
    const std::vector<nurbs_interval::Homogeneous> a = nurbs_interval::surface_controls(
        field.a,
        {pair.a[8], pair.a[9], pair.a[10], pair.a[11]},
        origin
    );
    const std::vector<nurbs_interval::Homogeneous> b = nurbs_interval::surface_controls(
        field.b,
        {pair.b[8], pair.b[9], pair.b[10], pair.b[11]},
        origin
    );

    if (a.empty() || b.empty())
        throw std::runtime_error("Native SSI could not bound candidate projections");

    Vector point;
    Vector au;
    Vector av;
    Vector bu;
    Vector bv;
    field.eval_a(
        pair.a[6],
        pair.a[7],
        point,
        au,
        av
    );
    field.eval_b(
        pair.b[6],
        pair.b[7],
        point,
        bu,
        bv
    );

    return hulls_separated(
        a,
        b,
        au,
        av,
        bu,
        bv,
        0.0
    );
}

/// Gap that keeps two surfaces out of reach of the section search at coordinates up to reach.
double search_gap(double tolerance, double reach) {
    return 4.0 * std::max(2.0 * tolerance, 1e-9 * reach);
}

/// Whether the coordinates resolve a quarter of the tolerance.
bool resolves_tolerance(double tolerance, double reach) {
    return reach * 32.0 * std::numeric_limits<double>::epsilon() <= tolerance * 0.25;
}

/// Whether an axis keeps the control nets of two surfaces of one knot cell each out of reach.
bool patches_apart(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    const NurbsSurface* surfaces[2] = {&a, &b};
    std::array<std::array<xyz, 6>, 2> jet;
    std::array<std::vector<nurbs_interval::Homogeneous>, 2> controls;

    for (int side = 0; side < 2; ++side) {
        const UvDomain d = uv_domain(*surfaces[side]);

        if (!surfaces[side]->jet(
            std::midpoint(d.u0, d.u1),
            std::midpoint(d.v0, d.v1),
            1,
            jet[side]
        ))
            return false;

        const xyz& origin = jet[0][0];
        controls[side] = nurbs_interval::surface_controls(
            *surfaces[side],
            {d.u0, d.u1, d.v0, d.v1},
            {origin[0], origin[1], origin[2]}
        );
    }

    const double reach = std::max(surface_reach(a), surface_reach(b));

    if (controls[0].empty() || controls[1].empty() || !resolves_tolerance(tolerance, reach))
        return false;

    return hulls_separated(
        controls[0],
        controls[1],
        Vector(jet[0][2]),
        Vector(jet[0][1]),
        Vector(jet[1][2]),
        Vector(jet[1][1]),
        search_gap(tolerance, reach)
    );
}

/// Recognised sphere of a surface with the shell its form keeps the surface in.
struct SphereShell {
    const NurbsSurface& surface; // Surface read.
    double tolerance; // Recognition tolerance.
    nurbs_memo::Recognised* kept = nullptr; // Entry of the surface in the memo, or null.
    std::optional<surface_ray::Form> own = std::nullopt; // Form of a surface outside the memo.
    nurbs_implicit::Implicit implicit = {}; // Recognised form.
    std::array<nurbs_interval::Interval, 3> centre = {}; // Center of the shell.
    double inner = 0.0; // Inner radius.
    double outer = 0.0; // Outer radius.

    /// The form of the surface, in the memo where it has an entry.
    std::optional<surface_ray::Form>& form();

    /// Whether the surface is recognised as a sphere.
    bool recognise();

    /// Take the center and radii of the shell; false when they are not proved.
    bool measure();
};

std::optional<surface_ray::Form>& SphereShell::form() {

    if (kept)
        return kept->form;

    return own;
}

bool SphereShell::recognise() {

    kept = nurbs_memo::recognised(surface, tolerance);

    if (form())
        implicit = form()->implicit;
    else
        implicit = nurbs_implicit::recognize(surface, tolerance);

    return implicit.kind == RecogSurface::SPHERE;
}

bool SphereShell::measure() {

    if (!form() && kept)
        kept->form.emplace(kept->surface, implicit);
    else if (!form())
        own.emplace(surface, implicit);

    const surface_ray::Form& read = *form();
    const std::array<double, 3>& origin = read.patches.origin;

    for (int d = 0; d < 3; ++d)
        centre[d] = nurbs_interval::Interval(origin[d]) -
            nurbs_interval::Interval(origin[d] - read.implicit.point[d]);

    const nurbs_interval::Interval squared(read.implicit.radius * read.implicit.radius);
    const nurbs_interval::Interval least = squared - nurbs_interval::Interval(read.band);
    const nurbs_interval::Interval most = squared + nurbs_interval::Interval(read.band);

    if (!nurbs_interval::finite(least) || !nurbs_interval::finite(most) || !(least.lo > 0.0))
        return false;

    inner = nurbs_interval::next_down(std::sqrt(least.lo));
    outer = nurbs_interval::next_up(std::sqrt(most.hi));

    return true;
}

/// Whether two recognised spheres lie apart or nested, out of reach of the section search.
bool spheres_apart(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    const double reach = std::max(surface_reach(a), surface_reach(b));

    if (!resolves_tolerance(tolerance, reach))
        return false;

    SphereShell first{a, tolerance};
    SphereShell second{b, tolerance};

    if (!first.recognise() || !second.recognise() || !first.measure() || !second.measure())
        return false;

    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval offset = first.centre[d] - second.centre[d];
        squared = squared + offset * offset;
    }

    if (!nurbs_interval::finite(squared))
        return false;

    const nurbs_interval::Interval distance = nurbs_interval::outward(
        std::sqrt(std::max(squared.lo, 0.0)),
        std::sqrt(squared.hi)
    );
    const nurbs_interval::Interval outer_a(first.outer);
    const nurbs_interval::Interval outer_b(second.outer);
    const std::array<nurbs_interval::Interval, 3> clear = {
        distance - outer_a - outer_b,
        nurbs_interval::Interval(first.inner) - distance - outer_b,
        nurbs_interval::Interval(second.inner) - distance - outer_a
    };
    const double gap = search_gap(tolerance, reach);

    for (const nurbs_interval::Interval& value : clear)
        if (nurbs_interval::finite(value) && value.lo > gap)
            return true;

    return false;
}

/// Whether no interior knot of more than full multiplicity lies in a rectangle of the surface.
bool ssi_continuous(const NurbsSurface& surface, const std::array<double, 4>& rectangle) {

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        const std::vector<double>& knots = surface.m_nurbsknot[d];

        for (size_t i = 0; i < knots.size();) {
            size_t j = i + 1;

            while (j < knots.size() && knots[j] == knots[i])
                ++j;

            if (j - i > static_cast<size_t>(surface.degree(d)) && knots[i] > domain.first &&
                knots[i] < domain.second && knots[i] >= rectangle[2 * d] &&
                knots[i] <= rectangle[2 * d + 1])
                return false;

            i = j;
        }
    }

    return true;
}

/// Enclosure of the scaled slopes of a graph from its Krawczyk matrix; false when unbounded.
bool normalized_graph_derivative(
    const std::array<std::array<nurbs_interval::Interval, 3>, 3>& matrix,
    const std::array<nurbs_interval::Interval, 3>& forcing,
    double contraction,
    std::array<nurbs_interval::Interval, 3>& derivative
) {

    if (!std::isfinite(contraction) || contraction < 0.0 || contraction >= 1.0)
        return false;

    double magnitude = 0.0;

    for (const nurbs_interval::Interval value : forcing) {
        if (!nurbs_interval::finite(value))
            return false;

        magnitude = std::max(magnitude, nurbs_interval::magnitude(value));
    }

    const nurbs_interval::Interval radius = nurbs_interval::Interval(magnitude) /
        (nurbs_interval::Interval(1.0) - nurbs_interval::Interval(contraction));

    if (!nurbs_interval::finite(radius))
        return false;

    derivative.fill(nurbs_interval::Interval(-radius.hi, radius.hi));

    for (int iteration = 0; iteration < 8; ++iteration) {
        std::array<nurbs_interval::Interval, 3> next = forcing;

        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c)
                next[r] = next[r] + matrix[r][c] * derivative[c];

            next[r] = nurbs_interval::Interval(
                std::max(derivative[r].lo, next[r].lo),
                std::min(derivative[r].hi, next[r].hi)
            );

            if (!nurbs_interval::finite(next[r]))
                return false;
        }

        derivative = next;
    }

    return true;
}

/// Homogeneous control point at one index across a parameter and one along the other.
const double* edge_control(
    const NurbsSurface& surface,
    int parameter,
    int across,
    int along
) {

    if (parameter)
        return surface.cv(along, across);

    return surface.cv(across, along);
}

/// Whether a clamped edge of the surface lies in the plane where a coordinate is zero.
bool zero_plane_boundary(
    const NurbsSurface& surface,
    int parameter,
    int end,
    int coordinate
) {

    const std::vector<double>& knots = surface.m_nurbsknot[parameter];
    double endpoint = surface.domain(parameter).first;
    size_t first = 0;
    int edge = 0;

    if (end) {
        endpoint = surface.domain(parameter).second;
        first = knots.size() - surface.degree(parameter);
        edge = surface.cv_count(parameter) - 1;
    }

    for (int i = 0; i < surface.degree(parameter); ++i)
        if (knots[first + i] != endpoint)
            return false;

    for (int i = 0; i < surface.cv_count(1 - parameter); ++i)
        if (edge_control(
            surface,
            parameter,
            edge,
            i
        )[coordinate] != 0.0)
            return false;

    return true;
}

/// Whether an enclosure lies strictly inside another.
bool strictly_inside(const nurbs_interval::Interval& value, const nurbs_interval::Interval& range) {
    return value.lo > range.lo && value.hi < range.hi;
}

/// Approximate inverse of a matrix, column by column; false when it is singular or not finite.
template <size_t N>
bool invert_matrix(
    const std::vector<std::vector<double>>& matrix,
    std::array<std::array<double, N>, N>& inverse
) {

    bool finite = true;

    for (size_t c = 0; c < N; ++c) {
        std::vector<double> rhs(N);
        std::vector<double> solution;
        rhs[c] = 1.0;

        if (!solve_gauss(
            matrix,
            rhs,
            static_cast<int>(N),
            solution
        ))
            return false;

        for (size_t r = 0; r < N; ++r) {
            inverse[r][c] = solution[r];
            finite = finite && std::isfinite(solution[r]);
        }
    }

    return finite;
}

/// Entry of the identity as an interval.
nurbs_interval::Interval identity_entry(int r, int c) {

    if (r == c)
        return nurbs_interval::Interval(1.0);

    return nurbs_interval::Interval(0.0);
}

/// Derivative of a - b in joint parameter k along coordinate d, over the bounds of both surfaces.
nurbs_interval::Interval gap_derivative(
    const nurbs_interval::SurfaceBounds& a,
    const nurbs_interval::SurfaceBounds& b,
    int k,
    int d
) {

    if (k < 2)
        return a.derivative[k][d];

    return nurbs_interval::Interval(-1.0) * b.derivative[k - 2][d];
}

/// Krawczyk proof of one root on an edge of each surface, both in one coordinate plane.
struct EdgeRootProof {
    const SurfaceSurfaceField& field; // Section field.
    const std::array<double, 4>& lower; // Start of the box.
    const std::array<double, 4>& upper; // End of the box.
    std::array<double, 4> center; // Start point on both edges.
    std::array<int, 2> variables; // Joint parameters running along the edges.
    std::array<int, 2> rows; // The two coordinates that vary.
    nurbs_interval::SurfaceBounds a = {}; // Bounds of a over the box.
    nurbs_interval::SurfaceBounds b = {}; // Bounds of b over the box.
    nurbs_interval::SurfaceBounds a0 = {}; // Bounds of a at the center.
    nurbs_interval::SurfaceBounds b0 = {}; // Bounds of b at the center.
    std::array<double, 2> scale = {}; // Box widths along the variables.
    std::array<nurbs_interval::Interval, 2> domain =
        {}; // The scaled box about the center, outward.
    std::array<nurbs_interval::Interval, 2> interior =
        {}; // The scaled box about the center, inward.
    std::array<std::array<double, 2>, 2> inverse =
        {}; // Approximate inverse of the scaled Jacobian.
    std::array<nurbs_interval::Interval, 2> image = {}; // Krawczyk image of the box.

    /// Bound both surfaces over the box and at the center.
    bool bound();

    /// Scale the box about the center; false when the center lies outside.
    bool place();

    /// Whether the Krawczyk operator contracts and maps the box into itself.
    bool contracts();

    /// Enclosure of the root; false when it leaves the domain or the box.
    bool enclose(std::array<nurbs_interval::Interval, 4>& root) const;

    /// Whether the box holds one root, enclosed.
    bool prove(std::array<nurbs_interval::Interval, 4>& root);
};

bool EdgeRootProof::bound() {

    const std::array<double, 3> origin = field.point(center);
    const std::array<double, 4>& c = center;

    return nurbs_interval::surface_bounds(
        field.a,
        {lower[0], upper[0], lower[1], upper[1]},
        origin,
        a,
        true,
        true
    ) &&
        nurbs_interval::surface_bounds(
            field.b,
            {lower[2], upper[2], lower[3], upper[3]},
            origin,
            b,
            true,
            true
        ) &&
        nurbs_interval::surface_bounds(
            field.a,
            {c[0], c[0], c[1], c[1]},
            origin,
            a0,
            false
        ) &&
        nurbs_interval::surface_bounds(
            field.b,
            {c[2], c[2], c[3], c[3]},
            origin,
            b0,
            false
        );
}

bool EdgeRootProof::place() {

    for (int c = 0; c < 2; ++c) {
        const int k = variables[c];
        scale[c] = upper[k] - lower[k];

        if (!(scale[c] > 0.0) || !std::isfinite(scale[c]) || !(center[k] >= lower[k]) ||
            !(center[k] <= upper[k]))
            return false;

        const nurbs_interval::Interval middle(center[k]);
        const nurbs_interval::Interval width(scale[c]);
        const nurbs_interval::Interval first = (nurbs_interval::Interval(lower[k]) - middle) /
            width;
        const nurbs_interval::Interval last = (nurbs_interval::Interval(upper[k]) - middle) / width;
        domain[c] = nurbs_interval::Interval(first.lo, last.hi);
        interior[c] = nurbs_interval::Interval(first.hi, last.lo);
    }

    const std::array<Vector, 4> columns = field.jets(center).columns();
    std::vector<std::vector<double>> jac(2, std::vector<double>(2));

    for (int c = 0; c < 2; ++c)
        for (int r = 0; r < 2; ++r)
            jac[r][c] = columns[variables[c]][rows[r]] * scale[c];

    return invert_matrix<2>(jac, inverse);
}

bool EdgeRootProof::contracts() {

    for (int r = 0; r < 2; ++r) {
        for (int d = 0; d < 2; ++d)
            image[r] = image[r] -
                nurbs_interval::Interval(inverse[r][d]) * (a0.point[rows[d]] - b0.point[rows[d]]);

        nurbs_interval::Interval contraction;

        for (int c = 0; c < 2; ++c) {
            nurbs_interval::Interval matrix = identity_entry(r, c);

            for (int d = 0; d < 2; ++d) {
                const nurbs_interval::Interval derivative = gap_derivative(
                    a,
                    b,
                    variables[c],
                    rows[d]
                );
                matrix = matrix -
                    nurbs_interval::Interval(inverse[r][d]) * derivative *
                    nurbs_interval::Interval(scale[c]);
            }

            contraction = contraction + nurbs_interval::Interval(nurbs_interval::magnitude(matrix));
            image[r] = image[r] + matrix * domain[c];
        }

        if (!(contraction.hi < 1.0) || !nurbs_interval::finite(image[r]) ||
            !strictly_inside(image[r], interior[r]))
            return false;
    }

    return true;
}

bool EdgeRootProof::enclose(std::array<nurbs_interval::Interval, 4>& root) const {

    for (int k = 0; k < 4; ++k)
        root[k] = nurbs_interval::Interval(center[k]);

    for (int c = 0; c < 2; ++c) {
        const int k = variables[c];
        root[k] = nurbs_interval::Interval(center[k]) +
            nurbs_interval::Interval(scale[c]) * image[c];
    }

    for (int k = 0; k < 4; ++k)
        if (!nurbs_interval::finite(root[k]) || !(root[k].lo >= field.lo[k]) ||
            !(root[k].hi <= field.hi[k]) || !(root[k].lo >= lower[k]) || !(root[k].hi <= upper[k]))
            return false;

    return true;
}

bool EdgeRootProof::prove(std::array<nurbs_interval::Interval, 4>& root) {
    return bound() && place() && contracts() && enclose(root);
}

/// Edge of each surface that a graph box may reach in one point.
struct EdgePair {
    int ka; // Parameter of a that is constant on its edge.
    int kb; // Joint parameter of b that is constant on its edge.
    int ea; // End of ka, 0 or 1.
    int eb; // End of kb, 0 or 1.

    /// Values of the two constant parameters.
    std::array<double, 2> seams(const SurfaceSurfaceField& field) const;
};

std::array<double, 2> EdgePair::seams(const SurfaceSurfaceField& field) const {

    std::array<double, 2> values = {field.lo[ka], field.lo[kb]};

    if (ea)
        values[0] = field.hi[ka];

    if (eb)
        values[1] = field.hi[kb];

    return values;
}

/// Enclosure of the root of a box on two coplanar edges; false when the box has none.
bool edge_pair_anchor(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& proposal,
    const std::array<double, 4>& lower,
    const std::array<double, 4>& upper,
    const EdgePair& edges,
    std::array<nurbs_interval::Interval, 4>& anchor
) {

    const std::array<double, 2> seams = edges.seams(field);

    if (seams[0] < lower[edges.ka] || seams[0] > upper[edges.ka] || seams[1] < lower[edges.kb] ||
        seams[1] > upper[edges.kb])
        return false;

    std::array<double, 4> center = proposal;
    center[edges.ka] = seams[0];
    center[edges.kb] = seams[1];

    for (int omitted = 0; omitted < 3; ++omitted) {
        if (!zero_plane_boundary(
            field.a,
            edges.ka,
            edges.ea,
            omitted
        ) ||
            !zero_plane_boundary(
                field.b,
                edges.kb - 2,
                edges.eb,
                omitted
            ))
            continue;

        const std::array<int, 3> kept = free_parameters(omitted);
        std::array<int, 2> rows = {kept[0], kept[1]};
        EdgeRootProof proof{field, lower, upper, center, {1 - edges.ka, 5 - edges.kb}, rows};

        if (proof.prove(anchor))
            return true;
    }

    return false;
}

/// Enclosure of the root of a graph box on an edge of each surface.
bool boundary_graph_anchor(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& proposal,
    const std::array<double, 4>& lower,
    const std::array<double, 4>& upper,
    int fixed,
    std::array<nurbs_interval::Interval, 4>& anchor,
    bool match_fixed_proposal = true
) {

    for (int index = 0; index < 16; ++index) {
        const EdgePair edges{index / 8, 2 + index / 4 % 2, index / 2 % 2, index % 2};

        if (fixed != edges.ka && fixed != edges.kb)
            continue;

        const std::array<double, 2> seams = edges.seams(field);
        const bool matches = (fixed != edges.ka || proposal[fixed] == seams[0]) &&
            (fixed != edges.kb || proposal[fixed] == seams[1]);

        if (match_fixed_proposal && !matches)
            continue;

        if (edge_pair_anchor(
            field,
            proposal,
            lower,
            upper,
            edges,
            anchor
        ))
            return true;
    }

    return false;
}

/// Rounding allowed past the domain of a joint parameter.
double domain_slack(const SurfaceSurfaceField& field, int k) {
    return (field.hi[k] - field.lo[k]) * 1e-12;
}

/// Whether an enclosure of a root is finite and inside the domain.
bool retained_root(
    const SurfaceSurfaceField& field,
    const std::array<nurbs_interval::Interval, 4>& root
) {

    for (int k = 0; k < 4; ++k)
        if (!nurbs_interval::finite(root[k]) || root[k].lo < field.lo[k] ||
            root[k].hi > field.hi[k])
            return false;

    return true;
}

/// Krawczyk residuals of a gap under an approximate inverse Jacobian.
std::array<nurbs_interval::Interval, 3> root_residual(
    const std::array<std::array<double, 3>, 3>& inverse,
    const std::array<nurbs_interval::Interval, 3>& gap
) {

    std::array<nurbs_interval::Interval, 3> residual;

    for (int r = 0; r < 3; ++r)
        for (int d = 0; d < 3; ++d)
            residual[r] = residual[r] - nurbs_interval::Interval(inverse[r][d]) * gap[d];

    return residual;
}

/// Radius about a point that holds the root of a contracting operator displacing it by so much.
nurbs_interval::Interval root_radius(double displacement, double contraction) {
    return nurbs_interval::Interval(displacement) /
        (nurbs_interval::Interval(1.0) - nurbs_interval::Interval(contraction));
}

/// The part two enclosures share.
nurbs_interval::Interval meet(
    const nurbs_interval::Interval& a,
    const nurbs_interval::Interval& b
) {
    return nurbs_interval::Interval(std::max(a.lo, b.lo), std::min(a.hi, b.hi));
}

bool implicit_root_box(
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& x,
    std::array<nurbs_interval::Interval, 4>& box
);

/// Whether a point is finite and lies in the box of a graph, inside the domain where that wraps.
bool graph_holds_point(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& point
) {

    for (int k = 0; k < 4; ++k) {
        if (!std::isfinite(point[k]) || point[k] < graph.lower[k] || point[k] > graph.upper[k])
            return false;

        if (field.closed[k] && (point[k] < field.lo[k] || point[k] > field.hi[k]))
            return false;
    }

    return true;
}

/// Enclosure of the free parameters of the root at a point of the fixed one, from the gap there.
bool krawczyk_root_box(
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& point,
    const std::array<nurbs_interval::Interval, 3>& gap,
    std::array<nurbs_interval::Interval, 4>& box
) {

    double displacement = 0.0;

    for (const nurbs_interval::Interval& residual : root_residual(graph.inverse, gap)) {
        if (!nurbs_interval::finite(residual))
            return false;

        displacement = std::max(displacement, nurbs_interval::magnitude(residual));
    }

    const nurbs_interval::Interval radius = root_radius(displacement, graph.contraction);

    if (!nurbs_interval::finite(radius))
        return false;

    box[graph.fixed] = nurbs_interval::Interval(point[graph.fixed]);

    for (int c = 0; c < 3; ++c) {
        const int k = graph.free[c];
        const nurbs_interval::Interval offset = nurbs_interval::Interval(graph.scale[c]) *
            nurbs_interval::Interval(-radius.hi, radius.hi);
        box[k] = meet(nurbs_interval::Interval(point[k]) + offset, graph.image[k]);

        if (!nurbs_interval::finite(box[k]))
            return false;
    }

    return true;
}

/// Cut a root enclosure with what the slopes of the graph give from its boundary anchor.
bool cut_from_anchor(
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& point,
    std::array<nurbs_interval::Interval, 4>& box
) {

    const nurbs_interval::Interval offset = nurbs_interval::Interval(point[graph.fixed]) -
        graph.anchor[graph.fixed];
    const nurbs_interval::Interval displacement = offset /
        nurbs_interval::Interval(graph.boundary_fixed_width);

    for (int c = 0; c < 3; ++c) {
        const int k = graph.free[c];
        const nurbs_interval::Interval change = nurbs_interval::Interval(graph.scale[c]) *
            graph.boundary_derivative[c] * displacement;
        nurbs_interval::Interval propagated = graph.anchor[k] + change;
        const bool exact = graph.anchor[k].lo == graph.anchor[k].hi;

        if (exact && change.lo >= 0.0)
            propagated.lo = std::max(propagated.lo, graph.anchor[k].lo);

        if (exact && change.hi <= 0.0)
            propagated.hi = std::min(propagated.hi, graph.anchor[k].hi);

        box[k] = meet(box[k], propagated);

        if (!nurbs_interval::finite(box[k]))
            return false;
    }

    return true;
}

/// Enclosure of the root of a graph near a point, at that point's fixed parameter.
bool graph_root_box(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& point,
    std::array<nurbs_interval::Interval, 4>& box,
    const std::array<nurbs_interval::Interval, 3>* known = nullptr
) {

    if (graph.cell)
        return implicit_root_box(graph, point, box);

    if (!graph_holds_point(field, graph, point))
        return false;

    if (boundary_graph_anchor(
        field,
        point,
        graph.lower,
        graph.upper,
        graph.fixed,
        box
    )) {
        for (int k = 0; k < 4; ++k)
            box[k] = meet(box[k], graph.image[k]);

        return graph_contains(graph, box);
    }

    std::array<nurbs_interval::Interval, 3> gap;

    if (known)
        gap = *known;
    else if (!point_gap(field, point, gap))
        return false;

    if (!krawczyk_root_box(
        graph,
        point,
        gap,
        box
    ))
        return false;

    if (graph.boundary_anchor_certified && !cut_from_anchor(graph, point, box))
        return false;

    return graph_contains(graph, box);
}

/// Bezier forms of the knot cells of one surface of a field, taken once.
nurbs_implicit::Patches& field_patches(const SurfaceSurfaceField& field, int side) {

    std::shared_ptr<nurbs_implicit::Patches>& patches = field.bezier[side];

    if (patches)
        return *patches;

    const std::vector<std::array<double, 12>>& boxes = field.boxes(side);
    std::array<double, 3> middle;

    for (int d = 0; d < 3; ++d)
        middle[d] = std::midpoint(boxes.front()[d], boxes.back()[d + 3]);

    patches = std::make_shared<nurbs_implicit::Patches>(field.surface(side), middle);

    return *patches;
}

/// Rectangle of a surface inside one knot cell, widened by a few roundings.
struct CellPart {
    std::array<int, 2> cell; // Knot cell holding the rectangle.
    std::array<std::array<double, 2>, 2>
        local; // Start in the cell, and end in what is left after it.
    std::array<nurbs_interval::Interval, 2> width; // Width in the parameters of the surface.

    /// Find the cell of one direction of a rectangle; false when it holds not all of it.
    bool locate(
        const std::vector<double>& knots,
        const std::array<double, 4>& rectangle,
        int d,
        bool derivatives
    );

    /// The Bezier form over the rectangle, cut from that of the cell.
    std::array<nurbs_implicit::Bernstein, 4> cut(
        const std::array<nurbs_implicit::Bernstein, 4>& form
    ) const;
};

bool CellPart::locate(
    const std::vector<double>& knots,
    const std::array<double, 4>& rectangle,
    int d,
    bool derivatives
) {

    const double rounding = 4.0 * std::numeric_limits<double>::epsilon();
    const double first = rectangle[2 * d];
    const double last = rectangle[2 * d + 1];
    const int after = static_cast<int>(
        std::upper_bound(knots.begin(), knots.end(), first) - knots.begin()
    );
    cell[d] = std::clamp(after - 1, 0, static_cast<int>(knots.size()) - 2);
    const double lo = knots[cell[d]];
    const double hi = knots[cell[d] + 1];

    if (!(first >= lo && last <= hi && first <= last) || (derivatives && !(first < last)))
        return false;

    const double start = std::max(0.0, (first - lo) / (hi - lo) - rounding);
    const double end = std::min(1.0, (last - lo) / (hi - lo) + rounding);
    local[d] = {start, 0.0};

    if (start < 1.0)
        local[d][1] = std::min(1.0, (end - start) / (1.0 - start) * (1.0 + rounding));

    const nurbs_interval::Interval left = nurbs_interval::Interval(1.0) -
        nurbs_interval::Interval(start);
    width[d] = nurbs_interval::Interval(local[d][1]) * left *
        (nurbs_interval::Interval(hi) - nurbs_interval::Interval(lo));

    return true;
}

std::array<nurbs_implicit::Bernstein, 4> CellPart::cut(
    const std::array<nurbs_implicit::Bernstein, 4>& form
) const {

    std::array<nurbs_implicit::Bernstein, 4> piece = form;

    for (nurbs_implicit::Bernstein& f : piece)
        for (int d = 0; d < 2; ++d)
            if (local[d][0] > 0.0 || local[d][1] < 1.0)
                f = nurbs_implicit::part(
                    f,
                    d,
                    local[d][0],
                    local[d][1]
                );

    return piece;
}

/// Bounds over a part of a knot cell from its Bezier form; false when it has none.
bool cell_bounds(
    nurbs_implicit::Patches& patches,
    const CellPart& part,
    const std::array<double, 3>& origin,
    nurbs_interval::SurfaceBounds& result,
    bool derivatives
) {

    const std::array<nurbs_implicit::Bernstein, 4>* form = patches.at(part.cell[0], part.cell[1]);
    std::array<nurbs_interval::Interval, 3> point;
    std::array<std::array<nurbs_interval::Interval, 3>, 2> derivative;

    if (!form || !nurbs_implicit::bounds(part.cut(*form), point, derivative))
        return false;

    for (int d = 0; d < 3; ++d) {
        result.point[d] = point[d] +
            (nurbs_interval::Interval(patches.origin[d]) - nurbs_interval::Interval(origin[d]));

        for (int k = 0; k < 2 && derivatives; ++k)
            result.derivative[k][d] = derivative[k][d] / part.width[k];
    }

    return true;
}

/// Bounds of one surface over a rectangle, from the Bezier form of its cell where one holds it.
bool field_bounds(
    const SurfaceSurfaceField& field,
    int side,
    const std::array<double, 4>& rectangle,
    const std::array<double, 3>& origin,
    nurbs_interval::SurfaceBounds& result,
    bool derivatives
) {

    const NurbsSurface& surface = field.surface(side);
    const bool small = std::max(surface.degree(0), surface.degree(1)) <=
        nurbs_implicit::degree_limit;
    CellPart part;
    bool inside = small;

    for (int d = 0; d < 2 && inside; ++d)
        inside = part.locate(
            field.knots[2 * side + d],
            rectangle,
            d,
            derivatives
        );

    if (inside &&
        cell_bounds(
            field_patches(field, side),
            part,
            origin,
            result,
            derivatives
        ))
        return true;

    if (small && !inside &&
        nurbs_interval::bezier_bounds(
            surface,
            rectangle,
            origin,
            result,
            derivatives,
            true
        ))
        return true;

    return nurbs_interval::surface_bounds(
        surface,
        rectangle,
        origin,
        result,
        derivatives,
        true
    );
}

/// Intervals as an array of [start, end] rows.
template <size_t N>
nlohmann::ordered_json interval_rows(const std::array<nurbs_interval::Interval, N>& values) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const nurbs_interval::Interval& value : values)
        rows.push_back({value.lo, value.hi});

    return rows;
}

/// Root found in a pair of cells with both surfaces read there.
struct CellRoot {
    const SurfaceSurfaceField& field; // Section field.
    const std::array<double, 4>& root; // The root.
    std::array<double, 4> lo; // Start of the cells.
    std::array<double, 4> hi; // End of the cells.
    std::array<double, 3> origin = {}; // Point of a at the root.
    std::array<Vector, 4> columns = {}; // Jacobian columns at the root.
    nurbs_interval::SurfaceBounds a = {}; // Enclosure of a at the root.
    nurbs_interval::SurfaceBounds b = {}; // Enclosure of b at the root.
    bool a_enclosed = false; // Whether a is enclosed at the root.
    bool b_enclosed = false; // Whether b is enclosed at the root.
    std::array<nurbs_interval::Interval, 3> gap = {}; // Enclosure of a - b at the root.

    /// Cells of a pair as one box.
    CellRoot(
        const SurfaceSurfaceField& field_,
        const SeedCellPair& pair,
        const std::array<double, 4>& root_
    );

    /// Whether the cells and the root lie in the domain; the failure goes to the diagnostics.
    bool in_domain(nlohmann::ordered_json* diagnostics) const;

    /// Read both surfaces at the root.
    void read();

    /// Whether both surfaces are enclosed at the root.
    bool enclosed() const;
};

CellRoot::CellRoot(
    const SurfaceSurfaceField& field_,
    const SeedCellPair& pair,
    const std::array<double, 4>& root_
)
    : field(field_),
    root(root_),
    lo{pair.a[8], pair.a[10], pair.b[8], pair.b[10]},
    hi{pair.a[9], pair.a[11], pair.b[9], pair.b[11]} {
    }

    bool CellRoot::in_domain(nlohmann::ordered_json* diagnostics) const {

    for (int k = 0; k < 4; ++k) {
        if (lo[k] < field.lo[k] || hi[k] > field.hi[k]) {
            if (diagnostics)
                diagnostics->push_back({{"status", "candidate_outside_original_domain"},
                    {"lower", lo}, {"upper", hi}});

            return false;
        }

        if (!std::isfinite(root[k]) || root[k] < field.lo[k] || root[k] > field.hi[k]) {
            if (diagnostics)
                diagnostics->push_back({{"status", "root_outside_original_domain"},
                    {"root", root}});

            return false;
        }
    }

    return true;
}

void CellRoot::read() {

    origin = field.point(root);
    columns = field.jets(root).columns();
    a_enclosed = surface_point_bounds(
        field.a,
        root[0],
        root[1],
        origin,
        a
    );
    b_enclosed = surface_point_bounds(
        field.b,
        root[2],
        root[3],
        origin,
        b
    );

    for (int d = 0; d < 3; ++d)
        gap[d] = a.point[d] - b.point[d];
}

bool CellRoot::enclosed() const {
    return a_enclosed && b_enclosed;
}

/// Krawczyk proof that every root in a pair of cells lies on one regular graph over one parameter.
struct ChartProof {
    const CellRoot& cell; // Root the proof starts from.
    int fixed; // Parameter of the graph.
    nlohmann::ordered_json* chart; // Diagnostics of this proof, or null.
    std::array<int, 3> free; // The other three parameters.
    double free_width; // Width of the cells in the parameter of the graph.
    std::array<double, 3> scale = {}; // Widths of the cells in the free parameters.
    std::array<std::array<double, 3>, 3> inverse =
        {}; // Approximate inverse of the scaled Jacobian.
    std::array<double, 4> lower; // Start of the chart.
    std::array<double, 4> upper; // End of the chart.
    nurbs_interval::SurfaceBounds a = {}; // Bounds of a over the chart.
    nurbs_interval::SurfaceBounds b = {}; // Bounds of b over the chart.
    std::array<std::array<nurbs_interval::Interval, 3>, 3> matrix =
        {}; // Identity less the preconditioned Jacobian.
    double contraction = 0.0; // Largest row sum of the matrix.
    nurbs_interval::SurfaceBounds a0 = {}; // Bounds of a along the fixed parameter at the root.
    nurbs_interval::SurfaceBounds b0 = {}; // Bounds of b along the fixed parameter at the root.
    std::array<nurbs_interval::Interval, 3> domain = {}; // Scaled chart about the root, outward.
    std::array<nurbs_interval::Interval, 3> interior = {}; // Scaled chart about the root, inward.
    std::array<nurbs_interval::Interval, 3> image = {}; // Krawczyk image of the chart.
    std::array<nurbs_interval::Interval, 3> forcing =
        {}; // Preconditioned derivative in the fixed parameter.
    std::array<nurbs_interval::Interval, 4> boundary_anchor =
        {}; // Root on an edge of both surfaces.
    bool boundary_certified = false; // Whether that root is proved.

    /// Proof over one parameter.
    ChartProof(const CellRoot& cell_, int fixed_, nlohmann::ordered_json* chart_);

    /// Set the status of the diagnostics.
    void status(std::string_view value) const;

    /// Invert the scaled Jacobian at the root.
    bool invert();

    /// Place the chart about the cells where both surfaces are continuous.
    bool place();

    /// Raise the row sums a contraction has at least by those at one corner of the chart.
    void corner_rows(int corner, std::array<std::array<double, 2>, 3>& least, double& size) const;

    /// Whether the derivatives near four corners of the chart leave a contraction possible.
    bool may_contract() const;

    /// Derivative enclosure of a - b in joint parameter k along coordinate d over the chart.
    nurbs_interval::Interval derivative(int k, int d) const;

    /// Whether the operator contracts over the chart.
    bool contracts();

    /// Bound both surfaces along the fixed parameter at the root.
    bool bound_center();

    /// Image of one row; false when it leaves the chart.
    bool include_row(int r);

    /// Whether the image lies inside the chart.
    bool included();

    /// Look for the root of the graph on an edge of both surfaces.
    void find_boundary_anchor();

    /// Whether the seed itself is proved to lie in the domain.
    bool seed_retained() const;

    /// Whether the part of the graph inside the domain is one piece.
    bool connected() const;

    /// The proved graph; false when its anchor is not enclosed inside the domain.
    bool make_graph(SurfaceSurfaceGraph& graph) const;

    /// Run the proof, giving the graph.
    bool prove(SurfaceSurfaceGraph& graph);
};

ChartProof::ChartProof(const CellRoot& cell_, int fixed_, nlohmann::ordered_json* chart_)
    : cell(cell_),
    fixed(fixed_),
    chart(chart_),
    free(free_parameters(fixed_)),
    free_width(cell_.hi[fixed_] - cell_.lo[fixed_]),
    lower(cell_.lo),
    upper(cell_.hi) {
}

void ChartProof::status(std::string_view value) const {
    if (chart)
        (*chart)["status"] = std::string(value);
}

bool ChartProof::invert() {

    status("singular_scaled_jacobian");
    std::vector<std::vector<double>> jac(3, std::vector<double>(3));

    for (int c = 0; c < 3; ++c) {
        scale[c] = cell.hi[free[c]] - cell.lo[free[c]];

        for (int r = 0; r < 3; ++r)
            jac[r][c] = cell.columns[free[c]][r] * scale[c];
    }

    return invert_matrix<3>(jac, inverse);
}

bool ChartProof::place() {

    status("invalid_or_discontinuous_chart");
    const std::array<double, 4>& root = cell.root;

    for (int c = 0; c < 3; ++c) {
        const int k = free[c];
        double tangent = 0.0;

        for (int d = 0; d < 3; ++d)
            tangent -= inverse[c][d] * cell.columns[fixed][d] * free_width;

        const double reach = std::max(
            std::abs(cell.lo[k] - root[k]),
            std::abs(cell.hi[k] - root[k])
        );
        const double radius = reach + (std::abs(tangent) + 1.0) * scale[c];
        lower[k] = std::min(cell.lo[k], root[k] - radius);
        upper[k] = std::max(cell.hi[k], root[k] + radius);

        if (!std::isfinite(lower[k]) || !std::isfinite(upper[k]) || !(root[k] >= lower[k]) ||
            !(root[k] <= upper[k]))
            return false;
    }

    if (!ssi_continuous(cell.field.a, {lower[0], upper[0], lower[1], upper[1]}) ||
        !ssi_continuous(cell.field.b, {lower[2], upper[2], lower[3], upper[3]}))
        return false;

    status("chart_derivative_bounds_unproved");

    if (chart) {
        (*chart)["lower"] = lower;
        (*chart)["upper"] = upper;
        (*chart)["scale"] = scale;
    }

    return true;
}

void ChartProof::corner_rows(
    int corner,
    std::array<std::array<double, 2>, 3>& least,
    double& size
) const {

    const SurfaceSurfaceField& field = cell.field;
    std::array<double, 4> x;

    for (int k = 0; k < 4; ++k) {
        double at = 0.0625;

        if (corner & (1 + k % 2))
            at = 0.9375;

        x[k] = std::clamp(std::lerp(lower[k], upper[k], at), field.lo[k], field.hi[k]);
    }

    std::array<std::array<xyz, 6>, 2> jet{};

    if (!field.a.jet(
        x[0],
        x[1],
        1,
        jet[0]
    ) ||
        !field.b.jet(
            x[2],
            x[3],
            1,
            jet[1]
        ))
        return;

    for (int r = 0; r < 3; ++r) {
        std::array<double, 2> sum{};

        for (int c = 0; c < 3; ++c) {
            const int k = free[c];
            double entry = static_cast<double>(r == c);

            for (int d = 0; d < 3; ++d) {
                const double term = inverse[r][d] * jet[k / 2][2 - k % 2][d] * scale[c];

                if (k < 2)
                    entry -= term;
                else
                    entry += term;

                size += std::abs(term);
            }

            sum[k / 2] += std::abs(entry);
        }

        for (int side = 0; side < 2; ++side)
            least[r][side] = std::max(least[r][side], sum[side]);
    }
}

bool ChartProof::may_contract() const {

    std::array<std::array<double, 2>, 3> least{};
    double size = 1.0;

    for (int corner = 0; corner < 4; ++corner)
        corner_rows(corner, least, size);

    for (const std::array<double, 2>& row : least)
        if (row[0] + row[1] > 1.0 + 1e-9 * size)
            return false;

    return true;
}

nurbs_interval::Interval ChartProof::derivative(int k, int d) const {
    return gap_derivative(
        a,
        b,
        k,
        d
    );
}

bool ChartProof::contracts() {

    if (!field_bounds(
        cell.field,
        0,
        {lower[0], upper[0], lower[1], upper[1]},
        cell.origin,
        a,
        true
    ) ||
        !field_bounds(
            cell.field,
            1,
            {lower[2], upper[2], lower[3], upper[3]},
            cell.origin,
            b,
            true
        ))
        return false;

    bool covered = true;

    for (int r = 0; r < 3; ++r) {
        nurbs_interval::Interval sum;

        for (int c = 0; c < 3; ++c) {
            matrix[r][c] = identity_entry(r, c);

            for (int d = 0; d < 3; ++d) {
                const nurbs_interval::Interval term = nurbs_interval::Interval(inverse[r][d]) *
                    derivative(free[c], d);
                matrix[r][c] = matrix[r][c] - term * nurbs_interval::Interval(scale[c]);
            }

            sum = sum + nurbs_interval::Interval(nurbs_interval::magnitude(matrix[r][c]));
        }

        contraction = std::max(contraction, sum.hi);
        covered = covered && sum.hi < 1.0;
    }

    status("krawczyk_inclusion_unproved");

    if (chart)
        (*chart)["contraction"] = contraction;

    return covered;
}

bool ChartProof::bound_center() {

    std::array<double, 4> lo = cell.root;
    std::array<double, 4> hi = cell.root;
    lo[fixed] = cell.lo[fixed];
    hi[fixed] = cell.hi[fixed];
    a0 = cell.a;
    b0 = cell.b;
    status("center_residual_bounds_unproved");

    if (fixed < 2)
        return cell.b_enclosed &&
            field_bounds(
                cell.field,
                0,
                {lo[0], hi[0], lo[1], hi[1]},
                cell.origin,
                a0,
                false
            );

    return cell.a_enclosed &&
        field_bounds(
            cell.field,
            1,
            {lo[2], hi[2], lo[3], hi[3]},
            cell.origin,
            b0,
            false
        );
}

bool ChartProof::include_row(int r) {

    nurbs_interval::Interval center_residual;
    nurbs_interval::Interval fixed_derivative;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval factor(inverse[r][d]);
        const nurbs_interval::Interval along = factor * derivative(fixed, d);
        image[r] = image[r] - factor * (a0.point[d] - b0.point[d]);
        forcing[r] = forcing[r] - along * nurbs_interval::Interval(free_width);
        center_residual = center_residual - factor * cell.gap[d];
        fixed_derivative = fixed_derivative - along;
    }

    bool covered = true;

    if (cell.enclosed()) {
        const nurbs_interval::Interval width(cell.lo[fixed], cell.hi[fixed]);
        const nurbs_interval::Interval displacement = width -
            nurbs_interval::Interval(cell.root[fixed]);
        const nurbs_interval::Interval common = meet(
            image[r],
            center_residual + fixed_derivative * displacement
        );
        covered = nurbs_interval::finite(common);

        if (covered)
            image[r] = common;
    }

    for (int c = 0; c < 3; ++c)
        image[r] = image[r] + matrix[r][c] * domain[c];

    return covered && strictly_inside(image[r], interior[r]);
}

bool ChartProof::included() {

    for (int c = 0; c < 3; ++c) {
        const nurbs_interval::Interval middle(cell.root[free[c]]);
        const nurbs_interval::Interval width(scale[c]);
        const nurbs_interval::Interval first = (nurbs_interval::Interval(lower[free[c]]) - middle) /
            width;
        const nurbs_interval::Interval last = (nurbs_interval::Interval(upper[free[c]]) - middle) /
            width;
        domain[c] = {first.lo, last.hi};
        interior[c] = {first.hi, last.lo};
    }

    bool covered = true;

    for (int r = 0; r < 3; ++r)
        covered = include_row(r) && covered;

    status("krawczyk_inclusion_unproved");

    if (chart) {
        (*chart)["image"] = interval_rows(image);
        (*chart)["interior"] = interval_rows(interior);
    }

    return covered;
}

void ChartProof::find_boundary_anchor() {

    boundary_certified = boundary_graph_anchor(
        cell.field,
        cell.root,
        lower,
        upper,
        fixed,
        boundary_anchor,
        false
    );

    for (int c = 0; c < 3 && boundary_certified; ++c) {
        const int k = free[c];
        const nurbs_interval::Interval offset = nurbs_interval::Interval(scale[c]) * image[c];
        boundary_anchor[k] = meet(
            boundary_anchor[k],
            nurbs_interval::Interval(cell.root[k]) + offset
        );
        boundary_certified = nurbs_interval::finite(boundary_anchor[k]);
    }

    if (chart && boundary_certified) {
        (*chart)["anchor_kind"] = "exact_zero_plane_boundary";
        (*chart)["boundary_anchor"] = interval_rows(boundary_anchor);
    }
}

bool ChartProof::seed_retained() const {

    const SurfaceSurfaceField& field = cell.field;
    const std::array<double, 4>& root = cell.root;
    nurbs_interval::SurfaceBounds first;
    nurbs_interval::SurfaceBounds second;

    if (!nurbs_interval::surface_bounds(
        field.a,
        {root[0], root[0], root[1], root[1]},
        cell.origin,
        first,
        false,
        true
    ) ||
        !nurbs_interval::surface_bounds(
            field.b,
            {root[2], root[2], root[3], root[3]},
            cell.origin,
            second,
            false,
            true
        ))
        return false;

    std::array<nurbs_interval::Interval, 3> gap;

    for (int d = 0; d < 3; ++d)
        gap[d] = first.point[d] - second.point[d];

    double displacement = 0.0;

    for (const nurbs_interval::Interval& residual : root_residual(inverse, gap))
        displacement = std::max(displacement, nurbs_interval::magnitude(residual));

    const nurbs_interval::Interval radius = root_radius(displacement, contraction);

    if (!nurbs_interval::finite(radius))
        return false;

    status("retained_seed_outside_original_domain");

    for (int c = 0; c < 3; ++c) {
        const int k = free[c];
        const nurbs_interval::Interval offset = nurbs_interval::Interval(scale[c]) *
            nurbs_interval::Interval(-radius.hi, radius.hi);
        const nurbs_interval::Interval seed = nurbs_interval::Interval(root[k]) + offset;
        const double slack = domain_slack(field, k);

        if (seed.lo < field.lo[k] - slack || seed.hi > field.hi[k] + slack)
            return false;
    }

    return true;
}

bool ChartProof::connected() const {

    const SurfaceSurfaceField& field = cell.field;
    status("invalid_graph_enclosure");
    std::array<bool, 3> clipped;

    for (int c = 0; c < 3; ++c) {
        const int k = free[c];
        const nurbs_interval::Interval world = nurbs_interval::Interval(cell.root[k]) +
            nurbs_interval::Interval(scale[c]) * image[c];

        if (!nurbs_interval::finite(world) || !nurbs_interval::finite(forcing[c]))
            return false;

        const double slack = domain_slack(field, k);
        clipped[c] = world.lo < field.lo[k] - slack || world.hi > field.hi[k] + slack;
    }

    if (!clipped[0] && !clipped[1] && !clipped[2])
        return true;

    status("retained_seed_bounds_unproved");

    if (boundary_certified && !retained_root(field, boundary_anchor))
        return false;

    if (!boundary_certified && !seed_retained())
        return false;

    status("implicit_derivative_unbounded");
    std::array<nurbs_interval::Interval, 3> slope;

    if (!normalized_graph_derivative(
        matrix,
        forcing,
        contraction,
        slope
    ))
        return false;

    status("clipped_coordinate_monotonicity_unproved");

    for (int c = 0; c < 3; ++c)
        if (clipped[c] && slope[c].lo < 0.0 && slope[c].hi > 0.0)
            return false;

    return true;
}

bool ChartProof::make_graph(SurfaceSurfaceGraph& graph) const {

    const SurfaceSurfaceField& field = cell.field;
    graph.fixed = fixed;
    graph.free = free;
    graph.lower = lower;
    graph.upper = upper;
    graph.center = cell.root;
    graph.scale = scale;
    graph.contraction = contraction;
    graph.inverse = inverse;
    graph.image[fixed] = nurbs_interval::Interval(cell.lo[fixed], cell.hi[fixed]);

    for (int r = 0; r < 3; ++r)
        graph.image[free[r]] = nurbs_interval::Interval(cell.root[free[r]]) +
            nurbs_interval::Interval(scale[r]) * image[r];

    const std::array<nurbs_interval::Interval, 3>* known = nullptr;

    if (cell.enclosed())
        known = &cell.gap;

    if (boundary_certified) {
        graph.anchor = boundary_anchor;
        graph.boundary_fixed_width = free_width;
        graph.boundary_anchor_certified = std::isfinite(free_width) && free_width > 0.0 &&
            normalized_graph_derivative(
                matrix,
                forcing,
                contraction,
                graph.boundary_derivative
            );
    } else if (!graph_root_box(
        field,
        graph,
        cell.root,
        graph.anchor,
        known
    )) {
        return false;
    }

    bool retained = true;

    for (int k = 0; k < 4; ++k) {
        const double slack = domain_slack(field, k);
        retained = retained && graph.anchor[k].lo >= field.lo[k] - slack &&
            graph.anchor[k].hi <= field.hi[k] + slack;
        graph.anchor[k] = meet(graph.anchor[k], nurbs_interval::Interval(field.lo[k], field.hi[k]));
    }

    return retained;
}

bool ChartProof::prove(SurfaceSurfaceGraph& graph) {

    if (!invert() || !place() || !may_contract() || !contracts() || !bound_center() || !included())
        return false;

    find_boundary_anchor();

    if (!connected())
        return false;

    status("covered");

    return make_graph(graph);
}

/// Whether every root in a pair of cells belongs to one continuous, regular parameter graph.
bool seed_cell_covered(
    const SurfaceSurfaceField& field,
    const SeedCellPair& pair,
    const std::array<double, 4>& root,
    SurfaceSurfaceGraph* provenance = nullptr,
    nlohmann::ordered_json* diagnostics = nullptr,
    int required_fixed = -1
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Coverage);

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->coverage_checks;

    CellRoot cell(field, pair, root);

    if (!cell.in_domain(diagnostics))
        return false;

    cell.read();

    for (int fixed : seed_isoparameters(field, root)) {
        if (required_fixed >= 0 && fixed != required_fixed)
            continue;

        nlohmann::ordered_json* chart = nullptr;

        if (diagnostics) {
            diagnostics->push_back({{"fixed", fixed}, {"status", "fixed_seed_outside_candidate"}});
            chart = &diagnostics->back();
        }

        if (root[fixed] < cell.lo[fixed] || root[fixed] > cell.hi[fixed])
            continue;

        SurfaceSurfaceGraph graph;

        if (!ChartProof(cell, fixed, chart).prove(graph))
            continue;

        if (provenance)
            *provenance = graph;

        return true;
    }

    return false;
}

/// Whether the control rows at both clamped ends of a parameter are equal to the last bit.
bool exact_seam_rows(const NurbsSurface& surface, int parameter) {

    const std::vector<double>& knots = surface.m_nurbsknot[parameter];
    const std::pair<double, double> domain = surface.domain(parameter);

    for (int i = 0; i < surface.degree(parameter); ++i)
        if (knots[i] != domain.first || knots[knots.size() - 1 - i] != domain.second)
            return false;

    const int components = surface.dimension() + static_cast<int>(surface.is_rational());

    for (int j = 0; j < surface.cv_count(1 - parameter); ++j) {
        const double* first = edge_control(
            surface,
            parameter,
            0,
            j
        );
        const double* last = edge_control(
            surface,
            parameter,
            surface.cv_count(parameter) - 1,
            j
        );

        for (int d = 0; d < components; ++d)
            if (!std::isfinite(first[d]) || first[d] != last[d])
                return false;
    }

    return true;
}

/// Step of a run brought into the domain on its side of two crossed seams.
struct SeamSide {
    std::array<double, 4> incident; // End of the step, shifted into the domain.
    std::array<double, 4> corner; // Joint crossing as seen from this side.
    std::array<double, 4> shifts; // Whole periods added.
};

/// Cell box of joint parameter k in a pair of cells.
void set_cell_range(
    SeedCellPair& pair,
    int k,
    double lo,
    double hi
) {

    std::array<double, 12>* box = &pair.a;

    if (k >= 2)
        box = &pair.b;

    (*box)[8 + 2 * (k % 2)] = lo;
    (*box)[9 + 2 * (k % 2)] = hi;
}

/// Seams of two surfaces crossed by one step of a run.
struct SeamPair {
    const SurfaceSurfaceField& field; // Section field.
    std::array<int, 2> crossed; // Joint parameter of each seam.
    std::array<double, 2> seams; // Value at each seam.
    std::array<std::array<double, 4>, 2> events; // Refined crossing of each seam.

    /// Whether each seam closes its surface to the last bit and its event lies on it.
    bool exact() const;

    /// Find the point where the section meets both seams.
    bool find_joint(std::array<double, 4>& joint) const;

    /// The step end on one side of the joint, with the joint as seen from there.
    SeamSide side(const std::array<double, 4>& incident, const std::array<double, 4>& joint) const;

    /// Cells about the step end and the joint; false when the end is outside the domain.
    bool cells(const SeamSide& side, SeedCellPair& pair) const;

    /// Whether the graph over one seam parameter holds the step end, the joint and the event.
    bool holds(const SurfaceSurfaceGraph& graph, const SeamSide& side, int c) const;

    /// Prove one graph over each seam parameter from the step end to the joint.
    bool certify_side(
        const std::array<double, 4>& incident,
        const std::array<double, 4>& joint,
        SurfaceSurfaceGraph* graphs
    ) const;

    /// Whether the step from first to last crosses both seams in one proved point.
    bool prove(
        const std::array<double, 4>& first,
        const std::array<double, 4>& last,
        std::array<double, 4>& joint
    ) const;
};

SeamSide SeamPair::side(
    const std::array<double, 4>& incident,
    const std::array<double, 4>& joint
) const {

    SeamSide side{incident, joint, {}};

    for (int c = 0; c < 2; ++c) {
        const int k = crossed[c];

        if (side.incident[k] < field.lo[k] && seams[c] == field.lo[k]) {
            side.shifts[k] = field.range[k];
            side.corner[k] = field.hi[k];
        } else if (side.incident[k] > field.hi[k] && seams[c] == field.hi[k]) {
            side.shifts[k] = -field.range[k];
            side.corner[k] = field.lo[k];
        }

        side.incident[k] += side.shifts[k];
    }

    return side;
}

bool SeamPair::cells(const SeamSide& side, SeedCellPair& pair) const {

    for (int k = 0; k < 4; ++k) {
        const double incident = side.incident[k];
        const double corner = side.corner[k];

        if (!std::isfinite(incident) || incident < field.lo[k] || incident > field.hi[k])
            return false;

        const double size =
            std::max({std::abs(incident), std::abs(corner), std::numeric_limits<double>::min()});
        const double rounding = 128 * std::numeric_limits<double>::epsilon() * size;
        double margin = field.parameter_width(k, corner) / 64;

        if (k == crossed[0] || k == crossed[1])
            margin = std::abs(incident - corner) / 8;

        const double padding = std::max(rounding, margin);
        set_cell_range(
            pair,
            k,
            std::max(field.lo[k], std::min(incident, corner) - padding),
            std::min(field.hi[k], std::max(incident, corner) + padding)
        );
    }

    return true;
}

bool SeamPair::holds(const SurfaceSurfaceGraph& graph, const SeamSide& side, int c) const {

    for (const int k : crossed)
        if (graph.anchor[k].lo != side.corner[k] || graph.anchor[k].hi != side.corner[k])
            return false;

    std::array<nurbs_interval::Interval, 4> incident_root;
    std::array<nurbs_interval::Interval, 4> corner_root;

    if (!graph_root_box(
        field,
        graph,
        side.incident,
        incident_root
    ) ||
        !graph_root_box(
            field,
            graph,
            side.corner,
            corner_root
        ) ||
        !retained_root(field, incident_root) || !retained_root(field, corner_root))
        return false;

    std::array<nurbs_interval::Interval, 4> event_box;

    for (int k = 0; k < 4; ++k)
        event_box[k] = nurbs_interval::Interval(events[c][k] + side.shifts[k]);

    event_box[crossed[c]] = nurbs_interval::Interval(side.corner[crossed[c]]);

    return graph_contains(graph, event_box);
}

bool SeamPair::certify_side(
    const std::array<double, 4>& incident,
    const std::array<double, 4>& joint,
    SurfaceSurfaceGraph* graphs
) const {

    const SeamSide end = side(incident, joint);
    SeedCellPair pair{};

    if (!cells(end, pair))
        return false;

    for (int c = 0; c < 2; ++c) {
        SurfaceSurfaceGraph& graph = graphs[c];

        if (!seed_cell_covered(
            field,
            pair,
            end.corner,
            &graph,
            nullptr,
            crossed[c]
        ) ||
            !graph.boundary_anchor_certified || !holds(graph, end, c))
            return false;
    }

    return true;
}

bool SeamPair::exact() const {

    if (crossed[0] / 2 == crossed[1] / 2 || events[0][crossed[0]] != seams[0] ||
        events[1][crossed[1]] != seams[1])
        return false;

    for (int c = 0; c < 2; ++c) {
        const int k = crossed[c];

        if (!field.closed[k] || (seams[c] != field.lo[k] && seams[c] != field.hi[k]) ||
            !exact_seam_rows(field.surface(k / 2), k % 2))
            return false;
    }

    return true;
}

/// Whether joint parameters are finite and inside the domain.
bool finite_in_domain(const SurfaceSurfaceField& field, const std::array<double, 4>& x) {

    for (int k = 0; k < 4; ++k)
        if (!std::isfinite(x[k]) || x[k] < field.lo[k] || x[k] > field.hi[k])
            return false;

    return true;
}

bool SeamPair::find_joint(std::array<double, 4>& joint) const {

    joint = events[0];
    joint[crossed[0]] = seams[0];
    joint[crossed[1]] = seams[1];
    bool corrected = false;

    for (int c = 0; c < 2 && !corrected; ++c) {
        std::array<double, 4> proposal = joint;
        corrected = field.correct_on_seam(proposal, crossed[c]) &&
            proposal[crossed[0]] == seams[0] && proposal[crossed[1]] == seams[1];

        if (corrected)
            joint = proposal;
    }

    if (!corrected || !finite_in_domain(field, joint))
        return false;

    const double gap = field.a.point_at(joint[0], joint[1])
        .distance(field.b.point_at(joint[2], joint[3]));

    return std::isfinite(gap) && gap <= field.conv_tol;
}

bool SeamPair::prove(
    const std::array<double, 4>& first,
    const std::array<double, 4>& last,
    std::array<double, 4>& joint
) const {

    if (!exact() || !find_joint(joint))
        return false;

    std::array<SurfaceSurfaceGraph, 4> graphs;

    if (!certify_side(first, joint, graphs.data()) || !certify_side(last, joint, graphs.data() + 2))
        return false;

    for (size_t i = 1; i < graphs.size(); ++i) {
        std::array<nurbs_interval::Interval, 4> mapped = graphs[i].anchor;

        for (const int k : crossed)
            mapped[k] = graphs[0].anchor[k];

        if (!graph_contains(graphs[0], mapped))
            return false;
    }

    return true;
}

/// Whether two cells are proved apart by their boxes or by an axis.
bool cells_apart(const SurfaceSurfaceField& field, const SeedCellPair& pair) {

    if (!cell_overlap(pair.a, pair.b)) {
        if (ssi_diagnostics::active)
            ++ssi_diagnostics::active->box_rejections;

        return true;
    }

    if (!seed_cell_separated(field, pair))
        return false;

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->projection_rejections;

    return true;
}

/// Keep the root of a covered pair of cells as a seed unless its arc has one.
void accept_seed(
    const std::array<double, 4>& x,
    const SurfaceSurfaceGraph& graph,
    std::vector<SurfaceSurfaceSeed>& seeds
) {

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->covered;

    if (seed_is_duplicate(x, graph, seeds))
        return;

    seeds.push_back({x[0], x[1], x[2], x[3], false, {graph}});

    if (ssi_diagnostics::active)
        ssi_diagnostics::active->accepted_seeds.push_back(x);
}

/// Whether the roots of a pair of cells are covered by one graph; throws at the depth limit.
bool cells_resolved(
    const SurfaceSurfaceField& field,
    const SeedCellPair& pair,
    std::vector<SurfaceSurfaceSeed>& seeds
) {

    std::array<double, 4> x;
    const bool found = seed_cell_root(field, pair, x);

    if (found && ssi_diagnostics::active)
        ++ssi_diagnostics::active->roots_found;

    const bool deepest = pair.depth >= 48;
    nlohmann::ordered_json charts;
    nlohmann::ordered_json* diagnostics = nullptr;

    if (deepest)
        diagnostics = &charts;

    SurfaceSurfaceGraph graph;

    if (found &&
        seed_cell_covered(
            field,
            pair,
            x,
            &graph,
            diagnostics
        )) {
        accept_seed(x, graph, seeds);

        return true;
    }

    if (!deepest)
        return false;

    std::string reason = "root_not_found_and_hulls_not_separated";

    if (found)
        reason = "root_graph_coverage_unproved";

    const nlohmann::ordered_json diagnostic = {
        {"depth", pair.depth},
        {"root_found", found},
        {"reason", reason},
        {"a", pair.a},
        {"b", pair.b},
        {"last_parameters", x},
        {"charts", charts}
    };
    throw std::runtime_error(
        "Native SSI could not resolve an overlapping rational hull pair: " + diagnostic.dump()
    );
}

/// Put the halves of the larger cell, each with the other cell, on the stack.
void halve_cells(
    const SurfaceSurfaceField& field,
    const SeedCellPair& pair,
    std::vector<SeedCellPair>& work
) {

    const int side = static_cast<int>(cell_size(pair.a) < cell_size(pair.b));
    const NurbsSurface& surface = field.surface(side);
    std::pair<std::array<double, 12>, std::array<double, 12>> halves = split_seed_cell(
        surface,
        parameter_cell(2 * side, pair.a, pair.b),
        field.tolerance
    );
    halves.first = bound_seed_cell(surface, halves.first);
    halves.second = bound_seed_cell(surface, halves.second);

    if (side == 0) {
        work.push_back({halves.second, pair.b, pair.depth + 1});
        work.push_back({halves.first, pair.b, pair.depth + 1});
    } else {
        work.push_back({pair.a, halves.second, pair.depth + 1});
        work.push_back({pair.a, halves.first, pair.depth + 1});
    }
}

/// Collect the seeds of a pair of cells, halving it until every part is empty or covered.
void seed_cell_pair(
    const SurfaceSurfaceField& field,
    const SeedCellPair& initial,
    std::vector<SurfaceSurfaceSeed>& seeds,
    size_t& remaining
) {

    std::vector<SeedCellPair> work = {initial};

    while (!work.empty() && remaining > 0) {
        --remaining;
        const SeedCellPair pair = work.back();
        work.pop_back();

        if (ssi_diagnostics::active) {
            ++ssi_diagnostics::active->cells;
            ssi_diagnostics::active->max_depth = std::max(
                ssi_diagnostics::active->max_depth,
                pair.depth
            );
        }

        if (!cells_apart(field, pair) && !cells_resolved(field, pair, seeds))
            halve_cells(field, pair, work);
    }

    if (!work.empty())
        throw std::runtime_error("Native SSI candidate subdivision work limit exceeded");
}

/// The field with a corrector tolerance at the rounding of the coordinates.
SurfaceSurfaceField precise_surface_field(const SurfaceSurfaceField& field) {

    SurfaceSurfaceField precise = field;
    double scale = 1.0;

    for (int side = 0; side < 2; ++side)
        for (const std::array<double, 12>& box : field.boxes(side))
            for (int k = 0; k < 6; ++k)
                scale = std::max(scale, std::abs(box[k]));

    precise.conv_tol = std::min(
        field.conv_tol,
        scale * 64.0 * std::numeric_limits<double>::epsilon()
    );

    return precise;
}

/// Preserve parameter-distinct roots of all conservatively overlapping knot-span cells.
std::vector<SurfaceSurfaceSeed> surface_surface_seeds(const SurfaceSurfaceField& field) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Discovery);
    std::vector<SurfaceSurfaceSeed> seeds;
    const SurfaceSurfaceField precise = precise_surface_field(field);
    std::vector<std::array<double, 12>> boxes_a = field.boxes_a;
    std::vector<std::array<double, 12>> boxes_b = field.boxes_b;

    for (std::array<double, 12>& box : boxes_a)
        box = bound_seed_cell(field.a, box);

    for (std::array<double, 12>& box : boxes_b)
        box = bound_seed_cell(field.b, box);

    size_t remaining = 200000;

    for (const std::array<double, 12>& a : boxes_a)
        for (const std::array<double, 12>& b : boxes_b) {
            if (!cell_overlap(a, b))
                continue;

            if (remaining == 0)
                throw std::runtime_error("Native SSI candidate work limit exceeded");

            seed_cell_pair(
                precise,
                {a, b, 0},
                seeds,
                remaining
            );
        }

    return seeds;
}

/// Marching state of one trace direction.
struct SurfaceSurfaceMarch {
    std::array<double, 4> x; // Current joint parameters.
    std::array<double, 3> d; // Current 3D direction.
    Vector sa; // Point of a at x.
    Vector sau; // u-derivative of a at x.
    Vector sav; // v-derivative of a at x.
    Vector sbu; // u-derivative of b at x.
    Vector sbv; // v-derivative of b at x.
    bool have_prev_d; // Whether a previous step exists.
    std::array<double, 3> prev_d; // Previous 3D direction.
    std::array<double, 3> p_prev; // Previous 3D point.
    double h; // Current 3D step.
    int smooth; // Accepted steps since the last change of h.
    int tang_reuse; // Steps that reused the previous direction.
    std::string_view why; // Reason the march stopped.
    std::array<double, 4> xn; // Accepted next parameters.
    std::array<double, 3> p_cur; // Accepted next 3D point.
    double step_len; // Accepted 3D step length.
    int boundary; // Fixed open-boundary coordinate, or -1 for an interior step.
    double boundary_value; // Value of that coordinate at the boundary.
};

/// Direction of the next step, reusing the previous one up to three times at tangencies.
bool march_direction(const SurfaceSurfaceField& field, SurfaceSurfaceMarch& m, double dir_sign) {

    if (field.tangent(
        m.x,
        dir_sign,
        m.d,
        m.sa,
        m.sau,
        m.sav,
        m.sbu,
        m.sbv
    )) {
        m.tang_reuse = 0;

        return true;
    }

    if (!m.have_prev_d || m.tang_reuse >= 3) {
        m.why = "tangency";

        return false;
    }

    m.d = m.prev_d;
    m.tang_reuse += 1;

    return true;
}

/// Parameter change of one surface that moves its point by h along d, in the least-squares sense.
bool tangent_move(
    const Vector& su,
    const Vector& sv,
    const std::array<double, 3>& d,
    double h,
    std::vector<double>& move
) {

    const double mixed = su[0] * sv[0] + su[1] * sv[1] + su[2] * sv[2];
    const std::vector<std::vector<double>> matrix = {
        {su[0] * su[0] + su[1] * su[1] + su[2] * su[2], mixed},
        {mixed, sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]}
    };
    const std::vector<double> right = {
        h * (d[0] * su[0] + d[1] * su[1] + d[2] * su[2]),
        h * (d[0] * sv[0] + d[1] * sv[1] + d[2] * sv[2])
    };

    return solve_gauss(
        matrix,
        right,
        2,
        move
    );
}

/// Fraction of a parameter step inside the domain, recording the open boundary that cuts it.
double cut_at_boundary(
    const SurfaceSurfaceField& field,
    SurfaceSurfaceMarch& m,
    const std::array<double, 4>& delta
) {

    double fraction = 1.0;
    m.boundary = -1;

    for (int k = 0; k < 4; k++) {
        if (field.closed[k] || delta[k] == 0.0)
            continue;

        double limit = field.lo[k];

        if (m.x[k] + delta[k] > field.hi[k])
            limit = field.hi[k];
        else if (!(m.x[k] + delta[k] < field.lo[k]))
            continue;

        const double reached = (limit - m.x[k]) / delta[k];

        if (reached <= fraction) {
            fraction = reached;
            m.boundary = k;
            m.boundary_value = limit;
        }
    }

    return fraction;
}

/// Parameters after a step h along d and the predicted point; false when singular.
bool march_predict(
    const SurfaceSurfaceField& field,
    SurfaceSurfaceMarch& m,
    std::array<double, 3>& p_pred
) {

    std::array<double, 4> scale;

    for (int k = 0; k < 4; ++k)
        scale[k] = field.parameter_width(k, m.x[k]);

    std::vector<double> move_a;
    std::vector<double> move_b;

    if (!tangent_move(
        m.sau * scale[0],
        m.sav * scale[1],
        m.d,
        m.h,
        move_a
    ) ||
        !tangent_move(
            m.sbu * scale[2],
            m.sbv * scale[3],
            m.d,
            m.h,
            move_b
        ))
        return false;

    const std::array<double, 4> delta =
        {move_a[0] * scale[0], move_a[1] * scale[1], move_b[0] * scale[2], move_b[1] * scale[3]};
    const double tc = cut_at_boundary(field, m, delta);

    for (int k = 0; k < 4; k++)
        m.xn[k] = m.x[k] + tc * delta[k];

    if (m.boundary >= 0)
        m.xn[m.boundary] = m.boundary_value;

    for (int c = 0; c < 3; ++c)
        p_pred[c] = m.sa[c] + m.d[c] * m.h * tc;

    return true;
}

/// Whether a step turns past acos(0.985) or ends where the curve runs back against it.
bool march_turns_sharply(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceMarch& m,
    double dir_sign
) {

    std::array<double, 3> from = m.d;

    if (m.have_prev_d)
        from = m.prev_d;

    double sd0 = (m.p_cur[0] - m.p_prev[0]) / m.step_len;
    double sd1 = (m.p_cur[1] - m.p_prev[1]) / m.step_len;
    double sd2 = (m.p_cur[2] - m.p_prev[2]) / m.step_len;

    if (sd0 * from[0] + sd1 * from[1] + sd2 * from[2] < 0.985)
        return true;

    std::array<double, 3> ahead;
    Vector sa;
    Vector sau;
    Vector sav;
    Vector sbu;
    Vector sbv;

    return field.tangent(
        m.xn,
        dir_sign,
        ahead,
        sa,
        sau,
        sav,
        sbu,
        sbv
    ) &&
        ahead[0] * m.d[0] + ahead[1] * m.d[1] + ahead[2] * m.d[2] < 0.0;
}

/// Correct a step onto the open boundary that cut it; false when that fails.
bool correct_boundary_step(const SurfaceSurfaceField& field, SurfaceSurfaceMarch& m) {

    if (!field.correct_on_seam(m.xn, m.boundary) || m.xn[m.boundary] != m.boundary_value)
        return false;

    for (int k = 0; k < 4; ++k) {
        const bool outside = m.xn[k] < field.lo[k] || m.xn[k] > field.hi[k];

        if (!std::isfinite(m.xn[k]) || (!field.closed[k] && outside))
            return false;
    }

    const Point a = field.a.point_at(field.wrap(0, m.xn[0]), field.wrap(1, m.xn[1]));
    const Point b = field.b.point_at(field.wrap(2, m.xn[2]), field.wrap(3, m.xn[3]));
    const double residual = a.distance(b);

    return std::isfinite(residual) && residual <= field.conv_tol * 2.0;
}

/// Correct the predicted step onto the section, in the boundary or in the plane across it.
bool correct_step(
    const SurfaceSurfaceField& field,
    SurfaceSurfaceMarch& m,
    const std::array<double, 3>& p_pred
) {

    if (m.boundary >= 0) {
        m.why = "boundary corrector";

        return correct_boundary_step(field, m);
    }

    m.why = "corrector";

    return field.correct(
        m.xn,
        true,
        m.d,
        p_pred
    );
}

/// Up to seven attempts at one step, halving h after a failed corrector or a sharp turn.
bool march_step(const SurfaceSurfaceField& field, SurfaceSurfaceMarch& m, double dir_sign) {

    for (int attempt = 0; attempt < 7; ++attempt) {
        std::array<double, 3> p_pred;

        if (!march_predict(field, m, p_pred)) {
            m.why = "singular";

            return false;
        }

        bool stepped = correct_step(field, m, p_pred);

        if (stepped) {
            m.p_cur = field.point(m.xn);
            m.step_len = triple_distance(m.p_cur, m.p_prev);

            if (m.step_len > 1e-14 && attempt < 6 && m.boundary < 0 &&
                march_turns_sharply(field, m, dir_sign)) {
                m.why = "angle";
                stepped = false;
            }
        }

        if (stepped)
            return true;

        m.h *= 0.5;
        m.smooth = 0;
    }

    return false;
}

/// Marching state at x0 with the initial step and no previous direction.
SurfaceSurfaceMarch start_march(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x0,
    const std::array<double, 3>& p_start
) {

    SurfaceSurfaceMarch m;
    m.x = x0;
    m.have_prev_d = false;
    m.prev_d = {0.0, 0.0, 0.0};
    m.p_prev = p_start;
    m.h = field.h_init;
    m.smooth = 0;
    m.tang_reuse = 0;
    m.why = "maxsteps";
    m.xn = {0.0, 0.0, 0.0, 0.0};
    m.p_cur = {0.0, 0.0, 0.0};
    m.step_len = 0.0;
    m.boundary = -1;
    m.boundary_value = 0.0;

    return m;
}

/// Take an accepted step: grow h after five smooth ones and move on.
void take_step(const SurfaceSurfaceField& field, SurfaceSurfaceMarch& m) {

    m.why = "maxsteps";
    m.prev_d = m.d;
    m.have_prev_d = true;
    m.smooth += 1;

    if (m.smooth >= 5 && m.h < field.h_init * 2.0) {
        m.h *= 1.4;
        m.smooth = 0;
    }

    m.x = m.xn;
}

/// Whether the last step passes the start of the march again.
bool passes_start(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceMarch& m,
    const std::array<double, 4>& x0,
    const std::array<double, 3>& p_start,
    const std::array<double, 3>& start_direction
) {

    double before = 0.0;
    double after = 0.0;

    for (int d = 0; d < 3; ++d) {
        before += (m.p_prev[d] - p_start[d]) * start_direction[d];
        after += (m.p_cur[d] - p_start[d]) * start_direction[d];
    }

    if (!(before < 0.0) || !(after >= 0.0) ||
        !(triple_distance(m.p_cur, p_start) <= m.step_len * 1.5))
        return false;

    for (int k = 0; k < 4; ++k)
        if (!(parameter_difference(
            field,
            k,
            m.x[k],
            x0[k]
        ) <= field.parameter_width(k, x0[k]) * 0.5))
            return false;

    return true;
}

/// The start of a march shifted by whole periods next to its end.
std::array<double, 4> start_beside_end(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x0,
    const std::array<double, 4>& end
) {

    std::array<double, 4> start = x0;

    for (int k = 0; k < 4; ++k)
        if (field.closed[k])
            start[k] += std::round((end[k] - x0[k]) / field.range[k]) * field.range[k];

    return start;
}

/// March from x0 until it closes, leaves the domain, stalls or hits the cap; true when closed.
bool trace_dir(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x0,
    double dir_sign,
    std::vector<std::array<double, 4>>& out,
    std::string_view& why_out
) {

    out.clear();
    const std::array<double, 3> p_start = field.point(x0);
    SurfaceSurfaceMarch m = start_march(field, x0, p_start);
    double dist_traveled = 0.0;
    std::array<double, 3> start_direction = {};

    for (int step_i = 0; step_i < field.max_steps; step_i++) {
        if (!march_direction(field, m, dir_sign) || !march_step(field, m, dir_sign))
            break;

        if (step_i == 0)
            start_direction = m.d;

        if (m.step_len <= field.tolerance * 0.1 && m.boundary < 0) {
            m.why = "stalled";
            break;
        }

        take_step(field, m);
        dist_traveled += m.step_len;
        out.push_back(m.x);

        if (step_i >= 4 && dist_traveled > m.step_len * 3.0 &&
            passes_start(
                field,
                m,
                x0,
                p_start,
                start_direction
            )) {
            out.back() = start_beside_end(field, x0, m.x);
            why_out = "closed";

            return true;
        }

        m.p_prev = m.p_cur;

        if (m.boundary >= 0) {
            m.why = "boundary";
            break;
        }
    }

    why_out = m.why;

    return false;
}

/// Shift closed parameters by whole periods so samples never jump more than half a period.
void unwrap_quad(const SurfaceSurfaceField& field, std::vector<std::array<double, 4>>& quad) {

    for (size_t i = 1; i < quad.size(); i++) {
        for (int k = 0; k < 4; k++) {
            if (!field.closed[k])
                continue;

            double jump = quad[i][k] - quad[i - 1][k];

            if (jump > field.range[k] * 0.5)
                quad[i][k] -= field.range[k];
            else if (jump < -field.range[k] * 0.5)
                quad[i][k] += field.range[k];
        }
    }
}

/// Middle of the anchor of a graph; false unless it is exactly on a seam of both surfaces.
bool seam_anchor(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceGraph& graph,
    std::array<double, 4>& proposal,
    std::array<bool, 4>& locked
) {

    std::array<bool, 2> surfaces{};

    for (int k = 0; k < 4; ++k) {
        proposal[k] = std::midpoint(graph.anchor[k].lo, graph.anchor[k].hi);
        const bool at_end = proposal[k] == field.lo[k] || proposal[k] == field.hi[k];
        locked[k] = field.closed[k] && graph.anchor[k].lo == graph.anchor[k].hi && at_end;
        surfaces[k / 2] = surfaces[k / 2] || locked[k];
    }

    return surfaces[0] && surfaces[1];
}

/// Move a trace start onto the proved seam anchor of one of its graphs; false when none has one.
bool boundary_trace_start(
    const SurfaceSurfaceField& field,
    const std::vector<SurfaceSurfaceGraph>& graphs,
    std::array<double, 4>& start
) {

    for (const SurfaceSurfaceGraph& graph : graphs) {
        if (!graph.boundary_anchor_certified ||
            graph.anchor[graph.fixed].lo != graph.anchor[graph.fixed].hi)
            continue;

        std::array<double, 4> proposal;
        std::array<bool, 4> locked{};

        if (!seam_anchor(
            field,
            graph,
            proposal,
            locked
        ) ||
            !field.correct_on_seam(proposal, graph.fixed, &graph))
            continue;

        bool preserved = true;

        for (int k = 0; k < 4; ++k)
            preserved = preserved && (!locked[k] || proposal[k] == graph.anchor[k].lo);

        std::array<nurbs_interval::Interval, 4> root;

        if (!preserved ||
            !graph_root_box(
                field,
                graph,
                proposal,
                root
            ) ||
            !retained_root(field, root))
            continue;

        start = proposal;

        return true;
    }

    return false;
}

/// Whether joint parameters lie in the domain.
bool inside_domain(const SurfaceSurfaceField& field, const std::array<double, 4>& q) {

    for (int k = 0; k < 4; ++k)
        if (q[k] < field.lo[k] || q[k] > field.hi[k])
            return false;

    return true;
}

/// Keep one of two samples a rounding apart, the one inside the domain.
void drop_repeated_points(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& quad
) {

    std::vector<std::array<double, 4>> distinct;

    for (const std::array<double, 4>& q : quad) {
        bool repeated = !distinct.empty();

        for (int k = 0; k < 4 && repeated; ++k)
            repeated = std::abs(q[k] - distinct.back()[k]) <= field.range[k] * 1e-12;

        if (!repeated)
            distinct.push_back(q);
        else if (!inside_domain(field, distinct.back()) && inside_domain(field, q))
            distinct.back() = q;
    }

    quad = std::move(distinct);
}

/// Trace both directions from a seed into one unwrapped run; false when it is too short.
bool trace_seed(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x0,
    std::vector<std::array<double, 4>>& quad,
    bool& is_loop
) {

    std::vector<std::array<double, 4>> fwd;
    std::vector<std::array<double, 4>> bwd;
    std::string_view fwd_why = "?";
    std::string_view bwd_why = "?";
    is_loop = trace_dir(
        field,
        x0,
        +1,
        fwd,
        fwd_why
    );

    if (!is_loop &&
        trace_dir(
            field,
            x0,
            -1,
            bwd,
            bwd_why
        )) {
        fwd.swap(bwd);
        bwd.clear();
        is_loop = true;
    }

    if (!is_loop && (fwd_why != "boundary" || bwd_why != "boundary"))
        throw std::runtime_error(
            "Native SSI unresolved trace: " + std::string(fwd_why) + "/" + std::string(bwd_why)
        );

    quad.assign(bwd.rbegin(), bwd.rend());
    quad.push_back(x0);
    quad.insert(quad.end(), fwd.begin(), fwd.end());
    size_t min_pts = 2;

    if (is_loop)
        min_pts = 4;

    if (quad.size() < min_pts)
        return false;

    unwrap_quad(field, quad);

    if (is_loop)
        quad.pop_back();

    return quad.size() >= min_pts;
}

/// Insert corrected midpoints into gaps longer than 1.5 median gaps, at most four passes.
void densify_quad(const SurfaceSurfaceField& field, std::vector<std::array<double, 4>>& quad) {

    const std::array<double, 3> dummy3 = {0.0, 0.0, 0.0};

    for (int gp = 0; gp < 4; gp++) {
        std::vector<double> gg;

        for (size_t i = 0; i + 1 < quad.size(); i++)
            gg.push_back(triple_distance(field.point(quad[i]), field.point(quad[i + 1])));

        if (gg.empty())
            break;

        std::sort(gg.begin(), gg.end());
        double med = gg[gg.size() / 2];

        if (med <= 0)
            break;

        bool changed = false;
        size_t i = 0;

        while (i + 1 < quad.size() && quad.size() < 4000) {
            if (triple_distance(field.point(quad[i]), field.point(quad[i + 1])) > 1.5 * med) {
                std::array<double, 4> midq;

                for (int k = 0; k < 4; k++)
                    midq[k] = (quad[i][k] + quad[i + 1][k]) * 0.5;

                if (field.correct(
                    midq,
                    false,
                    dummy3,
                    dummy3
                )) {
                    quad.insert(quad.begin() + i + 1, midq);
                    changed = true;
                    i += 2;
                    continue;
                }
            }

            i++;
        }

        if (!changed)
            break;
    }
}

/// Append the loop start shifted by whole periods after the end; returns the shift.
std::array<double, 4> close_quad(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& quad,
    bool is_loop
) {

    std::array<double, 4> closure = {0.0, 0.0, 0.0, 0.0};

    if (!is_loop || quad.size() < 2)
        return closure;

    std::array<double, 4> virt = quad[0];

    for (int k = 0; k < 4; k++) {
        double jump = quad[0][k] - quad.back()[k];

        if (field.closed[k])
            jump = unwrap_period(jump, 0.0, field.range[k]);

        const double original_jump = quad[0][k] - quad.back()[k];

        if (jump == original_jump)
            continue;

        const NurbsSurface& surface = field.surface(k / 2);

        if (exact_seam_rows(surface, k % 2) && quad[0][k] == field.hi[k] &&
            original_jump > field.range[k] * 0.5 && original_jump <= field.range[k] * 1.5) {
            virt[k] = field.lo[k];
            closure[k] = -field.range[k];
        } else if (
            exact_seam_rows(surface, k % 2) && quad[0][k] == field.lo[k] &&
                original_jump < -field.range[k] * 0.5 && original_jump >= -field.range[k] * 1.5
        ) {
            virt[k] = field.hi[k];
            closure[k] = field.range[k];
        } else {
            virt[k] = quad.back()[k] + jump;
            closure[k] = virt[k] - quad[0][k];
        }
    }

    quad.push_back(virt);

    return closure;
}

/// Seam crossings (t, parameter, seam value) of the step pa -> pb, sorted by t.
std::vector<std::tuple<double, int, double>> quad_seam_crossings(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& pa,
    const std::array<double, 4>& pb
) {

    std::vector<std::tuple<double, int, double>> crossings;

    for (int k = 0; k < 4; k++) {
        if (!field.closed[k] || std::abs(pb[k] - pa[k]) <= 1e-15)
            continue;

        int k0 = (int)std::floor((pa[k] - field.lo[k]) / field.range[k]);
        int k1 = (int)std::floor((pb[k] - field.lo[k]) / field.range[k]);

        for (int j = std::min(k0, k1) + 1; j <= std::max(k0, k1); j++) {
            double seam = field.lo[k] + j * field.range[k];
            double t = (seam - pa[k]) / (pb[k] - pa[k]);

            if (0.0 < t && t < 1.0)
                crossings.push_back({t, k, seam});
        }
    }

    std::sort(crossings.begin(), crossings.end());

    return crossings;
}

/// Snap closed parameters of p that sit on a seam onto it; false when none moved.
bool snap_quad_to_seam(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& prev,
    std::array<double, 4>& p
) {

    bool on_seam = false;

    for (int k = 0; k < 4; k++) {
        if (!field.closed[k])
            continue;

        double j = std::round((p[k] - field.lo[k]) / field.range[k]);
        double seam = field.lo[k] + j * field.range[k];

        if (std::abs(p[k] - seam) < field.range[k] * 1e-9 &&
            std::abs(p[k] - prev[k]) > field.range[k] * 1e-9) {
            p[k] = seam;
            std::array<double, 4> solved = p;

            if (field.correct_on_seam(solved, k) && solved[k] == seam)
                p = solved;

            on_seam = true;
        }
    }

    return on_seam;
}

/// Run of joint samples with the indices where it is cut.
struct SplitRun {
    std::vector<std::array<double, 4>>& points; // Samples.
    std::vector<int>& cuts; // Indices of the samples it is cut at.

    /// Cut the run at its last sample.
    void cut();

    /// Append a sample and cut the run there.
    void push_cut(const std::array<double, 4>& x);
};

void SplitRun::cut() {
    cuts.push_back(static_cast<int>(points.size()) - 1);
}

void SplitRun::push_cut(const std::array<double, 4>& x) {

    points.push_back(x);
    cut();
}

/// Section point where a step crosses a parameter value; throws when it is not refined.
std::array<double, 4> refined_crossing(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& pa,
    const std::array<double, 4>& pb,
    const std::tuple<double, int, double>& crossing,
    const std::string& kind
) {

    std::array<double, 4> cp;

    for (int k = 0; k < 4; ++k)
        cp[k] = pa[k] + (pb[k] - pa[k]) * std::get<0>(crossing);

    cp[std::get<1>(crossing)] = std::get<2>(crossing);

    if (!field.correct_on_seam(cp, std::get<1>(crossing)))
        throw std::runtime_error("Native SSI " + kind + " crossing could not be refined");

    return cp;
}

/// Whether a closed parameter lies on its seam.
bool starts_on_seam(const SurfaceSurfaceField& field, const std::array<double, 4>& x) {

    for (int k = 0; k < 4; ++k)
        if (field.closed[k] && (x[k] == field.lo[k] || x[k] == field.hi[k]))
            return true;

    return false;
}

/// Append the seam crossings of the step pa to pb; true when two of them are one proved point.
bool push_seam_crossings(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& pa,
    const std::array<double, 4>& pb,
    SplitRun& run
) {

    const std::vector<std::tuple<double, int, double>> crossings = quad_seam_crossings(
        field,
        pa,
        pb
    );
    std::vector<std::array<double, 4>> corrected;

    for (const std::tuple<double, int, double>& crossing : crossings)
        corrected.push_back(refined_crossing(
            field,
            pa,
            pb,
            crossing,
            "seam"
        ));

    if (crossings.size() == 2) {
        const SeamPair seams{
            field,
            {std::get<1>(crossings[0]), std::get<1>(crossings[1])},
            {std::get<2>(crossings[0]), std::get<2>(crossings[1])},
            {corrected[0], corrected[1]}
        };
        std::array<double, 4> joint;

        if (seams.prove(pa, pb, joint)) {
            run.push_cut(joint);

            return true;
        }
    }

    for (const std::array<double, 4>& cp : corrected)
        run.push_cut(cp);

    return false;
}

/// Insert corrected seam crossings into the run and record the indices of every seam sample.
void split_quad_at_seams(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& quad,
    std::vector<std::array<double, 4>>& out_pts,
    std::vector<int>& cross_idx,
    nlohmann::ordered_json* joint_proofs = nullptr
) {

    SplitRun run{out_pts, cross_idx};
    out_pts.push_back(quad[0]);

    if (starts_on_seam(field, quad[0]))
        cross_idx.push_back(0);

    for (size_t i = 1; i < quad.size(); ++i) {
        const bool joint = push_seam_crossings(
            field,
            quad[i - 1],
            quad[i],
            run
        );

        if (joint && joint_proofs) {
            const std::vector<std::tuple<double, int, double>> crossings = quad_seam_crossings(
                field,
                quad[i - 1],
                quad[i]
            );
            joint_proofs->push_back({
                {"step", i},
                {"fixed", {std::get<1>(crossings[0]), std::get<1>(crossings[1])}},
                {"joint", out_pts.back()},
                {"incident_graphs", 4}
            });
        }

        out_pts.push_back(quad[i]);

        if (i < quad.size() - 1 && snap_quad_to_seam(field, quad[i - 1], out_pts.back()))
            run.cut();
    }
}

/// Crease crossings (t, parameter, value) of the step pa to pb, sorted by t.
std::vector<std::tuple<double, int, double>> crease_crossings(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& pa,
    const std::array<double, 4>& pb
) {

    std::vector<std::tuple<double, int, double>> crossings;

    for (int k = 0; k < 4; ++k) {
        const double low = std::min(pa[k], pb[k]);
        const double high = std::max(pa[k], pb[k]);
        const double margin = field.range[k] * 1e-12;
        const double reach = std::max(std::abs(low - field.lo[k]), std::abs(high - field.lo[k]));
        int turns = 0;

        if (field.closed[k])
            turns = static_cast<int>(std::ceil(reach / field.range[k]));

        for (double knot : field.creases[k])
            for (int j = -turns; j <= turns; ++j) {
                const double value = knot + j * field.range[k];

                if (value > low + margin && value < high - margin)
                    crossings.push_back({(value - pa[k]) / (pb[k] - pa[k]), k, value});
            }
    }

    std::sort(crossings.begin(), crossings.end());

    return crossings;
}

/// Whether two samples lie a rounding apart in space.
bool samples_coincide(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x,
    const std::array<double, 4>& y
) {

    const std::array<double, 3> here = field.point(x);
    const std::array<double, 3> last = field.point(y);
    double gap = 0.0;
    double size = 1.0;

    for (int d = 0; d < 3; ++d) {
        gap = std::max(gap, std::abs(here[d] - last[d]));
        size = std::max(size, std::abs(here[d]));
    }

    return gap <= 64.0 * std::numeric_limits<double>::epsilon() * size;
}

/// Whether an index is among the cuts of a run.
bool is_cut(const std::vector<int>& cuts, size_t index) {
    return std::find(cuts.begin(), cuts.end(), static_cast<int>(index)) != cuts.end();
}

/// Drop samples a rounding behind the one before, handing on their cuts.
void drop_coincident_samples(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& pts,
    std::vector<int>& cuts
) {

    std::vector<std::array<double, 4>> kept;
    std::vector<int> kept_cuts;

    for (size_t i = 0; i < pts.size(); ++i) {
        if (kept.empty() || !samples_coincide(field, pts[i], kept.back()))
            kept.push_back(pts[i]);

        const int index = static_cast<int>(kept.size()) - 1;

        if (is_cut(cuts, i) && (kept_cuts.empty() || kept_cuts.back() != index))
            kept_cuts.push_back(index);
    }

    pts = std::move(kept);
    cuts = std::move(kept_cuts);
}

/// Insert corrected samples where the run crosses a crease of either surface and cut it there.
void split_quad_at_creases(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& pts,
    std::vector<int>& cross_idx
) {

    std::vector<std::array<double, 4>> result;
    std::vector<int> cuts;
    SplitRun run{result, cuts};

    for (size_t i = 0; i < pts.size(); ++i) {
        result.push_back(pts[i]);

        if (is_cut(cross_idx, i))
            run.cut();

        if (i + 1 == pts.size())
            break;

        for (const std::tuple<double, int, double>& crossing :
            crease_crossings(field, pts[i], pts[i + 1]))
            run.push_cut(refined_crossing(
                field,
                pts[i],
                pts[i + 1],
                crossing,
                "crease"
            ));
    }

    drop_coincident_samples(field, result, cuts);
    pts = std::move(result);
    cross_idx = std::move(cuts);
}

/// Part of a run without a seam inside.
struct QuadPiece {
    std::vector<std::array<double, 4>> points; // Samples.
    bool loop; // Whether the part is the whole closed run.
};

/// Samples first to last of a run as an open piece.
QuadPiece quad_range(const std::vector<std::array<double, 4>>& points, int first, int last) {
    return {
        std::vector<std::array<double, 4>>(points.begin() + first, points.begin() + last + 1),
        false
    };
}

/// Seam-free pieces of a split run, the last loop piece wrapped past the start.
std::vector<QuadPiece> quad_pieces(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& out_pts,
    const std::vector<int>& cross_idx,
    bool is_loop,
    const std::array<double, 4>& closure
) {

    std::vector<QuadPiece> pieces;

    if (cross_idx.empty()) {
        bool whole = is_loop;

        for (int k = 0; k < 4; k++)
            if (std::abs(closure[k]) > field.range[k] * 0.5)
                whole = false;

        pieces.push_back({out_pts, whole});

        return pieces;
    }

    const int last = static_cast<int>(out_pts.size()) - 1;

    if (!is_loop && cross_idx[0] > 0)
        pieces.push_back(quad_range(out_pts, 0, cross_idx[0]));

    for (size_t ci = 0; ci + 1 < cross_idx.size(); ci++)
        if (is_loop || cross_idx[ci + 1] > cross_idx[ci])
            pieces.push_back(quad_range(out_pts, cross_idx[ci], cross_idx[ci + 1]));

    if (!is_loop && last > cross_idx.back())
        pieces.push_back(quad_range(out_pts, cross_idx.back(), last));

    if (!is_loop)
        return pieces;

    QuadPiece wrapped = quad_range(out_pts, cross_idx.back(), last);

    for (int pi = 1; pi <= cross_idx[0]; pi++) {
        std::array<double, 4> p;

        for (int k = 0; k < 4; k++)
            p[k] = out_pts[pi][k] + closure[k];

        wrapped.points.push_back(p);
    }

    pieces.push_back(wrapped);

    return pieces;
}

/// Shift closed parameters of a piece by whole periods so its middle lies in the domain.
void shift_quad_piece(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& piece_pts
) {

    std::array<double, 4> mid;

    for (int k = 0; k < 4; k++) {
        double lowest = piece_pts.front()[k];
        double highest = lowest;

        for (const std::array<double, 4>& p : piece_pts) {
            lowest = std::min(lowest, p[k]);
            highest = std::max(highest, p[k]);
        }

        mid[k] = std::midpoint(lowest, highest);
    }

    for (int k = 0; k < 4; k++) {
        if (!field.closed[k])
            continue;

        int k_s = (int)std::floor((mid[k] - field.lo[k]) / field.range[k]);

        if (k_s != 0)
            for (std::array<double, 4>& p : piece_pts)
                p[k] -= k_s * field.range[k];
    }
}

/// Distance of pm from the line through pa and pb, 0 for a degenerate chord.
double chord_deviation(
    const std::array<double, 3>& pa,
    const std::array<double, 3>& pm,
    const std::array<double, 3>& pb
) {

    double ex = pb[0] - pa[0];
    double ey = pb[1] - pa[1];
    double ez = pb[2] - pa[2];
    double l2 = ex * ex + ey * ey + ez * ez;

    if (l2 <= 1e-30)
        return 0.0;

    double tt = ((pm[0] - pa[0]) * ex + (pm[1] - pa[1]) * ey + (pm[2] - pa[2]) * ez) / l2;
    std::array<double, 3> c{pa[0] + tt * ex, pa[1] + tt * ey, pa[2] + tt * ez};

    return triple_distance(pm, c);
}

/// Insert corrected midpoints that deviate from their chord, at most eight passes and 3000 samples.
void refine_quad_piece(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& piece_pts
) {

    const std::array<double, 3> dummy3 = {0.0, 0.0, 0.0};
    const double refine_tol = std::max(field.tolerance * 10.0, 1e-6);

    for (int dp = 0; dp < 8; dp++) {
        if (piece_pts.size() >= 3000)
            break;

        bool refined = false;
        std::vector<std::array<double, 4>> new_pp;
        new_pp.push_back(piece_pts[0]);

        for (size_t i = 0; i + 1 < piece_pts.size(); i++) {
            std::array<double, 4> midq;

            for (int k = 0; k < 4; k++)
                midq[k] = (piece_pts[i][k] + piece_pts[i + 1][k]) * 0.5;

            if (field.correct(
                midq,
                false,
                dummy3,
                dummy3
            )) {
                double dev = chord_deviation(
                    field.point(piece_pts[i]),
                    field.point(midq),
                    field.point(piece_pts[i + 1])
                );

                if (dev > refine_tol) {

                    new_pp.push_back(midq);
                    refined = true;
                }
            }

            new_pp.push_back(piece_pts[i + 1]);
        }

        piece_pts = new_pp;

        if (!refined)
            break;
    }
}

/// Whether a pcurve parameter is finite and at most a rounding outside an open domain.
bool track_in_domain(const SurfaceSurfaceField& field, int k, double value) {

    if (!std::isfinite(value))
        return false;

    return field.closed[k] ||
        (!(value < field.lo[k] - field.range[k] * 1e-12) &&
        !(value > field.hi[k] + field.range[k] * 1e-12));
}

/// Paired world and pcurve residual at a common section parameter.
double surface_fit_error(
    const SurfaceSurfaceField& field,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple,
    double t
) {

    const Point world = evaluate_valid_curve(std::get<0>(triple), t);
    const Point pa = evaluate_valid_curve(std::get<1>(triple), t);
    const Point pb = evaluate_valid_curve(std::get<2>(triple), t);
    const std::array<double, 4> uv = {pa[0], pa[1], pb[0], pb[1]};

    for (int k = 0; k < 4; ++k)
        if (!track_in_domain(field, k, uv[k]))
            return std::numeric_limits<double>::infinity();

    const Point a = field.a.point_at(field.wrap(0, pa[0]), field.wrap(1, pa[1]));
    const Point b = field.b.point_at(field.wrap(2, pb[0]), field.wrap(3, pb[1]));
    const double error = std::max(world.distance(a), world.distance(b));

    if (!std::isfinite(error))
        return std::numeric_limits<double>::infinity();

    return error;
}

/// Refine every interval whose world fit disagrees with either lifted pcurve.
bool refine_surface_fit(
    const SurfaceSurfaceField& field,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple,
    const std::vector<double>& parameters,
    std::vector<std::array<double, 4>>& samples,
    double share
) {

    std::vector<std::array<double, 4>> refined = {samples.front()};
    const std::array<double, 3> dummy = {};

    for (size_t i = 1; i < samples.size(); ++i) {
        bool split = false;

        for (double fraction : {0.25, 0.5, 0.75}) {
            const double t = parameters[i - 1] + fraction * (parameters[i] - parameters[i - 1]);
            split = split || surface_fit_error(field, triple, t) > field.tolerance * share;
        }

        if (split) {
            const double t = std::midpoint(parameters[i - 1], parameters[i]);
            const Point pa = evaluate_valid_curve(std::get<1>(triple), t);
            const Point pb = evaluate_valid_curve(std::get<2>(triple), t);
            std::array<double, 4> uv = {pa[0], pa[1], pb[0], pb[1]};

            if (!field.correct(
                uv,
                false,
                dummy,
                dummy
            ))
                throw std::runtime_error("Native SSI paired fit refinement did not converge");

            refined.push_back(uv);
        }

        refined.push_back(samples[i]);
    }

    if (refined.size() == samples.size())
        return false;

    samples = std::move(refined);

    return true;
}

/// Message of a paired fit that ran out of refinements, at its worst parameter.
std::string surface_fit_failure(
    const SurfaceSurfaceField& field,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple,
    size_t sample_count
) {

    double worst = -1.0;
    double parameter = 0.0;
    const std::vector<double> spans = std::get<0>(triple).get_span_vector();

    for (size_t i = 1; i < spans.size(); ++i)
        for (double fraction : {0.0, 0.25, 0.5, 0.75, 1.0}) {
            const double t = spans[i - 1] + fraction * (spans[i] - spans[i - 1]);
            const double error = surface_fit_error(field, triple, t);

            if (error > worst) {
                worst = error;
                parameter = t;
            }
        }

    const Point pa = evaluate_valid_curve(std::get<1>(triple), parameter);
    const Point pb = evaluate_valid_curve(std::get<2>(triple), parameter);
    const Point world = evaluate_valid_curve(std::get<0>(triple), parameter);
    const Point a = field.a.point_at(field.wrap(0, pa[0]), field.wrap(1, pa[1]));
    const Point b = field.b.point_at(field.wrap(2, pb[0]), field.wrap(3, pb[1]));

    return "Native SSI paired fit exceeded its refinement budget with " +
        std::to_string(sample_count) + " samples, t=" + std::to_string(parameter) +
        ", error/tol=" + std::to_string(worst / field.tolerance) +
        ", lifts/tol=" + std::to_string(world.distance(a) / field.tolerance) + "/" +
        std::to_string(world.distance(b) / field.tolerance) + ", UV=" + std::to_string(pa[0]) +
        "," + std::to_string(pa[1]) + "/" + std::to_string(pb[0]) + "," + std::to_string(pb[1]);
}

/// Curve through samples, fitted about the first one.
NurbsCurve fit_surface_track(
    const std::vector<Point>& samples,
    const std::vector<double>& parameters,
    bool loop
) {

    const Point origin = samples.front();
    std::vector<Point> local = samples;

    for (Point& point : local)
        for (int d = 0; d < 3; ++d)
            point[d] -= origin[d];

    NurbsCurve curve = fit_track(local, parameters, loop);

    for (int i = 0; i < curve.cv_count(); ++i) {
        Point point = curve.get_cv(i);

        for (int d = 0; d < 3; ++d)
            point[d] += origin[d];

        curve.set_cv(i, point);
    }

    return curve;
}

/// Whether a curve and its pcurve on a surface agree at every parameter within the tolerance.
bool matched_track(
    const SurfaceSurfaceField& field,
    const NurbsCurve& world,
    const NurbsCurve& track,
    const NurbsSurface& surface
) {
    return curve_surface_intersection::same_parameter(
        world,
        track,
        surface,
        field.tolerance
    ) == curve_surface_intersection::ParameterMatch::Matched;
}

/// Whether both pcurves of a section are proved within the tolerance of its curve.
bool certified_surface_fit(
    const SurfaceSurfaceField& field,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Certificate);

    return matched_track(
        field,
        std::get<0>(triple),
        std::get<1>(triple),
        field.a
    ) &&
        matched_track(
            field,
            std::get<0>(triple),
            std::get<2>(triple),
            field.b
        );
}

/// Section jet at a joint point, its tangent turned forward.
bool section_jet(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x,
    const Vector& forward,
    SectionJet& jet
) {
    return section_jet(
        field.a.evaluate(field.wrap(0, x[0]), field.wrap(1, x[1]), 2),
        field.b.evaluate(field.wrap(2, x[2]), field.wrap(3, x[3]), 2),
        forward,
        jet
    );
}

/// Section jets at both ends of every sample interval, one shared at each inner sample.
struct IntervalJets {
    std::vector<SectionJet> starts; // Jet at each interval's first sample.
    std::vector<SectionJet> ends; // Jet at each interval's last sample.

    /// Take the jets of a run, those at its ends a little inside.
    bool take(
        const SurfaceSurfaceField& field,
        const std::vector<std::array<double, 4>>& samples,
        const std::vector<Point>& points
    );

    /// Quintic pieces through points with the derivatives of one curve of the section.
    NurbsCurve track(
        const std::vector<Point>& points,
        const std::vector<double>& along,
        double speed,
        Vector SectionJet::* first,
        Vector SectionJet::* second
    ) const;
};

bool IntervalJets::take(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& samples,
    const std::vector<Point>& points
) {

    const double inside = 1e-10;
    const size_t count = samples.size();
    starts.resize(count);
    ends.resize(count);

    for (size_t i = 1; i < count; ++i) {
        const Vector forward = points[i] - points[i - 1];
        std::array<double, 4> head = samples[i - 1];
        std::array<double, 4> tail = samples[i];

        for (int k = 0; k < 4; ++k) {
            if (i == 1)
                head[k] += (samples[i][k] - samples[i - 1][k]) * inside;

            if (i + 1 == count)
                tail[k] -= (samples[i][k] - samples[i - 1][k]) * inside;
        }

        if (i > 1)
            starts[i] = ends[i - 1];
        else if (!section_jet(
            field,
            head,
            forward,
            starts[i]
        ))
            return false;

        if (!section_jet(
            field,
            tail,
            forward,
            ends[i]
        ))
            return false;
    }

    return true;
}

NurbsCurve IntervalJets::track(
    const std::vector<Point>& points,
    const std::vector<double>& along,
    double speed,
    Vector SectionJet::* first,
    Vector SectionJet::* second
) const {
    return section_track(
        points,
        along,
        speed,
        starts,
        ends,
        first,
        second
    );
}

/// Points of a run in space and in the parameters of both surfaces.
struct RunPoints {
    std::vector<Point> world; // Points in space.
    std::vector<Point> first; // Parameters on a.
    std::vector<Point> second; // Parameters on b.

    /// Read a run.
    RunPoints(const SurfaceSurfaceField& field, const std::vector<std::array<double, 4>>& samples);
};

RunPoints::RunPoints(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& samples
) {
    for (const std::array<double, 4>& x : samples) {
        const std::array<double, 3> p = field.point(x);
        world.push_back(Point(p[0], p[1], p[2]));
        first.push_back(Point(x[0], x[1], 0.0));
        second.push_back(Point(x[2], x[3], 0.0));
    }
}

/// Whether all three curves of a section are valid.
bool valid_triple(const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple) {
    return std::get<0>(triple).is_valid() && std::get<1>(triple).is_valid() &&
        std::get<2>(triple).is_valid();
}

/// Quintic pieces over the sample intervals from the exact section jets, C2 along the arc.
bool quintic_section(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& samples,
    std::vector<double>& parameters,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    const RunPoints points(field, samples);
    IntervalJets jets;

    if (!jets.take(field, samples, points.world))
        return false;

    std::vector<double> along;
    double speed;

    if (!section_arcs(
        points.world,
        jets.starts,
        jets.ends,
        along,
        speed
    ))
        return false;

    triple = {
        jets.track(
            points.world,
            along,
            speed,
            &SectionJet::world_first,
            &SectionJet::world_second
        ),
        jets.track(
            points.first,
            along,
            speed,
            &SectionJet::a_first,
            &SectionJet::a_second
        ),
        jets.track(
            points.second,
            along,
            speed,
            &SectionJet::b_first,
            &SectionJet::b_second
        )
    };

    if (!valid_triple(triple))
        return false;

    parameters = std::move(along);

    return true;
}

/// Sixth order fit of a surface section and its pcurves through nodes chosen among samples.
struct SurfaceSectionFit {
    const SurfaceSurfaceField& field; // Section being fitted.
    const SurfaceSurfaceField& refined; // The same field with a tighter correction tolerance.
    std::vector<std::array<double, 4>> samples; // Samples on both surfaces.
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple; // Curves of the last build.

    /// Build the curves on the nodes and give their parameters.
    bool build(const std::vector<size_t>& nodes, std::vector<double>& along);

    /// Largest distance between the world curve and the lifted pcurves at t.
    double gap(double t) const;

    /// Insert the corrected middle of samples index - 1 and index.
    bool split(size_t index);
};

bool SurfaceSectionFit::build(const std::vector<size_t>& nodes, std::vector<double>& along) {

    std::vector<std::array<double, 4>> picked;

    for (size_t node : nodes)
        picked.push_back(samples[node]);

    return quintic_section(
        refined,
        picked,
        along,
        triple
    );
}

double SurfaceSectionFit::gap(double t) const {
    return surface_fit_error(field, triple, t);
}

bool SurfaceSectionFit::split(size_t index) {

    const std::array<double, 3> dummy = {0.0, 0.0, 0.0};
    std::array<double, 4> middle;

    for (int k = 0; k < 4; ++k)
        middle[k] = std::midpoint(samples[index - 1][k], samples[index][k]);

    if (!refined.correct(
        middle,
        false,
        dummy,
        dummy
    ) ||
        middle == samples[index - 1] || middle == samples[index])
        return false;

    samples.insert(samples.begin() + index, middle);

    return true;
}

/// Quintic triple through nodes among the marched samples; false near a tangency.
bool quintic_piece_triple(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceField& refined,
    double enough,
    const std::vector<std::array<double, 4>>& piece_pts,
    bool piece_loop,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    SurfaceSectionFit fit{field, refined, piece_pts, triple};
    fit.samples.erase(std::unique(fit.samples.begin(), fit.samples.end()), fit.samples.end());
    std::vector<int> role(fit.samples.size(), 0);
    role.front() = 2;
    role.back() = 2;
    size_t fewest = 2;

    if (piece_loop)
        fewest = 4;

    for (size_t part = 1; piece_loop && part < 4; ++part) {
        const size_t node = (fit.samples.size() - 1) * part / 4;

        if (role[node] == 0)
            role[node] = 1;
    }

    return fit.samples.size() >= fewest && even_nodes(role, enough, fit);
}

/// Parameter of a piece end on a domain edge, seam or crease, else -1; snaps it to a near seam.
int pinned_parameter(const SurfaceSurfaceField& field, std::array<double, 4>& x) {

    int pinned = -1;

    for (int k = 0; k < 4; ++k) {
        if (field.closed[k]) {
            const double seam = field.lo[k] +
                std::round((x[k] - field.lo[k]) / field.range[k]) * field.range[k];

            if (std::abs(x[k] - seam) <=
                64.0 * std::numeric_limits<double>::epsilon() * field.range[k])
                x[k] = seam;
        }

        const double value = field.wrap(k, x[k]);
        const std::vector<double>& creases = field.creases[k];
        const bool creased = std::find(creases.begin(), creases.end(), value) != creases.end();

        if (value == field.lo[k] || value == field.hi[k] || creased)
            pinned = k;
    }

    return pinned;
}

/// Correct every sample of a piece onto the section, its ends along the edge they are pinned to.
void correct_piece(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& piece_pts
) {

    const std::array<double, 3> dummy = {0.0, 0.0, 0.0};

    for (size_t i = 0; i < piece_pts.size(); ++i) {
        int pinned = -1;

        if (i == 0 || i + 1 == piece_pts.size())
            pinned = pinned_parameter(field, piece_pts[i]);

        bool corrected;

        if (pinned >= 0)
            corrected = field.correct_on_seam(piece_pts[i], pinned);
        else
            corrected = field.correct(
                piece_pts[i],
                false,
                dummy,
                dummy
            );

        if (!corrected)
            throw std::runtime_error("Native surface section point could not be refined");
    }
}

/// Interpolate the samples of a piece at shared world chord parameters.
void spline_triple(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& piece_pts,
    bool piece_loop,
    std::vector<double>& parameters,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    std::vector<Point> pts3(piece_pts.size());
    std::vector<Point> pts_pa(piece_pts.size());
    std::vector<Point> pts_pb(piece_pts.size());

    for (size_t i = 0; i < piece_pts.size(); i++) {
        const std::array<double, 3> p = field.point(piece_pts[i]);
        pts3[i] = Point(p[0], p[1], p[2]);
        pts_pa[i] = Point(piece_pts[i][0], piece_pts[i][1], 0.0);
        pts_pb[i] = Point(piece_pts[i][2], piece_pts[i][3], 0.0);
    }

    parameters = track_parameters(pts3, piece_loop);

    if (ssi_diagnostics::active) {
        ++ssi_diagnostics::active->fit_iterations;
        ssi_diagnostics::active->fit_sizes.push_back(piece_pts.size());
    }

    try {
        ssi_diagnostics::Timer interpolation(ssi_diagnostics::Stage::Interpolation);
        triple = {
            fit_surface_track(pts3, parameters, piece_loop),
            fit_surface_track(pts_pa, parameters, piece_loop),
            fit_surface_track(pts_pb, parameters, piece_loop)
        };
    } catch (section_fit::Error& error) {
        error.world_samples = pts3;
        error.pcurve_samples = pts_pa;
        error.second_pcurve_samples = pts_pb;
        throw;
    }
}

/// Spline triple through the samples, refined until its lifts agree within half the tolerance.
bool spline_piece_triple(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceField& refined,
    std::vector<std::array<double, 4>>& piece_pts,
    bool piece_loop,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    refine_quad_piece(refined, piece_pts);
    size_t fewest = 2;

    if (piece_loop)
        fewest = 4;

    for (int iteration = 0; iteration < 20 && piece_pts.size() <= 32768; ++iteration) {
        piece_pts.erase(std::unique(piece_pts.begin(), piece_pts.end()), piece_pts.end());

        if (piece_pts.size() < fewest)
            throw std::runtime_error(
                "Native SSI walking line has too few distinct parameter samples"
            );

        std::vector<double> parameters;
        spline_triple(
            field,
            piece_pts,
            piece_loop,
            parameters,
            triple
        );
        ssi_diagnostics::Timer refinement(ssi_diagnostics::Stage::Refinement);

        if (!refine_surface_fit(
            refined,
            triple,
            parameters,
            piece_pts,
            0.5
        ))
            return true;
    }

    if (certified_surface_fit(field, triple))
        return true;

    throw std::runtime_error(surface_fit_failure(field, triple, piece_pts.size()));
}

/// Section triple of one seam-free piece with adaptive paired-lift residual checks.
bool piece_triple(
    const SurfaceSurfaceField& field,
    std::vector<std::array<double, 4>>& piece_pts,
    bool piece_loop,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Fit);

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->pieces;

    shift_quad_piece(field, piece_pts);
    double chord3 = 0.0;

    for (size_t i = 1; i < piece_pts.size(); i++)
        chord3 += triple_distance(field.point(piece_pts[i]), field.point(piece_pts[i - 1]));

    if (chord3 <= field.tolerance)
        return false;

    SurfaceSurfaceField refined = field;
    double enough = 0.0;

    if (field.chart_pieces) {
        const double reach = std::max(surface_reach(field.a), surface_reach(field.b));
        const double sampled = std::max(
            field.tolerance * 1e-4,
            reach * 64.0 * std::numeric_limits<double>::epsilon()
        );
        refined.conv_tol = std::min(field.conv_tol, sampled);
        enough = traced_gap(field.tolerance, reach);
    }

    correct_piece(refined, piece_pts);

    if (field.chart_pieces &&
        quintic_piece_triple(
            field,
            refined,
            enough,
            piece_pts,
            piece_loop,
            triple
        ))
        return true;

    return spline_piece_triple(
        field,
        refined,
        piece_pts,
        piece_loop,
        triple
    );
}

/// Recognised form of a surface with a unit axis; kind 0 without one or past the degree limit.
nurbs_implicit::Implicit recognised_form(
    const NurbsSurface& surface,
    double tolerance,
    int degree
) {

    const RecogSurface recognised = recognize_surface(surface, tolerance);
    nurbs_implicit::Implicit f = {
        static_cast<int>(recognised.kind),
        recognised.p1,
        recognised.p2,
        recognised.r,
        recognised.r2
    };
    const double length = std::hypot(f.axis[0], f.axis[1], f.axis[2]);

    if (f.kind == RecogSurface::NONE || (f.kind != RecogSurface::SPHERE && !(length > 0.0)) ||
        (f.kind != RecogSurface::PLANE && !(f.radius > 0.0)) ||
        (f.kind == RecogSurface::TORUS && !(f.minor > 0.0 && f.minor < f.radius)) ||
        f.degree() * degree > nurbs_implicit::degree_limit)
        return {};

    if (f.kind != RecogSurface::SPHERE)
        for (double& value : f.axis)
            value /= length;

    return f;
}

/// A bound of the slope of a polynomial along one parameter of its square.
nurbs_interval::Interval bernstein_slope(const nurbs_implicit::Bernstein& f, int direction) {

    const int di = static_cast<int>(direction == 0);
    const int dj = static_cast<int>(direction == 1);
    double change = 0.0;

    for (int i = 0; i + di <= f.m; ++i)
        for (int j = 0; j + dj <= f.n; ++j)
            change = std::max(change, std::abs(f.at(i + di, j + dj) - f.at(i, j)));

    int degree = f.m;

    if (direction)
        degree = f.n;

    return nurbs_interval::Interval(degree) *
        (nurbs_interval::outward(change, change) + nurbs_interval::Interval(4.0 * f.error));
}

/// Gradient of the polynomial of a recognised form over a box of points about the origin.
std::array<nurbs_interval::Interval, 3> implicit_gradient(
    const nurbs_implicit::Implicit& f,
    const std::array<double, 3>& origin,
    const std::array<nurbs_interval::Interval, 3>& x
) {

    std::array<nurbs_interval::Interval, 3> d;
    nurbs_interval::Interval along;
    nurbs_interval::Interval square;

    for (int k = 0; k < 3; ++k) {
        d[k] = x[k] + nurbs_interval::Interval(origin[k] - f.point[k]);
        along = along + nurbs_interval::Interval(f.axis[k]) * d[k];
        square = square + d[k] * d[k];
    }

    const double cosine = std::cos(f.radius);
    const double major = f.radius * f.radius;
    std::array<nurbs_interval::Interval, 3> gradient;

    for (int k = 0; k < 3; ++k) {
        const nurbs_interval::Interval axis(f.axis[k]);
        const nurbs_interval::Interval radial = d[k] - along * axis;

        if (f.kind == RecogSurface::PLANE)
            gradient[k] = axis;
        else if (f.kind == RecogSurface::SPHERE)
            gradient[k] = nurbs_interval::Interval(2.0) * d[k];
        else if (f.kind == RecogSurface::CYLINDER)
            gradient[k] = nurbs_interval::Interval(2.0) * radial;
        else if (f.kind == RecogSurface::CONE)
            gradient[k] = nurbs_interval::Interval(2.0) * along * axis +
                nurbs_interval::Interval(2.0 * -(cosine * cosine)) * d[k];
        else
            gradient[k] = nurbs_interval::Interval(4.0) *
                (square + nurbs_interval::Interval(major - f.minor * f.minor)) * d[k] +
                nurbs_interval::Interval(2.0 * (-4.0 * major)) * radial;
    }

    return gradient;
}

/// Recognised form of one surface composed on the Bezier patches of the other, about one origin.
struct ImplicitWalk {
    const SurfaceSurfaceField& field; // Section field.
    int p; // Side whose parameters the form is read in.
    int q; // Recognised side.
    nurbs_implicit::Implicit f; // Recognised form.
    std::array<double, 3> origin; // Origin of both sets of patches.
    std::array<nurbs_implicit::Patches, 2> patches; // Bezier patches of both surfaces.
    mutable std::vector<std::optional<nurbs_implicit::Bernstein>>
        forms; // Form on each patch of p, once asked for.
    mutable std::vector<std::optional<std::array<double, 3>>> rims; // Bounds on each patch of q.

    /// Form of side q_ on the patches of the other.
    ImplicitWalk(
        const SurfaceSurfaceField& field_,
        int q_,
        const nurbs_implicit::Implicit& f_,
        const std::array<double, 3>& origin_
    );

    /// The form on a patch of p, null where the patch has no Bezier form.
    const nurbs_implicit::Bernstein* form(int i, int j) const;

    /// How far the form strays from zero on a patch of q, and its slopes; -1 when unbounded.
    std::array<double, 3> measure_rim(int i, int j) const;

    /// Kept bounds of a patch of q, null where they are not finite.
    const std::array<double, 3>* rim(int i, int j) const;

    /// Patch index along direction r of the span holding a parameter.
    int patch_index(int side, int r, double x) const;

    /// Width of span i along direction r.
    nurbs_interval::Interval span_width(int side, int r, int i) const;

    /// Parameter at a fraction of span i along direction r.
    nurbs_interval::Interval parameter(
        int side,
        int r,
        int i,
        const nurbs_interval::Interval& t
    ) const;
};

ImplicitWalk::ImplicitWalk(
    const SurfaceSurfaceField& field_,
    int q_,
    const nurbs_implicit::Implicit& f_,
    const std::array<double, 3>& origin_
)
    : field(field_),
    p(1 - q_),
    q(q_),
    f(f_),
    origin(origin_),
    patches{{{field_.a, origin_}, {field_.b, origin_}}},
    forms(patches[p].count(0) * patches[p].count(1)),
    rims(patches[q].count(0) * patches[q].count(1)) {
}

const nurbs_implicit::Bernstein* ImplicitWalk::form(int i, int j) const {

    std::optional<nurbs_implicit::Bernstein>& slot = forms[i * patches[p].count(1) + j];

    if (!slot) {
        const std::array<nurbs_implicit::Bernstein, 4>* h = patches[p].at(i, j);

        if (h)
            slot = nurbs_implicit::compose(*h, f, origin);
        else
            slot = nurbs_implicit::Bernstein(-1, 0);
    }

    if (slot->m < 0)
        return nullptr;

    return &*slot;
}

std::array<double, 3> ImplicitWalk::measure_rim(int i, int j) const {

    std::array<double, 3> bounds = {-1.0, 0.0, 0.0};
    const std::array<nurbs_implicit::Bernstein, 4>* h = patches[q].at(i, j);

    if (!h)
        return bounds;

    const nurbs_implicit::Bernstein own = nurbs_implicit::compose(*h, f, origin);
    const nurbs_implicit::Bernstein& weight = (*h)[3];
    const nurbs_interval::Interval stray = nurbs_interval::Interval(own.peak()) +
        nurbs_interval::Interval(own.error);
    const nurbs_interval::Interval light = nurbs_interval::Interval(
        *std::min_element(weight.c.begin(), weight.c.end())
    ) -
        nurbs_interval::Interval(weight.error);
    const nurbs_interval::Interval heavy = nurbs_interval::Interval(weight.peak()) +
        nurbs_interval::Interval(weight.error);

    if (!(light.lo > 0.0))
        return bounds;

    nurbs_interval::Interval power(1.0);

    for (int k = 0; k < f.degree(); ++k)
        power = power * light;

    bounds[0] = (stray / power).hi;

    for (int direction = 0; direction < 2; ++direction) {
        const nurbs_interval::Interval turn = bernstein_slope(own, direction) * heavy +
            nurbs_interval::Interval(f.degree()) * stray * bernstein_slope(weight, direction);
        bounds[1 + direction] = (turn / (power * light)).hi;
    }

    return bounds;
}

const std::array<double, 3>* ImplicitWalk::rim(int i, int j) const {

    std::optional<std::array<double, 3>>& slot = rims[i * patches[q].count(1) + j];

    if (!slot)
        slot = measure_rim(i, j);

    const std::array<double, 3>& bounds = *slot;

    if (!(bounds[0] >= 0.0) || !std::isfinite(bounds[0] + bounds[1] + bounds[2]))
        return nullptr;

    return &bounds;
}

int ImplicitWalk::patch_index(int side, int r, double x) const {

    const std::vector<double>& spans = patches[side].spans[r];
    const int after = static_cast<int>(
        std::upper_bound(spans.begin(), spans.end(), x) - spans.begin()
    );

    return std::clamp(after - 1, 0, patches[side].count(r) - 1);
}

nurbs_interval::Interval ImplicitWalk::span_width(int side, int r, int i) const {

    const std::vector<double>& spans = patches[side].spans[r];

    return nurbs_interval::Interval(spans[i + 1]) - nurbs_interval::Interval(spans[i]);
}

nurbs_interval::Interval ImplicitWalk::parameter(
    int side,
    int r,
    int i,
    const nurbs_interval::Interval& t
) const {
    return nurbs_interval::Interval(patches[side].spans[r][i]) + t * span_width(side, r, i);
}

/// The middle of where the two surfaces' cell boxes overlap.
std::array<double, 3> overlap_middle(const SurfaceSurfaceField& field) {

    std::array<double, 3> middle;

    for (int d = 0; d < 3; ++d) {
        std::array<double, 2> low;
        std::array<double, 2> high;

        for (int side = 0; side < 2; ++side) {
            const std::vector<std::array<double, 12>>& boxes = field.boxes(side);
            low[side] = boxes.front()[d];
            high[side] = boxes.front()[d + 3];

            for (const std::array<double, 12>& box : boxes) {
                low[side] = std::min(low[side], box[d]);
                high[side] = std::max(high[side], box[d + 3]);
            }
        }

        middle[d] = std::midpoint(std::max(low[0], low[1]), std::min(high[0], high[1]));
    }

    return middle;
}

/// Recognised forms on the other surface's patches: first where that has no pole, then by degree.
std::vector<ImplicitWalk> implicit_walks(const SurfaceSurfaceField& field) {

    std::array<nurbs_implicit::Implicit, 2> forms;
    std::vector<std::pair<double, int>> order;

    for (int q = 0; q < 2; ++q) {
        const NurbsSurface& other = field.surface(1 - q);
        forms[q] = recognised_form(
            field.surface(q),
            field.tolerance,
            std::max(other.degree(0), other.degree(1))
        );

        if (forms[q].kind == RecogSurface::NONE)
            continue;

        double cost = 1.0;

        if (other.is_singular(0) || other.is_singular(1) || other.is_singular(2) ||
            other.is_singular(3))
            cost = 1e6;

        order.push_back({
            cost * (forms[q].degree() * other.degree(0) + 1.0) *
                (forms[q].degree() * other.degree(1) + 1.0),
            q
        });
    }

    std::sort(order.begin(), order.end());
    std::vector<ImplicitWalk> walks;
    walks.reserve(2);
    const std::array<double, 3> origin = overlap_middle(field);

    for (const std::pair<double, int>& entry : order)
        walks.emplace_back(
            field,
            entry.second,
            forms[entry.second],
            origin
        );

    return walks;
}

/// Cell of one surface's parameters where the section is proved one graph over parameter d.
struct ImplicitCell {
    const ImplicitWalk* walk = nullptr; // Composed form the cell is cut from.
    int d = 0; // Direction of p the arc is a graph over.
    std::array<int, 2> patch{}; // Patch of p holding the cell.
    std::array<nurbs_interval::Interval, 4>
        start; // Start of the cell, and of the box of q its points lift to.
    std::array<nurbs_interval::Interval, 4> end; // End of both.
    nurbs_implicit::Bernstein form; // Form over the cell.
    double slope = 0.0; // Least rise of the form across d, less what the lift takes from it.
    double band = 0.0; // Most the form strays from zero at a lift.
    double drift = 0.0; // Most the tangent coordinates change across d.
    double inverse = 0.0; // Bound of the inverse of the lift.
    std::array<std::array<double, 3>, 2> tangents{}; // Directions the lift keeps.

    /// Enclosure of a surface's point at joint parameters, about the origin.
    std::array<nurbs_interval::Interval, 3> point(int side, const std::array<double, 4>& x) const;

    /// Coordinate of a point along one of the kept directions.
    nurbs_interval::Interval project(const std::array<nurbs_interval::Interval, 3>& x, int r) const;

    /// Bound of the distance between both surfaces' points along the kept directions.
    double tangent_gap(const std::array<double, 4>& x) const;
};

std::array<nurbs_interval::Interval, 3> ImplicitCell::point(
    int side,
    const std::array<double, 4>& x
) const {

    const nurbs_implicit::Patches& patches = walk->patches[side];
    std::array<int, 2> at = patch;
    std::array<nurbs_interval::Interval, 2> unit;

    for (int r = 0; r < 2; ++r) {
        if (side == walk->q)
            at[r] = walk->patch_index(side, r, x[2 * side + r]);

        unit[r] = (nurbs_interval::Interval(x[2 * side + r]) -
            nurbs_interval::Interval(patches.spans[r][at[r]])) /
            walk->span_width(side, r, at[r]);
    }

    const std::array<nurbs_implicit::Bernstein, 4>& h = *patches.at(at[0], at[1]);
    const nurbs_interval::Interval weight = nurbs_implicit::value(h[3], unit[0], unit[1]);
    std::array<nurbs_interval::Interval, 3> result;

    for (int k = 0; k < 3; ++k)
        result[k] = nurbs_implicit::value(h[k], unit[0], unit[1]) / weight;

    return result;
}

nurbs_interval::Interval ImplicitCell::project(
    const std::array<nurbs_interval::Interval, 3>& x,
    int r
) const {

    nurbs_interval::Interval along;

    for (int k = 0; k < 3; ++k)
        along = along + nurbs_interval::Interval(tangents[r][k]) * x[k];

    return along;
}

double ImplicitCell::tangent_gap(const std::array<double, 4>& x) const {

    const std::array<nurbs_interval::Interval, 3> sp = point(walk->p, x);
    const std::array<nurbs_interval::Interval, 3> sq = point(walk->q, x);
    std::array<nurbs_interval::Interval, 3> apart;

    for (int k = 0; k < 3; ++k)
        apart[k] = sp[k] - sq[k];

    return std::max(
        std::max(0.0, nurbs_interval::magnitude(project(apart, 0))),
        nurbs_interval::magnitude(project(apart, 1))
    );
}

/// Box about joint parameters that holds the arc's point at their value of the graph's parameter.
bool implicit_root_box(
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& x,
    std::array<nurbs_interval::Interval, 4>& box
) {

    const ImplicitCell& cell = *graph.cell;
    const int p = cell.walk->p;
    const int q = cell.walk->q;
    const int e = 1 - cell.d;

    for (int k = 0; k < 4; ++k)
        if (!(x[k] >= graph.lower[k] && x[k] <= graph.upper[k]))
            return false;

    std::array<nurbs_interval::Interval, 2> local;

    for (int r = 0; r < 2; ++r)
        local[r] = (nurbs_interval::Interval(x[2 * p + r]) - cell.start[2 * p + r]) /
            (cell.end[2 * p + r] - cell.start[2 * p + r]);

    const nurbs_interval::Interval value = nurbs_implicit::value(cell.form, local[0], local[1]);
    const double move = ((nurbs_interval::Interval(nurbs_interval::magnitude(value)) +
        nurbs_interval::Interval(cell.band)) /
        nurbs_interval::Interval(cell.slope))
        .hi;
    const nurbs_interval::Interval across = nurbs_interval::outward(
        std::max(0.0, local[e].lo - move),
        std::min(1.0, local[e].hi + move)
    );
    const nurbs_interval::Interval drift = nurbs_interval::Interval(cell.drift) *
        (nurbs_interval::Interval(across.hi) - nurbs_interval::Interval(across.lo));
    const double reach = (nurbs_interval::Interval(cell.inverse) *
        (nurbs_interval::Interval(cell.tangent_gap(x)) + drift))
        .hi;
    box[2 * p + cell.d] = nurbs_interval::Interval(x[2 * p + cell.d]);
    box[2 * p + e] = cell.start[2 * p + e] + across * (cell.end[2 * p + e] - cell.start[2 * p + e]);

    for (int r = 0; r < 2; ++r)
        box[2 * q + r] = nurbs_interval::Interval(x[2 * q + r]) +
            nurbs_interval::Interval(-reach, reach);

    for (int k = 0; k < 4; ++k)
        box[k] = meet(box[k], graph.image[k]);

    return graph_contains(graph, box);
}

/// Section arc between two samples with the graph it was proved on.
struct SurfaceSurfaceArc {
    SurfaceSurfaceGraph graph; // Graph holding the arc.
    std::string failure = "middle_corrector_failed"; // Step at which the proof stopped.
    std::array<double, 4> start{}; // First sample.
    std::array<double, 4> end{}; // Last sample.
    std::array<nurbs_interval::Interval, 4> first; // Enclosure of the root at the first sample.
    std::array<nurbs_interval::Interval, 4> last; // Enclosure of the root at the last sample.
};

/// Enclosures of a - b at the samples of a walk, each shared by two arcs.
struct PointGaps {
    std::map<std::array<double, 4>, std::array<nurbs_interval::Interval, 3>>
        known; // Enclosures taken so far.

    /// Enclosure at a sample, null when it cannot be bounded.
    const std::array<nurbs_interval::Interval, 3>* at(
        const SurfaceSurfaceField& field,
        const std::array<double, 4>& x
    );
};

const std::array<nurbs_interval::Interval, 3>* PointGaps::at(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x
) {

    std::map<std::array<double, 4>, std::array<nurbs_interval::Interval, 3>>::iterator found =
        known.find(x);

    if (found == known.end()) {
        std::array<nurbs_interval::Interval, 3> gap;

        if (!point_gap(field, x, gap))
            return nullptr;

        found = known.emplace(x, gap).first;
    }

    return &found->second;
}

/// Point and first derivatives of one surface at joint parameters.
struct SideJet {
    Vector s; // Point.
    Vector su; // u-derivative.
    Vector sv; // v-derivative.
};

/// Jet of the surface of one side at joint parameters.
SideJet side_jet(const SurfaceSurfaceField& field, int side, const std::array<double, 4>& x) {

    SideJet jet;

    if (side)
        field.eval_b(
            x[2],
            x[3],
            jet.s,
            jet.su,
            jet.sv
        );
    else
        field.eval_a(
            x[0],
            x[1],
            jet.s,
            jet.su,
            jet.sv
        );

    return jet;
}

/// Part of a homogeneous Bezier patch from lo over a share of what is left after it.
std::array<nurbs_implicit::Bernstein, 4> patch_part(
    const std::array<nurbs_implicit::Bernstein, 4>& h,
    const std::array<double, 2>& lo,
    const std::array<double, 2>& share
) {

    std::array<nurbs_implicit::Bernstein, 4> result;

    for (int k = 0; k < 4; ++k)
        result[k] = nurbs_implicit::part(
            nurbs_implicit::part(
                h[k],
                0,
                lo[0],
                share[0]
            ),
            1,
            lo[1],
            share[1]
        );

    return result;
}

/// Part of one knot span covered by a box.
struct SpanPart {
    int index; // Span.
    double from; // Start in the span.
    double share; // Share of what is left after the start.
};

/// Fraction of the span at which a part ends.
nurbs_interval::Interval part_end(
    const nurbs_interval::Interval& from,
    const nurbs_interval::Interval& share
) {
    return from + share * (nurbs_interval::Interval(1.0) - from);
}

/// Proof in two parameters that the section between two samples is one arc.
struct ImplicitArcProof {
    const ImplicitWalk& walk; // Composed form.
    const std::array<double, 4>& first; // First sample.
    const std::array<double, 4>& last; // Last sample.
    int p; // Side the form is read on.
    int q; // Recognised side.
    std::shared_ptr<ImplicitCell> cell; // Cell being proved.
    const std::array<nurbs_implicit::Bernstein, 4>* patch =
        nullptr; // Patch of p holding both samples.
    const nurbs_implicit::Bernstein* whole = nullptr; // Form on that patch.
    SideJet jet = {}; // Jet of p at the first sample.
    std::array<double, 2> lo = {}; // Start of the cell in the patch.
    std::array<double, 2> share = {}; // Share of the patch it takes after that.
    double sign = 0.0; // Sign of the form's rise across the arc.
    nurbs_interval::Interval rise = {}; // Bound of that rise.
    std::array<nurbs_implicit::Bernstein, 4> piece = {}; // Patch over the cell.
    std::array<nurbs_interval::Interval, 3> sp = {}; // Points of p over the cell.
    std::array<std::array<nurbs_interval::Interval, 3>, 2> dp =
        {}; // Derivatives of p over the cell.
    std::array<double, 4> middle = {}; // Middle of the samples.
    std::array<std::array<double, 2>, 2> inverse =
        {}; // Approximate inverse of the lift's Jacobian.
    std::array<nurbs_interval::Interval, 2> image =
        {}; // Krawczyk image of the middle of the box of q.
    std::array<double, 2> reach = {}; // Half widths of the box of q.
    std::array<nurbs_interval::Interval, 3> sq = {}; // Points of q over its box.
    std::array<double, 3> stray = {}; // Bounds of the form on q over the patches met.
    double contraction = 1.0; // Contraction bound of the lift.

    /// Proof of the arc between two samples.
    ImplicitArcProof(
        const ImplicitWalk& walk_,
        const std::array<double, 4>& first_,
        const std::array<double, 4>& last_
    );

    /// Find the patch of p that holds both samples.
    bool find_patch();

    /// Pad the samples to the cell, the arc a graph over the parameter it moves more along.
    bool place_cell();

    /// Whether the form is monotone across the arc.
    bool monotone();

    /// Choose two directions across the form's gradient at the first sample.
    bool choose_tangents();

    /// Set the first box of q from the Jacobian at the middle.
    bool start_lift();

    /// Spans of q met by the box in one direction; false when a part is empty.
    bool cut_spans(int r, std::vector<SpanPart>& parts);

    /// Hull of the slopes and points of q over the patches the box meets.
    bool bound_lift(
        const std::array<std::vector<SpanPart>, 2>& parts,
        std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes
    );

    /// Take one patch of q into the hull.
    bool bound_patch(
        const std::array<SpanPart, 2>& part,
        bool started,
        std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes
    );

    /// Whether the box maps into itself; widens it for the next round.
    bool lift_holds(const std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes);

    /// Whether every point of the cell lifts to one point of a box of q.
    bool lift();

    /// Whether the form's gradient is nowhere normal to both kept directions.
    bool transverse() const;

    /// Bound the form at the lifts against its rise.
    bool bound_band();

    /// Whether the form keeps one sign on each side across the arc.
    bool sides_clear() const;

    /// Write the graph and the roots at both samples.
    bool make_arc(SurfaceSurfaceArc& arc) const;

    /// Run the proof.
    bool prove(SurfaceSurfaceArc& arc);
};

ImplicitArcProof::ImplicitArcProof(
    const ImplicitWalk& walk_,
    const std::array<double, 4>& first_,
    const std::array<double, 4>& last_
)
    : walk(walk_),
    first(first_),
    last(last_),
    p(walk_.p),
    q(walk_.q),
    cell(std::make_shared<ImplicitCell>()) {
    cell->walk = &walk_;
}

bool ImplicitArcProof::find_patch() {

    for (int k = 0; k < 4; ++k) {
        const std::vector<double>& spans = walk.patches[k / 2].spans[k % 2];

        if (!(std::min(first[k], last[k]) >= spans.front() &&
            std::max(first[k], last[k]) <= spans.back()))
            return false;
    }

    for (int r = 0; r < 2; ++r) {
        cell->patch[r] = walk.patch_index(p, r, std::min(first[2 * p + r], last[2 * p + r]));

        if (std::max(first[2 * p + r], last[2 * p + r]) >
            walk.patches[p].spans[r][cell->patch[r] + 1])
            return false;
    }

    patch = walk.patches[p].at(cell->patch[0], cell->patch[1]);
    whole = walk.form(cell->patch[0], cell->patch[1]);

    return patch && whole;
}

bool ImplicitArcProof::place_cell() {

    const SurfaceSurfaceField& field = walk.field;
    jet = side_jet(field, p, first);
    const std::array<double, 2> speed = {jet.su.magnitude(), jet.sv.magnitude()};
    const std::array<double, 2> change = {
        last[2 * p] - first[2 * p],
        last[2 * p + 1] - first[2 * p + 1]
    };
    cell->d = 1;

    if (std::abs(change[0]) * speed[0] >= std::abs(change[1]) * speed[1])
        cell->d = 0;

    const double distance = std::hypot(change[0] * speed[0], change[1] * speed[1]);

    for (int r = 0; r < 2; ++r) {
        const int k = 2 * p + r;
        const double k0 = walk.patches[p].spans[r][cell->patch[r]];
        const double width = walk.patches[p].spans[r][cell->patch[r] + 1] - k0;
        const double rounding = 128.0 * std::numeric_limits<double>::epsilon() *
            std::max(std::abs(first[k]), std::abs(last[k]));
        const double margin = std::max(distance, field.tolerance) /
            (8.0 * std::max(speed[r], 1e-300));
        const double padding = std::max(rounding, std::min(width / 16.0, margin));
        lo[r] = std::max(0.0, (std::min(first[k], last[k]) - padding - k0) / width);
        const double hi = std::min(1.0, (std::max(first[k], last[k]) + padding - k0) / width);

        if (!(lo[r] < hi))
            return false;

        share[r] = std::min(1.0, nurbs_interval::next_up((hi - lo[r]) / (1.0 - lo[r])));
        cell->start[k] = walk.parameter(
            p,
            r,
            cell->patch[r],
            nurbs_interval::Interval(lo[r])
        );
        cell->end[k] = walk.parameter(
            p,
            r,
            cell->patch[r],
            part_end(nurbs_interval::Interval(lo[r]), nurbs_interval::Interval(share[r]))
        );
    }

    return true;
}

bool ImplicitArcProof::monotone() {

    cell->form = nurbs_implicit::part(
        nurbs_implicit::part(
            *whole,
            0,
            lo[0],
            share[0]
        ),
        1,
        lo[1],
        share[1]
    );
    const nurbs_implicit::Bernstein& form = cell->form;
    const int di = cell->d;
    const int dj = 1 - di;
    int count = form.m;

    if (dj)
        count = form.n;

    double low = std::numeric_limits<double>::infinity();
    double high = -low;

    for (int i = 0; i + di <= form.m; ++i)
        for (int j = 0; j + dj <= form.n; ++j) {
            const double step = form.at(i + di, j + dj) - form.at(i, j);
            low = std::min(low, step);
            high = std::max(high, step);
        }

    if (count == 0 || !(low > 0.0 || high < 0.0))
        return false;

    sign = 1.0;
    nurbs_interval::Interval least = nurbs_interval::outward(low, low);

    if (!(low > 0.0)) {
        sign = -1.0;
        least = nurbs_interval::Interval(0.0) - nurbs_interval::outward(high, high);
    }

    rise = nurbs_interval::Interval(count) * (least - nurbs_interval::Interval(2.0 * form.error));

    return true;
}

bool ImplicitArcProof::choose_tangents() {

    std::array<nurbs_interval::Interval, 3> here;

    for (int k = 0; k < 3; ++k)
        here[k] = nurbs_interval::Interval(jet.s[k] - walk.origin[k]);

    const std::array<nurbs_interval::Interval, 3> gradient = implicit_gradient(
        walk.f,
        walk.origin,
        here
    );
    Vector normal(
        std::midpoint(gradient[0].lo, gradient[0].hi),
        std::midpoint(gradient[1].lo, gradient[1].hi),
        std::midpoint(gradient[2].lo, gradient[2].hi)
    );

    if (!(normal.magnitude() > 0.0) || !std::isfinite(normal.magnitude()))
        return false;

    normal /= normal.magnitude();
    const std::array<double, 3> size =
        {std::abs(normal[0]), std::abs(normal[1]), std::abs(normal[2])};
    int least = 2;

    if (size[0] <= size[1] && size[0] <= size[2])
        least = 0;
    else if (size[1] <= size[2])
        least = 1;

    Vector along = normal.cross(Vector(least == 0, least == 1, least == 2));
    along /= along.magnitude();
    const Vector over = normal.cross(along);
    cell->tangents = {{{along[0], along[1], along[2]}, {over[0], over[1], over[2]}}};

    return true;
}

bool ImplicitArcProof::start_lift() {

    for (int k = 0; k < 4; ++k)
        middle[k] = std::midpoint(first[k], last[k]);

    const SideJet at_middle = side_jet(walk.field, q, middle);
    const std::array<Vector, 2> columns = {at_middle.su, at_middle.sv};
    std::array<std::array<double, 2>, 2> jacobian;

    for (int r = 0; r < 2; ++r)
        for (int s = 0; s < 2; ++s) {
            const std::array<double, 3>& tangent = cell->tangents[r];
            jacobian[r][s] = tangent[0] * columns[s][0] + tangent[1] * columns[s][1] +
                tangent[2] * columns[s][2];
        }

    const double determinant = jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0];
    inverse[0] = {jacobian[1][1] / determinant, -jacobian[0][1] / determinant};
    inverse[1] = {-jacobian[1][0] / determinant, jacobian[0][0] / determinant};

    if (!std::isfinite(inverse[0][0] + inverse[0][1] + inverse[1][0] + inverse[1][1]))
        return false;

    const std::array<nurbs_interval::Interval, 3> centre = cell->point(q, middle);
    const std::array<nurbs_interval::Interval, 2> gap = {
        cell->project(centre, 0) - cell->project(sp, 0),
        cell->project(centre, 1) - cell->project(sp, 1)
    };

    for (int r = 0; r < 2; ++r) {
        const double start = middle[2 * q + r];
        image[r] = nurbs_interval::Interval(start) -
            (nurbs_interval::Interval(inverse[r][0]) * gap[0] +
            nurbs_interval::Interval(inverse[r][1]) * gap[1]);
        const double rounding = 64.0 * std::numeric_limits<double>::epsilon() *
            (1.0 + std::abs(start));
        reach[r] = 1.25 * nurbs_interval::magnitude(image[r] - nurbs_interval::Interval(start)) +
            rounding;
    }

    return true;
}

bool ImplicitArcProof::cut_spans(int r, std::vector<SpanPart>& parts) {

    const std::vector<double>& spans = walk.patches[q].spans[r];
    const double low = std::max(spans.front(), middle[2 * q + r] - reach[r]);
    const double high = std::min(spans.back(), middle[2 * q + r] + reach[r]);
    const int i0 = walk.patch_index(q, r, low);
    const int before = static_cast<int>(
        std::lower_bound(spans.begin(), spans.end(), high) - spans.begin()
    ) -
        1;
    const int i1 = std::max(i0, before);

    for (int i = i0; i <= i1; ++i) {
        const double width = spans[i + 1] - spans[i];
        SpanPart part{i, 0.0, 1.0};
        double to = 1.0;

        if (i == i0)
            part.from = std::clamp((low - spans[i]) / width, 0.0, 1.0);

        if (i == i1)
            to = std::clamp((high - spans[i]) / width, 0.0, 1.0);

        if (!(part.from < to))
            return false;

        if (i == i1)
            part.share = std::min(
                1.0,
                nurbs_interval::next_up((to - part.from) / (1.0 - part.from))
            );

        parts.push_back(part);
    }

    cell->start[2 * q + r] = walk.parameter(
        q,
        r,
        i0,
        nurbs_interval::Interval(parts.front().from)
    );
    cell->end[2 * q + r] = walk.parameter(
        q,
        r,
        i1,
        part_end(
            nurbs_interval::Interval(parts.back().from),
            nurbs_interval::Interval(parts.back().share)
        )
    );

    return true;
}

/// An enclosure widened to hold another, or that other when it is the first.
nurbs_interval::Interval joined_hull(
    const nurbs_interval::Interval& hull,
    const nurbs_interval::Interval& value,
    bool started
) {

    if (!started)
        return value;

    return nurbs_interval::interval_hull(hull, value);
}

bool ImplicitArcProof::bound_patch(
    const std::array<SpanPart, 2>& part,
    bool started,
    std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes
) {

    const std::array<nurbs_implicit::Bernstein, 4>* h = walk.patches[q].at(
        part[0].index,
        part[1].index
    );
    const std::array<double, 3>* rim = walk.rim(part[0].index, part[1].index);

    if (!h || !rim)
        return false;

    std::array<nurbs_interval::Interval, 3> box;
    std::array<std::array<nurbs_interval::Interval, 3>, 2> dq;

    if (!nurbs_implicit::bounds(
        patch_part(*h, {part[0].from, part[1].from}, {part[0].share, part[1].share}),
        box,
        dq
    ))
        return false;

    for (int s = 0; s < 2; ++s) {
        const nurbs_interval::Interval width = walk.span_width(q, s, part[s].index);
        const nurbs_interval::Interval scale = nurbs_interval::Interval(part[s].share) *
            (nurbs_interval::Interval(1.0) - nurbs_interval::Interval(part[s].from)) * width;
        stray[1 + s] = std::max(stray[1 + s], (nurbs_interval::Interval((*rim)[1 + s]) / width).hi);

        for (int r = 0; r < 2; ++r)
            slopes[r][s] = joined_hull(slopes[r][s], cell->project(dq[s], r) / scale, started);
    }

    stray[0] = std::max(stray[0], (*rim)[0]);

    for (int k = 0; k < 3; ++k)
        sq[k] = joined_hull(sq[k], box[k], started);

    return true;
}

bool ImplicitArcProof::bound_lift(
    const std::array<std::vector<SpanPart>, 2>& parts,
    std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes
) {

    bool started = false;

    for (const SpanPart& along : parts[0])
        for (const SpanPart& over : parts[1]) {
            if (!bound_patch({along, over}, started, slopes))
                return false;

            started = true;
        }

    return true;
}

bool ImplicitArcProof::lift_holds(
    const std::array<std::array<nurbs_interval::Interval, 2>, 2>& slopes
) {

    contraction = 0.0;
    bool lifted = true;

    for (int r = 0; r < 2; ++r) {
        nurbs_interval::Interval row;
        nurbs_interval::Interval krawczyk = image[r];

        for (int s = 0; s < 2; ++s) {
            const nurbs_interval::Interval entry = identity_entry(r, s) -
                (nurbs_interval::Interval(inverse[r][0]) * slopes[0][s] +
                nurbs_interval::Interval(inverse[r][1]) * slopes[1][s]);
            const nurbs_interval::Interval box(cell->start[2 * q + s].lo, cell->end[2 * q + s].hi);
            row = row + nurbs_interval::Interval(nurbs_interval::magnitude(entry));
            krawczyk = krawczyk + entry * (box - nurbs_interval::Interval(middle[2 * q + s]));
        }

        contraction = std::max(contraction, row.hi);
        lifted = lifted && krawczyk.lo > cell->start[2 * q + r].hi &&
            krawczyk.hi < cell->end[2 * q + r].lo;
        reach[r] = std::max(
            reach[r],
            1.25 * nurbs_interval::magnitude(krawczyk - nurbs_interval::Interval(middle[2 * q + r]))
        );
    }

    return lifted && contraction < 1.0;
}

bool ImplicitArcProof::lift() {

    const NurbsSurface& surface = walk.field.surface(q);

    for (int round = 0; round < 4; ++round) {
        std::array<std::vector<SpanPart>, 2> parts;
        std::array<double, 4> box;

        for (int r = 0; r < 2; ++r) {
            const std::vector<double>& spans = walk.patches[q].spans[r];
            box[2 * r] = std::max(spans.front(), middle[2 * q + r] - reach[r]);
            box[2 * r + 1] = std::min(spans.back(), middle[2 * q + r] + reach[r]);

            if (!cut_spans(r, parts[r]))
                return false;
        }

        if ((parts[0].size() > 1 || parts[1].size() > 1) && !ssi_continuous(surface, box))
            return false;

        std::array<std::array<nurbs_interval::Interval, 2>, 2> slopes;

        if (!bound_lift(parts, slopes))
            return false;

        if (lift_holds(slopes))
            return true;
    }

    return false;
}

bool ImplicitArcProof::transverse() const {

    std::array<nurbs_interval::Interval, 3> both;

    for (int k = 0; k < 3; ++k)
        both[k] = nurbs_interval::interval_hull(sp[k], sq[k]);

    const std::array<nurbs_interval::Interval, 3> gradient = implicit_gradient(
        walk.f,
        walk.origin,
        both
    );
    const std::array<std::array<double, 3>, 2>& tangents = cell->tangents;
    nurbs_interval::Interval across;

    for (int k = 0; k < 3; ++k) {
        const int i = (k + 1) % 3;
        const int j = (k + 2) % 3;
        const nurbs_interval::Interval kernel = nurbs_interval::Interval(tangents[0][i]) *
            nurbs_interval::Interval(tangents[1][j]) -
            nurbs_interval::Interval(tangents[0][j]) * nurbs_interval::Interval(tangents[1][i]);
        across = across + gradient[k] * kernel;
    }

    return across.lo > 0.0 || across.hi < 0.0;
}

bool ImplicitArcProof::bound_band() {

    const int e = 1 - cell->d;
    std::array<double, 2> rows;

    for (int r = 0; r < 2; ++r)
        rows[r] = (nurbs_interval::Interval(std::abs(inverse[r][0])) +
            nurbs_interval::Interval(std::abs(inverse[r][1])))
            .hi;

    cell->inverse = (nurbs_interval::Interval(std::max(rows[0], rows[1])) /
        (nurbs_interval::Interval(1.0) - nurbs_interval::Interval(contraction)))
        .hi;
    cell->drift = std::max(
        nurbs_interval::magnitude(cell->project(dp[e], 0)),
        nurbs_interval::magnitude(cell->project(dp[e], 1))
    );
    const nurbs_interval::Interval heavy = nurbs_interval::Interval(piece[3].peak()) +
        nurbs_interval::Interval(piece[3].error);
    nurbs_interval::Interval power(1.0);

    for (int k = 1; k < walk.f.degree(); ++k)
        power = power * heavy;

    cell->band = (power * heavy * nurbs_interval::Interval(stray[0])).hi;
    const nurbs_interval::Interval weighed = nurbs_interval::Interval(walk.f.degree()) * power *
        bernstein_slope(piece[3], e) * nurbs_interval::Interval(stray[0]);
    const nurbs_interval::Interval carried = power * heavy *
        (nurbs_interval::Interval(stray[1]) + nurbs_interval::Interval(stray[2])) *
        nurbs_interval::Interval(cell->inverse) * nurbs_interval::Interval(cell->drift);
    cell->slope = (rise - (weighed + carried)).lo;

    return cell->slope > 0.0 && std::isfinite(cell->band);
}

bool ImplicitArcProof::sides_clear() const {

    const double beyond =
        (nurbs_interval::Interval(cell->form.error) + nurbs_interval::Interval(cell->band)).hi;

    for (double value : nurbs_implicit::side(cell->form, cell->d, 0).c)
        if (!(-sign * value > beyond))
            return false;

    for (double value : nurbs_implicit::side(cell->form, cell->d, 1).c)
        if (!(sign * value > beyond))
            return false;

    return true;
}

bool ImplicitArcProof::make_arc(SurfaceSurfaceArc& arc) const {

    SurfaceSurfaceGraph& graph = arc.graph;
    graph = SurfaceSurfaceGraph{};
    graph.cell = cell;
    graph.fixed = 2 * p + cell->d;
    graph.free = free_parameters(graph.fixed);

    for (int k = 0; k < 4; ++k) {
        graph.lower[k] = cell->start[k].hi;
        graph.upper[k] = cell->end[k].lo;
        graph.image[k] = nurbs_interval::Interval(cell->start[k].lo, cell->end[k].hi);

        if (!(graph.lower[k] <= graph.upper[k]))
            return false;
    }

    graph.center = first;
    arc.start = first;
    arc.end = last;

    if (!implicit_root_box(graph, first, arc.first) || !implicit_root_box(graph, last, arc.last))
        return false;

    graph.anchor = arc.first;

    return true;
}

bool ImplicitArcProof::prove(SurfaceSurfaceArc& arc) {

    if (!find_patch() || !place_cell() || !monotone())
        return false;

    piece = patch_part(*patch, lo, share);

    return nurbs_implicit::bounds(piece, sp, dp) && choose_tangents() && start_lift() && lift() &&
        transverse() && bound_band() && sides_clear() && make_arc(arc);
}

/// Pair of cells about two samples and the point between them, padded by the size of the step.
SeedCellPair step_cells(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& first,
    const std::array<double, 4>& last,
    const std::array<double, 4>& middle
) {

    const std::array<double, 4> speeds = field.jets(middle).speeds();
    const double distance = triple_distance(field.point(first), field.point(last));
    SeedCellPair pair{};

    for (int k = 0; k < 4; ++k) {
        const double size =
            std::max({std::abs(first[k]), std::abs(last[k]), std::numeric_limits<double>::min()});
        const double rounding = 128.0 * std::numeric_limits<double>::epsilon() * size;
        const double margin = std::max(distance, field.tolerance) /
            (8.0 * std::max(speeds[k], 1e-300));
        const double padding = std::max(
            rounding,
            std::min(field.parameter_width(k, middle[k]) / 16.0, margin)
        );
        set_cell_range(
            pair,
            k,
            std::max(field.lo[k], std::min({first[k], last[k], middle[k]}) - padding),
            std::min(field.hi[k], std::max({first[k], last[k], middle[k]}) + padding)
        );
    }

    return pair;
}

/// Name the step a proof would fail at next.
void set_failure(
    SurfaceSurfaceArc& arc,
    nlohmann::ordered_json* diagnostic,
    const std::string& failure
) {

    arc.failure = failure;

    if (diagnostic)
        (*diagnostic)["status"] = failure;
}

/// Correct the middle of two samples onto the section inside the domain.
bool find_middle(
    const SurfaceSurfaceField& field,
    std::array<double, 4>& middle,
    SurfaceSurfaceArc& arc,
    nlohmann::ordered_json* diagnostic
) {

    const std::array<double, 3> dummy = {};

    for (int k = 0; k < 4; ++k)
        middle[k] = std::midpoint(arc.start[k], arc.end[k]);

    set_failure(arc, diagnostic, "middle_corrector_failed");

    if (!field.correct(
        middle,
        false,
        dummy,
        dummy
    ))
        return false;

    set_failure(arc, diagnostic, "middle_invalid_or_outside_domain");

    return finite_in_domain(field, middle);
}

/// Enclose the roots of a proved arc at both of its samples.
bool enclose_ends(const SurfaceSurfaceField& field, SurfaceSurfaceArc& arc, PointGaps* gaps) {

    const std::array<nurbs_interval::Interval, 3>* known = nullptr;

    if (gaps)
        known = gaps->at(field, arc.start);

    if (!graph_root_box(
        field,
        arc.graph,
        arc.start,
        arc.first,
        known
    ))
        return false;

    if (gaps)
        known = gaps->at(field, arc.end);

    return graph_root_box(
        field,
        arc.graph,
        arc.end,
        arc.last,
        known
    );
}

/// Prove the section between two samples one arc of a graph about the point between them.
bool continuation_arc(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& first,
    const std::array<double, 4>& last,
    std::array<double, 4>& middle,
    SurfaceSurfaceArc& arc,
    nlohmann::ordered_json* diagnostic = nullptr,
    PointGaps* gaps = nullptr
) {

    arc.start = first;
    arc.end = last;

    if (!find_middle(
        field,
        middle,
        arc,
        diagnostic
    ))
        return false;

    const SeedCellPair pair = step_cells(
        field,
        first,
        last,
        middle
    );
    set_failure(arc, diagnostic, "graph_unproved");
    nlohmann::ordered_json* charts = nullptr;

    if (diagnostic) {
        (*diagnostic)["a"] = pair.a;
        (*diagnostic)["b"] = pair.b;
        (*diagnostic)["charts"] = nlohmann::ordered_json::array();
        charts = &(*diagnostic)["charts"];
    }

    if (!seed_cell_covered(
        field,
        pair,
        middle,
        &arc.graph,
        charts
    ))
        return false;

    set_failure(arc, diagnostic, "endpoint_roots_unproved");

    return enclose_ends(field, arc, gaps);
}

/// Whether the root of a graph at a sample, polished, lies in the box of another graph.
bool junction_held(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceField& precise,
    const SurfaceSurfaceGraph& graph,
    const std::array<double, 4>& sample,
    const SurfaceSurfaceGraph& other
) {

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->junction_polishes;

    std::array<double, 4> point = sample;
    std::array<nurbs_interval::Interval, 4> root;

    if (!precise.correct_on_seam(point, graph.fixed, &graph) ||
        point[graph.fixed] != sample[graph.fixed] ||
        !graph_root_box(
            field,
            graph,
            point,
            root
        ) ||
        !retained_root(field, root) || !graph_contains(other, root))
        return false;

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->polished_junctions;

    return true;
}

/// Whether two arcs that follow each other are proved to lie on one section curve.
bool connected_arcs(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceArc& a,
    const SurfaceSurfaceArc& b
) {

    if (same_graph(a.graph, b.graph) ||
        (retained_root(field, a.last) && graph_contains(b.graph, a.last)) ||
        (retained_root(field, b.first) && graph_contains(a.graph, b.first)))
        return true;

    SurfaceSurfaceField precise = field;
    const std::array<double, 3> position = field.point(a.end);
    const double scale =
        std::max({1.0, std::abs(position[0]), std::abs(position[1]), std::abs(position[2])});
    precise.conv_tol = std::min(
        field.conv_tol,
        scale * 64.0 * std::numeric_limits<double>::epsilon()
    );

    return junction_held(
        field,
        precise,
        a.graph,
        a.end,
        b.graph
    ) ||
        junction_held(
            field,
            precise,
            b.graph,
            b.start,
            a.graph
        );
}

/// An arc and its graph as JSON.
nlohmann::ordered_json graph_diagnostic(const SurfaceSurfaceArc& arc) {
    return {
        {"start", arc.start},
        {"end", arc.end},
        {"fixed", arc.graph.fixed},
        {"free", arc.graph.free},
        {"lower", arc.graph.lower},
        {"upper", arc.graph.upper},
        {"center", arc.graph.center},
        {"scale", arc.graph.scale},
        {"inverse", arc.graph.inverse},
        {"contraction", arc.graph.contraction},
        {"image", interval_rows(arc.graph.image)},
        {"anchor", interval_rows(arc.graph.anchor)},
        {"first", interval_rows(arc.first)},
        {"last", interval_rows(arc.last)}
    };
}

/// Distance between both surfaces' points at joint parameters, null outside the domain.
nlohmann::ordered_json world_residual(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x
) {

    if (!finite_in_domain(field, x))
        return nullptr;

    const PairJet j = field.jets(x);

    return std::hypot(j.sa[0] - j.sb[0], j.sa[1] - j.sb[1], j.sa[2] - j.sb[2]);
}

/// Keep the deepest failed step of a walk in the diagnostics, and every eighth level in full.
void record_continuation_failure(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& first,
    const std::array<double, 4>& last,
    const std::array<double, 4>& middle,
    int depth,
    const std::string& failure
) {

    if (!ssi_diagnostics::active)
        return;

    ssi_diagnostics::Statistics& stats = *ssi_diagnostics::active;
    ++stats.continuation_failures;

    if (depth > stats.continuation_max_depth) {
        stats.continuation_max_depth = depth;
        stats.continuation_first = first;
        stats.continuation_last = last;
        stats.continuation_middle = middle;
        stats.continuation_failure_stage = failure;
    }

    if (depth < stats.continuation_diagnostic_depth + 8)
        return;

    stats.continuation_diagnostic_depth = depth;
    ++stats.continuation_diagnostic_calls;
    std::array<double, 4> proposal = middle;
    SurfaceSurfaceArc rejected;
    nlohmann::ordered_json diagnostic =
        {{"first", first}, {"last", last}, {"middle", middle}, {"depth", depth}};
    continuation_arc(
        field,
        first,
        last,
        proposal,
        rejected,
        &diagnostic
    );
    diagnostic["world_residuals"] = nlohmann::ordered_json::array();

    for (const std::array<double, 4>& parameters : {first, last, middle})
        diagnostic["world_residuals"].push_back(world_residual(field, parameters));

    if (failure == "endpoint_roots_unproved")
        diagnostic["graph"] = graph_diagnostic(rejected);

    stats.continuation_diagnostic = diagnostic.dump();
}

/// Step between two samples of a walk still to be proved.
struct WalkStep {
    std::array<double, 4> first; // First sample.
    std::array<double, 4> last; // Last sample.
    int depth; // Number of halvings so far.
};

/// Whether one of the composed forms proves the arc of a step.
bool implicit_step(
    const std::vector<ImplicitWalk>& walks,
    const WalkStep& step,
    SurfaceSurfaceArc& arc
) {

    for (const ImplicitWalk& walk : walks)
        if (ImplicitArcProof(walk, step.first, step.last).prove(arc))
            return true;

    return false;
}

/// Append an arc proved to continue the last one; throws when it is not.
void append_arc(
    const SurfaceSurfaceField& field,
    SurfaceSurfaceArc arc,
    std::vector<SurfaceSurfaceArc>& arcs
) {

    if (!arcs.empty() && !connected_arcs(field, arcs.back(), arc)) {
        const nlohmann::ordered_json diagnostic = {
            {"previous", graph_diagnostic(arcs.back())},
            {"next", graph_diagnostic(arc)}
        };
        throw std::runtime_error(
            "Native SSI could not certify adjacent walking graphs: " + diagnostic.dump()
        );
    }

    arcs.push_back(std::move(arc));

    if (ssi_diagnostics::active)
        ++ssi_diagnostics::active->continuation_arcs;
}

/// Throw the proof of a step that cannot be halved any more.
[[noreturn]] void refuse_step(
    const SurfaceSurfaceField& precise,
    const WalkStep& step,
    std::array<double, 4> middle,
    const std::vector<std::array<double, 4>>& points
) {

    nlohmann::ordered_json diagnostic = {
        {"first", step.first},
        {"last", step.last},
        {"middle", middle},
        {"depth", step.depth},
        {"piece_points", points.size()},
        {"piece_first", points.front()},
        {"piece_second", points[1]},
        {"piece_before_last", points[points.size() - 2]},
        {"piece_last", points.back()},
        {"domain_lo", precise.lo},
        {"domain_hi", precise.hi}
    };
    SurfaceSurfaceArc arc;
    continuation_arc(
        precise,
        step.first,
        step.last,
        middle,
        arc,
        &diagnostic
    );
    throw std::runtime_error(
        "Native SSI could not certify walking continuation: " + diagnostic.dump()
    );
}

/// Steps between the samples of a walk, the first on top of the stack.
std::vector<WalkStep> walk_steps(const std::vector<std::array<double, 4>>& points, bool loop) {

    std::vector<WalkStep> steps;

    if (loop && points.back() != points.front())
        steps.push_back({points.back(), points.front(), 0});

    for (size_t i = points.size() - 1; i > 0; --i)
        steps.push_back({points[i - 1], points[i], 0});

    return steps;
}

/// Connected arcs over the samples of a walk, every step halved until its graph is proved.
std::vector<SurfaceSurfaceArc> continuation_arcs(
    const SurfaceSurfaceField& field,
    const std::vector<std::array<double, 4>>& points,
    bool loop,
    const std::vector<ImplicitWalk>& walks = {}
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::Continuation);
    const SurfaceSurfaceField precise = precise_surface_field(field);
    std::vector<WalkStep> work = walk_steps(points, loop);
    std::vector<SurfaceSurfaceArc> result;
    PointGaps gaps;
    size_t attempts = 0;

    while (!work.empty()) {
        const WalkStep step = work.back();
        work.pop_back();
        std::array<double, 4> middle;
        SurfaceSurfaceArc arc;

        if (implicit_step(walks, step, arc) ||
            continuation_arc(
                precise,
                step.first,
                step.last,
                middle,
                arc,
                nullptr,
                &gaps
            )) {
            append_arc(field, std::move(arc), result);
            continue;
        }

        record_continuation_failure(
            precise,
            step.first,
            step.last,
            middle,
            step.depth,
            arc.failure
        );

        if (++attempts >= 32768 || step.depth >= 48 || middle == step.first || middle == step.last)
            refuse_step(
                precise,
                step,
                middle,
                points
            );

        work.push_back({middle, step.last, step.depth + 1});
        work.push_back({step.first, middle, step.depth + 1});
    }

    if (loop && !result.empty() && !connected_arcs(field, result.back(), result.front()))
        throw std::runtime_error("Native SSI could not certify walking-loop closure");

    return result;
}

/// Span of a section between knots with the hull of its control points.
struct SectionSpan {
    double first; // Start parameter.
    double last; // End parameter.
    std::array<nurbs_interval::Interval, 3> world{}; // Hull of the curve.
    std::array<nurbs_interval::Interval, 4> parameters{}; // Hull of both pcurves.
};

/// Hull of the control points of the span of a curve that starts at a knot.
std::array<nurbs_interval::Interval, 3> curve_span_hull(const NurbsCurve& curve, double first) {

    const std::vector<double>& knots = curve.m_nurbsknot;
    const int span = static_cast<int>(
        std::upper_bound(knots.begin(), knots.end(), first) - knots.begin()
    );
    std::array<nurbs_interval::Interval, 3> result;

    for (int i = span - curve.degree(); i <= span; ++i) {
        if (i < 0 || i >= curve.cv_count())
            throw std::runtime_error("Native SSI section span is outside the curve support");

        const double* cv = curve.cv(i);
        nurbs_interval::Interval weight(1.0);

        if (curve.is_rational())
            weight = nurbs_interval::Interval(cv[curve.dimension()]);

        if (!(weight.lo > 0.0) || !nurbs_interval::finite(weight))
            throw std::runtime_error("Native SSI section bounds require positive finite weights");

        for (int d = 0; d < 3; ++d) {
            nurbs_interval::Interval value = nurbs_interval::Interval(0.0) / weight;

            if (d < curve.dimension())
                value = nurbs_interval::Interval(cv[d]) / weight;

            if (!nurbs_interval::finite(value))
                throw std::runtime_error("Native SSI section bounds are not finite");

            if (i == span - curve.degree())
                result[d] = value;
            else
                result[d] = nurbs_interval::Interval(
                    std::min(result[d].lo, value.lo),
                    std::max(result[d].hi, value.hi)
                );
        }
    }

    return result;
}

/// Spans of a section between the knots of its three curves.
std::vector<SectionSpan> section_spans(
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    std::vector<double> knots;
    const std::array<const NurbsCurve*, 3> curves =
        {&std::get<0>(triple), &std::get<1>(triple), &std::get<2>(triple)};

    for (const NurbsCurve* curve : curves) {
        const std::vector<double> spans = curve->get_span_vector();
        knots.insert(knots.end(), spans.begin(), spans.end());
    }

    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
    std::vector<SectionSpan> result;

    for (size_t i = 1; i < knots.size(); ++i) {
        SectionSpan span{knots[i - 1], knots[i]};
        span.world = curve_span_hull(*curves[0], span.first);
        const std::array<nurbs_interval::Interval, 3> a = curve_span_hull(*curves[1], span.first);
        const std::array<nurbs_interval::Interval, 3> b = curve_span_hull(*curves[2], span.first);
        span.parameters = {a[0], a[1], b[0], b[1]};
        result.push_back(span);
    }

    return result;
}

/// Whether an interval widened by an allowance holds a value, or a period of it.
bool span_contains(
    nurbs_interval::Interval interval,
    double value,
    double allowance,
    double period = 0.0
) {

    interval = interval + nurbs_interval::Interval(-allowance, allowance);

    if (value >= interval.lo && value <= interval.hi)
        return true;

    if (!(period > 0.0))
        return false;

    const nurbs_interval::Interval turns = (interval - nurbs_interval::Interval(value)) /
        nurbs_interval::Interval(period);

    return !nurbs_interval::finite(turns) || std::ceil(turns.lo) <= std::floor(turns.hi);
}

/// Whether a graph parameter that is exactly at a domain end leaves the domain along the graph.
bool leaves_domain(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceGraph& graph,
    int c,
    bool at_upper,
    bool at_lower
) {

    const int k = graph.free[c];
    const nurbs_interval::Interval anchor = graph.anchor[k];
    const nurbs_interval::Interval derivative = graph.boundary_derivative[c];

    if (!nurbs_interval::finite(anchor) || anchor.lo != anchor.hi ||
        !nurbs_interval::finite(derivative) || !(graph.scale[c] > 0.0) ||
        !std::isfinite(graph.scale[c]))
        return false;

    if (anchor.lo == field.lo[k] &&
        ((at_upper && derivative.lo > 0.0) || (at_lower && derivative.hi < 0.0)))
        return true;

    return anchor.lo == field.hi[k] &&
        ((at_upper && derivative.hi < 0.0) || (at_lower && derivative.lo > 0.0));
}

/// Whether the part of a boundary graph inside the domain is its anchor alone.
bool boundary_graph_is_point(const SurfaceSurfaceField& field, const SurfaceSurfaceGraph& graph) {

    if (!graph.boundary_anchor_certified || !(graph.boundary_fixed_width > 0.0) ||
        !std::isfinite(graph.boundary_fixed_width))
        return false;

    const nurbs_interval::Interval fixed = graph.anchor[graph.fixed];

    if (!nurbs_interval::finite(fixed) || fixed.lo != fixed.hi)
        return false;

    const double lower = std::max(field.lo[graph.fixed], graph.lower[graph.fixed]);
    const double upper = std::min(field.hi[graph.fixed], graph.upper[graph.fixed]);

    if (lower > fixed.lo || upper < fixed.hi)
        return false;

    if (lower == upper)
        return true;

    for (int c = 0; c < 3; ++c)
        if (leaves_domain(
            field,
            graph,
            c,
            upper == fixed.lo,
            lower == fixed.lo
        ))
            return true;

    return false;
}

/// Whether the point a graph is reduced to is the anchor of another across a seam.
bool same_boundary_point(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceGraph& source,
    const SurfaceSurfaceGraph& destination
) {

    if (!boundary_graph_is_point(field, source))
        return false;

    std::array<nurbs_interval::Interval, 4> image = destination.anchor;
    bool transported = false;

    for (int k = 0; k < 4; ++k) {
        if (image[k].lo != image[k].hi || source.anchor[k].lo != source.anchor[k].hi)
            continue;

        const double from = image[k].lo;
        const double to = source.anchor[k].lo;
        const bool across = (from == field.lo[k] && to == field.hi[k]) ||
            (from == field.hi[k] && to == field.lo[k]);

        if (!field.closed[k] || !across)
            continue;

        if (!exact_seam_rows(field.surface(k / 2), k % 2))
            return false;

        image[k] = nurbs_interval::Interval(to);
        transported = true;
    }

    if (!transported || image[source.fixed].lo != source.anchor[source.fixed].lo ||
        image[source.fixed].hi != source.anchor[source.fixed].hi)
        return false;

    return retained_root(field, image) && graph_contains(source, image);
}

/// Move the parameters picked by the bits of turn to the other end of their seam; false off a seam.
bool turn_over_seams(const SurfaceSurfaceField& field, int turn, std::array<double, 4>& x) {

    for (int k = 0; k < 4; ++k) {
        if (!(turn >> k & 1))
            continue;

        const double margin = 64.0 * std::numeric_limits<double>::epsilon() * field.range[k];
        const bool at_start = x[k] - field.lo[k] <= margin;

        if (!field.closed[k] || (!at_start && !(field.hi[k] - x[k] <= margin)))
            return false;

        x[k] = field.lo[k];

        if (at_start)
            x[k] = field.hi[k];
    }

    return true;
}

/// Whether the root at x lies in the graph of an arc, from either side of a seam.
bool arcs_hold_root(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& x,
    const std::vector<SurfaceSurfaceArc>& arcs
) {

    for (const SurfaceSurfaceArc& arc : arcs)
        for (int turn = 0; turn < 16; ++turn) {
            std::array<double, 4> y = x;
            std::array<nurbs_interval::Interval, 4> root;

            if (turn_over_seams(field, turn, y) &&
                graph_root_box(
                    field,
                    arc.graph,
                    y,
                    root
                ))
                return true;
        }

    return false;
}

/// Arcs of a walk proved in four parameters, taken when first asked for.
struct FullWalk {
    const SurfaceSurfaceField& field; // Section field.
    const QuadPiece& piece; // Samples of the walk.
    bool usable; // Whether the walk was proved in two parameters before.
    std::optional<std::vector<SurfaceSurfaceArc>> arcs = std::nullopt; // Arcs once taken.

    /// Whether the root at x lies on the arcs.
    bool holds(const std::array<double, 4>& x);
};

bool FullWalk::holds(const std::array<double, 4>& x) {

    if (!usable)
        return false;

    if (!arcs)
        arcs = continuation_arcs(field, piece.points, piece.loop);

    return arcs_hold_root(field, x, *arcs);
}

/// Whether a graph of a seed is that of an arc.
bool seed_shares_arc(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceSeed& seed,
    const std::vector<SurfaceSurfaceArc>& arcs
) {

    for (const SurfaceSurfaceGraph& graph : seed.graphs)
        for (const SurfaceSurfaceArc& arc : arcs)
            if (same_graph(graph, arc.graph) || same_boundary_point(field, graph, arc.graph))
                return true;

    return false;
}

/// Fitted section with what is needed to find a seed on it.
struct SectionLocator {
    const SurfaceSurfaceField& field; // Section field.
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple; // The section.
    std::vector<SectionSpan> spans; // Its spans.

    /// Whether the hulls of a span hold a seed within the fit's allowance.
    bool may_hold(
        const SectionSpan& span,
        const std::array<double, 4>& x,
        const std::array<double, 3>& p,
        const std::array<double, 4>& allowed
    ) const;

    /// Whether the section passes a seed, giving its parameters there.
    bool passes(const std::array<double, 4>& x, std::array<double, 4>& y) const;
};

bool SectionLocator::may_hold(
    const SectionSpan& span,
    const std::array<double, 4>& x,
    const std::array<double, 3>& p,
    const std::array<double, 4>& allowed
) const {

    for (int d = 0; d < 3; ++d)
        if (!span_contains(span.world[d], p[d], field.tolerance * 4.0))
            return false;

    for (int k = 0; k < 4; ++k) {
        double period = 0.0;

        if (field.closed[k])
            period = field.range[k];

        if (!span_contains(
            span.parameters[k],
            x[k],
            allowed[k],
            period
        ))
            return false;
    }

    return true;
}

bool SectionLocator::passes(const std::array<double, 4>& x, std::array<double, 4>& y) const {

    const std::array<double, 3> p = field.point(x);
    const std::array<double, 4> speeds = field.jets(x).speeds();
    std::array<double, 4> allowed;

    for (int k = 0; k < 4; ++k)
        allowed[k] = std::min(
            field.parameter_width(k, x[k]) * 1e-5,
            field.tolerance * 4.0 / std::max(speeds[k], 1e-300)
        );

    for (const SectionSpan& span : spans) {
        if (!may_hold(
            span,
            x,
            p,
            allowed
        ))
            continue;

        if (ssi_diagnostics::active)
            ++ssi_diagnostics::active->local_projections;

        const std::pair<double, double> closest = Closest::curve_point(
            std::get<0>(triple),
            {p[0], p[1], p[2]},
            span.first,
            span.last
        );

        if (closest.second > field.tolerance * 4.0)
            continue;

        const Point pa = evaluate_valid_curve(std::get<1>(triple), closest.first);
        const Point pb = evaluate_valid_curve(std::get<2>(triple), closest.first);
        y = {pa[0], pa[1], pb[0], pb[1]};
        bool matches = true;

        for (int k = 0; k < 4; ++k)
            matches = matches &&
                parameter_difference(
                    field,
                    k,
                    x[k],
                    y[k]
                ) <= allowed[k];

        if (matches)
            return true;
    }

    return false;
}

/// Mark the seeds a fitted section passes on one of its proved arcs.
void consume_section_seeds(
    const SurfaceSurfaceField& field,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple,
    const std::vector<SurfaceSurfaceArc>& arcs,
    std::vector<SurfaceSurfaceSeed>& seeds,
    FullWalk& walked
) {

    ssi_diagnostics::Timer timer(ssi_diagnostics::Stage::SectionConsumption);
    const SectionLocator section{field, triple, section_spans(triple)};

    for (SurfaceSurfaceSeed& seed : seeds) {
        if (seed.used)
            continue;

        const std::array<double, 4> x = {seed.u, seed.v, seed.s, seed.t};
        const bool charted = !seed.graphs.empty();

        if (!charted)
            seed.used = arcs_hold_root(field, x, arcs);

        if (seed.used || (charted && !seed_shares_arc(field, seed, arcs)))
            continue;

        std::array<double, 4> y;

        if (!section.passes(x, y))
            continue;

        if (!charted && !walked.holds(x))
            throw std::runtime_error(
                "Native SSI seed lies on a fitted section without a shared root graph"
            );

        seed.used = true;

        if (ssi_diagnostics::active)
            ssi_diagnostics::active->consumed_seeds.push_back({x, y});
    }
}

/// Whether a parameter sits on a seam or a crease knot.
bool on_chart_line(const SurfaceSurfaceField& field, const std::array<double, 4>& x) {

    for (int k = 0; k < 4; ++k) {
        const double margin = field.range[k] * 1e-12;

        if (field.closed[k] && (x[k] <= field.lo[k] + margin || x[k] >= field.hi[k] - margin))
            return true;

        for (double knot : field.creases[k])
            if (std::abs(x[k] - knot) <= margin)
                return true;
    }

    return false;
}

/// One step along the section off a seam or a crease knot.
void leave_chart_line(const SurfaceSurfaceField& field, std::array<double, 4>& x) {
    for (double way : {1.0, -1.0}) {
        if (!on_chart_line(field, x))
            return;

        SurfaceSurfaceMarch m = start_march(field, x, field.point(x));

        if (march_direction(field, m, way) && march_step(field, m, way) && m.boundary < 0)
            for (int k = 0; k < 4; ++k)
                x[k] = field.wrap(k, m.xn[k]);
    }
}

/// Correct x onto the section, with one parameter held where it is not negative.
bool correct_held(const SurfaceSurfaceField& field, std::array<double, 4>& x, int fixed) {

    const std::array<double, 3> dummy = {};

    if (fixed >= 0)
        return field.correct_on_seam(x, fixed);

    return field.correct(
        x,
        false,
        dummy,
        dummy
    );
}

/// Whether a seed lies at x.
bool seed_at(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceSeed& seed,
    const std::array<double, 4>& x
) {

    const std::array<double, 4> other = {seed.u, seed.v, seed.s, seed.t};

    for (int k = 0; k < 4; ++k)
        if (!(parameter_difference(
            field,
            k,
            x[k],
            other[k]
        ) <= field.range[k] * 1e-10))
            return false;

    return true;
}

/// Add the section point near x as a seed; false when it is not resolved within the tolerance.
bool add_seed(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceField& precise,
    std::array<double, 4> x,
    int fixed,
    std::vector<SurfaceSurfaceSeed>& seeds
) {

    const std::array<double, 3> found = field.point(x);
    std::array<double, 4> polished = x;

    if (correct_held(precise, polished, fixed))
        x = polished;
    else if (!correct_held(field, x, fixed))
        return false;

    if (!(triple_distance(found, field.point(x)) <= field.tolerance))
        return false;

    for (int k = 0; k < 4; ++k)
        x[k] = field.wrap(k, x[k]);

    for (const SurfaceSurfaceSeed& seed : seeds)
        if (seed_at(field, seed, x))
            return true;

    seeds.push_back({x[0], x[1], x[2], x[3], false, {}});

    return true;
}

/// Rectangle of one surface's parameters inside a Bezier patch, with its normal there.
struct FreeformCell {
    int side; // Side of the surface.
    std::array<double, 4> box; // Parameters (u0, u1, v0, v1).
    std::array<nurbs_implicit::Bernstein, 4> h; // Homogeneous patch over the cell.
    std::array<nurbs_implicit::Bernstein, 3> n; // Normal times the cube of the weight.
    std::array<double, 6> hull{}; // World box.
    std::array<nurbs_interval::Interval, 3> normal{}; // Enclosure of the normal.
    double spread = 0.0; // Width of that enclosure over its size.
    double size = 0.0; // Diagonal of the world box.
    int children = -1; // Index of the first half, -1 while whole.
};

/// Cell of a patch with its box and the enclosure of its normal.
FreeformCell freeform_cell(
    int side,
    const std::array<double, 4>& box,
    std::array<nurbs_implicit::Bernstein, 4> h,
    std::array<nurbs_implicit::Bernstein, 3> n
) {

    FreeformCell cell{side, box, std::move(h), std::move(n)};
    cell.hull = nurbs_implicit::hull(cell.h);
    double middle = 0.0;
    double width = 0.0;

    for (int d = 0; d < 3; ++d) {
        const std::vector<double>& c = cell.n[d].c;
        const double low = *std::min_element(c.begin(), c.end());
        const double high = *std::max_element(c.begin(), c.end());
        cell.normal[d] = nurbs_interval::outward(low - cell.n[d].error, high + cell.n[d].error);
        middle = std::hypot(middle, std::midpoint(cell.normal[d].lo, cell.normal[d].hi));
        width = std::hypot(width, cell.normal[d].hi - cell.normal[d].lo);
    }

    cell.size = std::hypot(
        cell.hull[3] - cell.hull[0],
        cell.hull[4] - cell.hull[1],
        cell.hull[5] - cell.hull[2]
    );
    cell.spread = std::numeric_limits<double>::infinity();

    if (middle > 0.0)
        cell.spread = width / middle;

    return cell;
}

/// Span of a patch along an axis, unbounded where a weight is not proved positive.
nurbs_interval::Interval freeform_reach(
    const std::array<nurbs_implicit::Bernstein, 4>& h,
    const std::array<double, 3>& axis
) {

    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;

    for (size_t k = 0; k < h[3].c.size(); ++k) {
        const double weight = h[3].c[k] - h[3].error;

        if (!(weight > 0.0))
            return {
                -std::numeric_limits<double>::infinity(),
                std::numeric_limits<double>::infinity()
            };

        double value = 0.0;
        double error = 0.0;

        for (int d = 0; d < 3; ++d) {
            value += axis[d] * h[d].c[k];
            error += std::abs(axis[d]) *
                (h[d].error + 8.0 * nurbs_implicit::rounding * std::abs(h[d].c[k]));
        }

        value /= h[3].c[k];
        error = (error + std::abs(value) * h[3].error) / weight +
            8.0 * nurbs_implicit::rounding * std::abs(value);
        lo = std::min(lo, value - error);
        hi = std::max(hi, value + error);
    }

    return nurbs_interval::outward(lo, hi);
}

/// The two halves of a cell cut at the middle of its first (direction 0) or second parameter.
std::array<FreeformCell, 2> freeform_halves(const FreeformCell& cell, int direction) {

    std::array<std::array<nurbs_implicit::Bernstein, 4>, 2> h;
    std::array<std::array<nurbs_implicit::Bernstein, 3>, 2> n;

    for (int d = 0; d < 4; ++d)
        nurbs_implicit::halve(
            cell.h[d],
            direction,
            h[0][d],
            h[1][d]
        );

    for (int d = 0; d < 3; ++d)
        nurbs_implicit::halve(
            cell.n[d],
            direction,
            n[0][d],
            n[1][d]
        );

    std::array<std::array<double, 4>, 2> boxes = {cell.box, cell.box};
    boxes[0][2 * direction + 1] = boxes[1][2 * direction] = std::midpoint(
        cell.box[2 * direction],
        cell.box[2 * direction + 1]
    );

    return {
        freeform_cell(
            cell.side,
            boxes[0],
            std::move(h[0]),
            std::move(n[0])
        ),
        freeform_cell(
            cell.side,
            boxes[1],
            std::move(h[1]),
            std::move(n[1])
        )
    };
}

/// Whether two world boxes meet.
bool freeform_overlap(const std::array<double, 6>& a, const std::array<double, 6>& b) {

    for (int d = 0; d < 3; ++d)
        if (a[d] > b[d + 3] || b[d] > a[d + 3])
            return false;

    return true;
}

/// Whether an axis keeps two patches, or a curve and a patch, apart.
bool reaches_apart(
    const std::array<nurbs_implicit::Bernstein, 4>& a,
    const std::array<nurbs_implicit::Bernstein, 4>& b,
    const std::array<double, 3>& axis
) {

    const nurbs_interval::Interval first = freeform_reach(a, axis);
    const nurbs_interval::Interval second = freeform_reach(b, axis);

    return first.hi < second.lo || second.hi < first.lo;
}

/// Cross product of two triples.
std::array<double, 3> triple_cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {

    std::array<double, 3> result;

    for (int d = 0; d < 3; ++d)
        result[d] = a[(d + 1) % 3] * b[(d + 2) % 3] - a[(d + 2) % 3] * b[(d + 1) % 3];

    return result;
}

/// World vector between two control points of a homogeneous Bezier form.
std::array<double, 3> control_chord(
    const std::array<nurbs_implicit::Bernstein, 4>& h,
    size_t from,
    size_t to
) {

    std::array<double, 3> chord;

    for (int d = 0; d < 3; ++d)
        chord[d] = h[d].c[to] / h[3].c[to] - h[d].c[from] / h[3].c[from];

    return chord;
}

/// Interval of a range between two fractions of it.
nurbs_interval::Interval lerp_range(double start, double end, const nurbs_interval::Interval& t) {
    return nurbs_interval::Interval(std::lerp(start, end, t.lo), std::lerp(start, end, t.hi));
}

/// Piece of a curve with a piece of a cell it may cross.
struct CrossingPiece {
    std::array<nurbs_implicit::Bernstein, 4> c; // Curve.
    std::array<nurbs_implicit::Bernstein, 4> h; // Patch.
    std::array<double, 2> t; // Range on the curve.
    std::array<double, 4> box; // Parameters on the surface.
    int depth; // Number of halvings so far.

    /// Sides of the patch from its first corner.
    std::array<std::array<double, 3>, 2> sides() const;

    /// Whether the patch normal, or the axis across it and the chord, keeps the curve off.
    bool apart() const;

    /// Halves of the longer of the two, pushed on the stack.
    void halve(std::vector<CrossingPiece>& work) const;
};

std::array<std::array<double, 3>, 2> CrossingPiece::sides() const {

    const int n = h[0].n;

    return {control_chord(h, 0, h[0].m * (n + 1)), control_chord(h, 0, n)};
}

bool CrossingPiece::apart() const {

    const std::array<std::array<double, 3>, 2> side = sides();
    const std::array<double, 3> chord = control_chord(c, 0, c[3].c.size() - 1);
    const std::array<double, 3> normal = triple_cross(side[0], side[1]);

    return reaches_apart(c, h, normal) || reaches_apart(c, h, triple_cross(chord, normal));
}

/// Diagonal of a world box.
double hull_size(const std::array<double, 6>& hull) {
    return std::hypot(hull[3] - hull[0], hull[4] - hull[1], hull[5] - hull[2]);
}

void CrossingPiece::halve(std::vector<CrossingPiece>& work) const {

    const bool curve = hull_size(nurbs_implicit::hull(c)) >= hull_size(nurbs_implicit::hull(h));
    const std::array<std::array<double, 3>, 2> side = sides();
    int direction = 1;

    if (curve ||
        std::hypot(side[0][0], side[0][1], side[0][2]) >=
        std::hypot(side[1][0], side[1][1], side[1][2]))
        direction = 0;

    std::array<CrossingPiece, 2> next = {*this, *this};

    for (int d = 0; d < 4; ++d) {
        if (curve)
            nurbs_implicit::halve(
                c[d],
                direction,
                next[0].c[d],
                next[1].c[d]
            );
        else
            nurbs_implicit::halve(
                h[d],
                direction,
                next[0].h[d],
                next[1].h[d]
            );
    }

    for (int half = 0; half < 2; ++half) {
        ++next[half].depth;

        if (curve)
            next[half].t[1 - half] = std::midpoint(t[0], t[1]);
        else
            next[half].box[2 * direction + 1 - half] = std::midpoint(
                box[2 * direction],
                box[2 * direction + 1]
            );

        work.push_back(std::move(next[half]));
    }
}

/// Krawczyk test of one crossing of a curve piece and a patch piece on the unit cube.
struct CrossingTest {
    std::array<nurbs_interval::Interval, 3> gap; // Curve less patch at the middle of the cube.
    std::array<std::array<nurbs_interval::Interval, 3>, 3>
        jacobian; // Its derivatives over the cube.
    std::array<nurbs_interval::Interval, 3> image; // Krawczyk image of the cube.

    /// Bound the piece; false when that fails.
    bool bound(const CrossingPiece& piece);

    /// Image of one parameter under a row of the approximate inverse.
    nurbs_interval::Interval image_row(int r, const std::array<double, 3>& inverse) const;

    /// Whether the image lies inside the cube.
    bool contracts();
};

bool CrossingTest::bound(const CrossingPiece& piece) {

    std::array<nurbs_interval::Interval, 3> point;
    std::array<std::array<nurbs_interval::Interval, 3>, 2> along;
    std::array<std::array<nurbs_interval::Interval, 3>, 2> sides;

    if (!nurbs_implicit::bounds(piece.c, point, along) ||
        !nurbs_implicit::bounds(piece.h, point, sides))
        return false;

    const nurbs_interval::Interval half(0.5);

    for (int d = 0; d < 3; ++d) {
        jacobian[d] = {
            along[0][d],
            nurbs_interval::Interval(-1.0) * sides[0][d],
            nurbs_interval::Interval(-1.0) * sides[1][d]
        };
        const nurbs_interval::Interval on_curve = nurbs_implicit::value(piece.c[d], half, half) /
            nurbs_implicit::value(piece.c[3], half, half);
        gap[d] = on_curve -
            nurbs_implicit::value(piece.h[d], half, half) /
            nurbs_implicit::value(piece.h[3], half, half);
    }

    return true;
}

nurbs_interval::Interval CrossingTest::image_row(
    int r,
    const std::array<double, 3>& inverse
) const {

    nurbs_interval::Interval result(0.5);

    for (int d = 0; d < 3; ++d)
        result = result - nurbs_interval::Interval(inverse[d]) * gap[d];

    for (int k = 0; k < 3; ++k) {
        nurbs_interval::Interval entry = identity_entry(r, k);

        for (int d = 0; d < 3; ++d)
            entry = entry - nurbs_interval::Interval(inverse[d]) * jacobian[d][k];

        result = result + entry * nurbs_interval::Interval(-0.5, 0.5);
    }

    return result;
}

bool CrossingTest::contracts() {

    std::array<std::array<double, 3>, 3> m;

    for (int d = 0; d < 3; ++d)
        for (int k = 0; k < 3; ++k)
            m[d][k] = std::midpoint(jacobian[d][k].lo, jacobian[d][k].hi);

    const double determinant = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);

    if (!std::isfinite(determinant) || determinant == 0.0)
        return false;

    for (int r = 0; r < 3; ++r) {
        const int s = (r + 1) % 3;
        const int t = (r + 2) % 3;
        std::array<double, 3> inverse;

        for (int d = 0; d < 3; ++d)
            inverse[d] = (m[(d + 1) % 3][s] * m[(d + 2) % 3][t] -
                m[(d + 1) % 3][t] * m[(d + 2) % 3][s]) /
                determinant;

        image[r] = image_row(r, inverse);

        if (!nurbs_interval::finite(image[r]) || !(image[r].lo > 0.0) || !(image[r].hi < 1.0))
            return false;
    }

    return true;
}

/// Every crossing of a Bezier curve with a cell, each isolated; false when one stays undecided.
bool freeform_crossings(
    const std::array<nurbs_implicit::Bernstein, 4>& curve,
    const FreeformCell& cell,
    std::vector<std::array<nurbs_interval::Interval, 3>>& found
) {

    std::vector<CrossingPiece> work = {{curve, cell.h, {0.0, 1.0}, cell.box, 0}};

    while (!work.empty()) {
        const CrossingPiece piece = std::move(work.back());
        work.pop_back();

        if (!freeform_overlap(nurbs_implicit::hull(piece.c), nurbs_implicit::hull(piece.h)) ||
            piece.apart())
            continue;

        CrossingTest test;

        if (!test.bound(piece))
            return false;

        if (test.contracts()) {
            found.push_back({
                lerp_range(piece.t[0], piece.t[1], test.image[0]),
                lerp_range(piece.box[0], piece.box[1], test.image[1]),
                lerp_range(piece.box[2], piece.box[3], test.image[2])
            });
            continue;
        }

        if (piece.depth >= 24 || work.size() > 256)
            return false;

        piece.halve(work);
    }

    return true;
}

/// Side of a cell as a homogeneous Bezier curve; direction 0 runs along the first parameter.
std::array<nurbs_implicit::Bernstein, 4> freeform_side(
    const FreeformCell& cell,
    int direction,
    int end
) {

    std::array<nurbs_implicit::Bernstein, 4> curve;

    for (int d = 0; d < 4; ++d)
        curve[d] = nurbs_implicit::side(cell.h[d], direction, end);

    return curve;
}

/// Section point with the joint parameter it is held at.
struct HeldRoot {
    std::array<double, 4> x; // Joint parameters.
    int fixed; // Parameter held.
};

/// Pair of cells, one of each surface, that may hold a closed branch.
struct FreeformPair {
    int a; // Cell of the first surface.
    int b; // Cell of the second surface.
    int depth; // Number of halvings so far.
};

/// Iso-curve of one surface over a range of its other parameter.
struct IsoCut {
    int side; // Side of the surface.
    int fixed; // Parameter held.
    double value; // Its value.
    std::array<double, 2> range; // Range of the other parameter.
    const std::array<nurbs_implicit::Bernstein, 4>*
        bezier; // The curve as one Bezier piece, or null.
};

/// Search for a point on every branch of the section of two unrecognised surfaces.
struct FreeformSearch {
    const SurfaceSurfaceField& field; // Section field.
    SurfaceSurfaceField precise; // Field with the corrector at the rounding.
    std::vector<HeldRoot> met = {}; // Crossings of the cuts.
    std::vector<FreeformCell> cells = {}; // Cells of both surfaces.
    std::array<std::vector<int>, 2> roots = {}; // Cells of whole patches.
    std::array<std::array<double, 6>, 2> whole = {}; // World box of each surface.
    std::vector<FreeformPair> undecided = {}; // Pairs left at the size of the tolerance.

    /// Take the patches of both surfaces; false when a weight is not proved positive.
    bool load();

    /// Crossings of a Bezier cut with the other surface; false when one is undecided.
    bool cut_bezier(const IsoCut& cut);

    /// Polish an isolated crossing inside the box that holds it alone.
    bool polish(
        const IsoCut& cut,
        const std::array<nurbs_interval::Interval, 3>& box,
        HeldRoot& root
    ) const;

    /// Crossings of a cut with the other surface.
    bool cut(const IsoCut& cut);

    /// Cut along the domain edges and the knots.
    bool cut_domain();

    /// Whether a pair of cells is apart or holds no closed branch.
    bool settled(const FreeformCell& a, const FreeformCell& b) const;

    /// Cut a cell across its longer side unless that is done.
    bool halve(int index);

    /// Cut pairs of cells until each is settled or as small as the tolerance.
    bool settle_pairs();

    /// Seeds at the crossings and in the pairs left undecided.
    bool collect(std::vector<SurfaceSurfaceSeed>& seeds) const;
};

/// Empty world box.
std::array<double, 6> empty_hull() {

    const double infinity = std::numeric_limits<double>::infinity();

    return {infinity, infinity, infinity, -infinity, -infinity, -infinity};
}

/// Widen a world box to hold another.
void join_hull(std::array<double, 6>& hull, const std::array<double, 6>& other) {
    for (int d = 0; d < 3; ++d) {
        hull[d] = std::min(hull[d], other[d]);
        hull[d + 3] = std::max(hull[d + 3], other[d + 3]);
    }
}

bool FreeformSearch::load() {

    const std::array<double, 3> origin = overlap_middle(field);

    for (int side = 0; side < 2; ++side) {
        const nurbs_implicit::Patches patches(field.surface(side), origin);
        const std::array<std::vector<double>, 2>& spans = patches.spans;
        whole[side] = empty_hull();

        for (int i = 0; i < patches.count(0); ++i)
            for (int j = 0; j < patches.count(1); ++j) {
                const std::array<nurbs_implicit::Bernstein, 4>* h = patches.at(i, j);

                if (!h || !(*std::min_element((*h)[3].c.begin(), (*h)[3].c.end()) > (*h)[3].error))
                    return false;

                roots[side].push_back(static_cast<int>(cells.size()));
                cells.push_back(freeform_cell(
                    side,
                    {spans[0][i], spans[0][i + 1], spans[1][j], spans[1][j + 1]},
                    *h,
                    nurbs_implicit::normal(*h)
                ));
                join_hull(whole[side], cells.back().hull);
            }
    }

    return true;
}

bool FreeformSearch::polish(
    const IsoCut& cut,
    const std::array<nurbs_interval::Interval, 3>& box,
    HeldRoot& root
) const {

    std::array<nurbs_interval::Interval, 4> x;
    x[2 * cut.side + cut.fixed] = nurbs_interval::Interval(cut.value);
    x[2 * cut.side + 1 - cut.fixed] = lerp_range(cut.range[0], cut.range[1], box[0]);
    x[2 - 2 * cut.side] = box[1];
    x[3 - 2 * cut.side] = box[2];
    root.fixed = 2 * cut.side + cut.fixed;

    for (int k = 0; k < 4; ++k)
        root.x[k] = std::midpoint(x[k].lo, x[k].hi);

    if (!precise.correct_on_seam(root.x, root.fixed) && !field.correct_on_seam(root.x, root.fixed))
        return false;

    for (int k = 0; k < 4; ++k)
        if (!(root.x[k] >= x[k].lo) || !(root.x[k] <= x[k].hi))
            return false;

    return true;
}

bool FreeformSearch::cut_bezier(const IsoCut& cut) {

    std::vector<HeldRoot> crossings;

    for (int other : roots[1 - cut.side]) {
        std::vector<std::array<nurbs_interval::Interval, 3>> found;

        if (!freeform_crossings(*cut.bezier, cells[other], found))
            return false;

        for (const std::array<nurbs_interval::Interval, 3>& box : found) {
            HeldRoot root;

            if (!polish(cut, box, root))
                return false;

            crossings.push_back(root);
        }
    }

    met.insert(met.end(), crossings.begin(), crossings.end());

    return true;
}

bool FreeformSearch::cut(const IsoCut& cut) {

    if (cut.bezier && cut_bezier(cut))
        return true;

    NurbsCurve curve = field.surface(cut.side).iso_curve(1 - cut.fixed, cut.value);

    if (!curve.is_valid())
        return false;

    const std::array<double, 2> domain = {curve.domain_start(), curve.domain_end()};

    if (cut.range != domain && !curve.trim(cut.range[0], cut.range[1]))
        return false;

    const curve_surface_intersection::Result crossed = curve_surface_intersection::intersect(
        curve,
        field.surface(1 - cut.side),
        field.tolerance
    );

    if (!crossed.complete || !crossed.overlaps.empty())
        return false;

    for (const curve_surface_intersection::Hit& hit : crossed.points) {
        HeldRoot root;
        root.fixed = 2 * cut.side + cut.fixed;
        root.x[2 * cut.side + cut.fixed] = cut.value;
        root.x[2 * cut.side + 1 - cut.fixed] = hit.t;
        root.x[2 - 2 * cut.side] = hit.u;
        root.x[3 - 2 * cut.side] = hit.v;
        met.push_back(root);
    }

    return true;
}

bool FreeformSearch::cut_domain() {

    for (int index = 0; index < 4; ++index) {
        const int side = index / 2;
        const int fixed = index % 2;
        const int other = 2 * side + 1 - fixed;
        const std::vector<double>& knots = field.knots[index];
        const size_t count = knots.size() - static_cast<size_t>(field.closed[index]);

        for (size_t k = 0; k < count; ++k) {
            const std::array<nurbs_implicit::Bernstein, 4> edge = freeform_side(
                cells[roots[side][0]],
                1 - fixed,
                static_cast<int>(k)
            );
            IsoCut line{side, fixed, knots[k], {field.lo[other], field.hi[other]}, nullptr};

            if (roots[side].size() == 1)
                line.bezier = &edge;

            if (!cut(line))
                return false;
        }
    }

    return true;
}

bool FreeformSearch::settled(const FreeformCell& a, const FreeformCell& b) const {

    std::array<double, 3> na;
    std::array<double, 3> nb;

    for (int d = 0; d < 3; ++d) {
        na[d] = std::midpoint(a.normal[d].lo, a.normal[d].hi);
        nb[d] = std::midpoint(b.normal[d].lo, b.normal[d].hi);
    }

    const std::array<double, 3> axis = triple_cross(na, nb);
    nurbs_interval::Interval triple;

    for (int d = 0; d < 3; ++d) {
        const int i = (d + 1) % 3;
        const int j = (d + 2) % 3;
        triple = triple +
            a.normal[d] *
            (b.normal[i] * nurbs_interval::Interval(axis[j]) -
            b.normal[j] * nurbs_interval::Interval(axis[i]));
    }

    if (nurbs_interval::finite(triple) && (triple.lo > 0.0 || triple.hi < 0.0))
        return true;

    return reaches_apart(a.h, b.h, na) || reaches_apart(a.h, b.h, nb) ||
        reaches_apart(a.h, b.h, axis);
}

/// Distance between two control points, summed coordinate by coordinate.
double control_step(const std::array<nurbs_implicit::Bernstein, 4>& h, int from, int to) {

    double step = 0.0;

    for (int d = 0; d < 3; ++d)
        step = std::hypot(step, h[d].c[to] / h[3].c[to] - h[d].c[from] / h[3].c[from]);

    return step;
}

/// Longest step between neighbouring control points along each parameter of a patch.
std::array<double, 2> control_steps(const std::array<nurbs_implicit::Bernstein, 4>& h) {

    const int m = h[0].m;
    const int n = h[0].n;
    std::array<double, 2> extent{};

    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j) {
            const int k = i * (n + 1) + j;

            if (i < m)
                extent[0] = std::max(extent[0], control_step(h, k, k + n + 1));

            if (j < n)
                extent[1] = std::max(extent[1], control_step(h, k, k + 1));
        }

    return extent;
}

bool FreeformSearch::halve(int index) {

    if (cells[index].children >= 0)
        return true;

    const FreeformCell& cell = cells[index];
    const std::array<double, 2> extent = control_steps(cell.h);
    const int direction = static_cast<int>(!(extent[0] >= extent[1]));
    std::array<FreeformCell, 2> halves = freeform_halves(cell, direction);
    const std::array<nurbs_implicit::Bernstein, 4> middle = freeform_side(
        halves[0],
        1 - direction,
        1
    );
    const std::array<double, 2> range = {cell.box[2 - 2 * direction], cell.box[3 - 2 * direction]};

    if (!cut({cell.side, direction, halves[0].box[2 * direction + 1], range, &middle}))
        return false;

    cells[index].children = static_cast<int>(cells.size());

    for (FreeformCell& half : halves)
        cells.push_back(std::move(half));

    return true;
}

bool FreeformSearch::settle_pairs() {

    std::vector<FreeformPair> work;

    for (int a : roots[0])
        for (int b : roots[1])
            if (freeform_overlap(cells[a].hull, whole[1]) &&
                freeform_overlap(cells[b].hull, whole[0]))
                work.push_back({a, b, 0});

    for (size_t budget = 100000; !work.empty(); --budget) {
        if (budget == 0)
            return false;

        const FreeformPair pair = work.back();
        work.pop_back();
        const FreeformCell& a = cells[pair.a];
        const FreeformCell& b = cells[pair.b];

        if (!freeform_overlap(a.hull, b.hull) || settled(a, b))
            continue;

        if (pair.depth >= 96 || std::max(a.size, b.size) <= 16.0 * field.tolerance) {
            undecided.push_back(pair);
            continue;
        }

        const bool first = a.spread * a.size >= b.spread * b.size;
        std::array<FreeformPair, 2> next = {
            FreeformPair{pair.a, pair.b, pair.depth + 1},
            FreeformPair{pair.a, pair.b, pair.depth + 1}
        };
        int FreeformPair::* halved = &FreeformPair::b;

        if (first)
            halved = &FreeformPair::a;

        if (!halve(pair.*halved))
            return false;

        for (int half = 0; half < 2; ++half) {
            next[half].*halved = cells[pair.*halved].children + half;
            work.push_back(next[half]);
        }
    }

    return true;
}

bool FreeformSearch::collect(std::vector<SurfaceSurfaceSeed>& seeds) const {

    seeds.clear();

    for (const HeldRoot& root : met)
        if (!add_seed(
            field,
            precise,
            root.x,
            root.fixed,
            seeds
        ))
            return false;

    size_t remaining = 200000;

    for (const FreeformPair& pair : undecided) {
        const std::array<const FreeformCell*, 2> sides = {&cells[pair.a], &cells[pair.b]};
        std::array<std::array<double, 12>, 2> boxes{};

        for (int side = 0; side < 2; ++side) {
            const std::array<double, 4>& box = sides[side]->box;
            boxes[side][6] = std::midpoint(box[0], box[1]);
            boxes[side][7] = std::midpoint(box[2], box[3]);
            std::copy(box.begin(), box.end(), boxes[side].begin() + 8);
            boxes[side] = bound_seed_cell(field.surface(side), boxes[side]);
        }

        seed_cell_pair(
            precise,
            {boxes[0], boxes[1], 0},
            seeds,
            remaining
        );
    }

    return true;
}

/// Seeds on every branch of two unrecognised surfaces; false when a cut stays undecided.
bool freeform_seeds(const SurfaceSurfaceField& field, std::vector<SurfaceSurfaceSeed>& seeds) {

    for (int side = 0; side < 2; ++side)
        if (3 * std::max(field.surface(side).degree(0), field.surface(side).degree(1)) - 1 >
            nurbs_implicit::degree_limit)
            return false;

    FreeformSearch search{field, precise_surface_field(field)};

    return search.load() && search.cut_domain() && search.settle_pairs() && search.collect(seeds);
}

/// Point on one surface that may lie on the other.
struct FormCandidate {
    std::array<double, 2> uv; // Parameters on its surface.
    int side; // Side of that surface.
    int fixed; // Parameter held on a domain edge, else -1.
};

/// World boxes of two surfaces from their cells, about one origin.
struct FormFrame {
    std::array<std::array<double, 6>, 2> extent; // World box of each surface.
    std::array<double, 3> origin; // Middle of where the boxes overlap.
    double margin; // Distance below which boxes count as meeting.

    /// Frame of the two surfaces of a field.
    explicit FormFrame(const SurfaceSurfaceField& field);
};

FormFrame::FormFrame(const SurfaceSurfaceField& field) : margin(2.0 * field.tolerance) {

    for (int side = 0; side < 2; ++side) {
        extent[side] = empty_hull();

        for (const std::array<double, 12>& box : field.boxes(side))
            join_hull(extent[side], {box[0], box[1], box[2], box[3], box[4], box[5]});

        for (double value : extent[side])
            margin = std::max(margin, 1e-9 * std::abs(value));
    }

    for (int d = 0; d < 3; ++d)
        origin[d] = std::midpoint(
            std::max(extent[0][d], extent[1][d]),
            std::min(extent[0][d + 3], extent[1][d + 3])
        );
}

/// Search for a point on every branch of a section with a recognised surface.
struct FormSearch {
    const SurfaceSurfaceField& field; // Section field.
    std::array<nurbs_implicit::Implicit, 2> model; // Recognised forms.
    std::array<bool, 2> known; // Whether each form is usable.
    FormFrame frame; // World boxes and origin.
    std::array<nurbs_implicit::Patches, 2> patches; // Bezier patches of both surfaces.
    std::array<std::vector<std::array<double, 6>>, 2> cover = {}; // World box of each patch.
    std::array<std::array<double, 6>, 2> hull = {}; // Box of the patches near the other surface.
    std::array<double, 2> slack = {}; // Most each form strays from zero on its own surface.
    int q = -1; // Side of the form searched with.
    std::array<std::vector<FormCandidate>, 3> candidates =
        {}; // Points in cells, on open edges and on inner edges.
    std::vector<HeldRoot> met = {}; // Crossings of the recognised surface's edges.
    size_t budget = 20000; // Work left for the root searches.

    /// Search over a field with the forms recognised on it.
    FormSearch(
        const SurfaceSurfaceField& field_,
        const std::array<nurbs_implicit::Implicit, 2>& model_,
        const std::array<bool, 2>& known_
    );

    /// Whether a patch has a cell box near the other surface's box.
    bool near(int side, int i, int j) const;

    /// Take the boxes of the patches near the other surface; false when one has no Bezier form.
    bool cover_patches();

    /// Whether the box of a patch reaches the other surface's box.
    bool live(int side, int i, int j) const;

    /// Whether any patch of a surface is live.
    bool reached(int side) const;

    /// Size of a form's gradient near its surface.
    double gauge(int side) const;

    /// Bound a form on its own surface and drop it when it strays too far.
    void bound_slack(int side);

    /// Pick the form whose other side has no pole, then the one with less to bound.
    void pick_form();

    /// Points where the form vanishes on one edge of a patch.
    bool edge_candidates(
        const nurbs_implicit::Bernstein& form,
        double band,
        int i,
        int j,
        int direction,
        int end
    );

    /// Points where the form vanishes on the edges and in the cells of the other surface's patches.
    bool grid_candidates();

    /// Whether a pole of the recognised surface is proved off the other one.
    bool pole_clear(int fixed, double value) const;

    /// Crossings of an open edge of the recognised surface with an unrecognised one.
    bool rim_crossings(int fixed, double value);

    /// Points where the other form vanishes on an open edge of the recognised surface.
    bool rim_candidates(int fixed, int end);

    /// Search the open edges of the recognised surface.
    bool search_rim();

    /// Seed at a candidate that lies on the other surface; false when that is undecided.
    bool add_candidate(
        const FormCandidate& candidate,
        const SurfaceSurfaceField& precise,
        std::vector<SurfaceSurfaceSeed>& seeds
    ) const;

    /// Seeds at every point found.
    bool collect(std::vector<SurfaceSurfaceSeed>& seeds) const;
};

FormSearch::FormSearch(
    const SurfaceSurfaceField& field_,
    const std::array<nurbs_implicit::Implicit, 2>& model_,
    const std::array<bool, 2>& known_
)
    : field(field_),
    model(model_),
    known(known_),
    frame(field_),
    patches{{{field_.a, frame.origin}, {field_.b, frame.origin}}} {
    }

    bool FormSearch::near(int side, int i, int j) const {

    const std::array<double, 6>& other = frame.extent[1 - side];
    const int row = 4 * patches[side].count(1);

    for (int k = 0; k < 16; ++k) {
        const std::array<double, 12>& box = field.boxes(
            side
        )[(4 * i + k / 4) * row + 4 * j + k % 4];
        bool apart = false;

        for (int d = 0; d < 3; ++d)
            apart = apart || box[d] > other[d + 3] + frame.margin ||
                other[d] > box[d + 3] + frame.margin;

        if (!apart)
            return true;
    }

    return false;
}

bool FormSearch::cover_patches() {

    for (int side = 0; side < 2; ++side) {
        hull[side] = empty_hull();

        for (int i = 0; i < patches[side].count(0); ++i)
            for (int j = 0; j < patches[side].count(1); ++j) {
                cover[side].push_back(empty_hull());

                if (!near(side, i, j))
                    continue;

                const std::array<nurbs_implicit::Bernstein, 4>* h = patches[side].at(i, j);

                if (!h)
                    return false;

                cover[side].back() = nurbs_implicit::hull(*h);
                join_hull(hull[side], cover[side].back());
            }
    }

    return true;
}

bool FormSearch::live(int side, int i, int j) const {
    return freeform_overlap(cover[side][i * patches[side].count(1) + j], hull[1 - side]);
}

bool FormSearch::reached(int side) const {

    for (int i = 0; i < patches[side].count(0); ++i)
        for (int j = 0; j < patches[side].count(1); ++j)
            if (live(side, i, j))
                return true;

    return false;
}

double FormSearch::gauge(int side) const {

    const nurbs_implicit::Implicit& f = model[side];

    if (f.kind == RecogSurface::PLANE)
        return 1.0;

    if (f.kind == RecogSurface::TORUS)
        return 8.0 * f.radius * (f.radius - f.minor) * f.minor;

    if (f.kind != RecogSurface::CONE)
        return 2.0 * f.radius;

    double reach = 0.0;

    for (int d = 0; d < 3; ++d) {
        const double low = std::abs(hull[side][d] + frame.origin[d] - f.point[d]);
        const double high = std::abs(hull[side][d + 3] + frame.origin[d] - f.point[d]);
        reach = std::hypot(reach, std::max(low, high));
    }

    return reach * std::sin(2.0 * f.radius);
}

void FormSearch::bound_slack(int side) {

    double weight = std::numeric_limits<double>::infinity();

    for (int i = 0; i < patches[side].count(0); ++i)
        for (int j = 0; j < patches[side].count(1); ++j) {
            if (!live(side, i, j))
                continue;

            const std::array<nurbs_implicit::Bernstein, 4>& h = *patches[side].at(i, j);
            const nurbs_implicit::Bernstein form = nurbs_implicit::compose(
                h,
                model[side],
                frame.origin
            );
            slack[side] = std::max(slack[side], form.peak() + form.error);
            weight = std::min(weight, *std::min_element(h[3].c.begin(), h[3].c.end()) - h[3].error);
        }

    slack[side] /= std::pow(weight, model[side].degree());
    known[side] = weight > 0.0 && slack[side] <= gauge(side) * field.conv_tol;
}

void FormSearch::pick_form() {

    double least = std::numeric_limits<double>::infinity();

    for (int side = 0; side < 2; ++side) {
        if (!known[side])
            continue;

        const NurbsSurface& other = field.surface(1 - side);
        const int degree = model[side].degree();
        double work = patches[1 - side].count(0) * patches[1 - side].count(1) *
            (degree * other.degree(0) + 1.0) * (degree * other.degree(1) + 1.0);

        if (other.is_singular(0) || other.is_singular(1) || other.is_singular(2) ||
            other.is_singular(3))
            work *= 1e6;

        if (work < least) {
            least = work;
            q = side;
        }
    }
}

/// Point of the unit square at t along the side at one end of a direction.
std::array<double, 2> square_side(int direction, int end, double t) {

    if (direction)
        return {static_cast<double>(end), t};

    return {t, static_cast<double>(end)};
}

bool FormSearch::edge_candidates(
    const nurbs_implicit::Bernstein& form,
    double band,
    int i,
    int j,
    int direction,
    int end
) {

    const nurbs_implicit::Patches& grid = patches[1 - q];
    const int fixed = 1 - direction;
    const int index = std::array<int, 2>{i, j}[fixed];

    if (end == 1 && (index + 1 < grid.count(fixed) || grid.closed[fixed]))
        return true;

    std::vector<double> roots;

    if (!nurbs_implicit::edge_roots(
        nurbs_implicit::side(form, direction, end),
        band,
        budget,
        roots
    ))
        return false;

    const bool open = !grid.closed[fixed] && (end == 1 || index == 0);

    for (double t : roots) {
        const std::array<double, 2> local = square_side(direction, end, t);
        const std::array<double, 2> uv = grid.parameters(
            i,
            j,
            local[0],
            local[1]
        );

        if (open)
            candidates[1].push_back({uv, 1 - q, fixed});
        else
            candidates[2].push_back({uv, 1 - q, -1});
    }

    return true;
}

bool FormSearch::grid_candidates() {

    const nurbs_implicit::Patches& grid = patches[1 - q];

    for (int i = 0; i < grid.count(0); ++i)
        for (int j = 0; j < grid.count(1); ++j) {
            if (!live(1 - q, i, j))
                continue;

            const std::array<nurbs_implicit::Bernstein, 4>& h = *grid.at(i, j);
            const nurbs_implicit::Bernstein form = nurbs_implicit::compose(
                h,
                model[q],
                frame.origin
            );
            const double band = slack[q] * std::pow(h[3].peak() + h[3].error, model[q].degree());

            for (int side = 0; side < 4; ++side)
                if (!edge_candidates(
                    form,
                    band,
                    i,
                    j,
                    side / 2,
                    side % 2
                ))
                    return false;

            std::vector<std::array<double, 2>> roots;

            if (!nurbs_implicit::loop_roots(
                form,
                band,
                budget,
                roots
            ))
                return false;

            for (const std::array<double, 2>& local : roots)
                candidates[0].push_back({
                    grid.parameters(
                        i,
                        j,
                        local[0],
                        local[1]
                    ),
                    1 - q,
                    -1
                });
        }

    return true;
}

bool FormSearch::pole_clear(int fixed, double value) const {

    std::array<double, 2> at = {patches[q].spans[0].front(), patches[q].spans[1].front()};
    at[fixed] = value;
    const Point pole = field.surface(q).point_at(at[0], at[1]);
    std::array<double, 2> uv;

    return nurbs_implicit::invert(
        patches[1 - q],
        cover[1 - q],
        {pole[0], pole[1], pole[2]},
        field.conv_tol,
        uv
    ) == 0;
}

bool FormSearch::rim_crossings(int fixed, double value) {

    const NurbsCurve curve = field.surface(q).iso_curve(1 - fixed, value);

    if (!curve.is_valid())
        return false;

    const curve_surface_intersection::Result crossed = curve_surface_intersection::intersect(
        curve,
        field.surface(1 - q),
        field.tolerance
    );

    if (!crossed.complete || !crossed.overlaps.empty())
        return false;

    for (const curve_surface_intersection::Hit& hit : crossed.points) {
        HeldRoot root;
        root.fixed = 2 * q + fixed;
        root.x[2 - 2 * q] = hit.u;
        root.x[3 - 2 * q] = hit.v;
        root.x[2 * q + 1 - fixed] = hit.t;
        root.x[2 * q + fixed] = value;
        met.push_back(root);
    }

    return true;
}

bool FormSearch::rim_candidates(int fixed, int end) {

    const nurbs_implicit::Patches& rim = patches[q];
    const int p = 1 - q;
    const int direction = 1 - fixed;

    for (int k = 0; k < rim.count(direction); ++k) {
        std::array<int, 2> at = {k, k};
        at[fixed] = end * (rim.count(fixed) - 1);

        if (!live(q, at[0], at[1]))
            continue;

        const std::array<nurbs_implicit::Bernstein, 4>& h = *rim.at(at[0], at[1]);
        const std::array<nurbs_implicit::Bernstein, 4> edge = {
            nurbs_implicit::side(h[0], direction, end),
            nurbs_implicit::side(h[1], direction, end),
            nurbs_implicit::side(h[2], direction, end),
            nurbs_implicit::side(h[3], direction, end)
        };
        const nurbs_implicit::Bernstein form = nurbs_implicit::compose(
            edge,
            model[p],
            frame.origin
        );
        const double band = slack[p] * std::pow(edge[3].peak() + edge[3].error, model[p].degree());
        std::vector<double> roots;

        if (!nurbs_implicit::edge_roots(
            form,
            band,
            budget,
            roots
        ))
            return false;

        for (double t : roots) {
            const std::array<double, 2> local = square_side(direction, end, t);
            candidates[1].push_back({
                rim.parameters(
                    at[0],
                    at[1],
                    local[0],
                    local[1]
                ),
                q,
                fixed
            });
        }
    }

    return true;
}

bool FormSearch::search_rim() {

    const nurbs_implicit::Patches& rim = patches[q];

    for (int side = 0; side < 4; ++side) {
        const int fixed = side / 2;
        const int end = side % 2;

        if (rim.closed[fixed])
            continue;

        const std::array<double, 2> ends = {rim.spans[fixed].front(), rim.spans[fixed].back()};
        const std::array<int, 2> poles = {3 - 2 * end, 2 * end};
        bool decided = false;

        if (field.surface(q).is_singular(poles[fixed]))
            decided = pole_clear(fixed, ends[end]);
        else if (known[1 - q])
            decided = rim_candidates(fixed, end);
        else
            decided = rim_crossings(fixed, ends[end]);

        if (!decided)
            return false;
    }

    return true;
}

bool FormSearch::add_candidate(
    const FormCandidate& candidate,
    const SurfaceSurfaceField& precise,
    std::vector<SurfaceSurfaceSeed>& seeds
) const {

    const int side = candidate.side;
    const Point world = field.surface(side).point_at(candidate.uv[0], candidate.uv[1]);
    std::array<double, 2> other;
    const int found = nurbs_implicit::invert(
        patches[1 - side],
        cover[1 - side],
        {world[0], world[1], world[2]},
        field.conv_tol,
        other
    );

    if (found <= 0)
        return found == 0;

    std::array<double, 4> x;
    x[2 * side] = candidate.uv[0];
    x[2 * side + 1] = candidate.uv[1];
    x[2 - 2 * side] = other[0];
    x[3 - 2 * side] = other[1];
    int fixed = -1;

    if (candidate.fixed >= 0)
        fixed = 2 * side + candidate.fixed;

    return add_seed(
        field,
        precise,
        x,
        fixed,
        seeds
    );
}

bool FormSearch::collect(std::vector<SurfaceSurfaceSeed>& seeds) const {

    const SurfaceSurfaceField precise = precise_surface_field(field);

    for (size_t group = 0; group < candidates.size(); ++group) {
        for (const FormCandidate& candidate : candidates[group])
            if (!add_candidate(candidate, precise, seeds))
                return false;

        if (group != 1)
            continue;

        for (const HeldRoot& root : met)
            if (!add_seed(
                field,
                precise,
                root.x,
                root.fixed,
                seeds
            ))
                return false;
    }

    return true;
}

/// Seeds of two unrecognised surfaces; false also when the search throws.
bool guarded_freeform_seeds(
    const SurfaceSurfaceField& field,
    std::vector<SurfaceSurfaceSeed>& seeds
) {
    try {
        return freeform_seeds(field, seeds);
    } catch (const std::exception&) {
        return false;
    }
}

/// Seeds on every branch, searched in two parameters; false when a sign or a point stays undecided.
bool boundary_first_seeds(
    const SurfaceSurfaceField& field,
    std::vector<SurfaceSurfaceSeed>& seeds
) {

    seeds.clear();
    const int degree =
        std::max({field.a.degree(0), field.a.degree(1), field.b.degree(0), field.b.degree(1)});
    std::array<nurbs_implicit::Implicit, 2> model;
    std::array<bool, 2> known{};

    for (int side = 0; side < 2; ++side) {
        model[side] = recognised_form(field.surface(side), field.tolerance, degree);
        known[side] = model[side].kind != RecogSurface::NONE;
    }

    if (!ssi_continuous(field.a, {field.lo[0], field.hi[0], field.lo[1], field.hi[1]}) ||
        !ssi_continuous(field.b, {field.lo[2], field.hi[2], field.lo[3], field.hi[3]}))
        return false;

    if (!known[0] && !known[1])
        return guarded_freeform_seeds(field, seeds);

    FormSearch search(field, model, known);

    if (!search.cover_patches())
        return false;

    if (!search.reached(0) || !search.reached(1))
        return true;

    for (int side = 0; side < 2; ++side)
        if (known[side])
            search.bound_slack(side);

    search.pick_form();

    if (search.q < 0)
        return guarded_freeform_seeds(field, seeds);

    return search.grid_candidates() && search.search_rim() && search.collect(seeds);
}

/// Trace the section through a seed; true when it closes.
bool trace_from_seed(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceSeed& seed,
    std::vector<std::array<double, 4>>& quad
) {

    const std::array<double, 3> dummy = {0.0, 0.0, 0.0};
    std::array<double, 4> x0 = {seed.u, seed.v, seed.s, seed.t};

    if (ssi_diagnostics::active) {
        ++ssi_diagnostics::active->traces;
        ssi_diagnostics::active->trace_starts.push_back(x0);
    }

    ssi_diagnostics::Timer trace(ssi_diagnostics::Stage::Trace);

    if (!field.correct(
        x0,
        false,
        dummy,
        dummy
    ))
        throw std::runtime_error("Native SSI seed did not produce a resolved section");

    boundary_trace_start(field, seed.graphs, x0);

    if (seed.graphs.empty())
        leave_chart_line(field, x0);

    bool is_loop = false;

    if (!trace_seed(
        field,
        x0,
        quad,
        is_loop
    ))
        throw std::runtime_error("Native SSI seed did not produce a resolved section");

    return is_loop;
}

/// Pieces of the section traced from a seed, split at seams and, where asked for, at creases.
std::vector<QuadPiece> traced_pieces(
    const SurfaceSurfaceField& field,
    const SurfaceSurfaceSeed& seed
) {

    std::vector<std::array<double, 4>> quad;
    const bool is_loop = trace_from_seed(field, seed, quad);
    ssi_diagnostics::Timer densify(ssi_diagnostics::Stage::DensifyAndSeams);
    densify_quad(field, quad);
    drop_repeated_points(field, quad);
    const std::array<double, 4> closure = close_quad(field, quad, is_loop);
    std::vector<std::array<double, 4>> points;
    std::vector<int> cuts;
    split_quad_at_seams(
        field,
        quad,
        points,
        cuts
    );

    if (field.chart_pieces)
        split_quad_at_creases(field, points, cuts);

    return quad_pieces(
        field,
        points,
        cuts,
        is_loop,
        closure
    );
}

/// Arcs over the samples of a piece, proved in two parameters where that carries through.
std::vector<SurfaceSurfaceArc> piece_arcs(
    const SurfaceSurfaceField& field,
    const QuadPiece& piece,
    const std::vector<ImplicitWalk>& walks
) {

    try {
        return continuation_arcs(
            field,
            piece.points,
            piece.loop,
            walks
        );
    } catch (const std::runtime_error&) {
        if (walks.empty())
            throw;
    }

    return continuation_arcs(field, piece.points, piece.loop);
}

/// Fit a piece of the section, prove it and mark the seeds on it; false when it is a point.
bool section_of_piece(
    const SurfaceSurfaceField& field,
    QuadPiece& piece,
    const std::vector<ImplicitWalk>& walks,
    std::vector<SurfaceSurfaceSeed>& seeds,
    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple
) {

    if (piece.points.size() < 2 ||
        !piece_triple(
            field,
            piece.points,
            piece.loop,
            triple
        ))
        return false;

    const std::vector<SurfaceSurfaceArc> arcs = piece_arcs(field, piece, walks);
    FullWalk walked{field, piece, !walks.empty()};
    consume_section_seeds(
        field,
        triple,
        arcs,
        seeds,
        walked
    );

    return true;
}

/// Section triples of two freeform surfaces by seeding, marching and fitting every trace.
std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> marched_section_triples(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance,
    bool chart_pieces,
    bool* boundary_first = nullptr
) {

    ssi_diagnostics::Timer total(ssi_diagnostics::Stage::Total);
    ssi_diagnostics::Timer initialize(ssi_diagnostics::Stage::Initialize);
    SurfaceSurfaceField field(a, b, tolerance);
    field.chart_pieces = chart_pieces;
    initialize.stop();
    std::vector<SurfaceSurfaceSeed> seeds;

    if (boundary_first)
        *boundary_first = boundary_first_seeds(field, seeds);

    if (!boundary_first || !*boundary_first)
        seeds = surface_surface_seeds(field);

    std::vector<ImplicitWalk> walks;

    if (!seeds.empty())
        walks = implicit_walks(field);

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> result;

    for (size_t si = 0; si < seeds.size(); si++) {
        if (seeds[si].used)
            continue;

        std::vector<QuadPiece> pieces = traced_pieces(field, seeds[si]);

        for (QuadPiece& piece : pieces) {
            std::tuple<NurbsCurve, NurbsCurve, NurbsCurve> triple;

            if (section_of_piece(
                field,
                piece,
                walks,
                seeds,
                triple
            ))
                result.push_back(std::move(triple));
        }

        if (!seeds[si].used)
            throw std::runtime_error(
                "Native SSI fitted section does not cover its certified starting seed"
            );
    }

    drop_point_sections(result, tolerance);

    return result;
}

}

/// Pair of cells over a box of joint parameters.
static SeedCellPair box_cells(
    const std::array<double, 4>& lower,
    const std::array<double, 4>& upper
) {

    SeedCellPair pair{};

    for (int k = 0; k < 4; ++k)
        set_cell_range(
            pair,
            k,
            lower[k],
            upper[k]
        );

    return pair;
}

std::string ssi_diagnostics::boundary_point_image_diagnostic(
    const NurbsSurface& a,
    const NurbsSurface& b,
    const std::array<Parameters, 3>& source,
    const std::array<Parameters, 3>& destination,
    const std::array<int, 2>& fixed,
    double tolerance
) {

    const SurfaceSurfaceField field(a, b, tolerance);
    std::array<SurfaceSurfaceGraph, 2> graphs;
    const std::array<bool, 2> covered = {
        seed_cell_covered(
            field,
            box_cells(source[0], source[1]),
            source[2],
            &graphs[0],
            nullptr,
            fixed[0]
        ),
        seed_cell_covered(
            field,
            box_cells(destination[0], destination[1]),
            destination[2],
            &graphs[1],
            nullptr,
            fixed[1]
        )
    };
    const nlohmann::ordered_json result = {
        {"covered", covered},
        {"source_is_point", covered[0] && boundary_graph_is_point(field, graphs[0])},
        {
            "same_boundary_point",
            covered[0] && covered[1] && same_boundary_point(field, graphs[0], graphs[1])
        }
    };

    return result.dump();
}

std::string ssi_diagnostics::loop_seam_diagnostic(
    const NurbsSurface& a,
    const NurbsSurface& b,
    const std::vector<Parameters>& input,
    double tolerance
) {

    const SurfaceSurfaceField field(a, b, tolerance);
    std::vector<Parameters> closed = input;
    const Parameters closure = close_quad(field, closed, true);
    std::vector<Parameters> output;
    std::vector<int> cuts;
    split_quad_at_seams(
        field,
        closed,
        output,
        cuts
    );
    const std::vector<QuadPiece> pieces = quad_pieces(
        field,
        output,
        cuts,
        true,
        closure
    );
    nlohmann::ordered_json result = {
        {"closed_quad", closed},
        {"closure", closure},
        {"output", output},
        {"cuts", cuts},
        {"pieces", nlohmann::ordered_json::array()}
    };

    for (const QuadPiece& piece : pieces)
        result["pieces"].push_back(piece.points);

    return result.dump();
}

std::string ssi_diagnostics::seam_step_diagnostic(
    const NurbsSurface& a,
    const NurbsSurface& b,
    const Parameters& first,
    const Parameters& last,
    double tolerance
) {

    const SurfaceSurfaceField field(a, b, tolerance);
    const std::vector<std::tuple<double, int, double>> descriptors = quad_seam_crossings(
        field,
        first,
        last
    );
    std::vector<Parameters> output;
    std::vector<int> cuts;
    nlohmann::ordered_json proofs = nlohmann::ordered_json::array();
    split_quad_at_seams(
        field,
        {first, last},
        output,
        cuts,
        &proofs
    );

    return nlohmann::ordered_json({
        {"descriptors", descriptors},
        {"output", output},
        {"cuts", cuts},
        {"joint_proofs", proofs}
    }).dump();
}

bool ssi_diagnostics::raw_graph_contains(
    const Parameters& lower,
    const Parameters& upper,
    const Parameters& root_lower,
    const Parameters& root_upper
) {

    SurfaceSurfaceGraph graph;
    graph.lower = lower;
    graph.upper = upper;
    std::array<nurbs_interval::Interval, 4> root;

    for (int k = 0; k < 4; ++k)
        root[k] = nurbs_interval::Interval(root_lower[k], root_upper[k]);

    return graph_contains(graph, root);
}

std::string ssi_diagnostics::seed_chart_diagnostic(
    const NurbsSurface& a,
    const NurbsSurface& b,
    const Parameters& lower,
    const Parameters& upper,
    const Parameters& root,
    double tolerance
) {

    SurfaceSurfaceField field(a, b, tolerance);
    nlohmann::ordered_json charts = nlohmann::ordered_json::array();
    SurfaceSurfaceGraph graph;
    const bool covered = seed_cell_covered(
        field,
        box_cells(lower, upper),
        root,
        &graph,
        &charts
    );
    nlohmann::ordered_json result = {
        {"covered", covered},
        {"root", root},
        {"candidate_lower", lower},
        {"candidate_upper", upper},
        {"charts", charts}
    };

    if (covered) {
        std::array<double, 4> start = root;
        result["boundary_start_proved"] = boundary_trace_start(field, {graph}, start);
        result["boundary_start"] = start;
        std::array<nurbs_interval::Interval, 4> box;
        result["root_box_proved"] = graph_root_box(
            field,
            graph,
            root,
            box
        );
        result["root_box"] = interval_rows(box);
    }

    return result.dump();
}

/// Whether a flat surface is an affine parallelogram that a curved one is cut with by bounds.
static bool parallelogram_plane(const NurbsSurface& planar, const NurbsSurface& other) {

    if (other.is_planar(nullptr, 1e-9))
        return false;

    if (planar.degree(0) != 1 || planar.degree(1) != 1 || planar.cv_count(0) != 2 ||
        planar.cv_count(1) != 2)
        return false;

    const double weight = planar.weight(0, 0);

    return weight > 0.0 && std::isfinite(weight) && planar.weight(0, 1) == weight &&
        planar.weight(1, 0) == weight && planar.weight(1, 1) == weight &&
        planar.is_planar(nullptr, 1e-9) && is_parallelogram_face(planar, face_frame(planar));
}

/// Whether a flat surface is a patch collapsed to a triangle that a curved one is cut with.
static bool triangle_plane(const NurbsSurface& planar, const NurbsSurface& other) {

    if (other.is_planar(nullptr, 1e-9) || !planar.is_planar(nullptr, 1e-9))
        return false;

    NurbsCurve probe(
        3,
        false,
        2,
        2
    );
    NurbsCurve bary;
    probe.m_nurbsknot = {0, 1};
    PatchTriangle triangle;

    return triangle_barycentric_curve(
        planar,
        probe,
        bary,
        triangle
    );
}

/// Exact sections of a surface with the plane of a flat one, where it is an extrusion or ruled.
static std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> exact_plane_sections(
    const NurbsSurface& other,
    const NurbsSurface& planar,
    double tolerance
) {

    std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> exact =
        surface_section::extrusion_plane(other, surface_mid_plane(planar), tolerance);

    if (!exact)
        exact = surface_section::ruling_plane(other, surface_mid_plane(planar), tolerance);

    return exact;
}

/// Parts of exact plane sections inside a flat triangle.
static std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> triangle_sections(
    const NurbsSurface& planar,
    const std::vector<std::pair<NurbsCurve, NurbsCurve>>& sections,
    bool planar_first
) {

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> result;

    for (const std::pair<NurbsCurve, NurbsCurve>& section : sections) {
        std::vector<std::pair<double, double>> ranges;
        triangle_clip_ranges(planar, section.first, ranges);

        for (const std::pair<double, double>& range : ranges) {
            NurbsCurve world = section.first;
            NurbsCurve other_uv = section.second;

            if (!world.trim(range.first, range.second) || !other_uv.trim(range.first, range.second))
                throw std::runtime_error(
                    "Exact extrusion section could not trim shared parameters"
                );

            NurbsCurve plane_uv = triangle_plane_pcurve(planar, world);

            if (!plane_uv.is_valid())
                throw std::runtime_error(
                    "Exact extrusion section has no valid triangle plane parameters"
                );

            result.push_back(ordered_triple(
                std::move(world),
                std::move(plane_uv),
                std::move(other_uv),
                planar_first
            ));
        }
    }

    return result;
}

/// Parameters where a pcurve starts, ends or crosses a domain edge of its surface, sorted.
static std::vector<double> domain_cuts(
    const NurbsSurface& planar,
    const NurbsCurve& track,
    double start,
    double end
) {

    std::vector<double> cuts = {start, end};

    for (int side = 0; side < 4; ++side) {
        const int direction = side / 2;
        const std::pair<double, double> domain = planar.domain(direction);
        const double bound = std::array<double, 2>{domain.first, domain.second}[side % 2];
        Point origin(0, 0, 0);
        Vector normal(0, 0, 0);
        origin[direction] = bound;
        normal[direction] = 1.0;
        double reach = std::max(1.0, std::abs(bound));

        for (int i = 0; i < track.cv_count(); ++i)
            reach = std::max(reach, std::abs(track.get_cv(i)[direction]));

        const double error = 128 * std::numeric_limits<double>::epsilon() * reach;
        const std::vector<double> roots = Intersection::curve_plane(
            track,
            Plane::from_point_normal(origin, normal),
            error
        );
        cuts.insert(cuts.end(), roots.begin(), roots.end());
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    return cuts;
}

/// Parts of exact plane sections inside a flat parallelogram.
static std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> parallelogram_sections(
    const NurbsSurface& planar,
    const std::vector<std::pair<NurbsCurve, NurbsCurve>>& sections,
    bool planar_first
) {

    const UvDomain domain = uv_domain(planar);
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> result;

    for (const std::pair<NurbsCurve, NurbsCurve>& section : sections) {
        const NurbsCurve track = plane_pcurve(planar, section.first);

        if (!track.is_valid())
            throw std::runtime_error(
                "Exact extrusion section has no valid affine plane parameters"
            );

        const std::vector<double> cuts = domain_cuts(
            planar,
            track,
            section.first.domain_start(),
            section.first.domain_end()
        );

        for (size_t i = 1; i < cuts.size(); ++i) {
            const Point uv = track.point_at(std::midpoint(cuts[i - 1], cuts[i]));

            if (uv[0] < domain.u0 || uv[0] > domain.u1 || uv[1] < domain.v0 || uv[1] > domain.v1)
                continue;

            NurbsCurve world = section.first;
            NurbsCurve plane_uv = track;
            NurbsCurve other_uv = section.second;

            if (!world.trim(cuts[i - 1], cuts[i]) || !plane_uv.trim(cuts[i - 1], cuts[i]) ||
                !other_uv.trim(cuts[i - 1], cuts[i]))
                throw std::runtime_error(
                    "Exact extrusion section could not trim shared parameters"
                );

            result.push_back(ordered_triple(
                std::move(world),
                std::move(plane_uv),
                std::move(other_uv),
                planar_first
            ));
        }
    }

    return result;
}

/// Exact section triples of a flat triangle or parallelogram with a curved surface; none otherwise.
static std::optional<std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>> flat_sections(
    const NurbsSurface& planar,
    const NurbsSurface& other,
    bool planar_first,
    double tolerance
) {

    const bool triangle = triangle_plane(planar, other);

    if (!triangle && !parallelogram_plane(planar, other))
        return std::nullopt;

    std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> exact = exact_plane_sections(
        other,
        planar,
        tolerance
    );

    if (!triangle && !exact && (other.is_closed(0) || other.is_closed(1)))
        exact = iso_plane_sections(other, surface_mid_plane(planar), tolerance);

    if (!exact)
        return std::nullopt;

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> result;

    if (triangle)
        result = triangle_sections(planar, *exact, planar_first);
    else
        result = parallelogram_sections(planar, *exact, planar_first);

    drop_point_sections(result, tolerance);

    return result;
}

/// Section of two recognised surfaces, not analytic where a pcurve is not certified.
static AnalyticResult certified_analytic_section(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance
) {
    try {
        return analytic_ssi(a, b, tolerance);
    } catch (const std::runtime_error&) {
        return AnalyticResult();
    }
}

/// Marched sections, seeded in two parameters where that carries through, else in four.
static std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> marched_sections(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance,
    bool chart_pieces
) {

    bool boundary_first = true;

    try {
        return marched_section_triples(
            a,
            b,
            tolerance,
            chart_pieces,
            &boundary_first
        );
    } catch (const std::runtime_error&) {
        if (!boundary_first)
            throw;
    }

    return marched_section_triples(
        a,
        b,
        tolerance,
        chart_pieces
    );
}

/// Section of two surfaces no exact route takes, from a planar one by projection, else marched.
static std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> general_sections(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance,
    bool chart_pieces
) {

    if (a.is_planar(nullptr, 1e-9))
        return planar_section_triples(
            a,
            b,
            true,
            tolerance
        );

    if (b.is_planar(nullptr, 1e-9))
        return planar_section_triples(
            b,
            a,
            false,
            tolerance
        );

    const std::optional<std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>> crossing =
        surface_section::bilinear_crossing(a, b, tolerance);

    if (crossing)
        return *crossing;

    return marched_sections(
        a,
        b,
        tolerance,
        chart_pieces
    );
}

std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> Intersection::surface_surface(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance,
    bool chart_pieces
) {

    if (!a.is_valid() || !b.is_valid())
        return {};

    if (tolerance <= 0.0)
        tolerance = 1e-12;

    std::optional<std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>> flat = flat_sections(
        a,
        b,
        true,
        tolerance
    );

    if (!flat)
        flat = flat_sections(
            b,
            a,
            false,
            tolerance
        );

    if (flat)
        return *flat;

    AnalyticResult analytic = certified_analytic_section(a, b, tolerance);

    if (analytic.status != AnalyticResult::NOT_ANALYTIC) {
        drop_point_sections(analytic.triples, tolerance);

        return analytic.triples;
    }

    return general_sections(
        a,
        b,
        tolerance,
        chart_pieces
    );
}

namespace {

/// Distance from a pcurve's lifted point to the cutter's rectangle or boundary polygon.
class CutterGap {
public:
    const NurbsSurface& target; // Surface the pcurve lives on.
    const NurbsCurve& pc; // Pcurve on the target.
    const NurbsSurface& cutter; // Cutting surface.
    Point q00; // Cutter corner at (u0, v0).
    Vector eu; // Cutter edge to (u1, v0).
    Vector ev; // Cutter edge to (u0, v1).
    double eu2; // Squared length of eu.
    double ev2; // Squared length of ev.
    bool rectangle; // Whether the cutter is a 2 x 2 rectangle.
    Plane frame; // Plane of the boundary polygon.
    Polyline outline; // Boundary polygon in the frame, empty without area.

    /// Corner frame and boundary polygon of the cutter.
    CutterGap(const NurbsSurface& target_, const NurbsCurve& pc_, const NurbsSurface& cutter_);

    /// Distance to the cutter at pcurve parameter t.
    double gap(double t) const;

    /// Distance from p3 to the rectangle spanned by eu and ev.
    double rectangle_gap(const Point& p3) const;

    /// Distance from p3 to the region inside the boundary polygon.
    double outline_gap(const Point& p3) const;
};

CutterGap::CutterGap(
    const NurbsSurface& target_,
    const NurbsCurve& pc_,
    const NurbsSurface& cutter_
)
    : target(target_),
    pc(pc_),
    cutter(cutter_) {

    const std::pair<double, double> cu = cutter.domain(0);
    const std::pair<double, double> cv = cutter.domain(1);
    q00 = cutter.point_at(cu.first, cv.first);
    Point q10 = cutter.point_at(cu.second, cv.first);
    Point q01 = cutter.point_at(cu.first, cv.second);
    const Point q11 = cutter.point_at(cu.second, cv.second);
    eu = Vector(q10[0] - q00[0], q10[1] - q00[1], q10[2] - q00[2]);
    ev = Vector(q01[0] - q00[0], q01[1] - q00[1], q01[2] - q00[2]);
    eu2 = eu[0] * eu[0] + eu[1] * eu[1] + eu[2] * eu[2];
    ev2 = ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2];
    const bool square = std::abs(eu.dot(ev)) <= 1e-9 * std::sqrt(eu2 * ev2);
    const bool parallelogram = q11.distance(q00 + eu + ev) <= 1e-9 * std::sqrt(eu2 + ev2);
    const bool bilinear = cutter.cv_count(0) == 2 && cutter.cv_count(1) == 2;
    rectangle = eu2 > 1e-28 && ev2 > 1e-28 && bilinear && square && parallelogram;

    if (!rectangle)
        outline = boundary_outline(cutter, frame);
}

double CutterGap::gap(double t) const {

    Point uv = evaluate_valid_curve(pc, t);
    Point p3 = target.point_at(uv[0], uv[1]);

    if (rectangle)
        return rectangle_gap(p3);

    if (outline.point_count() == 0)
        return std::get<2>(Closest::surface_point(
            cutter,
            p3,
            0.0,
            0.0,
            0.0,
            0.0
        ));

    return outline_gap(p3);
}

double CutterGap::rectangle_gap(const Point& p3) const {

    double dx = p3[0] - q00[0];
    double dy = p3[1] - q00[1];
    double dz = p3[2] - q00[2];
    double a = (dx * eu[0] + dy * eu[1] + dz * eu[2]) / eu2;
    double b = (dx * ev[0] + dy * ev[1] + dz * ev[2]) / ev2;
    a = std::min(std::max(a, 0.0), 1.0);
    b = std::min(std::max(b, 0.0), 1.0);
    double cx = q00[0] + a * eu[0] + b * ev[0];
    double cy = q00[1] + a * eu[1] + b * ev[1];
    double cz = q00[2] + a * eu[2] + b * ev[2];

    return std::sqrt(
        (p3[0] - cx) * (p3[0] - cx) + (p3[1] - cy) * (p3[1] - cy) + (p3[2] - cz) * (p3[2] - cz)
    );
}

double CutterGap::outline_gap(const Point& p3) const {

    const Vector d = p3 - frame.origin();
    const Point p(d.dot(frame.x_axis()), d.dot(frame.y_axis()), d.dot(frame.z_axis()));

    if (outline.point_in_polygon_2d(p))
        return std::abs(p[2]);

    const size_t n = outline.point_count();
    double d2 = std::numeric_limits<double>::max();

    for (size_t i = 0; i < n; ++i) {
        const Point a = outline[i];
        const Point b = outline[(i + 1) % n];
        const double ex = b[0] - a[0];
        const double ey = b[1] - a[1];
        const double len2 = ex * ex + ey * ey;
        double s = 0.0;

        if (len2 > 0.0)
            s = std::clamp(((p[0] - a[0]) * ex + (p[1] - a[1]) * ey) / len2, 0.0, 1.0);

        const double dx = p[0] - a[0] - s * ex;
        const double dy = p[1] - a[1] - s * ey;
        d2 = std::min(d2, dx * dx + dy * dy);
    }

    return std::sqrt(d2 + p[2] * p[2]);
}

/// Footprint edge between an inside and an outside parameter, by 24 bisections.
double refine_footprint_edge(
    const CutterGap& g,
    double t_in,
    double t_out,
    double edge_tol
) {

    double a = t_in;
    double b = t_out;

    for (int k = 0; k < 24; ++k) {
        double tm = (a + b) * 0.5;

        if (g.gap(tm) < edge_tol)
            a = tm;
        else
            b = tm;
    }

    return b;
}

/// End of a flagged run at sample i, bisected towards the unflagged sample a step beyond.
double footprint_end(
    const CutterGap& g,
    const std::vector<std::pair<double, bool>>& flags,
    int i,
    int step,
    double edge_tol
) {

    const int beyond = i + step;

    if (beyond < 0 || beyond >= static_cast<int>(flags.size()))
        return flags[i].first;

    return refine_footprint_edge(
        g,
        flags[i].first,
        flags[beyond].first,
        edge_tol
    );
}

/// Parameter spans of the pcurve inside the footprint from n + 1 samples, ends bisected.
std::vector<std::pair<double, double>> footprint_spans(
    const CutterGap& g,
    int n,
    double on_tol,
    double edge_tol
) {

    const std::pair<double, double> dc = g.pc.domain();
    const double d0 = dc.first;
    const double d1 = dc.second;
    std::vector<std::pair<double, bool>> flags;
    flags.reserve(n + 1);

    for (int i = 0; i <= n; ++i) {
        const double t = d0 + (d1 - d0) * i / n;
        flags.emplace_back(t, g.gap(t) < on_tol);
    }

    std::vector<std::pair<double, double>> spans;

    for (int i = 0; i <= n; ++i) {
        if (!flags[i].second)
            continue;

        int j = i;

        while (j + 1 <= n && flags[j + 1].second)
            ++j;

        const double ta = footprint_end(
            g,
            flags,
            i,
            -1,
            edge_tol
        );
        const double tb = footprint_end(
            g,
            flags,
            j,
            1,
            edge_tol
        );

        if (tb - ta > (d1 - d0) * 1e-6)
            spans.push_back({ta, tb});

        i = j;
    }

    return spans;
}

/// Join the first and last spans of a closed pcurve across its start into one polyline piece.
void join_wrapped_spans(
    const NurbsCurve& pc,
    int n,
    std::vector<std::pair<double, double>>& spans,
    std::vector<NurbsCurve>& pieces
) {

    const std::pair<double, double> dc = pc.domain();
    const double d0 = dc.first;
    const double d1 = dc.second;
    bool pc_closed = pc.point_at(d0).distance(pc.point_at(d1)) < 1e-9;

    if (!pc_closed || spans.size() < 2 || spans.front().first > d0 + (d1 - d0) * 1e-9 ||
        spans.back().second < d1 - (d1 - d0) * 1e-9)
        return;

    double ta = spans.back().first;
    double tb = spans.front().second;
    spans.pop_back();
    spans.erase(spans.begin());
    int m2 = std::max(32, n / 2);
    std::vector<Point> pts;
    double len1 = d1 - ta;
    double len2 = tb - d0;
    double tot = len1 + len2;

    for (int k2 = 0; k2 <= m2; ++k2) {
        double f = tot * k2 / m2;
        double t;

        if (f < len1)
            t = ta + f;
        else
            t = d0 + (f - len1);

        pts.push_back(pc.point_at(std::min(t, d1)));
    }

    NurbsCurve joined = NurbsCurve::create(false, 1, pts);

    if (joined.is_valid())
        pieces.push_back(joined);
}

/// Keep the pcurve sub-segments whose lifted 3D point lies inside the cutter footprint.
std::vector<NurbsCurve> clip_pcurve_to_cutter(
    const NurbsSurface& target,
    const NurbsCurve& pc,
    const NurbsSurface& cutter
) {

    const CutterGap g(target, pc, cutter);
    const std::pair<double, double> cu = cutter.domain(0);
    const std::pair<double, double> cv = cutter.domain(1);
    const double corner_diag = g.q00.distance(cutter.point_at(cu.second, cv.second));
    const int n = std::max(pc.cv_count() * 4, 16);
    std::vector<std::pair<double, double>> spans = footprint_spans(
        g,
        n,
        std::max(1e-6, corner_diag * 2e-3),
        std::max(1e-6, corner_diag * 2e-4)
    );
    std::vector<NurbsCurve> pieces;
    join_wrapped_spans(
        pc,
        n,
        spans,
        pieces
    );

    for (std::pair<double, double>& sp : spans) {
        NurbsCurve piece = pc;

        if (piece.trim(sp.first, sp.second) && piece.is_valid())
            pieces.push_back(piece);
    }

    return pieces;
}

/// Whether a pcurve keeps to its world curve within the tolerance over the same domain.
bool matching_pcurve(
    const NurbsSurface& surface,
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    double tolerance
) {

    if (!pcurve.is_valid() || pcurve.domain() != world.domain())
        return false;

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    for (int i = 0; i < pcurve.cv_count(); ++i) {
        const Point p = pcurve.get_cv(i);

        if (p[0] < u.first - 1e-12 || p[0] > u.second + 1e-12 || p[1] < v.first - 1e-12 ||
            p[1] > v.second + 1e-12)
            return false;
    }

    for (double parameter : pcurve.get_span_vector()) {
        const Point uv = evaluate_valid_curve(pcurve, parameter);

        if (surface.point_at(uv[0], uv[1]).distance(evaluate_valid_curve(world, parameter)) >
            tolerance)
            return false;
    }

    return true;
}

/// Keep a matching traced pcurve before attempting a separate pullback.
std::vector<NurbsCurve> target_pcurves(
    const NurbsSurface& target,
    const RecogSurface& rt,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& tr,
    double tolerance
) {

    const NurbsCurve& c3d = std::get<0>(tr);
    const NurbsCurve& pa_tr = std::get<1>(tr);
    NurbsCurve pa_an = analytic_pcurve(target, rt, c3d);

    if (pa_an.is_valid())
        return {pa_an};

    if (matching_pcurve(
        target,
        c3d,
        pa_tr,
        tolerance
    ))
        return {pa_tr};

    if (rt.kind == RecogSurface::NONE || rt.kind == RecogSurface::PLANE) {
        if (pa_tr.is_valid())
            return {pa_tr};

        return Closest::surface_curve(
            target,
            c3d,
            0.0,
            0.0,
            tolerance
        );
    }

    std::vector<NurbsCurve> pcs = run_curves(analytic_pullback(
        target,
        rt,
        c3d,
        tolerance
    ));

    if (pcs.empty())
        pcs = Closest::surface_curve(
            target,
            c3d,
            0.0,
            0.0,
            tolerance
        );

    if (pcs.empty())
        pcs.push_back(pa_tr);

    return pcs;
}

}

std::vector<NurbsCurve> Intersection::cut_curves_on_surface(
    const NurbsSurface& target,
    const NurbsSurface& cutter,
    double tolerance
) {

    std::vector<NurbsCurve> out;
    bool cutter_planar = cutter.is_planar(nullptr, 1e-6);
    RecogSurface rt = recognize_surface(target, tolerance);

    for (std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& tr :
        surface_surface(target, cutter, tolerance)) {
        for (const NurbsCurve& pc : target_pcurves(
            target,
            rt,
            tr,
            tolerance
        )) {
            if (!cutter_planar) {
                out.push_back(pc);
                continue;
            }

            std::vector<NurbsCurve> clipped = clip_pcurve_to_cutter(target, pc, cutter);
            out.insert(out.end(), clipped.begin(), clipped.end());
        }
    }

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Polylines and plane sets
// ═══════════════════════════════════════════════════════════════════════════
/// Whether two vectors are parallel within angle_tol.
static bool vectors_nearly_parallel(const Vector& v0, const Vector& v1, double angle_tol) {

    double m0 = v0.magnitude();
    double m1 = v1.magnitude();

    if (m0 < 1e-12 || m1 < 1e-12)
        return false;

    double cos_angle = std::fabs(v0.dot(v1) / (m0 * m1));

    return cos_angle >= std::cos(angle_tol);
}

bool Intersection::plane_plane_plane_check(
    const Plane& p0,
    const Plane& p1,
    const Plane& p2,
    double angle_tol,
    Point& output
) {

    if (vectors_nearly_parallel(p0.z_axis(), p1.z_axis(), angle_tol))
        return false;

    if (vectors_nearly_parallel(p0.z_axis(), p2.z_axis(), angle_tol))
        return false;

    if (vectors_nearly_parallel(p1.z_axis(), p2.z_axis(), angle_tol))
        return false;

    return plane_plane_plane(
        p0,
        p1,
        p2,
        output
    );
}

double Intersection::remap(
    double val,
    double from1,
    double to1,
    double from2,
    double to2
) {

    double span = to1 - from1;

    if (std::fabs(span) < 1e-12)
        return from2;

    double t = (val - from1) / span;

    return from2 + t * (to2 - from2);
}

bool Intersection::closest_point_on_segment(
    const Point& pt,
    const Line& seg,
    Point& output,
    double& t
) {

    Point start = seg.start();
    Point end = seg.end();
    double dx = end[0] - start[0];
    double dy = end[1] - start[1];
    double dz = end[2] - start[2];
    double len_sq = dx * dx + dy * dy + dz * dz;

    if (len_sq < 1e-20) {
        output = start;
        t = 0.0;

        return true;
    }

    double vx = pt[0] - start[0];
    double vy = pt[1] - start[1];
    double vz = pt[2] - start[2];
    t = clamp_unit((vx * dx + vy * dy + vz * dz) / len_sq);
    output = Point(start[0] + t * dx, start[1] + t * dy, start[2] + t * dz);

    return true;
}

bool Intersection::plane_4planes(
    const Plane& main_plane,
    const std::array<Plane, 4>& planes,
    Polyline& output
) {

    Point p0;
    Point p1;
    Point p2;
    Point p3;

    if (!plane_plane_plane_check(
        planes[0],
        planes[1],
        main_plane,
        0.1,
        p0
    ))
        return false;

    if (!plane_plane_plane_check(
        planes[1],
        planes[2],
        main_plane,
        0.1,
        p1
    ))
        return false;

    if (!plane_plane_plane_check(
        planes[2],
        planes[3],
        main_plane,
        0.1,
        p2
    ))
        return false;

    if (!plane_plane_plane_check(
        planes[3],
        planes[0],
        main_plane,
        0.1,
        p3
    ))
        return false;

    output = Polyline(
        std::vector<Point>{
            p0,
            p1,
            p2,
            p3,
            p0,
        }
    );

    return true;
}

bool Intersection::plane_4planes_open(
    const Plane& main_plane,
    const std::array<Plane, 4>& planes,
    Polyline& output
) {

    std::vector<Point> corners;

    for (size_t i = 0; i < 4; i++) {
        Line edge;

        if (!plane_plane_to_line_canonical(planes[i], planes[(i + 1) % 4], edge))
            return false;

        Point corner;

        if (!line_plane(
            edge,
            main_plane,
            corner,
            false
        ))
            return false;

        corners.push_back(corner);
    }

    output = Polyline(corners);

    return true;
}

bool Intersection::plane_4lines(
    const Plane& plane,
    const Line& l0,
    const Line& l1,
    const Line& l2,
    const Line& l3,
    Polyline& output
) {

    Point p0;
    Point p1;
    Point p2;
    Point p3;

    if (!line_plane(
        l0,
        plane,
        p0,
        false
    ))
        return false;

    if (!line_plane(
        l1,
        plane,
        p1,
        false
    ))
        return false;

    if (!line_plane(
        l2,
        plane,
        p2,
        false
    ))
        return false;

    if (!line_plane(
        l3,
        plane,
        p3,
        false
    ))
        return false;

    output = Polyline(
        std::vector<Point>{
            p0,
            p1,
            p2,
            p3,
            p0,
        }
    );

    return true;
}

bool Intersection::line_two_planes(
    const Line& line,
    const Plane& plane0,
    const Plane& plane1,
    Line& output
) {

    Point q0;
    Point q1;

    if (!line_plane(
        line,
        plane0,
        q0,
        true
    ))
        return false;

    if (!line_plane(
        line,
        plane1,
        q1,
        true
    ))
        return false;

    output = Line(
        q0[0],
        q0[1],
        q0[2],
        q1[0],
        q1[1],
        q1[2]
    );

    return true;
}

/// Where edge i meets a plane its ends have values to, its end only on the last open edge.
static bool polyline_edge_hit(
    const Polyline& polyline,
    const Plane& plane,
    size_t i,
    const std::array<double, 2>& values,
    Point& hit
) {

    const Point a = polyline.get_point(i);
    const Point b = polyline.get_point(i + 1);
    const bool a_on = std::fabs(values[0]) < 1e-12;
    const bool b_on = std::fabs(values[1]) < 1e-12;

    if (a_on && b_on)
        return false;

    if (a_on) {
        hit = a;

        return true;
    }

    if (!b_on)
        return Intersection::line_plane(
            Line(
                a[0],
                a[1],
                a[2],
                b[0],
                b[1],
                b[2]
            ),
            plane,
            hit,
            true
        );

    if (i + 2 != polyline.point_count())
        return false;

    const Point front = polyline.get_point(0);
    hit = b;

    return !(
        std::fabs(b[0] - front[0]) < 1e-12 && std::fabs(b[1] - front[1]) < 1e-12 &&
            std::fabs(b[2] - front[2]) < 1e-12
    );
}

bool Intersection::polyline_plane(
    const Polyline& polyline,
    const Plane& plane,
    std::vector<Point>& points,
    std::vector<int>& edge_ids
) {

    const size_t n = polyline.point_count();

    if (n < 2)
        return false;

    for (size_t i = 0; i < n - 1; i++) {
        const double start = plane_value_at(plane, polyline.get_point(i));
        const double end = plane_value_at(plane, polyline.get_point(i + 1));
        Point hit;

        if (!polyline_edge_hit(
            polyline,
            plane,
            i,
            {start, end},
            hit
        ))
            continue;

        points.push_back(hit);
        edge_ids.push_back(static_cast<int>(i));
    }

    return !points.empty();
}

bool Intersection::line_line_3d(const Line& cutter, const Line& seg, Point& output) {

    double t0;
    double t1;

    if (!line_line_parameters(
        cutter,
        seg,
        t0,
        t1,
        0.0,
        false,
        false
    ))
        return false;

    output = cutter.point_at(t0);

    return true;
}

bool Intersection::scale_vector_to_distance_of_2planes(
    const Vector& direction,
    const Plane& plane0,
    const Plane& plane1,
    Vector& output
) {

    if (direction.magnitude() < 1e-12)
        return false;

    Line ray(
        0.0,
        0.0,
        0.0,
        direction[0],
        direction[1],
        direction[2]
    );
    Point q0;
    Point q1;

    if (!line_plane(
        ray,
        plane0,
        q0,
        false
    ) ||
        !line_plane(
            ray,
            plane1,
            q1,
            false
        ))
        return false;

    output = q1 - q0;
    Vector n1 = plane1.z_axis();
    double n1_mag = n1.magnitude();

    if (n1_mag < 1e-12)
        return false;

    Point o0 = plane0.origin();
    double d = ((o0[0] - plane1.origin()[0]) * n1[0] + (o0[1] - plane1.origin()[1]) * n1[1] +
        (o0[2] - plane1.origin()[2]) * n1[2]) /
        n1_mag;

    double dist_ortho_sq = d * d;

    if (dist_ortho_sq < 1e-12)
        return false;

    double dist_sq = output.dot(output);

    if (dist_sq / dist_ortho_sq >= 10.0)
        return false;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Plane 2D helpers
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Project a point into plane coordinates.
std::array<double, 2> plane_to_2d(
    const Point& p,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {

    const Vector d = p - origin;

    return {d.dot(xax), d.dot(yax)};
}

/// Lift plane coordinates back to a point.
Point plane_to_3d(
    const std::array<double, 2>& p,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {
    return origin + xax * p[0] + yax * p[1];
}

/// Squared distance of two 2D points.
double distance_sq_2d(const std::array<double, 2>& a, const std::array<double, 2>& b) {

    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];

    return dx * dx + dy * dy;
}

/// Signed area of a 2D ring, positive when counter-clockwise.
double signed_area_2d(const std::vector<std::array<double, 2>>& ring) {

    double area = 0.0;
    const size_t n = ring.size();

    for (size_t i = 0; i < n; i++)
        area += ring[i][0] * ring[(i + 1) % n][1] - ring[(i + 1) % n][0] * ring[i][1];

    return area;
}

/// Project a polyline into plane coordinates.
std::vector<std::array<double, 2>> polyline_to_2d(
    const Polyline& polyline,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {

    std::vector<std::array<double, 2>> ring;
    ring.reserve(polyline.point_count());

    for (size_t i = 0; i < polyline.point_count(); i++)
        ring.push_back(plane_to_2d(
            polyline.get_point(i),
            origin,
            xax,
            yax
        ));

    if (ring.size() > 1 && distance_sq_2d(ring.front(), ring.back()) < 1e-12)
        ring.pop_back();

    return ring;
}

/// Lift a 2D ring back to a polyline.
Polyline polyline_to_3d(
    const std::vector<std::array<double, 2>>& ring,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {

    std::vector<Point> pts;
    pts.reserve(ring.size() + 1);

    for (const std::array<double, 2>& p : ring)
        pts.push_back(plane_to_3d(
            p,
            origin,
            xax,
            yax
        ));

    pts.push_back(pts.front());

    return Polyline(pts);
}

/// Even-odd point in polygon test.
bool point_in_polygon_2d(
    const std::vector<std::array<double, 2>>& ring,
    const std::array<double, 2>& p
) {

    int wn = 0;
    const size_t n = ring.size();

    for (size_t i = 0; i < n; i++) {
        const std::array<double, 2>& a = ring[i];
        const std::array<double, 2>& b = ring[(i + 1) % n];
        const double e = (b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1]);

        if (a[1] <= p[1] && b[1] > p[1] && e > 0.0)
            wn++;
        else if (a[1] > p[1] && b[1] <= p[1] && e < 0.0)
            wn--;
    }

    return wn != 0;
}

/// Segment-segment crossing with parameters on both.
bool seg_seg_2d(
    const std::array<double, 2>& s0,
    const std::array<double, 2>& s1,
    const std::array<double, 2>& e0,
    const std::array<double, 2>& e1,
    double& t_s,
    double& t_e
) {

    const double sx = s1[0] - s0[0];
    const double sy = s1[1] - s0[1];
    const double ex = e1[0] - e0[0];
    const double ey = e1[1] - e0[1];
    const double denom = sx * ey - sy * ex;

    if (std::abs(denom) < 1e-20)
        return false;

    const double dx = e0[0] - s0[0];
    const double dy = e0[1] - s0[1];
    t_s = (dx * ey - dy * ex) / denom;
    t_e = (dx * sy - dy * sx) / denom;

    return true;
}

/// Overlap range of two collinear segments on the first.
bool collinear_overlap_2d(
    const std::array<double, 2>& s0,
    const std::array<double, 2>& s1,
    const std::array<double, 2>& e0,
    const std::array<double, 2>& e1,
    double& t_enter,
    double& t_exit
) {

    const double sx = s1[0] - s0[0];
    const double sy = s1[1] - s0[1];
    const double ex = e1[0] - e0[0];
    const double ey = e1[1] - e0[1];
    const double sl2 = sx * sx + sy * sy;
    const double el2 = ex * ex + ey * ey;

    if (sl2 < 1e-20 || el2 < 1e-20)
        return false;

    if (std::abs((sx * ey - sy * ex) / std::sqrt(sl2 * el2)) > 1e-4)
        return false;

    const double apx = s0[0] - e0[0];
    const double apy = s0[1] - e0[1];

    if (std::abs((apx * ey - apy * ex) / std::sqrt(el2)) > 1e-3)
        return false;

    const double ts0 = (apx * ex + apy * ey) / el2;
    const double ts1 = ((s1[0] - e0[0]) * ex + (s1[1] - e0[1]) * ey) / el2;
    const double ov_min = std::max(0.0, std::min(ts0, ts1));
    const double ov_max = std::min(1.0, std::max(ts0, ts1));

    if (ov_max - ov_min < 1e-9)
        return false;

    const double tsr = ts1 - ts0;

    if (std::abs(tsr) < 1e-20)
        return false;

    t_enter = std::max(0.0, std::min((ov_min - ts0) / tsr, (ov_max - ts0) / tsr));
    t_exit = std::min(1.0, std::max((ov_min - ts0) / tsr, (ov_max - ts0) / tsr));

    return (t_exit - t_enter) > 1e-9;
}

/// Parameter of the closest point on segment ab to p.
double closest_param_2d(
    const std::array<double, 2>& p,
    const std::array<double, 2>& a,
    const std::array<double, 2>& b
) {

    const double abx = b[0] - a[0];
    const double aby = b[1] - a[1];
    const double l2 = abx * abx + aby * aby;

    if (l2 < 1e-20)
        return 0.0;

    const double t = ((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2;

    return std::max(0.0, std::min(1.0, t));
}

/// Squared distance from p to segment ab.
double distance_sq_seg_2d(
    const std::array<double, 2>& p,
    const std::array<double, 2>& a,
    const std::array<double, 2>& b
) {

    const double t = closest_param_2d(p, a, b);
    const std::array<double, 2> q{a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])};

    return distance_sq_2d(p, q);
}

/// Parameters along one joint segment where it crosses or overlaps the plate edges.
std::vector<double> segment_plate_parameters_2d(
    const std::vector<std::array<double, 2>>& plate,
    const std::array<double, 2>& p0,
    const std::array<double, 2>& p1,
    std::vector<std::pair<double, double>>& coll_ranges
) {

    const double EPS = 1e-9;
    std::vector<double> ts;
    ts.push_back(0.0);

    for (size_t i = 0; i < plate.size(); i++) {
        const std::array<double, 2>& a = plate[i];
        const std::array<double, 2>& b = plate[(i + 1) % plate.size()];
        double t_s;
        double t_e;

        if (seg_seg_2d(
            p0,
            p1,
            a,
            b,
            t_s,
            t_e
        ) &&
            t_s > EPS && t_s < 1.0 - EPS && t_e >= -EPS && t_e <= 1.0 + EPS)
            ts.push_back(t_s);

        double t_in;
        double t_out;

        if (!collinear_overlap_2d(
            p0,
            p1,
            a,
            b,
            t_in,
            t_out
        ))
            continue;

        coll_ranges.emplace_back(t_in, t_out);

        if (t_in > EPS && t_in < 1.0 - EPS)
            ts.push_back(t_in);

        if (t_out > EPS && t_out < 1.0 - EPS)
            ts.push_back(t_out);
    }

    ts.push_back(1.0);
    std::sort(ts.begin(), ts.end());
    std::vector<double> unique;

    for (const double t : ts)
        if (unique.empty() || std::abs(t - unique.back()) >= EPS)
            unique.push_back(t);

    return unique;
}

/// Whether t falls in any of the ranges.
bool in_ranges_2d(const std::vector<std::pair<double, double>>& ranges, double t) {

    for (const std::pair<double, double>& r : ranges)
        if (t >= r.first - 1e-9 && t <= r.second + 1e-9)
            return true;

    return false;
}

/// Point at a fraction of a flat segment.
std::array<double, 2> point_along_2d(
    const std::array<double, 2>& p0,
    const std::array<double, 2>& p1,
    double t
) {
    return {p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t};
}

/// Append the pieces of one path segment inside the plate.
void clip_segment_2d(
    const std::vector<std::array<double, 2>>& plate,
    const std::array<double, 2>& p0,
    const std::array<double, 2>& p1,
    std::vector<std::vector<std::array<double, 2>>>& pieces
) {

    std::vector<std::pair<double, double>> coll_ranges;
    const std::vector<double> ts = segment_plate_parameters_2d(
        plate,
        p0,
        p1,
        coll_ranges
    );
    std::vector<std::array<double, 2>> current;

    for (size_t i = 0; i + 1 < ts.size(); i++) {
        const double t_mid = 0.5 * (ts[i] + ts[i + 1]);
        const bool include = point_in_polygon_2d(plate, point_along_2d(p0, p1, t_mid)) ||
            in_ranges_2d(coll_ranges, t_mid);
        const std::array<double, 2> start = point_along_2d(p0, p1, ts[i]);

        if (!current.empty() && (!include || distance_sq_2d(current.back(), start) >= 1e-18)) {
            pieces.push_back(std::move(current));
            current.clear();
        }

        if (!include)
            continue;

        if (current.empty())
            current.push_back(start);

        current.push_back(point_along_2d(p0, p1, ts[i + 1]));
    }

    if (!current.empty())
        pieces.push_back(std::move(current));
}

/// Sub-segments of the open joint path inside the plate, as separate pieces.
std::vector<std::vector<std::array<double, 2>>> clip_open_path_2d(
    const std::vector<std::array<double, 2>>& plate,
    const std::vector<std::array<double, 2>>& joint
) {

    std::vector<std::vector<std::array<double, 2>>> pieces;

    for (size_t s = 0; s + 1 < joint.size(); s++)
        clip_segment_2d(
            plate,
            joint[s],
            joint[s + 1],
            pieces
        );

    return pieces;
}

/// Chains clipped pieces end to end into one path.
std::vector<std::array<double, 2>> chain_pieces_2d(
    const std::vector<std::vector<std::array<double, 2>>>& pieces
) {

    const double DISTANCE_SQ = 0.01;
    std::vector<std::array<double, 2>> chain;

    for (const std::vector<std::array<double, 2>>& piece : pieces) {
        if (piece.size() <= 1)
            continue;

        if (chain.empty()) {
            chain = piece;
            continue;
        }

        std::vector<std::array<double, 2>> pts = piece;

        if (distance_sq_2d(chain.back(), pts.front()) > DISTANCE_SQ &&
            distance_sq_2d(chain.back(), pts.back()) > DISTANCE_SQ)
            std::reverse(chain.begin(), chain.end());

        if (distance_sq_2d(chain.back(), pts.front()) > distance_sq_2d(chain.back(), pts.back()))
            std::reverse(pts.begin(), pts.end());

        for (size_t j = 1; j < pts.size(); j++)
            chain.push_back(pts[j]);
    }

    return chain;
}

/// Plate edge parameters of the chain ends, or -1 when an end is off the plate.
void chain_plate_parameters_2d(
    const std::vector<std::array<double, 2>>& plate,
    const std::vector<std::array<double, 2>>& chain,
    double& t0,
    double& t1
) {

    t0 = -1.0;
    t1 = -1.0;

    for (size_t i = 0; i < plate.size(); i++) {
        const std::array<double, 2>& a = plate[i];
        const std::array<double, 2>& b = plate[(i + 1) % plate.size()];

        if (distance_sq_seg_2d(chain.front(), a, b) < 1.0)
            t0 = (double)i + closest_param_2d(chain.front(), a, b);

        if (distance_sq_seg_2d(chain.back(), a, b) < 1.0)
            t1 = (double)i + closest_param_2d(chain.back(), a, b);

        if (t0 >= 0.0 && t1 >= 0.0)
            return;
    }
}

/// Miter offset of a closed 2D ring by delta along the edge normals.
std::vector<std::array<double, 2>> offset_ring_2d(
    const std::vector<std::array<double, 2>>& ring,
    double delta,
    bool concave_notch
) {

    const size_t n = ring.size();
    std::vector<std::array<double, 2>> normals;
    normals.reserve(n);

    for (size_t i = 0; i < n; i++) {
        const double ex = ring[(i + 1) % n][0] - ring[i][0];
        const double ey = ring[(i + 1) % n][1] - ring[i][1];
        const double len = std::sqrt(ex * ex + ey * ey);

        if (len < 1e-12)
            normals.push_back({0.0, 0.0});
        else
            normals.push_back({ey / len, -ex / len});
    }

    std::vector<std::array<double, 2>> out;
    out.reserve(n * 3);

    for (size_t i = 0; i < n; i++) {
        const std::array<double, 2>& np = normals[(i + n - 1) % n];
        const std::array<double, 2>& nn = normals[i];
        const std::array<double, 2>& p = ring[i];
        const double cos_a = np[0] * nn[0] + np[1] * nn[1];
        const double sin_a = np[0] * nn[1] - np[1] * nn[0];
        const double denom = 1.0 + cos_a;

        if (cos_a > -0.999 && sin_a * delta < 0.0 && concave_notch) {
            out.push_back({p[0] + np[0] * delta, p[1] + np[1] * delta});
            out.push_back(p);
            out.push_back({p[0] + nn[0] * delta, p[1] + nn[1] * delta});
        } else if (std::abs(denom) < 1e-9) {
            const double bx = np[0] + nn[0];
            const double by = np[1] + nn[1];
            const double bl = std::sqrt(bx * bx + by * by);

            if (bl < 1e-12)
                out.push_back({p[0] + nn[0] * delta, p[1] + nn[1] * delta});
            else
                out.push_back({p[0] + (bx / bl) * delta, p[1] + (by / bl) * delta});
        } else {
            const double k = delta / denom;
            out.push_back({p[0] + (np[0] + nn[0]) * k, p[1] + (np[1] + nn[1]) * k});
        }
    }

    return out;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Polyline booleans
// ═══════════════════════════════════════════════════════════════════════════
std::vector<Polyline> Intersection::polyline_boolean(
    const Polyline& a,
    const Polyline& b,
    int clip_type
) {
    return BooleanPolyline::compute(a, b, clip_type);
}

bool Intersection::offset_in_3d(Polyline& polyline, const Plane& plane, double offset) {

    if (polyline.point_count() < 3)
        return false;

    const Point origin = polyline.get_point(0);
    const Vector xax = plane.base1();
    const Vector yax = plane.base2();
    const std::vector<std::array<double, 2>> ring = polyline_to_2d(
        polyline,
        origin,
        xax,
        yax
    );

    if (ring.size() < 3)
        return false;

    double delta;

    if (signed_area_2d(ring) < 0.0)
        delta = -offset;
    else
        delta = offset;

    std::vector<std::array<double, 2>> out = offset_ring_2d(ring, delta, offset > 0.0);

    if (out.size() < 3)
        return false;

    if (std::abs(signed_area_2d(out)) * 0.5 < 0.0001)
        return false;

    size_t cp = 0;

    for (size_t i = 1; i < out.size(); i++)
        if (distance_sq_2d(out[i], ring[0]) < distance_sq_2d(out[cp], ring[0]))
            cp = i;

    std::rotate(out.begin(), out.begin() + cp, out.end());
    polyline = polyline_to_3d(
        out,
        origin,
        xax,
        yax
    );

    return true;
}

/// Boolean of two flat polylines: 0 intersect, 1 union, 2 difference, 3 xor; empty on failure.
static std::vector<Polyline> polyline_boolean_2d(
    const Polyline& a2d,
    const Polyline& b2d,
    int intersection_type
) {

    if (intersection_type >= 0 && intersection_type <= 2)
        return BooleanPolyline::compute(a2d, b2d, intersection_type);

    if (intersection_type != 3)
        return {};

    const std::vector<Polyline> u = BooleanPolyline::compute(a2d, b2d, 1);
    const std::vector<Polyline> inter = BooleanPolyline::compute(a2d, b2d, 0);

    if (u.empty())
        return {};

    if (inter.empty())
        return u;

    return BooleanPolyline::compute(u[0], inter[0], 2);
}

/// Ring without consecutive points closer than eps, the closing point included.
static std::vector<std::array<double, 2>> collapse_close_points(
    const std::vector<std::array<double, 2>>& ring,
    double eps
) {

    const double eps_sq = eps * eps;
    std::vector<std::array<double, 2>> collapsed;

    for (const std::array<double, 2>& p : ring)
        if (collapsed.empty() || distance_sq_2d(p, collapsed.back()) >= eps_sq)
            collapsed.push_back(p);

    if (collapsed.size() >= 2 && distance_sq_2d(collapsed.back(), collapsed.front()) < eps_sq)
        collapsed.pop_back();

    return collapsed;
}

/// Polyline in the coordinates of a plane, as a polyline at height zero.
static Polyline flattened(
    const Polyline& polyline,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {
    return polyline_to_3d(
        polyline_to_2d(
            polyline,
            origin,
            xax,
            yax
        ),
        Point(),
        Vector(1, 0, 0),
        Vector(0, 1, 0)
    );
}

/// Collapse close points of a ring; false when what is left is too small.
static bool clean_ring(
    std::vector<std::array<double, 2>>& ring,
    bool include_triangles,
    double min_area,
    double collapse_eps
) {

    if (ring.size() < 3)
        return false;

    if (collapse_eps > 0.0)
        ring = collapse_close_points(ring, collapse_eps);

    if (ring.size() < 3 || (ring.size() == 3 && !include_triangles))
        return false;

    return !(std::abs(signed_area_2d(ring)) * 0.5 <= min_area);
}

bool Intersection::polyline_boolean_2d_in_plane(
    const Polyline& polyline0,
    const Polyline& polyline1,
    const Plane& plane,
    Polyline& intersection_result,
    int intersection_type,
    bool include_triangles,
    double min_area,
    double collapse_eps
) {

    if (polyline0.point_count() < 3 || polyline1.point_count() < 3)
        return false;

    const Point origin = polyline0.get_point(0);
    const Vector xax = plane.base1();
    const Vector yax = plane.base2();
    const Polyline a2d = flattened(
        polyline0,
        origin,
        xax,
        yax
    );
    const Polyline b2d = flattened(
        polyline1,
        origin,
        xax,
        yax
    );
    const std::vector<Polyline> result_2d = polyline_boolean_2d(a2d, b2d, intersection_type);

    if (result_2d.empty())
        return false;

    std::vector<std::array<double, 2>> ring = polyline_to_2d(
        result_2d[0],
        Point(),
        Vector(1, 0, 0),
        Vector(0, 1, 0)
    );

    if (!clean_ring(
        ring,
        include_triangles,
        min_area,
        collapse_eps
    ))
        return false;

    intersection_result = polyline_to_3d(
        ring,
        origin,
        xax,
        yax
    );

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Joints
// ═══════════════════════════════════════════════════════════════════════════
bool Intersection::polyline_plane_to_line(
    const Polyline& poly,
    const Plane& plane,
    const Point& align_start,
    Line& out
) {

    std::vector<Point> pts;
    std::vector<int> edge_ids;

    if (!polyline_plane(
        poly,
        plane,
        pts,
        edge_ids
    ))
        return false;

    if (pts.size() < 2)
        return false;

    size_t ia = 0;
    size_t ib = 1;
    double best = -1.0;

    for (size_t p1 = 0; p1 + 1 < pts.size(); p1++)
        for (size_t p2 = p1 + 1; p2 < pts.size(); p2++)
            if ((pts[p1] - pts[p2]).magnitude_squared() > best) {
                best = (pts[p1] - pts[p2]).magnitude_squared();
                ia = p1;
                ib = p2;
            }

    const Point& a = pts[ia];
    const Point& b = pts[ib];

    if ((a - align_start).magnitude_squared() <= (b - align_start).magnitude_squared())
        out = Line::from_points(a, b);
    else
        out = Line::from_points(b, a);

    return true;
}

bool Intersection::quad_from_line_top_bottom_planes(
    const Plane& face_plane,
    const Line& line,
    const Plane& plane0,
    const Plane& plane1,
    Polyline& out
) {

    const Plane lp0 = Plane::from_point_normal(line.start(), line.to_vector());
    const Plane lp1 = Plane::from_point_normal(line.end(), line.to_vector());
    Line edge0;
    Line edge1;

    if (!plane_plane(plane0, face_plane, edge0) || !plane_plane(plane1, face_plane, edge1))
        return false;

    Point p0;
    Point p1;
    Point p2;
    Point p3;

    if (!line_plane(
        edge0,
        lp0,
        p0,
        false
    ) ||
        !line_plane(
            edge1,
            lp0,
            p1,
            false
        ))
        return false;

    if (!line_plane(
        edge1,
        lp1,
        p2,
        false
    ) ||
        !line_plane(
            edge0,
            lp1,
            p3,
            false
        ))
        return false;

    out = Polyline(std::vector<Point>{p0, p1, p2, p3, p0});

    return true;
}

bool Intersection::orthogonal_vector_between_two_plane_pairs(
    const Plane& pp00,
    const Plane& pp10,
    const Plane& pp11,
    Vector& out
) {

    Line l0;
    Line l1;

    if (!plane_plane_to_line_canonical(pp00, pp10, l0) ||
        !plane_plane_to_line_canonical(pp00, pp11, l1))
        return false;

    if (l0.to_vector().magnitude_squared() < 1e-20)
        return false;

    out = l1.start() - l0.closest_point(l1.start(), false).second;

    return true;
}

/// Plate parameters of both ends of a chain, the chain turned to run with the plate.
static void orient_chain_2d(
    const std::vector<std::array<double, 2>>& plate,
    std::vector<std::array<double, 2>>& chain,
    double& t0,
    double& t1
) {

    chain_plate_parameters_2d(
        plate,
        chain,
        t0,
        t1
    );
    bool reversed = t0 > t1;

    if (static_cast<size_t>(std::floor(t0)) == 0 &&
        static_cast<size_t>(std::floor(t1)) == chain.size() - 1)
        reversed = !reversed;

    if (reversed) {
        std::swap(t0, t1);
        std::reverse(chain.begin(), chain.end());
    }
}

/// Points of a polyline in the coordinates of a plane, its closing point kept.
static std::vector<std::array<double, 2>> path_to_2d(
    const Polyline& path,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {

    std::vector<std::array<double, 2>> points;

    for (size_t i = 0; i < path.point_count(); i++)
        points.push_back(plane_to_2d(
            path.get_point(i),
            origin,
            xax,
            yax
        ));

    return points;
}

/// Polyline of points in the coordinates of a plane.
static Polyline path_to_3d(
    const std::vector<std::array<double, 2>>& path,
    const Point& origin,
    const Vector& xax,
    const Vector& yax
) {

    std::vector<Point> points;

    for (const std::array<double, 2>& p : path)
        points.push_back(plane_to_3d(
            p,
            origin,
            xax,
            yax
        ));

    return Polyline(points);
}

bool Intersection::closed_and_open_paths_2d(
    const Polyline& plate,
    const Polyline& joint,
    const Plane& plane,
    Polyline& out,
    std::pair<double, double>& cp_pair
) {

    const Point origin = plate.get_point(0);
    const Vector xax = plane.base1();
    const Vector yax = plane.base2();
    const std::vector<std::array<double, 2>> plate2d = polyline_to_2d(
        plate,
        origin,
        xax,
        yax
    );
    const std::vector<std::array<double, 2>> joint2d = path_to_2d(
        joint,
        origin,
        xax,
        yax
    );

    if (plate2d.size() < 3 || joint2d.size() < 2)
        return false;

    std::vector<std::array<double, 2>> c2d = chain_pieces_2d(clip_open_path_2d(plate2d, joint2d));

    if (c2d.size() < 2)
        return false;

    double t0;
    double t1;
    orient_chain_2d(
        plate2d,
        c2d,
        t0,
        t1
    );

    if (t0 < 0.0 || t1 < 0.0)
        return false;

    out = path_to_3d(
        c2d,
        origin,
        xax,
        yax
    );
    cp_pair = std::pair<double, double>(t0, t1);

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Elements
// ═══════════════════════════════════════════════════════════════════════════
/// Bounding box (min xyz, max xyz) of every face, padded by tolerance.
static std::vector<std::vector<std::array<double, 6>>> padded_face_boxes(
    const std::vector<std::vector<Polyline>>& polylines,
    double tolerance
) {

    std::vector<std::vector<std::array<double, 6>>> face_boxes(polylines.size());

    for (size_t e = 0; e < polylines.size(); ++e) {
        face_boxes[e].reserve(polylines[e].size());

        for (const Polyline& f : polylines[e]) {
            std::array<double, 6> bx = {
                std::numeric_limits<double>::infinity(),
                std::numeric_limits<double>::infinity(),
                std::numeric_limits<double>::infinity(),
                -std::numeric_limits<double>::infinity(),
                -std::numeric_limits<double>::infinity(),
                -std::numeric_limits<double>::infinity()
            };

            const std::vector<double>& c = f._coords;

            for (size_t k = 0; k + 2 < c.size(); k += 3) {
                bx[0] = std::min(bx[0], c[k]);
                bx[3] = std::max(bx[3], c[k]);
                bx[1] = std::min(bx[1], c[k + 1]);
                bx[4] = std::max(bx[4], c[k + 1]);
                bx[2] = std::min(bx[2], c[k + 2]);
                bx[5] = std::max(bx[5], c[k + 2]);
            }

            for (int k = 0; k < 3; ++k) {
                bx[k] -= tolerance;
                bx[k + 3] += tolerance;
            }

            face_boxes[e].push_back(bx);
        }
    }

    return face_boxes;
}

/// Closed overlap of two coplanar faces in the frame of face_a's first edge, empty on a touch.
static std::optional<Polyline> coplanar_face_overlap(
    const Polyline& face_a,
    const Vector& za,
    const Polyline& face_b
) {

    std::vector<Point> pts_i = face_a.get_points();
    Vector edge(pts_i[1][0] - pts_i[0][0], pts_i[1][1] - pts_i[0][1], pts_i[1][2] - pts_i[0][2]);
    edge.normalize_self();
    Vector zax = za;
    Vector yax = zax.cross(edge);
    yax.normalize_self();
    Plane pln = Plane::from_frame(
        pts_i[0],
        edge,
        yax,
        zax
    );

    std::vector<Polyline> bools = Polyline::boolean_op(
        face_a,
        face_b,
        pln,
        0
    );

    if (bools.empty() || bools[0].point_count() < 3)
        return std::nullopt;

    if (bools[0].is_closed())
        return std::move(bools[0]);

    return bools[0].closed();
}

/// Faces of all elements with their padded boxes.
struct FaceTable {
    const std::vector<std::vector<Polyline>>& polylines; // Outline of each face.
    const std::vector<std::vector<Plane>>& planes; // Plane of each face.
    std::vector<std::vector<std::array<double, 6>>> boxes; // Padded world box of each face.
    double tolerance; // Coplanarity tolerance.

    /// Overlap of face i of element a with face j of element b, none when they do not touch.
    std::optional<Polyline> overlap(
        int a,
        int i,
        int b,
        int j
    ) const;

    /// Append the first overlap of two elements.
    void push_contact(
        int a,
        int b,
        std::vector<std::tuple<int, int, int, int, int, Polyline>>& results
    ) const;
};

std::optional<Polyline> FaceTable::overlap(
    int a,
    int i,
    int b,
    int j
) const {

    const std::array<double, 6>& ba = boxes[a][i];
    const std::array<double, 6>& bb = boxes[b][j];

    if (ba[0] > bb[3] || bb[0] > ba[3] || ba[1] > bb[4] || bb[1] > ba[4] || ba[2] > bb[5] ||
        bb[2] > ba[5])
        return std::nullopt;

    const Vector za = planes[a][i].z_axis();

    if (!Plane::is_coplanar_from_normals(
        planes[a][i].origin(),
        za,
        planes[b][j].origin(),
        planes[b][j].z_axis(),
        false,
        tolerance
    ))
        return std::nullopt;

    return coplanar_face_overlap(polylines[a][i], za, polylines[b][j]);
}

void FaceTable::push_contact(
    int a,
    int b,
    std::vector<std::tuple<int, int, int, int, int, Polyline>>& results
) const {
    for (int i = 0; i < static_cast<int>(planes[a].size()); i++)
        for (int j = 0; j < static_cast<int>(planes[b].size()); j++) {
            std::optional<Polyline> found = overlap(
                a,
                i,
                b,
                j
            );

            if (!found)
                continue;

            const int type = static_cast<int>(i <= 1) + static_cast<int>(j <= 1);
            results.emplace_back(
                a,
                b,
                i,
                j,
                type,
                std::move(*found)
            );

            return;
        }
}

std::vector<std::tuple<int, int, int, int, int, Polyline>> Intersection::face_to_face(
    const std::vector<int>& adjacency,
    const std::vector<std::vector<Polyline>>& polylines,
    const std::vector<std::vector<Plane>>& planes,
    double coplanar_tolerance
) {

    std::vector<std::tuple<int, int, int, int, int, Polyline>> results;
    const FaceTable faces{
        polylines,
        planes,
        padded_face_boxes(polylines, coplanar_tolerance),
        coplanar_tolerance
    };

    for (size_t idx = 0; idx < adjacency.size(); idx += 4)
        faces.push_contact(adjacency[idx], adjacency[idx + 1], results);

    return results;
}

std::vector<int> Intersection::adjacency_search(std::vector<Element*>& elements, double inflate) {

    size_t N = elements.size();
    std::vector<OBB> obbs(N);

    for (size_t i = 0; i < N; i++) {
        std::vector<Point> pts;

        for (Polyline& pl : elements[i]->polylines())
            for (Point& p : pl.get_points())
                pts.push_back(p);

        obbs[i] = OBB::from_points(pts, inflate);
    }

    std::vector<AABB> aabbs(N);

    for (size_t i = 0; i < N; i++)
        aabbs[i] = obbs[i].aabb();

    double ws = 0;

    for (AABB& a : aabbs) {
        ws = std::max(ws, std::abs(a.cx + a.hx));
        ws = std::max(ws, std::abs(a.cy + a.hy));
        ws = std::max(ws, std::abs(a.cz + a.hz));
        ws = std::max(ws, std::abs(a.cx - a.hx));
        ws = std::max(ws, std::abs(a.cy - a.hy));
        ws = std::max(ws, std::abs(a.cz - a.hz));
    }

    SpatialBVH bvh;
    bvh.build_from_aabbs(aabbs.data(), N, ws * 2);
    std::vector<int> adjacency;

    for (size_t i = 0; i < N; i++) {
        std::vector<int> hits = bvh.query_aabb(aabbs[i]);

        for (int j : hits) {
            if ((int)i < j && obbs[i].collides_with(obbs[j])) {
                adjacency.push_back(static_cast<int>(i));
                adjacency.push_back(j);
                adjacency.push_back(-1);
                adjacency.push_back(-1);
            }
        }
    }

    return adjacency;
}

std::vector<std::tuple<int, int, int, int, int, Polyline>> Intersection::face_to_face(
    const std::vector<int>& adjacency,
    std::vector<Element*>& elements,
    double coplanar_tolerance
) {

    size_t N = elements.size();
    std::vector<std::vector<Polyline>> all_polys(N);
    std::vector<std::vector<Plane>> all_planes(N);

    for (size_t i = 0; i < N; i++) {
        all_polys[i] = elements[i]->polylines();
        all_planes[i] = elements[i]->planes();
    }

    return face_to_face(
        adjacency,
        all_polys,
        all_planes,
        coplanar_tolerance
    );
}

/// Directions of two segments, their unit normal, and whether they are parallel within one degree.
static bool line_line_frame(
    const Line& s0,
    const Line& s1,
    Vector& v0,
    Vector& v1,
    Vector& normal
) {

    const double EPS_PAR = 1.0;
    v0 = s0.to_vector();
    v1 = s1.to_vector();
    normal = v0.cross(v1);
    const double ang = v0.angle(v1, false, true);
    const bool is_parallel = normal.magnitude_squared() < 1e-24 ||
        (90.0 - std::abs(ang - 90.0)) < EPS_PAR;

    if (is_parallel)
        normal = Plane::from_point_normal(s0.start(), v0).base1();

    normal.normalize_self();

    return is_parallel;
}

/// End shared by two segments as p0 and p1, with unit directions leaving it along each segment.
static bool line_line_shared_end(
    const Line& s0,
    const Line& s1,
    Point& p0,
    Point& p1,
    Vector& v0,
    Vector& v1
) {

    const double DIST_SQ = 1e-6;
    const std::array<Point, 2> ends0{s0.start(), s0.end()};
    const std::array<Point, 2> ends1{s1.start(), s1.end()};

    for (size_t i = 0; i < 2; i++)
        for (size_t j = 0; j < 2; j++)
            if ((ends0[i] - ends1[j]).magnitude_squared() < DIST_SQ) {
                p0 = ends0[i];
                p1 = ends0[i];
                v0 = ends0[1 - i] - ends0[i];
                v1 = ends1[1 - j] - ends1[j];
                v0.normalize_self();
                v1.normalize_self();

                return true;
            }

    return false;
}

/// Closest points of two parallel segments at the middle of their overlap, directions outward.
static void line_line_parallel(
    const Line& s0,
    const Line& s1,
    Point& p0,
    Point& p1,
    Vector& v0,
    Vector& v1
) {

    std::vector<std::pair<double, double>> pts;

    for (const Point& q : {s0.start(), s0.end(), s1.start(), s1.end()}) {
        const Point q0 = s0.closest_point(q, false).second;
        const Point q1 = s1.closest_point(q, false).second;
        pts.emplace_back((q0 - s0.start()).dot(v0), (q1 - s1.start()).dot(v1));
    }

    std::sort(pts.begin(), pts.end());
    const Point m0 = s0.start() + v0 * ((pts[1].first + pts[2].first) * 0.5);
    const Point m1 = s1.start() + v1 * ((pts[1].second + pts[2].second) * 0.5);
    const Point avg = m0 + (m1 - m0) * 0.5;
    p0 = s0.closest_point(avg, false).second;
    p1 = s1.closest_point(avg, false).second;

    if (s0.closest_point(p0, false).first > 0.5)
        v0 = -v0;

    if (s1.closest_point(p1, false).first > 0.5)
        v1 = -v1;
}

/// Types (0 end, 1 side) and outward directions from the positions along the polylines.
static void line_line_types(
    double tt0,
    double tt1,
    double above_closer_to_edge,
    bool& type0,
    bool& type1,
    Vector& v0,
    Vector& v1
) {

    const double close0 = 2.0 * std::abs(0.5 - tt0);
    const double close1 = 2.0 * std::abs(0.5 - tt1);

    if (above_closer_to_edge < 0.0) {
        type0 = 1;
        type1 = 1;
    } else if (above_closer_to_edge > 1.0) {
        if (tt0 < tt1)
            type0 = 0;
        else
            type0 = 1;

        if (tt0 < tt1)
            type1 = 1;
        else
            type1 = 0;
    } else {
        if (close0 > above_closer_to_edge)
            type0 = 0;
        else
            type0 = 1;

        if (close1 > above_closer_to_edge)
            type1 = 0;
        else
            type1 = 1;

        if (close0 > close1 && type0 == 0 && type1 == 0)
            type1 = 1;
        else if (close0 < close1 && type0 == 0 && type1 == 0)
            type0 = 1;
    }

    if (tt0 > 0.5 && type0 == 0)
        v0 = -v0;

    if (tt1 > 0.5 && type1 == 0)
        v1 = -v1;
}

/// Two segments with their closest points and directions.
struct SegmentPair {
    const Line& s0; // First segment.
    const Line& s1; // Second segment.
    Point& p0; // Closest point on the first.
    Point& p1; // Closest point on the second.
    Vector& v0; // Direction of the first.
    Vector& v1; // Direction of the second.

    /// Set the directions and their common normal; true when they are parallel.
    bool frame(Vector& normal);

    /// Closest points of segments that share an end or are parallel; false for others.
    bool settle(bool is_parallel);
};

bool SegmentPair::frame(Vector& normal) {
    return line_line_frame(
        s0,
        s1,
        v0,
        v1,
        normal
    );
}

bool SegmentPair::settle(bool is_parallel) {

    if (line_line_shared_end(
        s0,
        s1,
        p0,
        p1,
        v0,
        v1
    ))
        return true;

    v0.normalize_self();
    v1.normalize_self();

    if (is_parallel)
        line_line_parallel(
            s0,
            s1,
            p0,
            p1,
            v0,
            v1
        );

    return is_parallel;
}

/// Closest parameters of two segments, clamped to them; false when there are none.
static bool closest_parameters(
    const Line& s0,
    const Line& s1,
    double& t0,
    double& t1
) {

    if (!Intersection::line_line_parameters(
        s0,
        s1,
        t0,
        t1,
        0.0,
        false,
        true
    ))
        return false;

    t0 = std::max(0.0, std::min(1.0, t0));
    t1 = std::max(0.0, std::min(1.0, t1));

    return true;
}

bool Intersection::line_line_classified(
    const Line& s0,
    const Line& s1,
    int n_segs_0,
    int n_segs_1,
    int cur_seg_0,
    int cur_seg_1,
    double above_closer_to_edge,
    Point& p0,
    Point& p1,
    Vector& v0,
    Vector& v1,
    Vector& normal,
    bool& type0,
    bool& type1,
    bool& is_parallel
) {

    SegmentPair pair{s0, s1, p0, p1, v0, v1};
    is_parallel = pair.frame(normal);

    if (pair.settle(is_parallel)) {
        type0 = false;
        type1 = false;

        return true;
    }

    double t0;
    double t1;

    if (!closest_parameters(
        s0,
        s1,
        t0,
        t1
    ))
        return false;

    p0 = s0.point_at(t0);
    p1 = s1.point_at(t1);
    const double tt0 = (t0 + static_cast<double>(cur_seg_0)) / static_cast<double>(n_segs_0);
    const double tt1 = (t1 + static_cast<double>(cur_seg_1)) / static_cast<double>(n_segs_1);
    line_line_types(
        tt0,
        tt1,
        above_closer_to_edge,
        type0,
        type1,
        v0,
        v1
    );

    return true;
}

namespace {

/// Knot spans of a surface whose control net is one of Bezier patches.
struct BezierChart {
    int p = 0; // Degree in u.
    int q = 0; // Degree in v.
    int nu = 0; // Number of patches in u, 0 for another surface.
    int nv = 0; // Number of patches in v.
    std::vector<double> u; // Distinct knots in u.
    std::vector<double> v; // Distinct knots in v.

    /// Read a surface.
    explicit BezierChart(const NurbsSurface& s);

    /// Whether the surface is one of Bezier patches with positive weights.
    bool valid() const;
};

/// Distinct knots of a parameter where each has full multiplicity; false otherwise.
bool full_knots(const NurbsSurface& s, int d, std::vector<double>& unique) {

    const std::vector<double>& knots = s.m_nurbsknot[d];

    for (size_t i = 0; i < knots.size();) {
        size_t j = i + 1;

        while (j < knots.size() && knots[j] == knots[i])
            ++j;

        if (j - i != static_cast<size_t>(s.degree(d)) || !std::isfinite(knots[i]))
            return false;

        unique.push_back(knots[i]);
        i = j;
    }

    return unique.size() >= 2 &&
        s.cv_count(d) == static_cast<int>((unique.size() - 1) * s.degree(d) + 1);
}

/// Whether every weight of a surface is positive and finite.
bool positive_weights(const NurbsSurface& s) {

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            if (!(s.weight(i, j) > 0) || !std::isfinite(s.weight(i, j)))
                return false;

    return true;
}

BezierChart::BezierChart(const NurbsSurface& s) : p(s.degree(0)), q(s.degree(1)) {

    if (s.dimension() != 3 || p < 1 || q < 1 || p > 5 || q > 5)
        return;

    if (!full_knots(s, 0, u) || !full_knots(s, 1, v) || !positive_weights(s))
        return;

    nu = static_cast<int>(u.size() - 1);
    nv = static_cast<int>(v.size() - 1);
}

bool BezierChart::valid() const {
    return nu > 0 && nv > 0;
}

/// Homogeneous control point.
struct ExactCorner {
    std::array<double, 3> h; // Coordinates times the weight.
    double w; // Weight.
};

/// Homogeneous control point of a surface.
ExactCorner projective_corner(const NurbsSurface& s, int i, int j) {

    const double* c = s.cv(i, j);

    return {{c[0], c[1], c[2]}, s.weight(i, j)};
}

/// Whether two homogeneous points are equal in exact arithmetic.
bool same_corner(const ExactCorner& a, const ExactCorner& b) {

    for (int d = 0; d < 3; ++d)
        if (!nurbs_coincidence::exact_products_equal(
            a.h[d],
            b.w,
            b.h[d],
            a.w
        ))
            return false;

    return true;
}

/// Sign of a coordinate of a less p, exact when 0, and 2 when it is not decided.
int corner_side(const ExactCorner& a, const ExactCorner& p, int d) {

    if (nurbs_coincidence::exact_products_equal(
        a.h[d],
        p.w,
        p.h[d],
        a.w
    ))
        return 0;

    const nurbs_interval::Interval gap = nurbs_interval::Interval(a.h[d]) *
        nurbs_interval::Interval(p.w) -
        nurbs_interval::Interval(p.h[d]) * nurbs_interval::Interval(a.w);

    if (!nurbs_interval::finite(gap))
        return 2;

    if (gap.lo > 0)
        return 1;

    if (gap.hi < 0)
        return -1;

    return 2;
}

/// Control points of a surface in a coordinate plane that supports it.
struct SupportSide {
    bool valid = false; // Whether the surface lies on one side and touches the plane.
    bool unique = true; // Whether it touches the plane in the tested point alone.
    std::vector<ExactCorner> zero; // Control points in the plane.
};

/// Whether some control point of a block of a net is off the plane, or all are the tested point.
bool stratum_owned(
    const NurbsSurface& s,
    const std::vector<int>& signs,
    const ExactCorner& point,
    const std::array<int, 4>& block
) {

    bool all_zero = true;
    bool all_point = true;

    for (int i = block[0]; i <= block[1]; ++i)
        for (int j = block[2]; j <= block[3]; ++j) {
            all_zero = all_zero && signs[static_cast<size_t>(i) * s.cv_count(1) + j] == 0;
            all_point = all_point && same_corner(projective_corner(s, i, j), point);
        }

    return !all_zero || all_point;
}

/// Whether the face, edges and corners of a patch meet the plane in the point at most.
bool patch_owned(
    const NurbsSurface& s,
    const BezierChart& chart,
    const std::vector<int>& signs,
    const ExactCorner& point,
    int a,
    int b
) {

    const int i0 = a * chart.p;
    const int j0 = b * chart.q;
    const std::array<std::array<int, 2>, 3> rows = {
        {{i0, i0 + chart.p}, {i0, i0}, {i0 + chart.p, i0 + chart.p}}
    };
    const std::array<std::array<int, 2>, 3> columns = {
        {{j0, j0 + chart.q}, {j0, j0}, {j0 + chart.q, j0 + chart.q}}
    };

    for (const std::array<int, 2>& row : rows)
        for (const std::array<int, 2>& column : columns)
            if (!stratum_owned(
                s,
                signs,
                point,
                {row[0], row[1], column[0], column[1]}
            ))
                return false;

    return true;
}

/// Contact of a surface with the coordinate plane through a point, from one side of it.
SupportSide support_side(
    const NurbsSurface& s,
    const BezierChart& chart,
    const ExactCorner& point,
    int axis,
    int side
) {

    SupportSide out;
    std::vector<int> signs(static_cast<size_t>(s.cv_count(0)) * s.cv_count(1));

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j) {
            const ExactCorner cv = projective_corner(s, i, j);
            const int raw = corner_side(cv, point, axis);

            if (raw == 2 || raw * side > 0)
                return out;

            signs[static_cast<size_t>(i) * s.cv_count(1) + j] = raw;

            if (raw == 0)
                out.zero.push_back(cv);
        }

    for (int a = 0; a < chart.nu; ++a)
        for (int b = 0; b < chart.nv; ++b)
            out.unique = out.unique &&
                patch_owned(
                    s,
                    chart,
                    signs,
                    point,
                    a,
                    b
                );

    out.valid = !out.zero.empty();

    return out;
}

/// Whether control points all lie on one side of a point along a coordinate, or level with it.
bool on_one_side(
    const std::vector<ExactCorner>& corners,
    const ExactCorner& point,
    int d,
    int side
) {

    for (const ExactCorner& corner : corners) {
        const int sign = corner_side(corner, point, d);

        if (sign == 2 || sign * side > 0)
            return false;
    }

    return true;
}

/// Whether two contacts lie on opposite sides of a point along a coordinate.
bool pinned_coordinate(
    const SupportSide& a,
    const SupportSide& b,
    const ExactCorner& point,
    int d
) {
    return (on_one_side(
        a.zero,
        point,
        d,
        1
    ) &&
        on_one_side(
            b.zero,
            point,
            d,
            -1
        )) ||
        (on_one_side(
            a.zero,
            point,
            d,
            -1
        ) &&
        on_one_side(
            b.zero,
            point,
            d,
            1
        ));
}

/// Parameter speeds of a surface along a tangent; false when its derivatives are parallel.
bool tangent_speeds(
    const Vector& first,
    const Vector& second,
    const Vector& tangent,
    double& along_first,
    double& along_second
) {

    const double ff = first.dot(first);
    const double fs = first.dot(second);
    const double ss = second.dot(second);
    const double ft = first.dot(tangent);
    const double st = second.dot(tangent);
    const double determinant = ff * ss - fs * fs;

    if (!(determinant > 0.0))
        return false;

    along_first = (ft * ss - st * fs) / determinant;
    along_second = (st * ff - ft * fs) / determinant;

    return true;
}

/// Whether a root on the domain boundary leaves the domain at given parameter speeds.
bool root_leaves(
    const SurfaceSurfaceField& field,
    const std::array<double, 4>& root,
    const std::array<double, 4>& speed,
    double side
) {

    for (int k = 0; k < 4; ++k) {
        if (field.closed[k])
            continue;

        const double margin = field.range[k] * 1e-9;
        const double along = side * speed[k] * field.range[k];

        if ((root[k] <= field.lo[k] + margin && along < -1e-9) ||
            (root[k] >= field.hi[k] - margin && along > 1e-9))
            return true;
    }

    return false;
}

/// Whether two surfaces cross at a boundary root and leave the domain both ways along the section.
bool isolated_boundary_seed(const SurfaceSurfaceField& field, const SurfaceSurfaceSeed& seed) {

    const std::array<double, 4> root = {seed.u, seed.v, seed.s, seed.t};
    const PairJet j = field.jets(root);
    Vector tangent = j.sau.cross(j.sav).cross(j.sbu.cross(j.sbv));

    if (!tangent.normalize_self())
        return false;

    std::array<double, 4> speed{};

    if (!tangent_speeds(
        j.sau,
        j.sav,
        tangent,
        speed[0],
        speed[1]
    ) ||
        !tangent_speeds(
            j.sbu,
            j.sbv,
            tangent,
            speed[2],
            speed[3]
        ))
        return false;

    return root_leaves(
        field,
        root,
        speed,
        -1.0
    ) &&
        root_leaves(
            field,
            root,
            speed,
            1.0
        );
}

/// Whether a coordinate plane through a corner keeps two surfaces apart but for that corner.
bool corner_isolated(
    const NurbsSurface& a,
    const BezierChart& ca,
    const NurbsSurface& b,
    const BezierChart& cb,
    const ExactCorner& point
) {

    for (int index = 0; index < 6; ++index) {
        const int axis = index / 2;
        const int orientation = 2 * (index % 2) - 1;
        const SupportSide first = support_side(
            a,
            ca,
            point,
            axis,
            orientation
        );
        const SupportSide second = support_side(
            b,
            cb,
            point,
            axis,
            -orientation
        );

        if (!first.valid || !second.valid)
            continue;

        if (first.unique || second.unique)
            return true;

        if (pinned_coordinate(
            first,
            second,
            point,
            (axis + 1) % 3
        ) &&
            pinned_coordinate(
                first,
                second,
                point,
                (axis + 2) % 3
            ))
            return true;
    }

    return false;
}

/// Contact of a patch corner of a with the patch corners of b, where it is all they share.
std::optional<surface_section::PointEvent> corner_contact(
    const NurbsSurface& a,
    const BezierChart& ca,
    const NurbsSurface& b,
    const BezierChart& cb,
    const std::array<int, 2>& at
) {

    const ExactCorner point = projective_corner(a, at[0] * ca.p, at[1] * ca.q);

    for (int k = 0; k <= cb.nu; ++k)
        for (int l = 0; l <= cb.nv; ++l) {
            if (!same_corner(point, projective_corner(b, k * cb.p, l * cb.q)) ||
                !corner_isolated(
                    a,
                    ca,
                    b,
                    cb,
                    point
                ))
                continue;

            surface_section::PointEvent event;
            event.point = Point(point.h[0] / point.w, point.h[1] / point.w, point.h[2] / point.w);
            event.first = Point(ca.u[at[0]], ca.v[at[1]], 0);
            event.second = Point(cb.u[k], cb.v[l], 0);
            event.exact_witness = {point.h[0], point.h[1], point.h[2], point.w};

            return event;
        }

    return std::nullopt;
}

/// Patch corner that is all two surfaces share, where a coordinate plane proves it.
std::optional<surface_section::PointEvent> isolated_support_corner(
    const NurbsSurface& a,
    const NurbsSurface& b
) {

    const BezierChart ca(a);
    const BezierChart cb(b);

    if (!ca.valid() || !cb.valid())
        return std::nullopt;

    for (int i = 0; i <= ca.nu; ++i)
        for (int j = 0; j <= ca.nv; ++j) {
            const std::optional<surface_section::PointEvent> contact = corner_contact(
                a,
                ca,
                b,
                cb,
                {i, j}
            );

            if (contact)
                return contact;
        }

    return std::nullopt;
}

}

/// Whether a curve and a pcurve on a bilinear patch share one basis.
static bool shares_flat_basis(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface
) {

    if (surface.is_rational() || surface.dimension() != 3 || surface.order(0) != 2 ||
        surface.order(1) != 2 || surface.cv_count(0) != 2 || surface.cv_count(1) != 2)
        return false;

    if (world.dimension() != 3 || pcurve.dimension() < 2 || world.order() != pcurve.order() ||
        world.is_rational() != pcurve.is_rational() || world.m_nurbsknot != pcurve.m_nurbsknot)
        return false;

    return world.is_valid() && pcurve.is_valid() && surface.is_valid();
}

/// Bounds of how far a curve strays from its pcurve on a bilinear patch.
struct FlatPatchGap {
    const NurbsSurface& surface; // Patch.
    std::array<std::array<nurbs_interval::Interval, 3>, 2> side =
        {}; // Its two sides from the first corner.
    std::array<nurbs_interval::Interval, 3> twist = {}; // What the opposite corner adds to them.
    std::array<nurbs_interval::Interval, 2> start = {}; // Domain starts.
    std::array<nurbs_interval::Interval, 2> width = {}; // Domain lengths.
    std::array<double, 3> off = {}; // Largest gap of the control points without the twist.
    std::array<double, 2> reach = {}; // Largest fraction of the domain reached.

    /// Read the patch.
    explicit FlatPatchGap(const NurbsSurface& surface_);

    /// Take one pair of control points; false when their gap is not finite.
    bool take(const NurbsCurve& world, const NurbsCurve& pcurve, int i);

    /// Bound of the squared distance.
    nurbs_interval::Interval squared() const;
};

FlatPatchGap::FlatPatchGap(const NurbsSurface& surface_) : surface(surface_) {

    for (int d = 0; d < 3; ++d) {
        side[0][d] = nurbs_interval::Interval(surface.cv(1, 0)[d]) -
            nurbs_interval::Interval(surface.cv(0, 0)[d]);
        side[1][d] = nurbs_interval::Interval(surface.cv(0, 1)[d]) -
            nurbs_interval::Interval(surface.cv(0, 0)[d]);
        twist[d] = nurbs_interval::Interval(surface.cv(1, 1)[d]) -
            nurbs_interval::Interval(surface.cv(1, 0)[d]) - side[1][d];
    }

    for (int k = 0; k < 2; ++k) {
        start[k] = nurbs_interval::Interval(surface.domain(k).first);
        width[k] = nurbs_interval::Interval(surface.domain(k).second) - start[k];
    }
}

bool FlatPatchGap::take(const NurbsCurve& world, const NurbsCurve& pcurve, int i) {

    double weight = 1.0;

    if (world.is_rational())
        weight = world.weight(i);

    if (!(weight > 0.0) || (world.is_rational() && pcurve.weight(i) != weight))
        return false;

    std::array<nurbs_interval::Interval, 2> fraction;

    for (int k = 0; k < 2; ++k) {
        fraction[k] = (nurbs_interval::Interval(pcurve.cv(i)[k]) /
            nurbs_interval::Interval(weight) -
            start[k]) /
            width[k];
        reach[k] = std::max(reach[k], nurbs_interval::magnitude(fraction[k]));
    }

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval from_corner = nurbs_interval::Interval(world.cv(i)[d]) /
            nurbs_interval::Interval(weight) -
            nurbs_interval::Interval(surface.cv(0, 0)[d]);
        const nurbs_interval::Interval gap = from_corner - fraction[0] * side[0][d] -
            fraction[1] * side[1][d];

        if (!nurbs_interval::finite(gap))
            return false;

        off[d] = std::max(off[d], nurbs_interval::magnitude(gap));
    }

    return true;
}

nurbs_interval::Interval FlatPatchGap::squared() const {

    nurbs_interval::Interval result;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval bound = nurbs_interval::Interval(off[d]) +
            nurbs_interval::Interval(reach[0]) * nurbs_interval::Interval(reach[1]) *
            nurbs_interval::Interval(nurbs_interval::magnitude(twist[d]));
        result = result + bound * bound;
    }

    return result;
}

/// Whether a bound of a squared distance is proved within a tolerance.
static bool within_tolerance(const nurbs_interval::Interval& squared, double tolerance) {

    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    return nurbs_interval::finite(squared) && nurbs_interval::finite(allowed) &&
        squared.hi <= allowed.lo;
}

bool surface_section::on_flat_patch(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    if (!(tolerance > 0.0) || !shares_flat_basis(world, pcurve, surface))
        return false;

    FlatPatchGap gap(surface);

    for (int i = 0; i < world.cv_count(); ++i)
        if (!gap.take(world, pcurve, i))
            return false;

    return within_tolerance(gap.squared(), tolerance);
}

/// Throw unless a surface at uv is proved to pass a point within the tolerance.
static void require_support_point(
    const NurbsSurface& surface,
    const Point& uv,
    const Point& point,
    double tolerance
) {

    nurbs_interval::SurfaceBounds bound;

    if (!nurbs_interval::surface_bounds(
        surface,
        {uv[0], uv[0], uv[1], uv[1]},
        {point[0], point[1], point[2]},
        bound,
        false
    ))
        throw std::runtime_error("Support point lacks an original singleton enclosure");

    nurbs_interval::Interval squared;

    for (const nurbs_interval::Interval& coordinate : bound.point) {
        const nurbs_interval::Interval distance(nurbs_interval::magnitude(coordinate));
        squared = squared + distance * distance;
    }

    if (!within_tolerance(squared, tolerance))
        throw std::runtime_error("Support point exceeds its original geometry precision");
}

/// Keep a pairing proved on a flat patch as the general proof keeps its own.
static void remember_match(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    nurbs_memo::Scope* memo = nurbs_memo::Scope::active;

    if (!memo)
        return;

    std::string key;
    nurbs_memo::add(key, world);
    nurbs_memo::add(key, pcurve);
    nurbs_memo::add(key, surface);
    nurbs_memo::add(key, &tolerance, 1);
    memo->matched.insert(std::move(key));
}

/// Throw unless a section curve and its pcurve on a surface are proved to agree.
static void require_pairing(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    if (surface_section::on_flat_patch(
        world,
        pcurve,
        surface,
        tolerance
    )) {
        remember_match(
            world,
            pcurve,
            surface,
            tolerance
        );

        return;
    }

    if (curve_surface_intersection::same_parameter(
        world,
        pcurve,
        surface,
        tolerance
    ) != curve_surface_intersection::ParameterMatch::Matched)
        throw std::runtime_error("Support inventory curve lacks original paired agreement");
}

/// Inventory of what two surfaces share.
struct SupportInventory {
    const NurbsSurface& a; // First surface.
    const NurbsSurface& b; // Second surface.
    double tolerance; // Model tolerance.
    surface_section::Result result = {}; // What was found.

    /// Mark the whole domains of both surfaces unresolved.
    void leave_domains_open();

    /// Take a corner that is all the surfaces share.
    void take_point(const surface_section::PointEvent& point);

    /// Whether the surfaces are proved to coincide.
    bool coincident() const;

    /// Take sections once each is proved on both surfaces.
    void take_curves(std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> curves);

    /// Whether an exact section covers one surface with the whole plane of a flat other.
    bool exact_section(const NurbsSurface& planar, const NurbsSurface& other) const;

    /// Whether no root but isolated boundary contacts is left.
    bool roots_isolated() const;

    /// Find the section curves, or prove there is none.
    void find_curves();

    /// Fill the inventory.
    void run();
};

void SupportInventory::leave_domains_open() {

    if (!a.is_valid() || !b.is_valid())
        return;

    const UvDomain first = uv_domain(a);
    const UvDomain second = uv_domain(b);
    result.unresolved_domains =
        {first.u0, first.u1, first.v0, first.v1, second.u0, second.u1, second.v0, second.v1};
}

void SupportInventory::take_point(const surface_section::PointEvent& point) {

    require_support_point(
        a,
        point.first,
        point.point,
        tolerance
    );
    require_support_point(
        b,
        point.second,
        point.point,
        tolerance
    );
    surface_section::PointEvent owned = point;
    owned.first_preimages = surface_point_preimages::enumerate(a, owned.exact_witness);
    owned.second_preimages = surface_point_preimages::enumerate(b, owned.exact_witness);
    result.points.push_back(std::move(owned));
    result.coverage = surface_section::Coverage::GlobalContactPoint;
}

bool SupportInventory::coincident() const {

    nurbs_coincidence::ParameterMap map;

    return nurbs_coincidence::same_parameters(a, b, tolerance) ||
        nurbs_coincidence::parameter_mapping(
            a,
            b,
            tolerance,
            map
        ) ||
        nurbs_coincidence::common_basis_agreement(a, b, tolerance) ||
        nurbs_coincidence::coplanar(a, b, tolerance);
}

void SupportInventory::take_curves(
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> curves
) {

    result.curves = std::move(curves);

    for (const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& section : result.curves) {
        require_pairing(
            std::get<0>(section),
            std::get<1>(section),
            a,
            tolerance
        );
        require_pairing(
            std::get<0>(section),
            std::get<2>(section),
            b,
            tolerance
        );
    }
}

bool SupportInventory::exact_section(const NurbsSurface& planar, const NurbsSurface& other) const {
    return parallelogram_plane(planar, other) &&
        exact_plane_sections(other, planar, tolerance).has_value();
}

bool SupportInventory::roots_isolated() const {

    const SurfaceSurfaceField original(a, b, tolerance);
    std::vector<SurfaceSurfaceSeed> roots;

    if (!boundary_first_seeds(original, roots) || !roots.empty())
        roots = surface_surface_seeds(original);

    for (const SurfaceSurfaceSeed& seed : roots)
        if (!isolated_boundary_seed(original, seed))
            return false;

    return true;
}

void SupportInventory::find_curves() {

    const double fitted = std::max(tolerance * .125, std::min(tolerance, 1e-7));
    take_curves(
        Intersection::surface_surface(
            a,
            b,
            fitted,
            true
        )
    );
    result.coverage = surface_section::Coverage::LegacyLocusOnly;

    if (!result.curves.empty())
        return;

    result.coverage = surface_section::Coverage::OriginalDomainExcluded;

    if (exact_section(a, b) || exact_section(b, a) || patches_apart(a, b, tolerance) ||
        spheres_apart(a, b, tolerance) || roots_isolated())
        return;

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> marched = marched_sections(
        a,
        b,
        fitted,
        true
    );

    if (marched.empty())
        throw std::runtime_error("Empty support inventory has unowned original root graphs");

    take_curves(std::move(marched));
    result.coverage = surface_section::Coverage::LegacyLocusOnly;
}

void SupportInventory::run() {

    const bool usable = a.is_valid() && b.is_valid() && a.dimension() == 3 && b.dimension() == 3;

    if (!usable || !std::isfinite(tolerance) || tolerance <= 0)
        throw std::runtime_error(
            "Support inventory requires valid surfaces and positive finite tolerance"
        );

    const std::optional<surface_section::PointEvent> point = isolated_support_corner(a, b);

    if (point) {
        take_point(*point);
    } else if (coincident()) {
        result.coincident = true;
        result.coverage = surface_section::Coverage::CoincidentUnverified;
    } else {
        find_curves();
    }

    result.complete = true;
}

surface_section::Result surface_section::intersect(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance
) {

    SupportInventory inventory{a, b, tolerance};
    inventory.leave_domains_open();

    try {
        inventory.run();
    } catch (const std::runtime_error& error) {
        inventory.result.coverage = Coverage::Unresolved;
        inventory.result.failure = error.what();
    }

    return inventory.result;
}

nurbs_implicit::Implicit nurbs_implicit::recognize(const NurbsSurface& surface, double tolerance) {

    const RecogSurface recognised = recognize_surface(surface, tolerance);

    return {
        static_cast<int>(recognised.kind),
        recognised.p1,
        recognised.p2,
        recognised.r,
        recognised.r2
    };
}

}
