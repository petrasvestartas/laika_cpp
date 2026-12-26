#include "surface_section.h"
#include "intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_coincidence.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace laika_cpp::surface_section {

namespace {

/// A surface of one curve moved along a straight line, and a plane.
struct Extrusion {
    int direction; // Parameter along the line.
    Vector displacement; // From one end of the line to the other.
    Vector normal; // Unit normal of the plane.
    Point origin; // Origin of the plane.
    double denominator; // Displacement along the normal.
    double start; // Start of the parameter along the line.
    double length; // Length of its domain.
};

bool finite(const Point& point) {
    return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
}

Point control_point(
    const NurbsSurface& surface,
    int direction,
    int row,
    int column
) {

    if (direction == 0)
        return surface.get_cv(row, column);

    return surface.get_cv(column, row);
}

double control_weight(
    const NurbsSurface& surface,
    int direction,
    int row,
    int column
) {

    if (direction == 0)
        return surface.weight(row, column);

    return surface.weight(column, row);
}

/// Whether every ruling along a direction is one displacement with equal weights at its ends.
bool ruled_evenly(
    const NurbsSurface& surface,
    int direction,
    const Vector& displacement,
    double tolerance
) {

    bool constant = displacement.magnitude() > 0.0;

    for (int i = 0; i < surface.cv_count(1 - direction); ++i) {
        const Point first = control_point(
            surface,
            direction,
            0,
            i
        );
        const Point last = control_point(
            surface,
            direction,
            1,
            i
        );
        const double weight = control_weight(
            surface,
            direction,
            0,
            i
        );
        constant = constant && finite(first) && finite(last) && std::isfinite(weight) &&
            weight > 0.0;
        const double last_weight = control_weight(
            surface,
            direction,
            1,
            i
        );
        constant = constant && weight == last_weight;
        constant = constant && (last - first - displacement).magnitude() <= tolerance * 0.0625;
    }

    return constant;
}

/// Whether a displacement of this height above a plane lies along it to rounding.
bool along(const Vector& displacement, double height) {

    const double rounding = 64.0 * std::numeric_limits<double>::epsilon();

    return std::abs(height) <= rounding * displacement.magnitude();
}

/// Read a surface as an extrusion, its direction in the plane or not as asked.
bool extrusion(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance,
    bool along_plane,
    Extrusion& result
) {

    for (int direction = 0; direction < 2; ++direction) {
        if (surface.degree(direction) != 1 || surface.cv_count(direction) != 2)
            continue;

        const Point first = control_point(
            surface,
            direction,
            0,
            0
        );
        const Point last = control_point(
            surface,
            direction,
            1,
            0
        );
        const Vector displacement = last - first;

        if (!ruled_evenly(
            surface,
            direction,
            displacement,
            tolerance
        ))
            continue;

        Vector normal = plane.z_axis();

        if (!normal.normalize_self())
            return false;

        const double denominator = displacement.dot(normal);

        if (!std::isfinite(denominator) || along(displacement, denominator) != along_plane)
            continue;

        const std::pair<double, double> domain = surface.domain(direction);
        result = {
            direction,
            displacement,
            normal,
            plane.origin(),
            denominator,
            domain.first,
            domain.second - domain.first
        };

        return true;
    }

    return false;
}

/// Fraction of the displacement from a point to the plane.
double position(const Extrusion& extrusion, const Point& point) {
    return (extrusion.origin - point).dot(extrusion.normal) / extrusion.denominator;
}

/// A curve moved along the extrusion onto the plane.
std::optional<NurbsCurve> projected_world(
    const NurbsCurve& base,
    const Extrusion& extrusion,
    double tolerance
) {

    NurbsCurve result = base;

    for (int i = 0; i < base.cv_count(); ++i) {
        const Point point = base.get_cv(i);
        const Point projected = point + extrusion.displacement * position(extrusion, point);
        const double weight = base.weight(i);

        if (!finite(projected) ||
            std::abs((projected - extrusion.origin).dot(extrusion.normal)) > tolerance * 0.125)
            return std::nullopt;

        if (!result.set_cv_4d(
            i,
            projected[0] * weight,
            projected[1] * weight,
            projected[2] * weight,
            weight
        ))
            return std::nullopt;
    }

    return result;
}

/// Pcurve of the section over one Bezier span of the base curve, one degree higher.
std::optional<NurbsCurve> section_pcurve(const NurbsCurve& span, const Extrusion& extrusion) {

    const int degree = span.degree();

    if (span.cv_count() != degree + 1)
        return std::nullopt;

    NurbsCurve result(
        3,
        true,
        degree + 2,
        degree + 2
    );
    const double start = span.domain_start();
    const double length = span.domain_end() - start;

    for (int i = 0; i < result.nurbsknot_count(); ++i) {
        double knot = start;

        if (i > degree)
            knot = start + length;

        if (!result.set_nurbsknot(i, knot))
            return std::nullopt;
    }

    for (int i = 0; i <= degree + 1; ++i) {
        const double alpha = static_cast<double>(i) / (degree + 1);
        double left = 0.0;
        double right = 0.0;
        double height = 0.0;

        if (i > 0) {
            left = span.weight(i - 1) * alpha;
            height += left * position(extrusion, span.get_cv(i - 1));
        }

        if (i <= degree) {
            right = span.weight(i) * (1.0 - alpha);
            height += right * position(extrusion, span.get_cv(i));
        }

        const double weight = left + right;
        Point uv;
        uv[1 - extrusion.direction] = start * weight + length * left;
        uv[extrusion.direction] = extrusion.start * weight + extrusion.length * height;

        if (!result.set_cv_4d(
            i,
            uv[0],
            uv[1],
            0.0,
            weight
        ))
            return std::nullopt;
    }

    return result;
}

/// Sorted parameters where a pcurve starts, ends or crosses the ends of the extrusion.
std::vector<double> clip_parameters(const NurbsCurve& pcurve, const Extrusion& extrusion) {

    std::vector<double> cuts = {pcurve.domain_start(), pcurve.domain_end()};

    for (double bound : {extrusion.start, extrusion.start + extrusion.length}) {
        Point origin;
        Vector normal;
        origin[extrusion.direction] = bound;
        normal[extrusion.direction] = 1.0;
        const Plane plane = Plane::from_point_normal(origin, normal);
        double reach = std::max(1.0, std::abs(bound));

        for (int i = 0; i < pcurve.cv_count(); ++i)
            reach = std::max(reach, std::abs(pcurve.get_cv(i)[extrusion.direction]));

        const double error = 128.0 * std::numeric_limits<double>::epsilon() * reach;
        const std::vector<double> roots = Intersection::curve_plane(pcurve, plane, error);
        cuts.insert(cuts.end(), roots.begin(), roots.end());
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    return cuts;
}

/// The rulings over the roots of the base curve on a plane holding the extrusion direction.
std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> plane_rulings(
    const NurbsCurve& base,
    const Extrusion& extrusion,
    const Plane& plane,
    double tolerance
) {

    double reach = 0.0;

    for (int i = 0; i < base.cv_count(); ++i)
        reach = std::max(
            reach,
            std::abs((base.get_cv(i) - extrusion.origin).dot(extrusion.normal))
        );

    if (reach <= tolerance)
        return std::nullopt;

    std::vector<std::pair<NurbsCurve, NurbsCurve>> result;

    for (double root : Intersection::curve_plane(base, plane, tolerance)) {
        const Point foot = base.point_at(root);
        NurbsCurve world = NurbsCurve::create(false, 1, {foot, foot + extrusion.displacement});
        Point first;
        Point last;
        first[1 - extrusion.direction] = root;
        last[1 - extrusion.direction] = root;
        first[extrusion.direction] = extrusion.start;
        last[extrusion.direction] = extrusion.start + extrusion.length;
        NurbsCurve parameters = NurbsCurve::create(false, 1, {first, last});

        if (!world.is_valid() || !parameters.is_valid())
            return std::nullopt;

        result.push_back({std::move(world), std::move(parameters)});
    }

    return result;
}

/// Join a section to the last one where it runs on from it, else add it.
bool append_section(
    std::vector<std::pair<NurbsCurve, NurbsCurve>>& sections,
    NurbsCurve world,
    NurbsCurve pcurve,
    double tolerance
) {

    if (sections.empty() || sections.back().first.domain_end() != world.domain_start()) {
        sections.push_back({std::move(world), std::move(pcurve)});

        return true;
    }

    std::pair<NurbsCurve, NurbsCurve>& last = sections.back();
    const double scale = std::max(1.0, pcurve.point_at_start().distance({0, 0, 0}));
    const double slack = scale * 128.0 * std::numeric_limits<double>::epsilon();
    const std::vector<NurbsCurve> joined = NurbsCurve::join({last.first, world}, tolerance);
    const std::vector<NurbsCurve> joined_uv = NurbsCurve::join({last.second, pcurve}, slack);

    if (joined.size() != 1 || joined_uv.size() != 1)
        return false;

    last = {joined[0], joined_uv[0]};

    return true;
}

/// Append the section over one Bezier span of the base curve, clipped to the extrusion.
bool clip_span(
    std::vector<std::pair<NurbsCurve, NurbsCurve>>& sections,
    const NurbsCurve& span,
    const Extrusion& extrusion,
    double tolerance
) {

    const std::optional<NurbsCurve> world = projected_world(span, extrusion, tolerance);
    const std::optional<NurbsCurve> pcurve = section_pcurve(span, extrusion);

    if (!world || !pcurve)
        return false;

    const std::vector<double> cuts = clip_parameters(*pcurve, extrusion);

    for (size_t i = 1; i < cuts.size(); ++i) {
        const Point uv = pcurve->point_at(std::midpoint(cuts[i - 1], cuts[i]));
        const double fraction = (uv[extrusion.direction] - extrusion.start) / extrusion.length;

        if (fraction < 0.0 || fraction > 1.0)
            continue;

        NurbsCurve section = *world;
        NurbsCurve parameters = *pcurve;

        if (!section.trim(cuts[i - 1], cuts[i]) || !parameters.trim(cuts[i - 1], cuts[i]))
            return false;

        if (!append_section(
            sections,
            std::move(section),
            std::move(parameters),
            tolerance
        ))
            return false;
    }

    return true;
}

/// Give every section and its pcurve the domain [0, 1].
bool normalize_domains(std::vector<std::pair<NurbsCurve, NurbsCurve>>& sections) {

    for (std::pair<NurbsCurve, NurbsCurve>& section : sections)
        if (!section.first.set_domain(0.0, 1.0) || !section.second.set_domain(0.0, 1.0))
            return false;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Bilinear patches
// ═══════════════════════════════════════════════════════════════════════════

/// Corners of an unweighted bilinear patch whose controls are held exactly.
bool polynomial_bilinear(const NurbsSurface& surface, std::array<Point, 4>& points) {

    if (!surface.is_valid() || surface.dimension() != 3 || surface.degree(0) != 1 ||
        surface.degree(1) != 1 || surface.cv_count(0) != 2 || surface.cv_count(1) != 2)
        return false;

    const double weight = surface.weight(0, 0);

    if (!(weight > 0) || !std::isfinite(weight))
        return false;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            if (surface.weight(i, j) != weight)
                return false;

            const Point point = surface.get_cv(i, j);

            for (int d = 0; d < 3; ++d)
                if (!nurbs_coincidence::exact_products_equal(
                    point[d],
                    weight,
                    surface.cv(i, j)[d],
                    1
                ))
                    return false;

            points[i + 2 * j] = point;
        }

    return true;
}

/// a - b, false where a component is rounded.
bool exact_vector(const Point& a, const Point& b, Vector& result) {

    for (int d = 0; d < 3; ++d)
        if (!nurbs_coincidence::exact_difference(a[d], b[d], result[d]))
            return false;

    return true;
}

/// Whether a vector is an exact multiple of a normal whose component along an axis is not zero.
bool parallel(const Vector& value, const Vector& normal, int axis) {

    for (int d = 0; d < 3; ++d)
        if (!nurbs_coincidence::exact_products_equal(
            value[d],
            normal[axis],
            value[axis],
            normal[d]
        ))
            return false;

    return true;
}

/// Whether u, v and the normal are proved independent.
bool projection_rank(const Vector& u, const Vector& v, const Vector& normal) {

    const nurbs_interval::Interval determinant = nurbs_interval::Interval(u[0]) *
        (nurbs_interval::Interval(v[1]) * nurbs_interval::Interval(normal[2]) -
        nurbs_interval::Interval(v[2]) * nurbs_interval::Interval(normal[1])) -
        nurbs_interval::Interval(u[1]) *
        (nurbs_interval::Interval(v[0]) * nurbs_interval::Interval(normal[2]) -
        nurbs_interval::Interval(v[2]) * nurbs_interval::Interval(normal[0])) +
        nurbs_interval::Interval(u[2]) *
        (nurbs_interval::Interval(v[0]) * nurbs_interval::Interval(normal[1]) -
        nurbs_interval::Interval(v[1]) * nurbs_interval::Interval(normal[0]));

    return nurbs_interval::finite(determinant) && (determinant.lo > 0 || determinant.hi < 0);
}

bool root_inside(double numerator, double denominator) {

    if (denominator > 0)
        return numerator > 0 && numerator < denominator;

    return numerator < 0 && numerator > denominator;
}

/// Whether a rounded parameter is proved to move the line at a root by at most an accuracy.
bool root_coverage(
    const std::array<Point, 4>& points,
    int fixed,
    const nurbs_interval::Interval& root,
    double raw,
    const std::pair<double, double>& domain,
    double accuracy
) {

    const nurbs_interval::Interval represented = (nurbs_interval::Interval(raw) -
        nurbs_interval::Interval(domain.first)) /
        (nurbs_interval::Interval(domain.second) - nurbs_interval::Interval(domain.first));
    const nurbs_interval::Interval gap = root - represented;

    if (!nurbs_interval::finite(gap))
        return false;

    const double delta = nurbs_interval::magnitude(gap);
    const int across = 1 + fixed;
    const int along = 2 - fixed;
    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval first = nurbs_interval::Interval(points[across][d]) -
            nurbs_interval::Interval(points[0][d]);
        const nurbs_interval::Interval last = nurbs_interval::Interval(points[3][d]) -
            nurbs_interval::Interval(points[along][d]);
        const double speed = std::max(
            nurbs_interval::magnitude(first),
            nurbs_interval::magnitude(last)
        );
        const nurbs_interval::Interval error = nurbs_interval::Interval(delta) *
            nurbs_interval::Interval(speed);
        squared = squared + error * error;
    }

    const nurbs_interval::Interval limit = nurbs_interval::Interval(accuracy) *
        nurbs_interval::Interval(accuracy);

    return nurbs_interval::finite(squared) && squared.hi <= limit.lo;
}

/// Straight curve over a domain without normalizing it.
NurbsCurve raw_line(const Point& start, const Point& end, const std::pair<double, double>& domain) {

    NurbsCurve curve(
        3,
        false,
        2,
        2
    );
    curve.m_nurbsknot = {domain.first, domain.second};

    if (!curve.set_cv(0, start) || !curve.set_cv(1, end) || !curve.is_valid())
        return {};

    return curve;
}

/// Raw pcurve where one parameter is fixed and the other runs over its domain.
NurbsCurve iso_line(int fixed, double value, const std::pair<double, double>& domain) {

    Point start;
    Point end;
    start[fixed] = value;
    end[fixed] = value;
    start[1 - fixed] = domain.first;
    end[1 - fixed] = domain.second;

    return raw_line(start, end, domain);
}

/// Zeros of the difference of two bilinear graphs: u and v at numerator over denominator.
struct BilinearFactor {
    std::array<double, 2> numerators; // Of u and v.
    double denominator; // Of both.
};

/// One of the eight ways the parameters of a second patch run along those of the first.
struct Correspondence {
    int variant; // Bit 0 reverses u, bit 1 reverses v, bit 2 swaps them.

    bool reversed(int axis) const {
        return (variant & (1 << axis)) != 0;
    }

    /// Parameter of the second patch that runs along one of the first.
    int target(int axis) const {

        if (variant & 4)
            return 1 - axis;

        return axis;
    }

    /// Index of the corner of the second patch at corner (i, j) of the first.
    int corner(int i, int j) const {

        std::array<int, 2> at = {i, j};
        std::array<int, 2> mapped;

        for (int axis = 0; axis < 2; ++axis) {
            if (reversed(axis))
                at[axis] = 1 - at[axis];

            mapped[target(axis)] = at[axis];
        }

        return mapped[0] + 2 * mapped[1];
    }
};

/// Differences of matching corners and the one of largest coordinate, false where rounded.
bool bilinear_differences(
    const std::array<Point, 4>& a,
    const std::array<Point, 4>& b,
    const Correspondence& map,
    std::array<Vector, 4>& difference,
    Vector& normal
) {

    double largest = 0;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            Vector& gap = difference[i + 2 * j];

            if (!exact_vector(a[i + 2 * j], b[map.corner(i, j)], gap))
                return false;

            for (int d = 0; d < 3; ++d)
                if (std::abs(gap[d]) > largest) {
                    largest = std::abs(gap[d]);
                    normal = gap;
                }
        }

    return largest > 0;
}

/// Roots of a bilinear difference that is exactly a product of two linear factors, both inside.
std::optional<BilinearFactor> factored(const std::array<Vector, 4>& difference, int component) {

    const double constant = difference[0][component];
    double linear_u;
    double linear_v;
    double product;
    double edge;

    if (!nurbs_coincidence::exact_difference(difference[1][component], constant, linear_u) ||
        !nurbs_coincidence::exact_difference(difference[2][component], constant, linear_v) ||
        !nurbs_coincidence::exact_difference(
            difference[3][component],
            difference[1][component],
            edge
        ) ||
        !nurbs_coincidence::exact_difference(edge, linear_v, product) || product == 0 ||
        !nurbs_coincidence::exact_products_equal(
            constant,
            product,
            linear_u,
            linear_v
        ))
        return std::nullopt;

    const BilinearFactor factor{{-linear_v, -linear_u}, product};

    if (!root_inside(factor.numerators[0], product) || !root_inside(factor.numerators[1], product))
        return std::nullopt;

    return factor;
}

/// The first patch as corner, two edges and mixed difference.
struct BilinearFrame {
    std::array<Point, 4> points; // Corners.
    Vector u; // Edge along u.
    Vector v; // Edge along v.
    Vector mixed; // Departure of the last corner from a parallelogram.
};

/// Two bilinear patches to cross.
struct BilinearPair {
    const NurbsSurface& first; // First surface.
    const NurbsSurface& second; // Second surface.
    double tolerance; // Distance the crossing may be off.
    BilinearFrame a{}; // Frame of the first.
    std::array<Point, 4> b{}; // Corners of the second.

    /// Distance each pcurve is proved to.
    double accuracy() const {
        return tolerance * 0.25;
    }
};

std::optional<BilinearFactor> crossing_factor(const BilinearPair& pair, const Correspondence& map) {

    const BilinearFrame& a = pair.a;
    std::array<Vector, 4> difference;
    Vector normal;

    if (!bilinear_differences(
        a.points,
        pair.b,
        map,
        difference,
        normal
    ))
        return std::nullopt;

    int component = 0;

    for (int d = 1; d < 3; ++d)
        if (std::abs(normal[d]) > std::abs(normal[component]))
            component = d;

    for (const Vector& value : difference)
        if (!parallel(value, normal, component))
            return std::nullopt;

    if (!parallel(a.mixed, normal, component) || !projection_rank(a.u, a.v, normal))
        return std::nullopt;

    return factored(difference, component);
}

/// Pcurve on the second surface of a line of the first over a domain, none at its border.
std::optional<NurbsCurve> mapped_line(
    const NurbsSurface& second,
    const Correspondence& map,
    int fixed,
    double parameter,
    const std::pair<double, double>& world_domain
) {

    Point start;
    Point end;

    for (int axis = 0; axis < 2; ++axis) {
        const int target = map.target(axis);
        const std::pair<double, double> domain = second.domain(target);
        double low = 0.0;
        double high = 1.0;

        if (axis == fixed) {
            low = parameter;
            high = parameter;
        }

        if (map.reversed(axis)) {
            low = 1 - low;
            high = 1 - high;
        }

        start[target] = std::lerp(domain.first, domain.second, low);
        end[target] = std::lerp(domain.first, domain.second, high);

        if (axis == fixed && !(start[target] > domain.first && start[target] < domain.second))
            return std::nullopt;
    }

    return raw_line(start, end, world_domain);
}

// ═══════════════════════════════════════════════════════════════════════════
// Observation of failed proofs
// ═══════════════════════════════════════════════════════════════════════════

/// File that failed proofs are appended to, empty where none is asked for.
std::string observation_path() {

    const char* path = std::getenv("LAIKA_BILINEAR_CRITICAL_FAILURE");

    if (path)
        return path;

    return "";
}

void append_observation(const std::string& path, const nlohmann::ordered_json& details) {

    std::ofstream output(path, std::ios::binary | std::ios::app);

    if (!output || !(output << details.dump() << '\n'))
        throw std::runtime_error("Cannot append critical proof observation");

    output.flush();

    if (!output)
        throw std::runtime_error("Cannot flush critical proof observation");

    output.close();

    if (!output)
        throw std::runtime_error("Cannot close critical proof observation");
}

/// Record a failed proof with its surfaces and, where made, its curves.
void observe_failure(
    const BilinearPair& pair,
    const std::string& stage,
    nlohmann::ordered_json details,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>* curves = nullptr
) {

    const std::string path = observation_path();

    if (path.empty())
        return;

    try {
        details["stage"] = stage;
        details["first"] = pair.first.jsondump();
        details["second"] = pair.second.jsondump();

        if (curves) {
            details["world"] = std::get<0>(*curves).jsondump();
            details["first_pcurve"] = std::get<1>(*curves).jsondump();
            details["second_pcurve"] = std::get<2>(*curves).jsondump();
        }

        append_observation(path, details);
    } catch (const std::exception& error) {
        std::cerr << "Critical proof observation failed: " << error.what() << std::endl;
    } catch (...) {
        std::cerr << "Critical proof observation failed with unknown error" << std::endl;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Bilinear crossing
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a curve kept its domain and both pcurves are proved to follow it; records a failure.
bool certified(
    const BilinearPair& pair,
    const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& curves,
    nlohmann::ordered_json details
) {

    const NurbsCurve& world = std::get<0>(curves);

    if (!world.is_valid() || !std::get<1>(curves).is_valid() || !std::get<2>(curves).is_valid() ||
        world.domain() != std::get<1>(curves).domain()) {
        observe_failure(
            pair,
            "raw_curves",
            details,
            &curves
        );

        return false;
    }

    std::string diagnostic;
    std::string* observed = nullptr;

    if (!observation_path().empty())
        observed = &diagnostic;

    std::string stage = "first_certificate";
    curve_surface_intersection::ParameterMatch match = curve_surface_intersection::same_parameter(
        world,
        std::get<1>(curves),
        pair.first,
        pair.accuracy(),
        observed
    );

    if (match == curve_surface_intersection::ParameterMatch::Matched) {
        stage = "second_certificate";
        match = curve_surface_intersection::same_parameter(
            world,
            std::get<2>(curves),
            pair.second,
            pair.accuracy(),
            observed
        );
    }

    if (match == curve_surface_intersection::ParameterMatch::Matched)
        return true;

    details["match"] = static_cast<int>(match);
    details["diagnostic"] = diagnostic;
    observe_failure(
        pair,
        stage,
        details,
        &curves
    );

    return false;
}

/// Raw parameter of a root on the first surface, false where it is not proved accurate.
bool raw_root(
    const BilinearPair& pair,
    const BilinearFactor& factor,
    int fixed,
    nlohmann::ordered_json details,
    double& raw
) {

    const nurbs_interval::Interval root = nurbs_interval::Interval(factor.numerators[fixed]) /
        nurbs_interval::Interval(factor.denominator);
    const double parameter = factor.numerators[fixed] / factor.denominator;
    const std::pair<double, double> domain = pair.first.domain(fixed);
    raw = std::lerp(domain.first, domain.second, parameter);

    if (std::isfinite(parameter) && raw > domain.first && raw < domain.second &&
        pair.accuracy() > 0 &&
        root_coverage(
            pair.a.points,
            fixed,
            root,
            raw,
            domain,
            pair.accuracy()
        ))
        return true;

    details["raw"] = raw;
    details["root"] = {root.lo, root.hi};
    details["accuracy"] = pair.accuracy();
    observe_failure(pair, "root_or_range", details);

    return false;
}

/// The crossing line at one root and its pcurves, none where it is not proved.
std::optional<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> crossing_branch(
    const BilinearPair& pair,
    const Correspondence& map,
    const BilinearFactor& factor,
    int fixed
) {

    const int varying = 1 - fixed;
    const double parameter = factor.numerators[fixed] / factor.denominator;
    nlohmann::ordered_json details =
        {{"variant", map.variant}, {"fixed", fixed}, {"parameter", parameter}};
    double raw;

    if (!raw_root(
        pair,
        factor,
        fixed,
        details,
        raw
    ))
        return std::nullopt;

    details["accuracy"] = pair.accuracy();
    const std::pair<double, double> domain = pair.first.domain(varying);
    const std::optional<NurbsCurve> mapped = mapped_line(
        pair.second,
        map,
        fixed,
        parameter,
        domain
    );

    if (!mapped) {
        observe_failure(pair, "mapped_raw_endpoints", details);

        return std::nullopt;
    }

    std::tuple<NurbsCurve, NurbsCurve, NurbsCurve> curves =
        {pair.first.iso_curve(varying, raw), iso_line(fixed, raw, domain), *mapped};

    if (!certified(pair, curves, details))
        return std::nullopt;

    return curves;
}

/// The crossing lines at both roots, empty where either is not proved.
std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> crossing_branches(
    const BilinearPair& pair,
    const Correspondence& map,
    const BilinearFactor& factor
) {

    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> branches;

    for (int fixed = 0; fixed < 2; ++fixed) {
        std::optional<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> branch = crossing_branch(
            pair,
            map,
            factor,
            fixed
        );

        if (!branch)
            return {};

        branches.push_back(std::move(*branch));
    }

    return branches;
}

/// Read the corners, edges and mixed difference of both patches, false where rounded.
bool exact_pair(BilinearPair& pair) {

    BilinearFrame& a = pair.a;

    if (!polynomial_bilinear(pair.first, a.points) || !polynomial_bilinear(pair.second, pair.b)) {
        observe_failure(pair, "polynomial_bilinear", {{"tolerance", pair.tolerance}});

        return false;
    }

    if (!exact_vector(a.points[1], a.points[0], a.u) ||
        !exact_vector(a.points[2], a.points[0], a.v)) {
        observe_failure(pair, "affine_frame", {{"tolerance", pair.tolerance}});

        return false;
    }

    for (int d = 0; d < 3; ++d) {
        double edge;

        if (!nurbs_coincidence::exact_difference(a.points[3][d], a.points[1][d], edge) ||
            !nurbs_coincidence::exact_difference(edge, a.v[d], a.mixed[d])) {
            observe_failure(
                pair,
                "mixed_exact",
                {{"tolerance", pair.tolerance}, {"coordinate", d}}
            );

            return false;
        }
    }

    return true;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Extrusions
// ═══════════════════════════════════════════════════════════════════════════

std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> extrusion_plane(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    if (!surface.is_valid() || !std::isfinite(tolerance) || tolerance <= 0.0 ||
        !finite(plane.origin()))
        throw std::invalid_argument(
            "Extrusion section requires valid geometry and a finite positive tolerance"
        );

    Extrusion detected;

    if (!extrusion(
        surface,
        plane,
        tolerance,
        false,
        detected
    ))
        return std::nullopt;

    const NurbsCurve base = surface.iso_curve(1 - detected.direction, detected.start);
    const std::vector<double> spans = base.get_span_vector();
    std::vector<std::pair<NurbsCurve, NurbsCurve>> result;

    for (size_t i = 1; i < spans.size(); ++i) {
        NurbsCurve span = base;

        if (!span.trim(spans[i - 1], spans[i]) ||
            !clip_span(
                result,
                span,
                detected,
                tolerance
            ))
            return std::nullopt;
    }

    if (!normalize_domains(result))
        return std::nullopt;

    return result;
}

std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> ruling_plane(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
) {

    if (!surface.is_valid() || !std::isfinite(tolerance) || tolerance <= 0.0 ||
        !finite(plane.origin()))
        throw std::invalid_argument(
            "Ruling section requires valid geometry and a finite positive tolerance"
        );

    Extrusion detected;

    if (!extrusion(
        surface,
        plane,
        tolerance,
        true,
        detected
    ))
        return std::nullopt;

    const NurbsCurve base = surface.iso_curve(1 - detected.direction, detected.start);
    std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> rulings = plane_rulings(
        base,
        detected,
        plane,
        tolerance
    );

    if (rulings && !normalize_domains(*rulings))
        return std::nullopt;

    return rulings;
}

// ═══════════════════════════════════════════════════════════════════════════
// Bilinear patches
// ═══════════════════════════════════════════════════════════════════════════

std::optional<std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>> bilinear_crossing(
    const NurbsSurface& first,
    const NurbsSurface& second,
    double tolerance
) {

    if (!std::isfinite(tolerance) || !(tolerance > 0))
        return std::nullopt;

    BilinearPair pair{first, second, tolerance};

    if (!exact_pair(pair))
        return std::nullopt;

    for (int variant = 0; variant < 8; ++variant) {
        const Correspondence map{variant};
        const std::optional<BilinearFactor> factor = crossing_factor(pair, map);

        if (!factor)
            continue;

        const std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> branches =
            crossing_branches(pair, map, *factor);

        if (!branches.empty())
            return branches;
    }

    observe_failure(pair, "no_proved_correspondence", {{"tolerance", tolerance}});

    return std::nullopt;
}

}
