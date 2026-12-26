#include "brep_section.h"
#include "brep_classify.h"
#include "brep_face_boundary.h"
#include "brep_interference_internal.h"
#include "closest.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "intersection.h"
#include "nurbs_bounds.h"
#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>

namespace laika_cpp::brep_section {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Operands
// ═══════════════════════════════════════════════════════════════════════════

/// Box of the controls of a surface.
struct Bounds {
    Point lo; // Lower corner.
    Point hi; // Upper corner.

    explicit Bounds(const NurbsSurface& surface) : lo(surface.get_cv(0, 0)), hi(lo) {
        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j) {
                const Point p = surface.get_cv(i, j);

                if (!(surface.weight(i, j) > 0.0))
                    throw std::invalid_argument(
                        "Native BRep sections require positive rational weights"
                    );

                for (int d = 0; d < 3; ++d) {
                    lo[d] = std::min(lo[d], p[d]);
                    hi[d] = std::max(hi[d], p[d]);
                }
            }
    }

    bool overlaps(const Bounds& other, double tolerance) const {

        for (int d = 0; d < 3; ++d)
            if (hi[d] + tolerance < other.lo[d] || other.hi[d] + tolerance < lo[d])
                return false;

        return true;
    }
};

/// The two solids of a section.
struct Operands {
    const BRep& first; // Operand 0.
    const BRep& second; // Operand 1.
    double tolerance; // Distance within which points are one.

    const BRep& owner(int operand) const {

        if (operand)
            return second;

        return first;
    }
};

/// A curve in the parameters of a face.
struct Trace {
    const BRep& brep; // Solid of the face.
    int face; // Face.
    const NurbsCurve& pcurve; // Curve.
    double tolerance; // Tolerance in parameters.
};

const NurbsSurface& face_surface(const BRep& brep, int face) {
    return brep.m_surfaces[brep.m_faces[face].surface_index].nurbs();
}

const NurbsCurve& edge_curve(const BRep& brep, int edge) {
    return brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
}

double uv_tolerance(const NurbsSurface& surface, double tolerance) {
    return tolerance / nurbs_bounds::surface_metric(surface);
}

bool has_pcurve(const BRep& brep, int pcurve) {
    return pcurve >= 0 && pcurve < static_cast<int>(brep.m_curves_2d.size());
}

/// Faces that bound the solids, or every face where there is none.
std::vector<int> active_faces(const BRep& brep) {

    std::vector<int> faces;

    if (brep.m_solids.empty()) {
        for (int i = 0; i < brep.face_count(); ++i)
            faces.push_back(i);

        return faces;
    }

    for (const BRepSolid& solid : brep.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces)
                if (brep_face_boundary::detail::active(
                    brep_compose(shell.orientation, face.orientation)
                ))
                    faces.push_back(face.index);

    std::sort(faces.begin(), faces.end());
    faces.erase(std::unique(faces.begin(), faces.end()), faces.end());

    return faces;
}

void check_input(const BRep& brep, double tolerance) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || !brep.is_valid())
        throw std::invalid_argument(
            "Native BRep sections require valid geometry and finite positive tolerance"
        );
}

// ═══════════════════════════════════════════════════════════════════════════
// Observation of failures
// ═══════════════════════════════════════════════════════════════════════════

/// File a failure is appended to where an environment variable names one.
std::optional<std::string> observation_path(const std::string& variable) {

    const char* path = std::getenv(variable.c_str());

    if (!path)
        return std::nullopt;

    return path;
}

void append_line(const std::string& path, const nlohmann::ordered_json& record) {

    std::ofstream output;
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output.open(path, std::ios::app);
    output << record.dump() << '\n';
    output.flush();
    output.close();
}

/// Record an incomplete intersection of a section curve and an edge in the parameters of a face.
void observe_trim_failure(
    const Trace& trace,
    int edge,
    const NurbsCurve& boundary,
    const std::string& failure
) {

    const std::optional<std::string> path = observation_path("LAIKA_SECTION_CC_FAILURE");

    if (!path)
        return;

    try {
        std::ofstream output(*path, std::ios::app);

        if (!output)
            throw std::runtime_error("cannot open capture file");

        nlohmann::ordered_json saved;
        saved["failure"] = failure;
        saved["face"] = trace.face;
        saved["boundary_edge"] = edge;
        saved["uv_tolerance"] = trace.tolerance;
        saved["section_pcurve"] = trace.pcurve.jsondump();
        saved["boundary_pcurve"] = boundary.jsondump();
        output << saved.dump() << '\n';

        if (!output)
            throw std::runtime_error("cannot write capture record");

        output.flush();

        if (!output)
            throw std::runtime_error("cannot flush capture file");

        output.close();

        if (output.fail())
            throw std::runtime_error("cannot close capture file");
    } catch (const std::exception& error) {
        std::cerr << "Section CC failure capture failed: " << error.what() << '\n';
    } catch (...) {
        std::cerr << "Section CC failure capture failed: unknown error\n";
    }
}

/// Record a curve that could not be trimmed to a range.
void observe_cut_failure(const NurbsCurve& curve, double first, double last) {

    const std::optional<std::string> path = observation_path("LAIKA_SECTION_TRIM_FAILURE");

    if (!path || path->empty())
        return;

    try {
        append_line(
            *path,
            {
                {"first", first},
                {"last", last},
                {"domain", curve.domain()},
                {"curve", curve.jsondump()}
            }
        );
    } catch (const std::exception& error) {
        std::cerr << "Section trim failure capture failed: " << error.what() << '\n';
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Trimming
// ═══════════════════════════════════════════════════════════════════════════

/// Move a curve by a point, false where a control would be rounded.
bool translate_parameters_exact(NurbsCurve& curve, const Point& origin) {

    if (curve.dimension() < 1 || curve.dimension() > 3)
        return false;

    for (int i = 0; i < curve.cv_count(); ++i) {
        double* cv = curve.cv(i);
        double weight = 1.0;

        if (curve.is_rational())
            weight = cv[curve.dimension()];

        for (int d = 0; d < curve.dimension(); ++d) {
            const double product = origin[d] * weight;
            double local;

            if (!nurbs_coincidence::exact_products_equal(
                origin[d],
                weight,
                product,
                1.0
            ) ||
                !nurbs_coincidence::exact_difference(cv[d], product, local))
                return false;

            cv[d] = local;
        }
    }

    return true;
}

/// Intersect two pcurves about the start of the second where moving them there is exact.
curve_intersection::Result boundary_hits(
    const NurbsCurve& pcurve,
    const NurbsCurve& boundary,
    double tolerance
) {

    NurbsCurve local_section = pcurve;
    NurbsCurve local_boundary = boundary;
    const Point origin = boundary.get_cv(0);

    if (translate_parameters_exact(local_section, origin) &&
        translate_parameters_exact(local_boundary, origin))
        return curve_intersection::intersect(local_section, local_boundary, tolerance);

    return curve_intersection::intersect(pcurve, boundary, tolerance);
}

/// Add the parameters and, where asked, the events of a trace crossing one edge of its face.
void append_crossings(
    const curve_intersection::Result& hits,
    OriginalTrimEvent event,
    std::vector<double>& parameters,
    std::vector<OriginalTrimEvent>* receipts
) {

    std::vector<std::array<double, 2>> crossings;

    for (const curve_intersection::Hit& point : hits.points)
        crossings.push_back({point.a, point.b});

    for (const curve_intersection::Overlap& overlap : hits.overlaps) {
        crossings.push_back({overlap.a0, overlap.b0});
        crossings.push_back({overlap.a1, overlap.b1});
    }

    for (size_t i = 0; i < crossings.size(); ++i) {
        parameters.push_back(crossings[i][0]);

        if (!receipts)
            continue;

        event.section_parameter = crossings[i][0];
        event.boundary_parameter = crossings[i][1];
        event.overlap_endpoint = i >= hits.points.size();
        receipts->push_back(event);
    }
}

/// Add the parameters where a trace crosses the boundary of its face.
void trim_parameters(
    const Trace& trace,
    std::vector<double>& parameters,
    std::vector<OriginalTrimEvent>* receipts = nullptr,
    int operand = -1
) {
    for (const BRepRef& wire : trace.brep.m_faces[trace.face].wires) {
        const std::vector<BRepRef> uses = trace.brep.wire_edges(wire);

        for (size_t occurrence = 0; occurrence < uses.size(); ++occurrence) {
            const BRepRef& edge = uses[occurrence];
            const int index = trace.brep.pcurve_index(edge.index, trace.face, edge.orientation);

            if (index < 0)
                throw std::runtime_error("Native section encountered a missing face pcurve");

            const NurbsCurve& boundary = trace.brep.m_curves_2d[index].nurbs();
            const curve_intersection::Result hits = boundary_hits(
                trace.pcurve,
                boundary,
                trace.tolerance
            );

            if (!hits.complete) {
                observe_trim_failure(
                    trace,
                    edge.index,
                    boundary,
                    hits.failure
                );
                throw std::runtime_error(hits.failure);
            }

            OriginalTrimEvent event;
            event.wire = wire.index;
            event.occurrence = static_cast<int>(occurrence);
            event.operand = operand;
            event.face = trace.face;
            event.edge = edge.index;
            event.pcurve = index;
            event.orientation = edge.orientation;
            append_crossings(
                hits,
                event,
                parameters,
                receipts
            );
        }
    }
}

/// Drop from sorted values each one within a gap of the last one kept.
void unique_within(std::vector<double>& values, double gap) {

    size_t kept = 0;

    for (size_t i = 1; i < values.size(); ++i)
        if (!(values[i] - values[kept] <= gap))
            values[++kept] = values[i];

    values.resize(kept + 1);
}

void sort_parameters(std::vector<double>& parameters) {

    std::sort(parameters.begin(), parameters.end());
    const double first = parameters.front();
    const double last = parameters.back();
    const double scale = std::max({std::abs(first), std::abs(last), last - first});
    unique_within(parameters, 32.0 * std::numeric_limits<double>::epsilon() * scale);
}

/// Whether a point of a trace lies in its face; throws where that is not decided.
brep_classify::State trim_state(const Trace& trace, double t) {

    const brep_classify::State state = brep_classify::face_uv(
        trace.brep,
        trace.face,
        trace.pcurve.point_at(t),
        trace.tolerance
    );

    if (state == brep_classify::State::Unknown)
        throw std::runtime_error("Native section could not classify a trimming interval");

    return state;
}

bool retained(const Trace& trace, double t) {
    return trim_state(trace, t) != brep_classify::State::Outside;
}

NurbsCurve trimmed(const NurbsCurve& curve, double first, double last) {

    NurbsCurve result = curve;

    if (!result.trim(first, last)) {
        observe_cut_failure(curve, first, last);
        throw std::runtime_error("Native section could not trim a curve interval");
    }

    return result;
}

/// Add the parts of a common range inside the face.
void append_overlap(
    CurveResult& result,
    const Trace& trace,
    double t0,
    double t1
) {

    if (!trace.pcurve.is_valid())
        throw std::runtime_error("Native curve/face overlap has no parameter-space curve");

    std::vector<double> parameters = {t0, t1};
    trim_parameters(trace, parameters);
    sort_parameters(parameters);

    for (size_t i = 1; i < parameters.size(); ++i) {
        const double first = parameters[i - 1];
        const double last = parameters[i];

        if (!retained(trace, std::midpoint(first, last)))
            continue;

        NurbsCurve pcurve = trimmed(trace.pcurve, first, last);
        result.overlaps.push_back({trace.face, first, last, std::move(pcurve)});
    }
}

bool earlier(const CurveHit& a, const CurveHit& b) {
    return a.t < b.t;
}

// ═══════════════════════════════════════════════════════════════════════════
// Sections of faces
// ═══════════════════════════════════════════════════════════════════════════

/// Whether two surfaces agree once one is reversed or transposed and given the other's domain.
bool unsupported_parameterization(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    for (int variant = 0; variant < 8; ++variant) {
        NurbsSurface candidate = b;

        if ((variant & 4) && !candidate.transpose())
            continue;

        if ((variant & 1) && !candidate.reverse(0))
            continue;

        if ((variant & 2) && !candidate.reverse(1))
            continue;

        bool valid = true;

        for (int d = 0; d < 2; ++d) {
            const std::pair<double, double> domain = a.domain(d);
            valid = candidate.set_domain(d, domain.first, domain.second) && valid;
        }

        if (valid && nurbs_coincidence::same_parameters(a, candidate, tolerance))
            return true;
    }

    return false;
}

bool coincident_supports(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    nurbs_coincidence::ParameterMap mapping;

    return nurbs_coincidence::same_parameters(a, b, tolerance) ||
        nurbs_coincidence::parameter_mapping(
            a,
            b,
            tolerance,
            mapping
        ) ||
        nurbs_coincidence::common_basis_agreement(a, b, tolerance) ||
        nurbs_coincidence::coplanar(a, b, tolerance);
}

/// Add each longest run of a section curve that both faces hold.
void append_runs(
    FaceResult& result,
    const NurbsCurve& world,
    const Trace& a,
    const Trace& b
) {

    if (world.domain() != a.pcurve.domain() || world.domain() != b.pcurve.domain())
        throw std::runtime_error("Native section pcurves have mismatched parameter domains");

    std::vector<double> parameters = {world.domain_start(), world.domain_end()};
    trim_parameters(a, parameters);
    trim_parameters(b, parameters);
    sort_parameters(parameters);
    size_t begin = 0;
    bool retaining = false;

    for (size_t i = 1; i < parameters.size(); ++i) {
        const double middle = std::midpoint(parameters[i - 1], parameters[i]);
        const bool keep = retained(a, middle) && retained(b, middle);

        if (keep && !retaining) {
            begin = i - 1;
            retaining = true;
        }

        if (!retaining || (keep && i + 1 < parameters.size()))
            continue;

        const double first = parameters[begin];
        double last = parameters[i];

        if (!keep)
            last = parameters[i - 1];

        result.curves.push_back({
            a.face,
            b.face,
            trimmed(world, first, last),
            trimmed(a.pcurve, first, last),
            trimmed(b.pcurve, first, last)
        });
        retaining = false;
    }
}

/// Add the section curves of two faces, or the pair where they lie on one surface.
void section_pair(
    FaceResult& result,
    const Operands& operands,
    int a,
    int b,
    double ta
) {

    const double tolerance = operands.tolerance;
    const NurbsSurface& sa = face_surface(operands.first, a);
    const NurbsSurface& sb = face_surface(operands.second, b);

    if (coincident_supports(sa, sb, tolerance)) {
        result.overlaps.push_back({a, b});

        return;
    }

    if (unsupported_parameterization(sa, sb, tolerance))
        throw std::runtime_error(
            "Native section has coincident supports with unsupported parameter mapping"
        );

    const double tb = uv_tolerance(sb, tolerance);

    for (const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& section :
        Intersection::surface_surface(sa, sb, tolerance)) {
        const Trace on_first{operands.first, a, std::get<1>(section), ta};
        const Trace on_second{operands.second, b, std::get<2>(section), tb};
        append_runs(
            result,
            std::get<0>(section),
            on_first,
            on_second
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Exact cuts
// ═══════════════════════════════════════════════════════════════════════════

/// The distance between two parameters NurbsCurve::trim can not tell apart.
double trim_resolution(const NurbsCurve& curve) {

    const double first = curve.domain_start();
    const double last = curve.domain_end();
    const double scale = std::max({std::abs(first), std::abs(last), last - first});

    return 4.0 * std::numeric_limits<double>::epsilon() * scale;
}

double snapped_to_knot(double value, const NurbsCurve& curve, double resolution) {

    for (double knot : curve.m_nurbsknot)
        if (std::abs(value - knot) <= resolution)
            return knot;

    return value;
}

/// Sort cuts, taking those nearer a knot or another cut than a trim resolves as that one.
void exact_cuts(std::vector<double>& cuts, const std::vector<const NurbsCurve*>& originals) {

    const NurbsCurve& original = *originals.front();
    const double resolution = trim_resolution(original);

    for (double& value : cuts) {
        if (!std::isfinite(value) || value < original.domain_start() ||
            value > original.domain_end())
            throw std::runtime_error("Interference has an invalid original raw cut");

        for (const NurbsCurve* curve : originals)
            value = snapped_to_knot(value, *curve, resolution);
    }

    std::sort(cuts.begin(), cuts.end());
    unique_within(cuts, resolution);
}

/// Trim a curve so that its end knots are the cuts themselves.
NurbsCurve exact_trim(const NurbsCurve& curve, double lo, double hi) {

    if (!(lo < hi))
        throw std::runtime_error("Interference requires a positive original raw interval");

    NurbsCurve result = trimmed(curve, lo, hi);
    const double resolution = trim_resolution(curve);
    const double first = result.domain_start();
    const double last = result.domain_end();

    if (std::abs(first - lo) <= resolution && std::abs(last - hi) <= resolution)
        for (double& knot : result.m_nurbsknot) {
            if (knot == first)
                knot = lo;
            else if (knot == last)
                knot = hi;
        }

    if (result.domain_start() != lo || result.domain_end() != hi)
        throw std::runtime_error("Interference trim lost a required original raw event");

    return result;
}

/// Middle of a cut interval, which must lie strictly between its ends.
double interior_middle(double first, double last, const std::string& failure) {

    const double middle = std::midpoint(first, last);

    if (!(first < middle && middle < last))
        throw std::runtime_error(failure);

    return middle;
}

/// Whether a range of a curve stays within tolerance of its start, at its middle and end.
bool point_sized(
    const NurbsCurve& world,
    double first,
    double last,
    double tolerance
) {

    const Point start = world.point_at(first);

    return start.distance(world.point_at(std::midpoint(first, last))) <= tolerance &&
        start.distance(world.point_at(last)) <= tolerance;
}

// ═══════════════════════════════════════════════════════════════════════════
// Certificates
// ═══════════════════════════════════════════════════════════════════════════

/// Enclosure of the projected controls of a surface, false where a weight is not positive.
bool original_hull(const NurbsSurface& surface, std::array<nurbs_interval::Interval, 3>& box) {

    if (surface.dimension() != 3)
        return false;

    bool first = true;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const double weight = surface.weight(i, j);

            if (!std::isfinite(weight) || !(weight > 0))
                return false;

            for (int d = 0; d < 3; ++d) {
                const nurbs_interval::Interval coordinate = nurbs_interval::Interval(
                    surface.cv(i, j)[d]
                ) /
                    nurbs_interval::Interval(weight);

                if (!nurbs_interval::finite(coordinate))
                    return false;

                if (first)
                    box[d] = coordinate;
                else
                    box[d] = {
                        std::min(box[d].lo, coordinate.lo),
                        std::max(box[d].hi, coordinate.hi)
                    };
            }

            first = false;
        }

    return !first;
}

/// Whether two surfaces are proved farther apart than the tolerance.
bool excluded(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    std::array<nurbs_interval::Interval, 3> x;
    std::array<nurbs_interval::Interval, 3> y;

    if (!original_hull(a, x) || !original_hull(b, y))
        return false;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval gap = x[d] - y[d];

        if (gap.lo > tolerance || gap.hi < -tolerance)
            return true;
    }

    return false;
}

/// Least absolute value in an interval.
double least_magnitude(const nurbs_interval::Interval& value) {

    if (value.lo > 0)
        return value.lo;

    if (value.hi < 0)
        return -value.hi;

    return 0;
}

/// Whether a control of a curve is exactly a homogeneous point.
bool projective_cv(const NurbsCurve& curve, int index, const std::array<double, 4>& point) {

    if (curve.dimension() != 3)
        return false;

    const double weight = curve.weight(index);

    if (!std::isfinite(weight) || !(weight > 0))
        return false;

    for (int d = 0; d < 3; ++d)
        if (!nurbs_coincidence::exact_products_equal(
            curve.cv(index)[d],
            point[3],
            point[d],
            weight
        ))
            return false;

    return true;
}

bool same_projective(const std::array<double, 4>& a, const std::array<double, 4>& b) {

    for (int d = 0; d < 3; ++d)
        if (!nurbs_coincidence::exact_products_equal(
            a[d],
            b[3],
            b[d],
            a[3]
        ))
            return false;

    return true;
}

/// Whether a point is exactly a homogeneous one.
bool exact_vertex(const Point& vertex, const std::array<double, 4>& witness) {

    if (!std::isfinite(witness[3]) || !(witness[3] > 0))
        return false;

    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(vertex[d]) ||
            !nurbs_coincidence::exact_products_equal(
                vertex[d],
                witness[3],
                witness[d],
                1.0
            ))
            return false;

    return true;
}

/// Whether a homogeneous point is proved farther than a radius from a vertex.
bool excludes_vertex_ball(
    const Point& vertex,
    const std::array<double, 4>& point,
    const nurbs_interval::Interval& radius
) {

    nurbs_interval::Interval lower;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval gap = nurbs_interval::Interval(point[d]) /
            nurbs_interval::Interval(point[3]) -
            nurbs_interval::Interval(vertex[d]);

        if (!nurbs_interval::finite(gap))
            return false;

        const nurbs_interval::Interval distance(least_magnitude(gap));
        lower = lower + distance * distance;
    }

    const nurbs_interval::Interval allowed = radius * radius;

    return nurbs_interval::finite(lower) && nurbs_interval::finite(allowed) &&
        lower.lo > allowed.hi;
}

/// Whether every knot span of a curve is proved farther than a radius from a point.
bool curve_clear(const NurbsCurve& curve, const Point& point, double radius) {

    const std::vector<double> spans = curve.get_span_vector();
    const nurbs_interval::Interval allowed = nurbs_interval::Interval(radius) *
        nurbs_interval::Interval(radius);

    for (size_t i = 1; i < spans.size(); ++i) {
        nurbs_interval::CurveBounds bounds;

        if (!nurbs_interval::curve_bounds(
            curve,
            {spans[i - 1], spans[i]},
            {point[0], point[1], point[2]},
            bounds
        ))
            return false;

        nurbs_interval::Interval lower;

        for (const nurbs_interval::Interval& coordinate : bounds.point) {
            const nurbs_interval::Interval nearest(least_magnitude(coordinate));
            lower = lower + nearest * nearest;
        }

        if (!nurbs_interval::finite(lower) || !(lower.lo > allowed.hi))
            return false;
    }

    return true;
}

/// Whether a curve between two parameters is proved within a quarter tolerance of a point.
bool within_quarter_ball(
    const NurbsCurve& curve,
    double a,
    double b,
    const Point& point,
    double tolerance
) {
    return nurbs_interval::curve_within_ball(
        curve,
        {a, b},
        {point[0], point[1], point[2]},
        tolerance * 0.25
    );
}

/// Whether two parameters of a curve are one event at a point.
bool interval_event(
    const NurbsCurve& curve,
    double a,
    double b,
    const Point& point,
    double tolerance
) {
    return a == b ||
        within_quarter_ball(
            curve,
            std::min(a, b),
            std::max(a, b),
            point,
            tolerance
        );
}

/// Whether a pcurve is proved to stay in the domain of a surface.
bool pcurve_inside_support(const NurbsCurve& curve, const NurbsSurface& surface) {

    for (int i = 0; i < curve.cv_count(); ++i) {
        const double weight = curve.weight(i);

        if (!std::isfinite(weight) || !(weight > 0))
            return false;

        for (int d = 0; d < 2; ++d) {
            const double value = curve.cv(i)[d];
            const std::pair<double, double> domain = surface.domain(d);

            if (!std::isfinite(value))
                return false;

            const nurbs_interval::Interval lower = nurbs_interval::Interval(value) -
                nurbs_interval::Interval(domain.first) * nurbs_interval::Interval(weight);
            const nurbs_interval::Interval upper = nurbs_interval::Interval(value) -
                nurbs_interval::Interval(domain.second) * nurbs_interval::Interval(weight);

            if (!nurbs_coincidence::exact_products_equal(
                value,
                1,
                domain.first,
                weight
            ) &&
                (!nurbs_interval::finite(lower) || lower.lo < 0))
                return false;

            if (!nurbs_coincidence::exact_products_equal(
                value,
                1,
                domain.second,
                weight
            ) &&
                (!nurbs_interval::finite(upper) || upper.hi > 0))
                return false;
        }
    }

    return true;
}

bool follows(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {
    return curve_surface_intersection::same_parameter(
        world,
        pcurve,
        surface,
        tolerance
    ) == curve_surface_intersection::ParameterMatch::Matched;
}

// ═══════════════════════════════════════════════════════════════════════════
// Boundaries of faces
// ═══════════════════════════════════════════════════════════════════════════

/// The wires of a face with every edge use; throws where they can not be read.
brep_face_boundary::Result boundary_of(const BRep& brep, int face) {

    brep_face_boundary::Result boundary = brep_face_boundary::extract(brep, face);

    if (!boundary.complete)
        throw std::runtime_error(boundary.failure);

    return boundary;
}

EdgeUse identity(int face, const brep_face_boundary::Wire& wire, size_t occurrence) {

    const brep_face_boundary::Use& use = wire.uses[occurrence];

    return {
        face,
        wire.reference.index,
        static_cast<int>(occurrence),
        use.pcurve,
        use.edge.orientation,
        wire.reference.orientation
    };
}

/// Uses of each edge with a curve in space by a face.
std::map<int, std::vector<EdgeUse>> edge_uses(const BRep& brep, int face) {

    const brep_face_boundary::Result boundary = boundary_of(brep, face);
    std::map<int, std::vector<EdgeUse>> result;

    for (const brep_face_boundary::Wire& wire : boundary.wires)
        for (size_t i = 0; i < wire.uses.size(); ++i)
            if (!wire.uses[i].degenerated)
                result[wire.uses[i].edge.index].push_back(identity(face, wire, i));

    return result;
}

/// Throw where a face has an internal, external or pcurveless edge use.
void validate_boundary_policy(const BRep& owner, int face, int operand) {

    const brep_face_boundary::Result boundary = boundary_of(owner, face);

    for (const brep_face_boundary::Wire& wire : boundary.wires)
        for (size_t i = 0; i < wire.uses.size(); ++i) {
            const brep_face_boundary::Use& use = wire.uses[i];

            if (!brep_face_boundary::detail::active(wire.reference.orientation) ||
                !brep_face_boundary::detail::active(use.edge.orientation) || use.pcurve < 0)
                throw InventoryError(
                    "Interference inventory does not admit Internal/External boundary uses",
                    {
                        FailureKind::InactiveBoundaryUse,
                        operand,
                        use.edge.index,
                        identity(face, wire, i)
                    }
                );
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// Section curves
// ═══════════════════════════════════════════════════════════════════════════

/// A parameter outside a range by rounding only, moved to the side of the range.
double moved_to_side(double value, const std::pair<double, double>& range) {

    const double scale = std::max(std::abs(range.first), std::abs(range.second));
    const double roundoff = 16.0 * std::numeric_limits<double>::epsilon() * scale;

    for (double side : {range.first, range.second})
        if (value != side && std::abs(value - side) <= roundoff &&
            (value < range.first || value > range.second))
            value = side;

    return value;
}

/// Move the ends of a pcurve that rounding left outside a surface onto its side.
void end_on_surface(NurbsCurve& pcurve, const NurbsSurface& surface) {
    for (int i : {0, pcurve.cv_count() - 1}) {
        Point uv = pcurve.get_cv(i);
        bool moved = false;

        for (int direction = 0; direction < 2; ++direction) {
            const double value = moved_to_side(uv[direction], surface.domain(direction));
            moved = moved || value != uv[direction];
            uv[direction] = value;
        }

        if (moved) {
            const double weight = pcurve.weight(i);
            pcurve.set_cv_4d(
                i,
                uv[0] * weight,
                uv[1] * weight,
                uv[2] * weight,
                weight
            );
        }
    }
}

/// Move a parameter past the end of a closed direction by one turn, false where it is open.
bool turned_inside(const NurbsSurface& surface, int direction, double& value) {

    const std::pair<double, double> domain = surface.domain(direction);

    if (!(value < domain.first) && !(value > domain.second))
        return true;

    if (!surface.is_closed(direction))
        return false;

    if (value < domain.first)
        value += domain.second - domain.first;
    else
        value -= domain.second - domain.first;

    return true;
}

/// Signed offset of a point of one surface from the nearest point of another.
double signed_offset(const NurbsSurface& from, const Point& point) {

    const std::pair<double, double> nearest = from.closest_parameters(point);
    const Vector offset = point - from.point_at(nearest.first, nearest.second);

    return offset.dot(from.normal_at(nearest.first, nearest.second));
}

/// Offsets from a surface of the two points of another a step either side of a common curve.
bool side_offsets(
    const NurbsSurface& along,
    const Point& uv,
    const Vector& across,
    const NurbsSurface& from,
    std::array<double, 2>& offsets
) {

    const Point corner = along.get_cv(0, 0);
    const double step = corner.distance(
        along.get_cv(along.cv_count(0) - 1, along.cv_count(1) - 1)
    ) *
        1e-3;
    const std::vector<Vector> frame = along.evaluate(uv[0], uv[1], 1);
    const Vector& su = frame[2];
    const Vector& sv = frame[1];
    const double uu = su.dot(su);
    const double mixed = su.dot(sv);
    const double vv = sv.dot(sv);
    const double determinant = uu * vv - mixed * mixed;

    if (!(determinant > 0))
        return false;

    const Vector offset = across * step;
    const double a = offset.dot(su);
    const double b = offset.dot(sv);
    const double du = (a * vv - b * mixed) / determinant;
    const double dv = (b * uu - a * mixed) / determinant;
    const std::array<double, 2> signs = {1.0, -1.0};

    for (int side = 0; side < 2; ++side) {
        double u = uv[0] + signs[side] * du;
        double v = uv[1] + signs[side] * dv;

        if (!turned_inside(along, 0, u) || !turned_inside(along, 1, v))
            return false;

        offsets[side] = signed_offset(from, along.point_at(u, v));
    }

    return true;
}

/// Whether two surfaces touch along a curve and part again to one side on both sides of it.
bool touching_only(const FaceCurve& curve, const Operands& operands) {

    const NurbsSurface& first = face_surface(operands.first, curve.first_face);
    const NurbsSurface& second = face_surface(operands.second, curve.second_face);
    const double middle = std::midpoint(curve.world.domain_start(), curve.world.domain_end());
    const Point ua = curve.first_pcurve.point_at(middle);
    const Point ub = curve.second_pcurve.point_at(middle);
    const Vector na = first.normal_at(ua[0], ua[1]);
    const Vector nb = second.normal_at(ub[0], ub[1]);

    if (na.cross(nb).magnitude() > 1e-6 * na.magnitude() * nb.magnitude())
        return false;

    Vector across = curve.world.evaluate(middle, 1)[1].cross(na);

    if (!across.normalize_self())
        return false;

    std::array<double, 2> offsets{};

    if (!side_offsets(
        second,
        ub,
        across,
        first,
        offsets
    ) &&
        !side_offsets(
            first,
            ua,
            across,
            second,
            offsets
        ))
        return false;

    return std::min(std::abs(offsets[0]), std::abs(offsets[1])) > operands.tolerance * 8.0 &&
        offsets[0] * offsets[1] > 0;
}

/// Throw where a pcurve of a section curve is not proved to follow it.
void check_paired(const FaceCurve& curve, const Operands& operands) {

    const std::array<const NurbsCurve*, 2> pcurves = {&curve.first_pcurve, &curve.second_pcurve};
    const std::array<int, 2> faces = {curve.first_face, curve.second_face};

    for (int side = 0; side < 2; ++side)
        if (curve.world.domain() != pcurves[side]->domain() ||
            !follows(
                curve.world,
                *pcurves[side],
                face_surface(operands.owner(side), faces[side]),
                operands.tolerance
            ))
            throw std::runtime_error("Interference lacks whole original paired agreement");
}

/// Add the part of a section curve between two cuts where both faces hold it.
void append_piece(
    FaceResult& result,
    const Operands& operands,
    const NurbsCurve& world,
    const Trace& a,
    const Trace& b,
    const std::array<double, 2>& cut
) {

    const double middle = std::midpoint(cut[0], cut[1]);
    const brep_classify::State in_first = trim_state(a, middle);

    if (in_first == brep_classify::State::Outside)
        return;

    const brep_classify::State in_second = trim_state(b, middle);

    if (in_second == brep_classify::State::Outside)
        return;

    const NurbsSurface& sa = face_surface(a.brep, a.face);
    const NurbsSurface& sb = face_surface(b.brep, b.face);
    FaceCurve curve{
        a.face,
        b.face,
        exact_trim(world, cut[0], cut[1]),
        exact_trim(a.pcurve, cut[0], cut[1]),
        exact_trim(b.pcurve, cut[0], cut[1])
    };
    curve.interior = in_first == brep_classify::State::Inside &&
        in_second == brep_classify::State::Inside;
    end_on_surface(curve.first_pcurve, sa);
    end_on_surface(curve.second_pcurve, sb);
    curve_surface_intersection::inherit(
        curve.world,
        curve.first_pcurve,
        world,
        a.pcurve,
        sa,
        operands.tolerance
    );
    curve_surface_intersection::inherit(
        curve.world,
        curve.second_pcurve,
        world,
        b.pcurve,
        sb,
        operands.tolerance
    );
    check_paired(curve, operands);
    curve.touching = touching_only(curve, operands);
    result.curves.push_back(std::move(curve));
}

/// Add the parts of a section curve that both faces hold, and its crossings of their boundaries.
void append_section(
    FaceResult& result,
    const Operands& operands,
    const NurbsCurve& world,
    const Trace& a,
    const Trace& b
) {

    if (world.domain() != a.pcurve.domain() || world.domain() != b.pcurve.domain())
        throw std::runtime_error("Interference support law has different raw domains");

    const double tolerance = operands.tolerance;
    std::vector<double> cuts = {world.domain_start(), world.domain_end()};
    OriginalTrimLaw law{{a.face, b.face, world, a.pcurve, b.pcurve}, {}};
    trim_parameters(
        a,
        cuts,
        &law.events,
        0
    );
    trim_parameters(
        b,
        cuts,
        &law.events,
        1
    );
    result.original_trim_laws.push_back(std::move(law));
    exact_cuts(cuts, {&world, &a.pcurve, &b.pcurve});
    const bool whole_short = point_sized(
        world,
        world.domain_start(),
        world.domain_end(),
        tolerance
    );

    for (size_t i = 1; i < cuts.size(); ++i) {
        interior_middle(
            cuts[i - 1],
            cuts[i],
            "Interference trim interval has no interior representative"
        );

        if (whole_short ||
            !point_sized(
                world,
                cuts[i - 1],
                cuts[i],
                tolerance
            ))
            append_piece(
                result,
                operands,
                world,
                a,
                b,
                {cuts[i - 1], cuts[i]}
            );
    }
}

void support_curves(
    FaceResult& result,
    const Operands& operands,
    int a,
    int b,
    const surface_section::Result& events
) {

    const double ta = uv_tolerance(face_surface(operands.first, a), operands.tolerance);
    const double tb = uv_tolerance(face_surface(operands.second, b), operands.tolerance);

    for (const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& section : events.curves) {
        const Trace on_first{operands.first, a, std::get<1>(section), ta};
        const Trace on_second{operands.second, b, std::get<2>(section), tb};
        append_section(
            result,
            operands,
            std::get<0>(section),
            on_first,
            on_second
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Edges on a surface
// ═══════════════════════════════════════════════════════════════════════════

/// The parameters of a pcurve on a surface of the same shape, false where a control is not finite.
bool map_to_target(NurbsCurve& pcurve, const nurbs_coincidence::ParameterMap& mapping) {

    const NurbsCurve original = pcurve;
    bool finite = true;

    for (int i = 0; i < pcurve.cv_count(); ++i) {
        const double weight = original.weight(i);
        const double u = mapping.scale[0] * original.cv(i)[mapping.axis[0]] +
            mapping.offset[0] * weight;
        const double v = mapping.scale[1] * original.cv(i)[mapping.axis[1]] +
            mapping.offset[1] * weight;
        finite = finite && std::isfinite(u) && std::isfinite(v) && std::isfinite(weight) &&
            weight > 0 &&
            pcurve.set_cv_4d(
                i,
                u,
                v,
                0,
                weight
            );
    }

    return finite;
}

/// Pcurve on a target surface of an edge's own pcurve, none unless both are proved to follow it.
std::optional<NurbsCurve> carried_pcurve(
    const NurbsCurve& world,
    NurbsCurve pcurve,
    const NurbsSurface& source,
    const NurbsSurface& target,
    const nurbs_coincidence::ParameterMap* mapping,
    double tolerance
) {

    if (!pcurve.set_domain(world.domain_start(), world.domain_end()) ||
        !follows(
            world,
            pcurve,
            source,
            tolerance
        ))
        return std::nullopt;

    if (mapping && !map_to_target(pcurve, *mapping))
        return std::nullopt;

    if (pcurve.domain() != world.domain() || !pcurve_inside_support(pcurve, target) ||
        !follows(
            world,
            pcurve,
            target,
            tolerance
        ))
        return std::nullopt;

    return pcurve;
}

/// Read an edge as lying on a target surface from its pcurves on surfaces of the same shape.
bool original_boundary_overlap(
    curve_surface_intersection::Result& result,
    const BRep& owner,
    const BRepEdge& edge,
    const NurbsSurface& target,
    double tolerance
) {

    const NurbsCurve& world = owner.m_curves_3d[edge.curve_3d_index].nurbs();

    for (const BRepCurveOnSurface& association : edge.pcurves) {
        if (association.surface_index < 0 ||
            association.surface_index >= static_cast<int>(owner.m_surfaces.size()))
            return false;

        const NurbsSurface& source = owner.m_surfaces[association.surface_index].nurbs();
        nurbs_coincidence::ParameterMap mapping;
        const nurbs_coincidence::ParameterMap* mapped = nullptr;

        if (nurbs_coincidence::parameter_mapping(
            source,
            target,
            tolerance,
            mapping
        ))
            mapped = &mapping;

        if (!mapped && !nurbs_coincidence::common_basis_agreement(source, target, tolerance))
            continue;

        if (association.curve_2d_index < 0)
            return false;

        for (int index : {association.curve_2d_index, association.curve_2d_index_2}) {
            if (index < 0)
                continue;

            if (!has_pcurve(owner, index))
                return false;

            std::optional<NurbsCurve> pcurve = carried_pcurve(
                world,
                owner.m_curves_2d[index].nurbs(),
                source,
                target,
                mapped,
                tolerance
            );

            if (!pcurve)
                return false;

            const std::pair<double, double> range = world.domain();
            result.overlaps.push_back({range.first, range.second, std::move(*pcurve)});
        }
    }

    return !result.overlaps.empty();
}

/// The edges of a face of one operand met with a face of the other.
struct BoundaryPass {
    const Operands& operands; // Both solids.
    std::array<int, 2> faces; // Face of each operand.
    int operand; // Operand whose edges are met.
    double uv_tolerance; // Tolerance in parameters of the other face.

    const BRep& source() const {
        return operands.owner(operand);
    }

    const BRep& other() const {
        return operands.owner(1 - operand);
    }

    int own_face() const {
        return faces[operand];
    }

    int other_face() const {
        return faces[1 - operand];
    }

    const NurbsSurface& surface() const {
        return face_surface(other(), other_face());
    }
};

/// One edge of that face.
struct MetEdge {
    int index; // Edge of the source.
    const NurbsCurve& world; // Its curve.
    const std::vector<EdgeUse>& uses; // Its uses by the face.
};

nlohmann::ordered_json use_record(const BRep& source, const EdgeUse& use) {
    return {
        {"face", use.face},
        {"wire", use.wire},
        {"occurrence", use.occurrence},
        {"pcurve_index", use.pcurve},
        {"orientation", static_cast<int>(use.orientation)},
        {"wire_orientation", static_cast<int>(use.wire_orientation)},
        {"pcurve", source.m_curves_2d.at(use.pcurve).nurbs().jsondump()}
    };
}

nlohmann::ordered_json association_record(
    const BRep& source,
    const BRepCurveOnSurface& association
) {

    nlohmann::ordered_json row = {
        {"surface_index", association.surface_index},
        {"primary_index", association.curve_2d_index},
        {"secondary_index", association.curve_2d_index_2}
    };

    if (association.curve_2d_index >= 0)
        row["primary"] = source.m_curves_2d.at(association.curve_2d_index).nurbs().jsondump();

    if (association.curve_2d_index_2 >= 0)
        row["secondary"] = source.m_curves_2d.at(association.curve_2d_index_2).nurbs().jsondump();

    return row;
}

/// Record an incomplete intersection of an edge and a surface.
void observe_boundary_failure(
    const BoundaryPass& pass,
    const MetEdge& met,
    const std::string& failure
) {

    const std::optional<std::string> path = observation_path("LAIKA_SECTION_BOUNDARY_FAILURE");

    if (!path || path->empty())
        return;

    try {
        const BRep& source = pass.source();
        const BRepEdge& edge = source.m_edges[met.index];
        nlohmann::ordered_json selected = nlohmann::ordered_json::array();

        for (const EdgeUse& use : met.uses)
            selected.push_back(use_record(source, use));

        nlohmann::ordered_json aliases = nlohmann::ordered_json::array();

        for (const BRepCurveOnSurface& association : edge.pcurves)
            aliases.push_back(association_record(source, association));

        append_line(
            *path,
            {
                {"first_face", pass.faces[0]},
                {"second_face", pass.faces[1]},
                {"operand", pass.operand},
                {"source_face", pass.own_face()},
                {"edge", met.index},
                {"start_vertex", edge.start_vertex},
                {"end_vertex", edge.end_vertex},
                {"world", met.world.jsondump()},
                {"world_domain", met.world.domain()},
                {"selected_uses", selected},
                {"aliases", aliases},
                {"source_surface", face_surface(source, pass.own_face()).jsondump()},
                {"target_surface", pass.surface().jsondump()},
                {"tolerance", pass.operands.tolerance},
                {"failure", failure}
            }
        );
    } catch (const std::exception& error) {
        std::cerr << "Boundary intersection failure capture failed: " << error.what() << '\n';
    }
}

/// A parameter of an edge moved to a knot or an earlier event within tolerance of it.
double settled_parameter(
    const FaceResult& result,
    const BoundaryPass& pass,
    const MetEdge& edge,
    double t
) {

    const double tolerance = pass.operands.tolerance;

    for (double knot : edge.world.m_nurbsknot)
        if (point_sized(
            edge.world,
            std::min(t, knot),
            std::max(t, knot),
            tolerance
        ))
            t = knot;

    for (const BoundaryEvent& previous : result.boundary_events)
        if (previous.operand == pass.operand && previous.edge == edge.index &&
            point_sized(
                edge.world,
                std::min(t, previous.hit.t),
                std::max(t, previous.hit.t),
                tolerance
            ))
            t = previous.hit.t;

    return t;
}

/// Vertex at an end of an edge, -1 between its ends.
int end_vertex(const BRepEdge& edge, const NurbsCurve& world, double t) {

    if (t == world.domain_start())
        return edge.start_vertex;

    if (t == world.domain_end())
        return edge.end_vertex;

    return -1;
}

/// Add the event of an edge meeting the other face where that face holds the point.
void append_event(
    FaceResult& result,
    const BoundaryPass& pass,
    const MetEdge& edge,
    double t,
    const Point& uv,
    bool tangent
) {

    const NurbsCurve& world = edge.world;

    if (!std::isfinite(t) || t < world.domain_start() || t > world.domain_end() ||
        !std::isfinite(uv[0]) || !std::isfinite(uv[1]))
        throw std::runtime_error("Boundary event has invalid original raw coordinates");

    t = settled_parameter(
        result,
        pass,
        edge,
        t
    );
    const brep_classify::State state = brep_classify::face_uv(
        pass.other(),
        pass.other_face(),
        uv,
        pass.uv_tolerance
    );

    if (state == brep_classify::State::Unknown)
        throw std::runtime_error("Interference boundary trim ownership is unresolved");

    if (state == brep_classify::State::Outside)
        return;

    BoundaryEvent event;
    event.operand = pass.operand;
    event.edge = edge.index;
    event.vertex = end_vertex(pass.source().m_edges[edge.index], world, t);
    event.hit = {world.point_at(t), pass.other_face(), t, uv[0], uv[1], tangent};
    event.uses = edge.uses;
    event.inside = state == brep_classify::State::Inside && !tangent;
    result.boundary_events.push_back(std::move(event));
}

/// The part of an edge between two cuts as a section curve, for one of its uses.
FaceCurve boundary_piece(
    const BoundaryPass& pass,
    const MetEdge& edge,
    const NurbsCurve& on_other,
    const EdgeUse& use,
    const std::array<double, 2>& cut
) {

    const BRep& source = pass.source();

    if (!has_pcurve(source, use.pcurve))
        throw InventoryError(
            "Boundary overlap has no admitted source pcurve",
            {FailureKind::InactiveBoundaryUse, pass.operand, edge.index, use}
        );

    NurbsCurve own = source.m_curves_2d[use.pcurve].nurbs();

    if (!own.set_domain(edge.world.domain_start(), edge.world.domain_end()))
        throw std::runtime_error("Boundary use cannot propose original normalized correspondence");

    std::array<NurbsCurve, 2> pieces;
    pieces[pass.operand] = exact_trim(own, cut[0], cut[1]);
    pieces[1 - pass.operand] = exact_trim(on_other, cut[0], cut[1]);
    FaceCurve curve{
        pass.faces[0],
        pass.faces[1],
        exact_trim(edge.world, cut[0], cut[1]),
        std::move(pieces[0]),
        std::move(pieces[1])
    };
    check_paired(curve, pass.operands);
    curve.touching = touching_only(curve, pass.operands);

    return curve;
}

/// Add the parts of an edge along the other face as section curves and their ends as events.
void append_edge_overlap(
    FaceResult& result,
    const BoundaryPass& pass,
    const MetEdge& edge,
    const curve_surface_intersection::Overlap& overlap
) {

    if (!overlap.pcurve.is_valid())
        throw std::runtime_error("Interference boundary overlap lacks its original law");

    const double tolerance = pass.operands.tolerance;
    const Trace trace{pass.other(), pass.other_face(), overlap.pcurve, pass.uv_tolerance};
    std::vector<double> cuts = {overlap.t0, overlap.t1};
    trim_parameters(trace, cuts);
    exact_cuts(cuts, {&edge.world, &overlap.pcurve});

    for (size_t i = 1; i < cuts.size(); ++i) {
        const double middle = interior_middle(
            cuts[i - 1],
            cuts[i],
            "Boundary overlap has no interior raw representative"
        );

        if (point_sized(
            edge.world,
            cuts[i - 1],
            cuts[i],
            tolerance
        ) ||
            !retained(trace, middle))
            continue;

        for (const EdgeUse& use : edge.uses)
            result.curves.push_back(boundary_piece(
                pass,
                edge,
                overlap.pcurve,
                use,
                {cuts[i - 1], cuts[i]}
            ));
    }

    for (double cut : cuts)
        append_event(
            result,
            pass,
            edge,
            cut,
            overlap.pcurve.point_at(cut),
            true
        );
}

/// Add an edge to a sorted list where it is not in it.
void insert_sorted(std::vector<int>& edges, int edge) {
    if (!std::binary_search(edges.begin(), edges.end(), edge))
        edges.insert(std::upper_bound(edges.begin(), edges.end(), edge), edge);
}

/// Points and ranges of an edge on the other face's surface, found once for all faces that ask.
const curve_surface_intersection::Result& edge_hits(
    const BoundaryPass& pass,
    const MetEdge& edge,
    std::map<std::array<int, 3>, curve_surface_intersection::Result>& met
) {

    const std::array<int, 3> key =
        {pass.operand, edge.index, pass.other().m_faces[pass.other_face()].surface_index};
    const std::map<std::array<int, 3>, curve_surface_intersection::Result>::iterator found =
        met.find(key);

    if (found != met.end())
        return found->second;

    const NurbsSurface& surface = pass.surface();
    const double tolerance = pass.operands.tolerance;
    curve_surface_intersection::Result hits;

    if (!original_boundary_overlap(
        hits,
        pass.source(),
        pass.source().m_edges[edge.index],
        surface,
        tolerance
    ))
        hits = curve_surface_intersection::intersect(edge.world, surface, tolerance);

    return met.emplace(key, std::move(hits)).first->second;
}

/// Add the events and common ranges of the edges of one face with the other.
void boundary_pair(
    FaceResult& result,
    const BoundaryPass& pass,
    std::map<std::array<int, 3>, curve_surface_intersection::Result>& met
) {
    for (const std::pair<const int, std::vector<EdgeUse>>& entry :
        edge_uses(pass.source(), pass.own_face())) {
        const MetEdge edge{entry.first, edge_curve(pass.source(), entry.first), entry.second};
        const curve_surface_intersection::Result& events = edge_hits(pass, edge, met);

        if (!events.complete) {
            observe_boundary_failure(pass, edge, events.failure);
            throw std::runtime_error(events.failure);
        }

        if (!events.overlaps.empty())
            insert_sorted(result.overlapping_edges[pass.operand], edge.index);

        for (const curve_surface_intersection::Hit& hit : events.points)
            append_event(
                result,
                pass,
                edge,
                hit.t,
                {hit.u, hit.v, 0},
                hit.tangent
            );

        for (const curve_surface_intersection::Overlap& overlap : events.overlaps)
            append_edge_overlap(
                result,
                pass,
                edge,
                overlap
            );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Shared points
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a face holds a parameter domain, tried on a grid; only a point is ever excluded.
struct DomainTrim {
    const BRep& brep; // Solid of the face.
    int face; // Face.
    double tolerance; // Tolerance in parameters.
    Point& included; // Receives the parameters found inside.

    surface_point_preimages::Membership operator()(
        const surface_point_preimages::Domain& domain
    ) const {

        const std::array<double, 4>& uv = domain.uv;
        const bool singleton = uv[0] == uv[1] && uv[2] == uv[3];

        for (double u : {0.0, 0.25, 0.5, 0.75, 1.0})
            for (double v : {0.0, 0.25, 0.5, 0.75, 1.0}) {
                const Point point(
                    std::clamp(std::lerp(uv[0], uv[1], u), uv[0], uv[1]),
                    std::clamp(std::lerp(uv[2], uv[3], v), uv[2], uv[3]),
                    0
                );
                const brep_classify::State state = brep_classify::face_uv(
                    brep,
                    face,
                    point,
                    tolerance
                );

                if (state == brep_classify::State::Inside ||
                    state == brep_classify::State::Boundary) {
                    included = point;

                    return surface_point_preimages::Membership::Included;
                }

                if (singleton && state == brep_classify::State::Outside)
                    return surface_point_preimages::Membership::Excluded;

                if (singleton)
                    return surface_point_preimages::Membership::Unresolved;
            }

        return surface_point_preimages::Membership::Unresolved;
    }
};

/// A curve that stays in one homogeneous point over a domain, none where it can not be made.
std::optional<NurbsCurve> constant_curve(
    const std::array<double, 4>& point,
    const std::pair<double, double>& domain
) {

    NurbsCurve constant(
        3,
        true,
        2,
        2
    );
    constant.m_nurbsknot = {domain.first, domain.second};

    for (int end = 0; end < 2; ++end)
        if (!constant.set_cv_4d(
            end,
            point[0],
            point[1],
            point[2],
            point[3]
        ))
            return std::nullopt;

    return constant;
}

/// Whether a pole or apex is met by a shared point, none where that is not decided.
std::optional<bool> meets_degenerate(
    const BRep& owner,
    int face,
    const brep_face_boundary::Use& use,
    const std::array<double, 4>& witness,
    double tolerance
) {

    const double quarter = tolerance * 0.25;

    if (!has_pcurve(owner, use.pcurve) || !(quarter > 0) || !std::isfinite(quarter))
        return std::nullopt;

    const NurbsCurve& pcurve = owner.m_curves_2d[use.pcurve].nurbs();
    const Point& vertex = owner.m_vertices[owner.m_edges[use.edge.index].start_vertex].point;
    const bool same = exact_vertex(vertex, witness);
    std::array<double, 4> point = {vertex[0], vertex[1], vertex[2], 1};

    if (same)
        point = witness;

    const std::optional<NurbsCurve> constant = constant_curve(point, pcurve.domain());

    if (!constant ||
        !follows(
            *constant,
            pcurve,
            face_surface(owner, face),
            quarter
        ))
        return std::nullopt;

    const nurbs_interval::Interval radius = nurbs_interval::Interval(tolerance) +
        nurbs_interval::Interval(quarter);

    if (!same && !excludes_vertex_ball(vertex, witness, radius))
        return std::nullopt;

    return same;
}

/// Add the degenerate edges of a face that a shared point meets.
void degenerate_point_uses(
    FaceResult& result,
    const Operands& operands,
    int operand,
    int face,
    size_t point_index
) {

    const BRep& owner = operands.owner(operand);
    const std::array<double, 4>& witness = result.support_points[point_index].event.exact_witness;
    const brep_face_boundary::Result boundary = boundary_of(owner, face);
    std::map<int, UVOnlyIncidence> related;

    for (const brep_face_boundary::Wire& wire : boundary.wires)
        for (size_t i = 0; i < wire.uses.size(); ++i) {
            const brep_face_boundary::Use& use = wire.uses[i];

            if (!use.degenerated)
                continue;

            const std::optional<bool> met = meets_degenerate(
                owner,
                face,
                use,
                witness,
                operands.tolerance
            );

            if (!met)
                throw InventoryError(
                    "Original degenerate UV-only contact incidence is unresolved",
                    {
                        FailureKind::UnrepresentedDegenerateUse,
                        operand,
                        use.edge.index,
                        identity(face, wire, i)
                    }
                );

            if (!*met)
                continue;

            UVOnlyIncidence& incidence = related[use.edge.index];
            incidence.operand = operand;
            incidence.edge = use.edge.index;
            incidence.vertex = owner.m_edges[use.edge.index].start_vertex;
            incidence.support_point = point_index;
            incidence.uses.push_back(identity(face, wire, i));
            incidence.pcurves.push_back(owner.m_curves_2d[use.pcurve].nurbs());
        }

    for (std::pair<const int, UVOnlyIncidence>& entry : related)
        result.uv_only_incidences.push_back(std::move(entry.second));
}

/// A shared point seen from one operand.
struct PointSide {
    int operand; // Operand.
    int face; // Its face.
    Point uv; // Parameters on it.
    int other_face; // Face of the other operand.
    Point other_uv; // Parameters on that one.
};

PointSide point_side(const SupportPoint& point, int operand) {

    if (operand)
        return {1, point.second_face, point.second_inside, point.first_face, point.first_inside};

    return {0, point.first_face, point.first_inside, point.second_face, point.second_inside};
}

/// Add the event of an edge passing through a shared point.
void append_point_event(
    FaceResult& result,
    const PointSide& side,
    const Point& point,
    const MetEdge& edge,
    int vertex,
    double t
) {

    BoundaryEvent event;
    event.operand = side.operand;
    event.edge = edge.index;
    event.vertex = vertex;
    event.hit = {point, side.other_face, t, side.other_uv[0], side.other_uv[1], true};
    event.uses = edge.uses;
    result.boundary_events.push_back(std::move(event));
}

/// Add the events of an edge that ends in a shared point, false where neither end does.
bool append_end_events(
    FaceResult& result,
    const Operands& operands,
    const PointSide& side,
    const surface_section::PointEvent& event,
    const MetEdge& edge
) {

    const BRepEdge& topology = operands.owner(side.operand).m_edges[edge.index];
    const std::array<int, 2> controls = {0, edge.world.cv_count() - 1};
    const std::array<double, 2> parameters = {edge.world.domain_start(), edge.world.domain_end()};
    const std::array<int, 2> vertices = {topology.start_vertex, topology.end_vertex};
    bool found = false;

    for (int end = 0; end < 2; ++end) {
        if (!projective_cv(edge.world, controls[end], event.exact_witness))
            continue;

        const double t = parameters[end];

        if (!within_quarter_ball(
            edge.world,
            t,
            t,
            event.point,
            operands.tolerance
        ))
            throw std::runtime_error("Point endpoint cannot establish its original incidence");

        append_point_event(
            result,
            side,
            event.point,
            edge,
            vertices[end],
            t
        );
        found = true;
    }

    return found;
}

/// Whether a shared point meets a degenerate edge of an operand.
bool meets_uv_only(const FaceResult& result, size_t point_index, int operand) {

    for (const UVOnlyIncidence& use : result.uv_only_incidences)
        if (use.support_point == point_index && use.operand == operand)
            return true;

    return false;
}

/// Add the events of the edges of a face through a shared point, false where there is none.
bool append_edge_events(
    FaceResult& result,
    const Operands& operands,
    const PointSide& side,
    const surface_section::PointEvent& event
) {

    const BRep& owner = operands.owner(side.operand);
    bool found = false;

    for (const std::pair<const int, std::vector<EdgeUse>>& entry : edge_uses(owner, side.face)) {
        const MetEdge edge{entry.first, edge_curve(owner, entry.first), entry.second};

        if (!edge.world.is_clamped())
            continue;

        found = append_end_events(
            result,
            operands,
            side,
            event,
            edge
        ) ||
            found;

        if (found)
            continue;

        const std::pair<double, double> nearest = Closest::curve_point(edge.world, event.point);

        if (nearest.second <= operands.tolerance * 0.25) {
            append_point_event(
                result,
                side,
                event.point,
                edge,
                -1,
                nearest.first
            );
            found = true;
        }
    }

    return found;
}

/// Add the events and degenerate edges of one operand's face through a shared point.
void point_side_events(
    FaceResult& result,
    const Operands& operands,
    size_t point_index,
    int operand
) {

    const SupportPoint& point = result.support_points[point_index];
    const PointSide side = point_side(point, operand);
    const BRep& owner = operands.owner(operand);
    degenerate_point_uses(
        result,
        operands,
        operand,
        side.face,
        point_index
    );
    const bool found = append_edge_events(
        result,
        operands,
        side,
        point.event
    );
    const double uv_tol = uv_tolerance(face_surface(owner, side.face), operands.tolerance);
    const brep_classify::State state = brep_classify::face_uv(
        owner,
        side.face,
        side.uv,
        uv_tol
    );

    if (state == brep_classify::State::Boundary && !found &&
        !meets_uv_only(result, point_index, operand))
        throw std::runtime_error(
            "Support point needs an unresolved original boundary raw incidence"
        );
}

void point_boundary_events(FaceResult& result, const Operands& operands) {
    for (size_t point_index = 0; point_index < result.support_points.size(); ++point_index)
        if (result.support_points[point_index].retained)
            for (int operand = 0; operand < 2; ++operand)
                point_side_events(
                    result,
                    operands,
                    point_index,
                    operand
                );
}

// ═══════════════════════════════════════════════════════════════════════════
// Nodes
// ═══════════════════════════════════════════════════════════════════════════

/// Intersections of pairs of curves, each made once.
struct MetCurves {
    std::map<std::array<int, 4>, curve_intersection::Result>
        found; // By operand (2 for section curves) and index of both.

    const curve_intersection::Result& events(
        const std::array<int, 4>& key,
        const NurbsCurve& x,
        const NurbsCurve& y,
        double tolerance
    ) {

        std::map<std::array<int, 4>, curve_intersection::Result>::iterator at = found.find(key);

        if (at == found.end())
            at = found.emplace(key, curve_intersection::intersect(x, y, tolerance)).first;

        if (!at->second.complete)
            throw std::runtime_error(at->second.failure);

        return at->second;
    }
};

bool between(double value, double a, double b) {
    return value >= std::min(a, b) && value <= std::max(a, b);
}

/// Whether two curves at two parameters are both proved to pass through a point.
bool both_pass(
    const NurbsCurve& x,
    double tx,
    const NurbsCurve& y,
    double ty,
    const Point& point,
    double tolerance
) {
    return within_quarter_ball(
        x,
        tx,
        tx,
        point,
        tolerance
    ) &&
        within_quarter_ball(
            y,
            ty,
            ty,
            point,
            tolerance
        );
}

/// Whether both events are proved to be one intersection of two curves.
bool shared_hit(
    const curve_intersection::Hit& hit,
    const BoundaryEvent& p,
    const BoundaryEvent& q,
    const NurbsCurve& x,
    const NurbsCurve& y,
    double tolerance
) {
    return interval_event(
        x,
        p.hit.t,
        hit.a,
        q.hit.point,
        tolerance
    ) &&
        interval_event(
            y,
            q.hit.t,
            hit.b,
            q.hit.point,
            tolerance
        );
}

/// Whether a common range holds both events and both curves are proved to pass there.
bool shared_range(
    const curve_intersection::Overlap& overlap,
    const BoundaryEvent& p,
    const BoundaryEvent& q,
    const NurbsCurve& x,
    const NurbsCurve& y,
    double tolerance
) {
    return between(p.hit.t, overlap.a0, overlap.a1) && between(q.hit.t, overlap.b0, overlap.b1) &&
        both_pass(
            x,
            p.hit.t,
            y,
            q.hit.t,
            q.hit.point,
            tolerance
        );
}

/// Whether two events of edges are proved to be one point of both.
bool boundary_equivalent(
    const BoundaryEvent& p,
    const BoundaryEvent& q,
    const Operands& operands,
    MetCurves& met
) {

    const double tolerance = operands.tolerance;
    const NurbsCurve& x = edge_curve(operands.owner(p.operand), p.edge);
    const NurbsCurve& y = edge_curve(operands.owner(q.operand), q.edge);
    const Point& at = q.hit.point;

    if (p.operand == q.operand && p.edge == q.edge)
        return interval_event(
            x,
            p.hit.t,
            q.hit.t,
            at,
            tolerance
        );

    if (x.point_at(p.hit.t).distance(at) > 2.0 * tolerance)
        return false;

    const std::array<int, 4> key = {p.operand, p.edge, q.operand, q.edge};
    const curve_intersection::Result& events = met.events(
        key,
        x,
        y,
        tolerance
    );

    for (const curve_intersection::Hit& hit : events.points)
        if (shared_hit(
            hit,
            p,
            q,
            x,
            y,
            tolerance
        ))
            return true;

    for (const curve_intersection::Overlap& overlap : events.overlaps)
        if (shared_range(
            overlap,
            p,
            q,
            x,
            y,
            tolerance
        ))
            return true;

    return false;
}

/// Whether an overlap covers both curves from end to end.
bool whole_range(
    const curve_intersection::Overlap& common,
    const NurbsCurve& x,
    const NurbsCurve& y
) {
    return std::min(common.a0, common.a1) == x.domain_start() &&
        std::max(common.a0, common.a1) == x.domain_end() &&
        std::min(common.b0, common.b1) == y.domain_start() &&
        std::max(common.b0, common.b1) == y.domain_end();
}

/// Representative of the group a section curve shares its whole range with, else the curve itself.
size_t curve_group(const FaceResult& result, size_t i, double tolerance) {

    const FaceCurve& curve = result.curves[i];

    for (size_t previous : result.curve_representatives) {
        const FaceCurve& other = result.curves[previous];

        if (curve.interior || other.interior)
            continue;

        const curve_intersection::Result events = curve_intersection::intersect(
            curve.world,
            other.world,
            tolerance
        );

        if (!events.complete)
            throw std::runtime_error(events.failure);

        for (const curve_intersection::Overlap& common : events.overlaps)
            if (whole_range(common, curve.world, other.world))
                return previous;
    }

    return i;
}

void group_curves(FaceResult& result, double tolerance) {
    for (size_t i = 0; i < result.curves.size(); ++i) {
        const size_t representative = curve_group(result, i, tolerance);

        if (representative == i)
            result.curve_representatives.push_back(i);

        result.curve_representative.push_back(representative);
    }
}

bool ends_at(const NurbsCurve& curve, const std::array<double, 4>& witness) {
    return curve.is_clamped() &&
        (projective_cv(curve, 0, witness) || projective_cv(curve, curve.cv_count() - 1, witness));
}

/// The node of the same shared point, or the number of nodes where there is none.
size_t support_node(const FaceResult& result, const SupportPoint& point) {

    for (size_t n = 0; n < result.nodes.size(); ++n) {
        const std::vector<size_t>& members = result.nodes[n].support_points;

        if (!members.empty() &&
            same_projective(
                point.event.exact_witness,
                result.support_points[members.front()].event.exact_witness
            ))
            return n;
    }

    return result.nodes.size();
}

/// Gather the shared points into nodes with the degenerate edges they meet.
void support_nodes(FaceResult& result, double tolerance) {
    for (size_t i = 0; i < result.support_points.size(); ++i) {
        SupportPoint& point = result.support_points[i];

        if (!point.retained)
            continue;

        for (const FaceCurve& curve : result.curves) {
            if (ends_at(curve.world, point.event.exact_witness))
                point.isolated = false;
            else if (!detail::curve_excludes_point(curve.world, point.event.point, tolerance))
                throw std::runtime_error("Mixed point/curve branch ownership is unresolved");
        }

        const size_t index = support_node(result, point);

        if (index == result.nodes.size())
            result.nodes.push_back({point.event.point, {}, {}, {}, {}, point.isolated});

        PointNode& node = result.nodes[index];
        node.support_points.push_back(i);

        for (size_t use = 0; use < result.uv_only_incidences.size(); ++use)
            if (result.uv_only_incidences[use].support_point == i)
                node.uv_only_incidences.push_back(use);

        node.isolated = node.isolated && point.isolated;
    }
}

/// Record a section curve through an event, where it is proved to pass through it or to miss it.
void own_event(
    BoundaryEvent& event,
    const NurbsCurve& world,
    const CurveOwnership& ownership,
    double tolerance
) {

    if (detail::owns_point(
        world,
        ownership.target_parameter,
        event.hit.point,
        tolerance
    )) {
        event.owners.push_back(ownership);
        event.isolated = false;

        return;
    }

    if (!detail::curve_excludes_point(world, event.hit.point, tolerance))
        throw InventoryError(
            "CC incidence lacks a direct original target singleton ownership proof",
            {FailureKind::CurvePointOwnership, event.operand, event.edge, event.uses.front()}
        );
}

/// Record a section curve through an event strictly inside both faces, false where not proved.
bool own_inside(
    BoundaryEvent& event,
    const NurbsCurve& world,
    size_t curve,
    double tolerance
) {

    double at = world.domain_start();

    if (!detail::owns_point(
        world,
        at,
        event.hit.point,
        tolerance
    ))
        at = world.domain_end();

    if (!detail::owns_point(
        world,
        at,
        event.hit.point,
        tolerance
    ))
        at = Closest::curve_point(world, event.hit.point).first;

    if (!detail::owns_point(
        world,
        at,
        event.hit.point,
        tolerance
    ))
        return false;

    event.owners.push_back({curve, event.hit.t, at});
    event.isolated = false;

    return true;
}

/// Parameter on the second curve of an event in a common range: in proportion, else the closest.
double common_parameter(
    const BoundaryEvent& event,
    const curve_intersection::Overlap& common,
    const NurbsCurve& world,
    double tolerance
) {

    if (common.a0 == common.a1)
        throw std::runtime_error("Positive common range has a zero source raw interval");

    const double fraction = (event.hit.t - common.a0) / (common.a1 - common.a0);
    const double proposal = std::lerp(common.b0, common.b1, fraction);

    if (detail::owns_point(
        world,
        proposal,
        event.hit.point,
        tolerance
    ))
        return proposal;

    const double closest = Closest::curve_point(world, event.hit.point).first;

    return std::clamp(closest, std::min(common.b0, common.b1), std::max(common.b0, common.b1));
}

/// Record a section curve at each of its intersections with the edge that is the event.
void own_hits(
    BoundaryEvent& event,
    const NurbsCurve& source,
    const NurbsCurve& world,
    size_t curve,
    const curve_intersection::Result& events,
    double tolerance
) {

    for (const curve_intersection::Hit& hit : events.points)
        if (interval_event(
            source,
            event.hit.t,
            hit.a,
            event.hit.point,
            tolerance
        ))
            own_event(
                event,
                world,
                {curve, hit.a, hit.b},
                tolerance
            );

    for (const curve_intersection::Overlap& common : events.overlaps) {
        if (!between(event.hit.t, common.a0, common.a1))
            continue;

        const double at = common_parameter(
            event,
            common,
            world,
            tolerance
        );
        own_event(
            event,
            world,
            {curve, event.hit.t, at},
            tolerance
        );
    }
}

/// Record the section curves through the event of an edge.
void own_curves(
    const FaceResult& result,
    BoundaryEvent& event,
    const Operands& operands,
    MetCurves& met
) {

    const double tolerance = operands.tolerance;
    const NurbsCurve& source = edge_curve(operands.owner(event.operand), event.edge);

    for (size_t i = 0; i < result.curves.size(); ++i) {
        const NurbsCurve& world = result.curves[i].world;

        if (detail::curve_excludes_point(world, event.hit.point, tolerance) ||
            curve_clear(world, event.hit.point, 2.0 * tolerance))
            continue;

        if (event.inside && result.curves[i].interior &&
            own_inside(
                event,
                world,
                i,
                tolerance
            ))
            continue;

        const std::array<int, 4> key = {event.operand, event.edge, 2, static_cast<int>(i)};
        own_hits(
            event,
            source,
            world,
            i,
            met.events(
                key,
                source,
                world,
                tolerance
            ),
            tolerance
        );
    }
}

/// Whether an event is the end of its edge in a shared point of the same two faces.
bool at_support_point(
    const BoundaryEvent& event,
    const SupportPoint& support,
    const NurbsCurve& source
) {

    const PointSide side = point_side(support, event.operand);
    bool incident = false;

    for (const EdgeUse& use : event.uses)
        incident = incident || use.face == side.face;

    if (!incident || event.hit.face != side.other_face || !source.is_clamped())
        return false;

    if (event.hit.t == source.domain_start() &&
        projective_cv(source, 0, support.event.exact_witness))
        return true;

    return event.hit.t == source.domain_end() &&
        projective_cv(source, source.cv_count() - 1, support.event.exact_witness);
}

/// The node an event lies in, or the number of nodes where there is none.
size_t boundary_node(
    const FaceResult& result,
    const BoundaryEvent& event,
    const Operands& operands,
    MetCurves& met
) {

    const NurbsCurve& source = edge_curve(operands.owner(event.operand), event.edge);

    for (size_t n = 0; n < result.nodes.size(); ++n) {
        const PointNode& node = result.nodes[n];

        if (!within_quarter_ball(
            source,
            event.hit.t,
            event.hit.t,
            node.point,
            operands.tolerance
        ))
            continue;

        bool same = false;

        for (size_t j : node.boundary_events)
            same = same ||
                boundary_equivalent(
                    event,
                    result.boundary_events[j],
                    operands,
                    met
                );

        for (size_t j : node.support_points)
            same = same || at_support_point(event, result.support_points[j], source);

        if (same)
            return n;
    }

    return result.nodes.size();
}

/// Gather the events of edges into nodes with the section curves through them.
void boundary_nodes(FaceResult& result, const Operands& operands) {

    MetCurves met;

    for (size_t i = 0; i < result.boundary_events.size(); ++i) {
        BoundaryEvent& event = result.boundary_events[i];
        own_curves(
            result,
            event,
            operands,
            met
        );
        const size_t index = boundary_node(
            result,
            event,
            operands,
            met
        );

        if (index == result.nodes.size())
            result.nodes.push_back({event.hit.point, {}, {}, {}, {}, event.isolated});

        PointNode& node = result.nodes[index];

        for (const CurveOwnership& ownership : event.owners)
            if (!detail::owns_point(
                result.curves[ownership.curve].world,
                ownership.target_parameter,
                node.point,
                operands.tolerance
            ))
                throw InventoryError(
                    "Canonical point center lacks direct target curve ownership",
                    {
                        FailureKind::CurvePointOwnership,
                        event.operand,
                        event.edge,
                        event.uses.front()
                    }
                );

        node.boundary_events.push_back(i);
        node.isolated = node.isolated && event.isolated;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Degenerate edges at nodes
// ═══════════════════════════════════════════════════════════════════════════

bool same_use(const EdgeUse& a, const EdgeUse& b) {
    return a.face == b.face && a.wire == b.wire && a.occurrence == b.occurrence &&
        a.pcurve == b.pcurve && a.orientation == b.orientation &&
        a.wire_orientation == b.wire_orientation;
}

/// Whether a node already holds a use of a degenerate edge, met by a shared point or not.
bool use_recorded(
    const FaceResult& result,
    const PointNode& node,
    int operand,
    int edge,
    const EdgeUse& use
) {

    for (size_t index : node.uv_only_incidences) {
        const UVOnlyIncidence& incidence = result.uv_only_incidences[index];

        if (incidence.operand != operand || incidence.edge != edge)
            continue;

        for (const EdgeUse& image : incidence.uses)
            if (same_use(image, use))
                return true;
    }

    for (size_t index : node.unrepresented_uv_incidences) {
        const UnrepresentedUVIncidence& incidence = result.unrepresented_uv_incidences[index];

        if (incidence.operand == operand && incidence.edge == edge && same_use(incidence.use, use))
            return true;
    }

    return false;
}

/// Record the degenerate edges of a face at the vertex of an event that its node does not hold.
void retain_face_uses(
    FaceResult& result,
    size_t node_index,
    const BoundaryEvent& event,
    const BRep& owner,
    int face
) {

    PointNode& node = result.nodes[node_index];
    const brep_face_boundary::Result boundary = boundary_of(owner, face);

    for (const brep_face_boundary::Wire& wire : boundary.wires)
        for (size_t i = 0; i < wire.uses.size(); ++i) {
            const brep_face_boundary::Use& use = wire.uses[i];

            if (!use.degenerated ||
                !brep_face_boundary::detail::active(wire.reference.orientation) ||
                !brep_face_boundary::detail::active(use.edge.orientation) ||
                owner.m_edges[use.edge.index].start_vertex != event.vertex)
                continue;

            const EdgeUse found = identity(face, wire, i);

            if (use_recorded(
                result,
                node,
                event.operand,
                use.edge.index,
                found
            ))
                continue;

            if (!has_pcurve(owner, use.pcurve))
                throw InventoryError(
                    "Relevant original UV-only use has no admitted pcurve",
                    {FailureKind::InactiveBoundaryUse, event.operand, use.edge.index, found}
                );

            node.unrepresented_uv_incidences.push_back(result.unrepresented_uv_incidences.size());
            result.unrepresented_uv_incidences.push_back({
                event.operand,
                use.edge.index,
                event.vertex,
                node_index,
                found,
                owner.m_curves_2d[use.pcurve].nurbs().domain()
            });
        }
}

void retain_unrepresented_uv_uses(FaceResult& result, const Operands& operands) {
    for (size_t node = 0; node < result.nodes.size(); ++node)
        for (size_t event_index : result.nodes[node].boundary_events) {
            const BoundaryEvent& event = result.boundary_events[event_index];

            if (event.vertex < 0)
                continue;

            for (const EdgeUse& use : event.uses)
                retain_face_uses(
                    result,
                    node,
                    event,
                    operands.owner(event.operand),
                    use.face
                );
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// Ends of section curves
// ═══════════════════════════════════════════════════════════════════════════

/// An end of a section curve that lies on no node.
struct OpenEnd {
    FaceCurve* curve; // Section curve.
    int end; // 0 at its start, 1 at its end.
    double t; // Parameter.
    Point at; // Point.

    int& node() const {
        return curve->nodes[end];
    }
};

/// Set the node of each end that lies on just one; returns the ends that lie on none.
std::vector<OpenEnd> place_ends(FaceResult& result, double tolerance) {

    std::vector<OpenEnd> open;

    for (FaceCurve& curve : result.curves) {
        const std::array<double, 2> parameters = {
            curve.world.domain_start(),
            curve.world.domain_end()
        };

        for (int end = 0; end < 2; ++end) {
            const double t = parameters[end];
            const Point at = curve.world.point_at(t);
            int found = -1;
            int count = 0;

            for (size_t n = 0; n < result.nodes.size(); ++n)
                if (at.distance(result.nodes[n].point) <= tolerance &&
                    detail::owns_point(
                        curve.world,
                        t,
                        result.nodes[n].point,
                        tolerance
                    )) {
                    found = static_cast<int>(n);
                    ++count;
                }

            if (count == 1)
                curve.nodes[end] = found;

            if (count == 0)
                open.push_back({&curve, end, t, at});
        }
    }

    return open;
}

/// Give open ends of one pair of faces that meet a common joint.
void join_ends(FaceResult& result, const std::vector<OpenEnd>& open, double tolerance) {
    for (size_t i = 0; i < open.size(); ++i) {
        const OpenEnd& a = open[i];

        if (a.node() >= 0)
            continue;

        const int joint = static_cast<int>(result.nodes.size() + result.joints.size());

        for (size_t j = i + 1; j < open.size(); ++j) {
            const OpenEnd& b = open[j];

            if (b.node() < 0 && b.curve->first_face == a.curve->first_face &&
                b.curve->second_face == a.curve->second_face && b.at.distance(a.at) <= tolerance &&
                detail::owns_point(
                    b.curve->world,
                    b.t,
                    a.at,
                    tolerance
                )) {
                a.node() = joint;
                b.node() = joint;
            }
        }

        if (a.node() >= 0)
            result.joints.push_back(a.at);
    }
}

/// Whether two interior curves of one pair of faces may be one curve found twice.
bool may_be_twins(const FaceCurve& x, const FaceCurve& y, double tolerance) {

    if (!x.interior || !y.interior || x.first_face != y.first_face ||
        x.second_face != y.second_face)
        return false;

    if (std::minmax(x.nodes[0], x.nodes[1]) != std::minmax(y.nodes[0], y.nodes[1]))
        return false;

    const double middle = std::midpoint(y.world.domain_start(), y.world.domain_end());

    return !curve_clear(x.world, y.world.point_at(middle), 4.0 * tolerance);
}

/// Set the node or joint of each end, and drop the interior mark of curves that may be twins.
void curve_nodes(FaceResult& result, double tolerance) {

    join_ends(result, place_ends(result, tolerance), tolerance);

    for (size_t i = 0; i < result.curves.size(); ++i)
        for (size_t j = i + 1; j < result.curves.size(); ++j)
            if (may_be_twins(result.curves[i], result.curves[j], tolerance)) {
                result.curves[i].interior = false;
                result.curves[j].interior = false;
            }
}

// ═══════════════════════════════════════════════════════════════════════════
// Inventory
// ═══════════════════════════════════════════════════════════════════════════

/// Add the shared points of two surfaces and whether the faces hold them.
void append_support_points(
    FaceResult& result,
    const Operands& operands,
    PairCoverage& receipt,
    const std::vector<surface_section::PointEvent>& points
) {

    const int a = receipt.first_face;
    const int b = receipt.second_face;
    const double ta = uv_tolerance(face_surface(operands.first, a), operands.tolerance);
    const double tb = uv_tolerance(face_surface(operands.second, b), operands.tolerance);

    for (const surface_section::PointEvent& point : points) {
        Point ua;
        Point ub;
        const surface_point_preimages::Membership ma = surface_point_preimages::trimmed_membership(
            point.first_preimages,
            DomainTrim{operands.first, a, ta, ua}
        );
        const surface_point_preimages::Membership mb = surface_point_preimages::trimmed_membership(
            point.second_preimages,
            DomainTrim{operands.second, b, tb, ub}
        );
        const bool included = ma == surface_point_preimages::Membership::Included &&
            mb == surface_point_preimages::Membership::Included;
        result.support_points.push_back({a, b, point, ua, ub, ma, mb, included, true});

        if (ma == surface_point_preimages::Membership::Excluded ||
            mb == surface_point_preimages::Membership::Excluded) {
            receipt.trim_ownership_complete = true;
            continue;
        }

        if (!included)
            throw std::runtime_error("Original support point trim ownership is unresolved");

        receipt.trim_ownership_complete = point.first_preimages.complete &&
            point.second_preimages.complete;
    }
}

/// Add everything one pair of faces shares.
void interfere_pair(
    FaceResult& result,
    const Operands& operands,
    int a,
    int b,
    std::map<std::array<int, 3>, curve_surface_intersection::Result>& met
) {

    const NurbsSurface& sa = face_surface(operands.first, a);
    const NurbsSurface& sb = face_surface(operands.second, b);
    result.coverage.push_back({a, b});
    PairCoverage& receipt = result.coverage.back();

    if (excluded(sa, sb, operands.tolerance)) {
        receipt.support = surface_section::Coverage::OriginalDomainExcluded;
        receipt.trim_ownership_complete = true;

        return;
    }

    const surface_section::Result events = surface_section::intersect(sa, sb, operands.tolerance);
    receipt.support = events.coverage;
    receipt.unresolved_domains = events.unresolved_domains;
    receipt.failure = events.failure;

    if (!events.complete)
        throw std::runtime_error(events.failure);

    append_support_points(
        result,
        operands,
        receipt,
        events.points
    );

    if (events.coincident)
        result.overlaps.push_back({a, b});

    support_curves(
        result,
        operands,
        a,
        b,
        events
    );

    if (events.coverage == surface_section::Coverage::OriginalDomainExcluded)
        receipt.trim_ownership_complete = true;

    if (surface_section::qualified(events.coverage))
        return;

    const double ta = uv_tolerance(sa, operands.tolerance);
    const double tb = uv_tolerance(sb, operands.tolerance);
    boundary_pair(result, {operands, {a, b}, 0, tb}, met);
    boundary_pair(result, {operands, {a, b}, 1, ta}, met);
}

void build_inventory(
    FaceResult& result,
    const Operands& operands,
    const std::vector<int>& first_faces,
    const std::vector<int>& second_faces
) {

    std::map<std::array<int, 3>, curve_surface_intersection::Result> met;

    for (int face : first_faces)
        validate_boundary_policy(operands.first, face, 0);

    for (int face : second_faces)
        validate_boundary_policy(operands.second, face, 1);

    for (int a : first_faces)
        for (int b : second_faces)
            interfere_pair(
                result,
                operands,
                a,
                b,
                met
            );

    point_boundary_events(result, operands);
    support_nodes(result, operands.tolerance);
    boundary_nodes(result, operands);
    curve_nodes(result, operands.tolerance);
    group_curves(result, operands.tolerance);
    retain_unrepresented_uv_uses(result, operands);
    result.boundary_ownership_complete = result.unrepresented_uv_incidences.empty();
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public functions
// ═══════════════════════════════════════════════════════════════════════════

CurveResult curve(const NurbsCurve& input, const BRep& brep, double tolerance) {

    check_input(brep, tolerance);
    CurveResult result;

    try {
        for (int face : active_faces(brep)) {
            const NurbsSurface& surface = face_surface(brep, face);
            const double uv_tol = uv_tolerance(surface, tolerance);
            const curve_surface_intersection::Result events = curve_surface_intersection::intersect(
                input,
                surface,
                tolerance
            );

            if (!events.complete)
                throw std::runtime_error(events.failure);

            for (const curve_surface_intersection::Hit& hit : events.points) {
                const brep_classify::State state = brep_classify::face_uv(
                    brep,
                    face,
                    {hit.u, hit.v, 0},
                    uv_tol
                );

                if (state == brep_classify::State::Unknown)
                    throw std::runtime_error(
                        "Native curve/face hit has unresolved trim classification"
                    );

                if (state != brep_classify::State::Outside)
                    result.points.push_back({hit.point, face, hit.t, hit.u, hit.v, hit.tangent});
            }

            for (const curve_surface_intersection::Overlap& overlap : events.overlaps)
                append_overlap(
                    result,
                    {brep, face, overlap.pcurve, uv_tol},
                    overlap.t0,
                    overlap.t1
                );
        }

        std::sort(result.points.begin(), result.points.end(), earlier);
    } catch (const std::runtime_error& error) {
        result.complete = false;
        result.failure = error.what();
    }

    return result;
}

FaceResult faces(const BRep& first, const BRep& second, double tolerance) {

    check_input(first, tolerance);
    check_input(second, tolerance);
    const Operands operands{first, second, tolerance};
    FaceResult result;
    int first_face = -1;
    int second_face = -1;

    try {
        for (int a : active_faces(first)) {
            first_face = a;
            const NurbsSurface& surface = face_surface(first, a);
            const Bounds box(surface);
            const double ta = uv_tolerance(surface, tolerance);

            for (int b : active_faces(second)) {
                second_face = b;

                if (box.overlaps(Bounds(face_surface(second, b)), tolerance))
                    section_pair(
                        result,
                        operands,
                        a,
                        b,
                        ta
                    );
            }
        }
    } catch (const std::runtime_error& error) {
        result.complete = false;
        result.failure = std::string(error.what()) + "; face pair " + std::to_string(first_face) +
            "," + std::to_string(second_face);
    }

    return result;
}

FaceResult interferences(const BRep& first, const BRep& second, double tolerance) {

    if (!first.is_nurbs() || !second.is_nurbs())
        return interferences(first.as_nurbs(), second.as_nurbs(), tolerance);

    check_input(first, tolerance);
    check_input(second, tolerance);
    const std::vector<int> first_faces = active_faces(first);
    const std::vector<int> second_faces = active_faces(second);
    FaceResult result;
    result.expected_pairs = first_faces.size() * second_faces.size();

    try {
        build_inventory(
            result,
            {first, second, tolerance},
            first_faces,
            second_faces
        );
    } catch (const InventoryError& error) {
        result.complete = false;
        result.failure = error.what();
        result.unresolved_incidences.push_back(error.incidence);
    } catch (const std::runtime_error& error) {
        result.complete = false;
        result.failure = error.what();
    }

    return result;
}

}
