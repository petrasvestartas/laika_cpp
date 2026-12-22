#include "split.h"
#include "brep_acceptance.h"
#include "brep_classify.h"
#include "brep_face_boundary.h"
#include "closest.h"
#include "curve_intersection.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "line.h"
#include "nurbs_bounds.h"
#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include "polyline.h"
#include "spatial_rtree.h"
#include "split_event_ownership.h"
#include "vector.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_cpp::split {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Internal arrangement types
// ═══════════════════════════════════════════════════════════════════════════

constexpr double EPSILON = 1e-12; // Relative parameter and determinant zero tolerance.
constexpr BRepOrientation FORWARD = BRepOrientation::Forward; // Forward curve orientation.
constexpr BRepOrientation REVERSED = BRepOrientation::Reversed; // Reversed curve orientation.
constexpr size_t WORK_LIMIT = 200000; // Hard upper bound on subdivision and graph steps.

/// Axis-aligned 3D bounding box around control points of a NURBS curve.
struct Bounds {
    std::array<double, 3> lo{}; // Minimum corner coordinates.
    std::array<double, 3> hi{}; // Maximum corner coordinates.

    /// Build control-point bounding box of curve.
    explicit Bounds(const NurbsCurve& curve) {
        Point p = curve.get_cv(0);
        for (int d = 0; d < 3; ++d) {
            lo[d] = p[d];
            hi[d] = p[d];
        }

        for (int i = 1; i < curve.cv_count(); ++i) {
            p = curve.get_cv(i);
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
    }

    /// Return Euclidean length of the bounding-box diagonal.
    double diagonal() const {
        return std::hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    }

    /// Return true when this box overlaps other expanded by tolerance.
    bool overlaps(const Bounds& other, double tolerance) const {
        for (int d = 0; d < 3; ++d) {
            if (hi[d] + tolerance < other.lo[d] || other.hi[d] + tolerance < lo[d])
                return false;
        }

        return true;
    }
};

/// Pair of subdivided curve segments queued for 3D intersection testing.
struct Pair {
    NurbsCurve a; // Sub-segment of first curve.
    NurbsCurve b; // Sub-segment of second curve.
    int depth = 0; // Recursive subdivision depth.
};

/// Single curve sub-segment queued for adaptive flatness subdivision.
struct Part {
    NurbsCurve curve; // Active curve piece.
    int depth = 0; // Recursive subdivision depth.
};

/// Face boundary edge or cutter curve paired in 3D world and 2D UV spaces.
struct Source {
    int edge = -1; // BRep edge index, or -1 for a cutter.
    NurbsCurve world; // 3D world-space NURBS curve.
    NurbsCurve uv; // 2D surface parameter-space NURBS curve.
    int section = -1; // Section curve identifier.
    int first_vertex = -1; // Start BRep vertex index.
    int last_vertex = -1; // End BRep vertex index.
    int family = -1; // Placed section family id.
};

/// Oriented parameter sub-interval [a, b] along one arrangement Source.
struct Run {
    size_t source = 0; // Index into sources table.
    double a = 0.0; // Traversal start parameter.
    double b = 0.0; // Traversal end parameter.
};

/// Single knot span of a Source 2D UV curve with accumulated cut events.
struct Span {
    size_t source = 0; // Index into sources table.
    double a = 0.0; // Knot-span start parameter.
    double b = 0.0; // Knot-span end parameter.
    std::vector<double> cuts; // Raw cut parameters including span endpoints.
    mutable NurbsCurve curve; // Lazily trimmed 2D span NURBS curve.
    std::vector<double> events{}; // Intersection and overlap event parameters.
    std::vector<ArrangementPointIncidence> point_incidence{}; // Raw point intersection pairs.
    std::vector<double> nonpoint_events{}; // Self or overlap event parameters.
};

/// Directed half-edge in the planar 2D UV arrangement graph.
struct Directed {
    size_t b = 0; // Head graph vertex index.
    Run run; // Parameter run along owning source curve.
};

/// Planar 2D UV arrangement graph with twin half-edges at index ^ 1.
struct Graph {
    std::vector<Directed> edges; // Paired directed half-edges.
    std::vector<std::vector<size_t>> outgoing; // Counterclockwise outgoing half-edges per node.
    std::vector<bool> events; // True on nodes created by intersection or overlap events.
    std::vector<std::vector<ArrangementPointIncidence>> point_incidence; // Incidences per node.
    std::vector<bool> nonpoint_events; // True on nodes carrying overlap or self events.
    std::vector<ArrangementVertexOwnership> vertex_owned_intervals; // Certified vertex intervals.
};

/// Closed directed cycle of UV runs with exact or sampled signed area.
struct Cycle {
    double area = 0.0; // Signed 2D parameter-space area.
    double margin = 0.0; // Certified error bound on closed-form area before sampling.
    std::vector<Run> loop; // Merged runs across smooth non-event knots.
    std::vector<Run> runs; // Unmerged per-half-edge runs in cycle order.
    std::vector<NurbsCurve> curves; // Lazily trimmed 2D curve pieces per run.
    std::vector<Point> points; // Lazily sampled 2D polygon vertices.
    std::vector<size_t> edges; // Sorted undirected graph edge indices.
};

/// Closed-form line-integral area, arc length, and quadrature defect of one undirected edge.
struct Swept {
    double area = 0.0; // Integral of u dv - v du along run.
    double gross = 0.0; // Integral of |u dv| + |v du| for rounding bound.
    double length = 0.0; // 2D UV arc length.
    double defect = 0.0; // Quadrature plus chord-flatness error bound.
    Point first; // 2D UV start point.
    Point last; // 2D UV end point.
};

/// Newly constructed BRep edge cut from an arrangement Source over [lo, hi].
struct Piece {
    size_t source = 0; // Index into sources table.
    double lo = 0.0; // Start parameter on 3D world curve.
    double hi = 0.0; // End parameter on 3D world curve.
    int edge = -1; // Output BRep edge index.
};

// ═══════════════════════════════════════════════════════════════════════════
// Input validation
// ═══════════════════════════════════════════════════════════════════════════

/// Throw std::invalid_argument with message when condition is false.
void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::invalid_argument(std::string(message));
}

/// Validate that split tolerance is finite and strictly positive.
void check_tolerance(double tolerance) {
    require(
        std::isfinite(tolerance) && tolerance > 0.0,
        "Split tolerance must be finite and positive"
    );
}

/// Validate that curve is valid with finite control points and positive weights.
void check_curve(const NurbsCurve& curve) {
    require(curve.is_valid(), "Split requires valid curves");

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point p = curve.get_cv(i);
        const double w = curve.weight(i);
        const bool finite_cv =
            std::isfinite(p[0]) &&
            std::isfinite(p[1]) &&
            std::isfinite(p[2]) &&
            std::isfinite(w) &&
            w > 0.0;
        require(
            finite_cv,
            "Split requires finite controls and positive rational weights"
        );
    }
}

/// Validate that surface is valid with finite control points and positive weights.
void check_surface(const NurbsSurface& surface) {
    require(surface.is_valid(), "Split requires a valid NURBS surface");

    for (int i = 0; i < surface.cv_count(0); ++i) {
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point p = surface.get_cv(i, j);
            const double w = surface.weight(i, j);
            const bool finite_cv =
                std::isfinite(p[0]) &&
                std::isfinite(p[1]) &&
                std::isfinite(p[2]) &&
                std::isfinite(w) &&
                w > 0.0;
            require(
                finite_cv,
                "Split requires finite surface controls and positive rational weights"
            );
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Curve parameter intervals and projection
// ═══════════════════════════════════════════════════════════════════════════

/// Return copy of curve trimmed to [a, b] clamped within its domain.
NurbsCurve interval(
    const NurbsCurve& curve,
    double a,
    double b
) {
    const double lo = curve.domain_start();
    const double hi = curve.domain_end();
    a = std::clamp(a, lo, hi);
    b = std::clamp(b, lo, hi);
    require(b > a, "Split produced an empty curve interval");

    NurbsCurve result;
    const bool trimmed = curve_intersection::trim_piece(
        curve,
        a,
        b,
        result
    );
    if (!trimmed) {
        result = curve;
        if (a > lo || b < hi)
            require(result.trim(a, b), "Kernel refused a split interval");
    }

    result.refresh_guid();
    return result;
}

/// Return exact closest parameter and distance from point onto a degree-1 NURBS curve.
std::pair<double, double> closest_segments(
    const NurbsCurve& curve,
    const Point& point,
    double t
) {
    const std::vector<double> spans = curve.get_span_vector();
    double best = std::numeric_limits<double>::infinity();

    for (size_t i = 1; i < spans.size(); ++i) {
        const Point a = curve.point_at(spans[i - 1]);
        const Point b = curve.point_at(spans[i]);
        const Vector v = b - a;
        const double length2 = v.dot(v);
        if (length2 <= EPSILON * EPSILON)
            continue;

        const double fraction = std::clamp((point - a).dot(v) / length2, 0.0, 1.0);
        const NurbsCurve segment = interval(curve, spans[i - 1], spans[i]);
        const double w0 = segment.weight(0);
        const double w1 = segment.weight(segment.cv_count() - 1);
        const double normalized = fraction * w0 / (w1 * (1.0 - fraction) + fraction * w0);
        const double candidate = spans[i - 1] + normalized * (spans[i] - spans[i - 1]);
        const double gap = curve.point_at(candidate).distance(point);
        if (gap < best) {
            best = gap;
            t = candidate;
        }
    }

    return {t, curve.point_at(t).distance(point)};
}

/// Return Newton-polished closest parameter and 3D distance from point to curve.
std::pair<double, double> closest(const NurbsCurve& curve, const Point& point) {
    double t = Closest::curve_point(curve, point).first;
    if (curve.degree() == 1)
        return closest_segments(curve, point, t);

    const double lo = curve.domain_start();
    const double hi = curve.domain_end();

    for (int i = 0; i < 24; ++i) {
        const std::vector<Vector> eval = curve.evaluate(t, 1);
        const Vector d = eval[1];
        const Vector r = eval[0] - Vector(point[0], point[1], point[2]);
        const double dd = d.dot(d);
        if (dd <= EPSILON * EPSILON)
            break;

        const double next = std::clamp(t - d.dot(r) / dd, lo, hi);
        if (std::abs(next - t) <= EPSILON * (hi - lo)) {
            t = next;
            break;
        }

        t = next;
    }

    return {t, curve.point_at(t).distance(point)};
}

/// Sort, clamp to [lo, hi], and deduplicate near-equal split parameters.
std::vector<double> unique_parameters(
    std::vector<double> values,
    double lo,
    double hi
) {
    std::sort(values.begin(), values.end());
    std::vector<double> result;

    for (double value : values) {
        value = std::clamp(value, lo, hi);
        if (result.empty() || value - result.back() > (hi - lo) * EPSILON * 16.0)
            result.push_back(value);
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Isolated 3D curve-curve intersection
// ═══════════════════════════════════════════════════════════════════════════

/// Return true when interval control bounds of curve lie within tolerance of its chord.
bool flat(const NurbsCurve& curve, double tolerance) {
    const Point a = curve.point_at_start();
    const Point b = curve.point_at_end();
    const Vector v = b - a;
    const double length2 = v.dot(v);
    const nurbs_interval::Interval allowed =
        nurbs_interval::Interval(tolerance) * nurbs_interval::Interval(tolerance);

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point p = curve.get_cv(i);
        double t = 0.0;
        if (length2 > 0.0)
            t = std::clamp((p - a).dot(v) / length2, 0.0, 1.0);

        const double* cv = curve.cv(i);
        const nurbs_interval::Interval weight(curve.weight(i));
        nurbs_interval::Interval squared;

        for (int d = 0; d < 3; ++d) {
            double raw_c = 0.0;
            if (d < curve.dimension())
                raw_c = cv[d];

            const nurbs_interval::Interval control = nurbs_interval::Interval(raw_c) / weight;
            const nurbs_interval::Interval chord =
                nurbs_interval::Interval(a[d]) +
                nurbs_interval::Interval(t) *
                    (nurbs_interval::Interval(b[d]) - nurbs_interval::Interval(a[d]));
            const nurbs_interval::Interval distance(nurbs_interval::magnitude(control - chord));
            squared = squared + distance * distance;
        }

        if (!nurbs_interval::finite(squared) || squared.hi > allowed.lo)
            return false;
    }

    return true;
}

/// Refine curve-curve intersection seed (ta, tb) on (a, b) by Gauss-Newton iteration.
std::pair<double, double> refine(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double ta,
    double tb
) {
    const double a0 = a.domain_start();
    const double a1 = a.domain_end();
    const double b0 = b.domain_start();
    const double b1 = b.domain_end();

    for (int k = 0; k < 40; ++k) {
        const std::vector<Vector> da = a.evaluate(ta, 1);
        const std::vector<Vector> db = b.evaluate(tb, 1);
        const Vector r = da[0] - db[0];
        const Vector u = da[1];
        const Vector v = db[1];
        const double aa = u.dot(u);
        const double ab = u.dot(v);
        const double bb = v.dot(v);
        const double det = aa * bb - ab * ab;
        if (det <= EPSILON * EPSILON * aa * bb)
            break;

        const double ar = u.dot(r);
        const double br = v.dot(r);
        const double na = std::clamp(ta + (-bb * ar + ab * br) / det, a0, a1);
        const double nb = std::clamp(tb + (-ab * ar + aa * br) / det, b0, b1);
        const bool converged =
            std::abs(na - ta) < EPSILON * (a1 - a0) &&
            std::abs(nb - tb) < EPSILON * (b1 - b0);
        ta = na;
        tb = nb;
        if (converged)
            break;
    }

    return {ta, tb};
}

/// Reject flat curve segments in pair when they overlap collinearly beyond tolerance.
void check_overlap(const Pair& pair, double tolerance) {
    const Point ap = pair.a.point_at_start();
    const Point aq = pair.a.point_at_end();
    const Point bp = pair.b.point_at_start();
    const Point bq = pair.b.point_at_end();
    const Vector u = aq - ap;
    const Vector v = bq - bp;
    const double aa = u.dot(u);
    const double ab = u.dot(v);
    const double vv = v.dot(v);
    const bool parallel =
        aa > tolerance * tolerance &&
        vv > tolerance * tolerance &&
        aa * vv - ab * ab < EPSILON * EPSILON * aa * vv;
    if (!parallel)
        return;

    const double t0 = (bp - ap).dot(u) / aa;
    const double t1 = (bq - ap).dot(u) / aa;
    const double gap = bp.distance(ap + u * t0);
    const double shared = std::min(1.0, std::max(t0, t1)) - std::max(0.0, std::min(t0, t1));
    if (gap <= tolerance && shared > tolerance / std::sqrt(aa))
        throw std::invalid_argument("Overlapping curves do not define isolated split points");
}

/// Return true when candidate intersection (ta, tb) matches an existing hit within 2*tolerance.
bool duplicate(
    const NurbsCurve& a,
    const NurbsCurve& b,
    const std::vector<std::pair<double, double>>& hits,
    double ta,
    double tb,
    double tolerance
) {
    const Point pa = a.point_at(ta);
    const Point pb = b.point_at(tb);
    for (const std::pair<double, double>& hit : hits) {
        const bool near_a =
            a.point_at(hit.first).distance(pa) <= tolerance * 2.0 &&
            a.point_at((hit.first + ta) * 0.5).distance(pa) <= tolerance * 2.0;
        const bool near_b =
            b.point_at(hit.second).distance(pb) <= tolerance * 2.0 &&
            b.point_at((hit.second + tb) * 0.5).distance(pb) <= tolerance * 2.0;
        if (near_a && near_b)
            return true;
    }

    return false;
}

/// Refine and append isolated intersection hit between flat segments in pair.
void add_hit(
    const NurbsCurve& a,
    const NurbsCurve& b,
    const Pair& pair,
    double tolerance,
    std::vector<std::pair<double, double>>& hits
) {
    check_overlap(pair, tolerance);

    double ta = 0.0;
    double tb = 0.0;
    double d = 0.0;
    std::tie(ta, tb, d) = Closest::curve_curve(pair.a, pair.b);
    if (d > tolerance * 2.0)
        return;

    std::tie(ta, tb) = refine(
        pair.a,
        pair.b,
        ta,
        tb
    );
    if (a.point_at(ta).distance(b.point_at(tb)) > tolerance)
        return;

    const bool is_dup = duplicate(
        a,
        b,
        hits,
        ta,
        tb,
        tolerance
    );
    if (!is_dup)
        hits.emplace_back(ta, tb);
}

/// Bisect the larger-diagonal curve segment of pair and push sub-pairs onto work.
void subdivide(
    const Pair& pair,
    const Bounds& ba,
    const Bounds& bb,
    std::vector<Pair>& work
) {
    if (ba.diagonal() >= bb.diagonal()) {
        const double lo = pair.a.domain_start();
        const double hi = pair.a.domain_end();
        const double mid = (lo + hi) * 0.5;
        work.push_back({interval(pair.a, lo, mid), pair.b, pair.depth + 1});
        work.push_back({interval(pair.a, mid, hi), pair.b, pair.depth + 1});
        return;
    }

    const double lo = pair.b.domain_start();
    const double hi = pair.b.domain_end();
    const double mid = (lo + hi) * 0.5;
    work.push_back({pair.a, interval(pair.b, lo, mid), pair.depth + 1});
    work.push_back({pair.a, interval(pair.b, mid, hi), pair.depth + 1});
}

/// Find sorted isolated parameter pairs where 3D curves a and b intersect within tolerance.
std::vector<std::pair<double, double>> intersections(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance,
    size_t& budget
) {
    const std::vector<double> av = a.get_span_vector();
    const std::vector<double> bv = b.get_span_vector();
    require(av.size() > 1 && bv.size() > 1, "Split requires nonempty curve spans");
    require(
        av.size() - 1 <= budget / (bv.size() - 1),
        "Curve intersection exceeds the bounded split workload"
    );

    std::vector<Pair> work;
    for (size_t i = 1; i < av.size(); ++i) {
        for (size_t j = 1; j < bv.size(); ++j)
            work.push_back({interval(a, av[i - 1], av[i]), interval(b, bv[j - 1], bv[j]), 0});
    }

    std::vector<std::pair<double, double>> hits;
    while (!work.empty()) {
        require(budget > 0, "Curve intersection exceeds the bounded split workload");
        --budget;

        const Pair pair = std::move(work.back());
        work.pop_back();
        const Bounds ba(pair.a);
        const Bounds bb(pair.b);
        if (!ba.overlaps(bb, tolerance))
            continue;

        if ((flat(pair.a, tolerance * 0.1) && flat(pair.b, tolerance * 0.1)) || pair.depth >= 48) {
            add_hit(
                a,
                b,
                pair,
                tolerance,
                hits
            );
        } else {
            subdivide(
                pair,
                ba,
                bb,
                work
            );
        }
    }

    std::sort(hits.begin(), hits.end());
    return hits;
}

// ═══════════════════════════════════════════════════════════════════════════
// Trim polygons and point-in-loop classification
// ═══════════════════════════════════════════════════════════════════════════

/// Pull 3D curve back onto parameter space of surface within tolerance.
std::vector<NurbsCurve> pullback(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    double tolerance
) {
    const bool bilinear =
        surface.m_cv_count[0] == 2 &&
        surface.m_cv_count[1] == 2 &&
        surface.m_order[0] == 2 &&
        surface.m_order[1] == 2 &&
        !surface.m_is_rat;
    if (!bilinear) {
        return Closest::surface_curve(
            surface,
            curve,
            0.0,
            0.0,
            tolerance
        );
    }

    const Point p = surface.get_cv(0, 0);
    const Vector u = surface.get_cv(1, 0) - p;
    const Vector v = surface.get_cv(0, 1) - p;
    const Point last = surface.get_cv(1, 1);
    const double uu = u.dot(u);
    const double uv = u.dot(v);
    const double vv = v.dot(v);
    const double det = uu * vv - uv * uv;
    const bool parallelogram =
        det > EPSILON * EPSILON * uu * vv &&
        last.distance(p + u + v) <= tolerance;
    if (!parallelogram) {
        return Closest::surface_curve(
            surface,
            curve,
            0.0,
            0.0,
            tolerance
        );
    }

    NurbsCurve result = curve;
    result.refresh_guid();
    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = surface.domain(0);
    std::tie(v0, v1) = surface.domain(1);

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point q = curve.get_cv(i);
        const Vector d = q - p;
        const double du = d.dot(u);
        const double dv = d.dot(v);
        const double a = (du * vv - dv * uv) / det;
        const double b = (dv * uu - du * uv) / det;
        if (q.distance(p + u * a + v * b) > tolerance)
            return {};

        const double w = curve.weight(i);
        const bool set_ok = result.set_cv_4d(
            i,
            (u0 + a * (u1 - u0)) * w,
            (v0 + b * (v1 - v0)) * w,
            0.0,
            w
        );
        require(set_ok, "Kernel refused a pullback control");
    }

    return {result};
}

/// Integrate signed area between single-span 2D curve piece and its straight chord.
double chord_area(const NurbsCurve& piece) {
    if (piece.degree() < 2)
        return 0.0;

    constexpr std::array<std::array<double, 2>, 5> NODES = {{
        {-0.9061798459386640, 0.2369268850561891},
        {-0.5384693101056831, 0.4786286704993665},
        {0.0, 0.5688888888888889},
        {0.5384693101056831, 0.4786286704993665},
        {0.9061798459386640, 0.2369268850561891},
    }};
    const Point start = piece.point_at_start();
    const double lo = piece.domain_start();
    const double hi = piece.domain_end();
    double area = 0.0;

    for (const std::array<double, 2>& node : NODES) {
        std::array<xyz, 3> d{};
        if (!piece.jet(0.5 * (lo + hi + node[0] * (hi - lo)), 1, d))
            continue;
        area += node[1] * ((d[0][0] - start[0]) * d[1][1] - (d[0][1] - start[1]) * d[1][0]);
    }

    return 0.25 * (hi - lo) * area;
}

/// Sample 2D curve adaptively into a flat polyline while accumulating sub-chord area.
std::vector<Point> polygon(
    const NurbsCurve& curve,
    double tolerance,
    double& chords
) {
    tolerance = std::max(tolerance, Bounds(curve).diagonal() * 1e-4);
    const std::vector<double> spans = curve.get_span_vector();
    std::vector<Part> work;
    for (size_t i = spans.size(); i > 1; --i)
        work.push_back({interval(curve, spans[i - 2], spans[i - 1]), 0});

    std::vector<Point> result;
    size_t visited = 0;

    while (!work.empty()) {
        ++visited;
        if (visited > WORK_LIMIT) {
            throw SamplingError(
                curve,
                work.back().curve,
                tolerance,
                visited
            );
        }

        const Part part = std::move(work.back());
        work.pop_back();
        if (flat(part.curve, tolerance * 0.25)) {
            result.push_back(part.curve.point_at_start());
            chords += chord_area(part.curve);
            continue;
        }

        require(part.depth < 40, "Trim sampling exceeds parameter precision");
        const double lo = part.curve.domain_start();
        const double hi = part.curve.domain_end();
        const double mid = (lo + hi) * 0.5;
        work.push_back({interval(part.curve, mid, hi), part.depth + 1});
        work.push_back({interval(part.curve, lo, mid), part.depth + 1});
    }

    return result;
}

/// Compute outward-rounded 2D UV box enclosing active basis control points at parameter.
std::pair<std::array<double, 2>, std::array<double, 2>> span_bounds(
    const NurbsCurve& curve,
    double parameter
) {
    const double infinity = std::numeric_limits<double>::infinity();
    std::array<double, 2> lo = {infinity, infinity};
    std::array<double, 2> hi = {-infinity, -infinity};
    const int first = nurbsknot::find_span(
        curve.order(),
        curve.cv_count(),
        curve.m_nurbsknot,
        parameter
    );

    for (int i = first; i < first + curve.order(); ++i) {
        const Point point = curve.get_cv(i);
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], std::nextafter(point[d], -infinity));
            hi[d] = std::max(hi[d], std::nextafter(point[d], infinity));
            require(
                std::isfinite(lo[d]) && std::isfinite(hi[d]),
                "Face split bounds exceed floating-point resolution"
            );
        }
    }

    return {lo, hi};
}

/// Return true when 2D point p lies inside closed curve loop by +X ray casting.
bool inside(
    const Point& p,
    const std::vector<NurbsCurve>& loop,
    double tolerance
) {
    bool result = false;
    std::vector<Part> work;
    std::vector<const NurbsCurve*> ends;
    for (const NurbsCurve& curve : loop)
        ends.push_back(&curve);

    const double height = brep_classify::clear_ray_height(ends, p[1], tolerance);
    const double eps = std::numeric_limits<double>::epsilon();

    for (const NurbsCurve& curve : loop) {
        const std::vector<double> spans = curve.get_span_vector();
        for (size_t i = 1; i < spans.size(); ++i) {
            const std::pair<std::array<double, 2>, std::array<double, 2>> bnd =
                span_bounds(curve, std::midpoint(spans[i - 1], spans[i]));
            const std::array<double, 2>& lo = bnd.first;
            const std::array<double, 2>& hi = bnd.second;
            const double scale = std::max({
                std::abs(lo[0]),
                std::abs(hi[0]),
                std::abs(lo[1]),
                std::abs(hi[1]),
                std::abs(height),
                std::abs(p[0]),
            });
            const double slack = 1024.0 * eps * scale;
            if (!(lo[1] - slack > height || hi[1] + slack <= height || hi[0] + slack < p[0]))
                work.push_back({interval(curve, spans[i - 1], spans[i]), 0});
        }
    }

    size_t visited = 0;
    while (!work.empty()) {
        ++visited;
        require(visited <= WORK_LIMIT, "Trim loop test exceeds the bounded workload");
        const Part part = std::move(work.back());
        work.pop_back();

        const Bounds box(part.curve);
        if (box.lo[1] > height || box.hi[1] <= height || box.hi[0] < p[0])
            continue;

        const Point a = part.curve.point_at_start();
        const Point b = part.curve.point_at_end();
        const bool across = (a[1] > height) != (b[1] > height);
        if (box.lo[0] > p[0]) {
            result = result != across;
            continue;
        }

        if (flat(part.curve, tolerance * 0.25)) {
            if (across && p[0] < (b[0] - a[0]) * (height - a[1]) / (b[1] - a[1]) + a[0])
                result = !result;
            continue;
        }

        require(part.depth < 40, "Trim loop test exceeds parameter precision");
        const double lo = part.curve.domain_start();
        const double hi = part.curve.domain_end();
        const double mid = (lo + hi) * 0.5;
        work.push_back({interval(part.curve, mid, hi), part.depth + 1});
        work.push_back({interval(part.curve, lo, mid), part.depth + 1});
    }

    return result;
}

/// Return true when 2D point p lies inside outer loop loops[0] and outside all hole loops.
bool inside_loops(
    const Point& p,
    const std::vector<std::vector<NurbsCurve>>& loops,
    double tolerance
) {
    if (loops.empty() || !inside(p, loops[0], tolerance))
        return false;

    for (size_t i = 1; i < loops.size(); ++i) {
        if (inside(p, loops[i], tolerance))
            return false;
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Trim arrangement span pruning and monotonicity certificates
// ═══════════════════════════════════════════════════════════════════════════

/// SpatialRTree hit callback recording candidate overlapping span pairs.
struct SpanPairCollector {
    std::vector<std::pair<size_t, size_t>>* pairs = nullptr; // Destination pair buffer.
    size_t current = 0; // Right-hand span index currently queried.

    /// Append candidate pair (j, current) and continue R-tree traversal.
    bool operator()(size_t j) const {
        require(pairs->size() < WORK_LIMIT, "Face split candidates exceed the bounded workload");
        pairs->emplace_back(j, current);
        return true;
    }
};

/// Collect sorted candidate overlapping knot-span pairs via 2D R-tree broadphase.
std::vector<std::pair<size_t, size_t>> span_candidates(
    const std::vector<Source>& sources,
    const std::vector<Span>& spans,
    double tolerance,
    ArrangementDiagnostic* diagnostic
) {
    SpatialRTree<size_t, double, 2> tree;
    std::vector<std::pair<size_t, size_t>> pairs;
    const double infinity = std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < spans.size(); ++i) {
        const std::pair<std::array<double, 2>, std::array<double, 2>> bounds =
            span_bounds(sources[spans[i].source].uv, spans[i].a);
        std::array<double, 2> lo{};
        std::array<double, 2> hi{};
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::nextafter(bounds.first[d] - tolerance, -infinity);
            hi[d] = std::nextafter(bounds.second[d] + tolerance, infinity);
        }

        if (diagnostic != nullptr) {
            const Source& source = sources[spans[i].source];
            diagnostic->span_boxes.push_back({
                spans[i].source,
                source.edge,
                source.section,
                spans[i].a,
                spans[i].b,
                bounds.first,
                bounds.second,
                lo,
                hi,
            });
        }

        tree.search(lo.data(), hi.data(), SpanPairCollector{&pairs, i});
        tree.insert(bounds.first.data(), bounds.second.data(), i);
    }

    std::sort(pairs.begin(), pairs.end());
    if (diagnostic != nullptr)
        diagnostic->candidate_pairs = pairs;

    return pairs;
}

/// Evaluate outward interval enclosure of curve - point at a single parameter.
bool eval_point_bounds_at_param(
    const NurbsCurve& curve,
    const Point& point,
    double parameter,
    nurbs_interval::CurveBounds& bounds
) {
    const std::vector<nurbs_interval::Homogeneous> data = nurbs_interval::curve_controls(
        curve,
        {parameter, parameter},
        {point[0], point[1], point[2]}
    );
    bool first = true;
    for (const nurbs_interval::Homogeneous& cv : data) {
        if (!(cv[3].lo > 0.0))
            return false;

        for (int d = 0; d < 3; ++d) {
            const nurbs_interval::Interval coordinate = cv[d] / cv[3];
            if (!nurbs_interval::finite(coordinate))
                return false;

            if (first)
                bounds.point[d] = coordinate;
            else
                bounds.point[d] = nurbs_interval::interval_hull(bounds.point[d], coordinate);
        }
        first = false;
    }

    return !first;
}

/// Return true when curve(parameter) is provably outside the squared tolerance ball around point.
bool point_param_outside_ball(
    const NurbsCurve& curve,
    const Point& point,
    double parameter,
    const nurbs_interval::Interval& allowed,
    nurbs_interval::CurveBounds& bounds,
    bool& taken
) {
    taken = eval_point_bounds_at_param(
        curve,
        point,
        parameter,
        bounds
    );
    if (!taken)
        return false;

    nurbs_interval::Interval lower;
    for (const nurbs_interval::Interval& coordinate : bounds.point) {
        double nearest = 0.0;
        if (coordinate.lo > 0.0)
            nearest = coordinate.lo;
        else if (coordinate.hi < 0.0)
            nearest = -coordinate.hi;

        const nurbs_interval::Interval distance(nearest);
        lower = lower + distance * distance;
    }

    return nurbs_interval::finite(lower) && lower.lo > allowed.hi;
}

/// Return true when curve([a, b]) lies wholly inside the closed tolerance ball around point.
bool vertex_interval(
    const NurbsCurve& curve,
    double a,
    double b,
    const Point& point,
    double tolerance
) {
    const nurbs_interval::Interval allowed =
        nurbs_interval::Interval(tolerance) * nurbs_interval::Interval(tolerance);
    nurbs_interval::CurveBounds bounds;
    bool taken = false;

    const bool b_out = point_param_outside_ball(
        curve,
        point,
        b,
        allowed,
        bounds,
        taken
    );
    if (b_out)
        return false;

    if (a != b) {
        const bool a_out = point_param_outside_ball(
            curve,
            point,
            a,
            allowed,
            bounds,
            taken
        );
        if (a_out)
            return false;
    }

    if (a == b) {
        if (!taken)
            return false;
    } else {
        const bool got_bounds = nurbs_interval::curve_bounds(
            curve,
            {std::min(a, b), std::max(a, b)},
            {point[0], point[1], point[2]},
            bounds
        );
        if (!got_bounds)
            return false;
    }

    nurbs_interval::Interval squared;
    for (const nurbs_interval::Interval& coordinate : bounds.point) {
        const nurbs_interval::Interval distance(nurbs_interval::magnitude(coordinate));
        squared = squared + distance * distance;
    }

    return nurbs_interval::finite(squared) && squared.hi <= allowed.lo;
}

/// Project homogeneous control points of curve onto 2D direction d as intervals.
std::vector<nurbs_interval::Interval> along(
    const NurbsCurve& curve,
    const std::array<double, 2>& d
) {
    std::vector<nurbs_interval::Interval> values;
    for (int i = 0; i < curve.cv_count(); ++i) {
        const double* cv = curve.cv(i);
        double w = 1.0;
        if (curve.is_rational())
            w = cv[curve.dimension()];

        const nurbs_interval::Interval num =
            nurbs_interval::Interval(d[0]) * cv[0] +
            nurbs_interval::Interval(d[1]) * cv[1];
        values.push_back(num / nurbs_interval::Interval(w));
    }

    return values;
}

/// Return 1 when interval sequence strictly rises, -1 when it strictly falls, else 0.
int sense(const std::vector<nurbs_interval::Interval>& values) {
    bool rising = true;
    bool falling = true;
    for (size_t i = 1; i < values.size(); ++i) {
        rising = rising && values[i - 1].hi < values[i].lo;
        falling = falling && values[i].hi < values[i - 1].lo;
    }

    if (rising)
        return 1;
    if (falling)
        return -1;
    return 0;
}

/// Return candidate 2D projection directions from coordinate axes and curve chords.
std::vector<std::array<double, 2>> directions(const NurbsCurve& a, const NurbsCurve& b) {
    std::vector<std::array<double, 2>> result = {{1.0, 0.0}, {0.0, 1.0}};
    const std::array<const NurbsCurve*, 2> curves = {&a, &b};
    for (const NurbsCurve* curve : curves) {
        const Point first = curve->point_at_start();
        const Point last = curve->point_at_end();
        result.push_back({last[0] - first[0], last[1] - first[1]});
    }

    return result;
}

/// Return maximum projection span along 2D direction d of two points within tolerance.
nurbs_interval::Interval reach(const std::array<double, 2>& d, double tolerance) {
    const nurbs_interval::Interval l1 =
        nurbs_interval::Interval(std::abs(d[0])) +
        nurbs_interval::Interval(std::abs(d[1]));
    return l1 * nurbs_interval::Interval(tolerance);
}

/// Return true when curve is 2D/3D and has no interior knot multiplicity above degree.
bool continuous(const NurbsCurve& curve) {
    const std::vector<double>& knots = curve.m_nurbsknot;
    for (size_t i = 0, end = 0; i < knots.size(); i = end) {
        end = i + 1;
        while (end < knots.size() && knots[end] == knots[i])
            ++end;

        if (knots[i] > curve.domain_start() &&
            knots[i] < curve.domain_end() &&
            end - i > static_cast<size_t>(curve.degree()))
            return false;
    }

    return curve.dimension() >= 2 && curve.dimension() <= 3;
}

/// Return true when clamped curve is provably self-intersection-free by directional monotonicity.
bool simple(const NurbsCurve& curve, double tolerance) {
    for (const std::array<double, 2>& d : directions(curve, curve)) {
        const std::vector<nurbs_interval::Interval> values = along(curve, d);
        const int s = sense(values);
        if (s != 0 && curve.is_clamped()) {
            const nurbs_interval::Interval span =
                (values.back() - values.front()) * nurbs_interval::Interval(s);
            if (span.lo > reach(d, tolerance).hi)
                return true;
        }
    }

    return false;
}

/// Project 2D interval points onto direction d and append scalar intervals to out.
void append_projected_uv_intervals(
    const std::vector<std::array<nurbs_interval::Interval, 2>>& points,
    const std::array<double, 2>& d,
    std::vector<nurbs_interval::Interval>& out
) {
    for (const std::array<nurbs_interval::Interval, 2>& p : points) {
        out.push_back(
            nurbs_interval::Interval(d[0]) * p[0] +
            nurbs_interval::Interval(d[1]) * p[1]
        );
    }
}

/// Return true when closed clamped curve meets itself only at its closing endpoint.
bool closed_simple(const NurbsCurve& curve, double tolerance) {
    const Point first = curve.get_cv(0);
    const Point last = curve.get_cv(curve.cv_count() - 1);
    const std::vector<double> knots = curve.get_span_vector();
    if (!curve.is_clamped() || first[0] != last[0] || first[1] != last[1] || knots.size() < 4)
        return false;

    std::vector<std::vector<std::array<nurbs_interval::Interval, 2>>> spans;
    std::vector<std::array<nurbs_interval::Interval, 2>> boxes;

    for (size_t i = 1; i < knots.size(); ++i) {
        const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
            curve,
            {knots[i - 1], knots[i]},
            {0.0, 0.0, 0.0}
        );
        if (controls.empty())
            return false;

        spans.emplace_back();
        std::vector<std::array<nurbs_interval::Interval, 2>>& points = spans.back();
        for (const nurbs_interval::Homogeneous& c : controls) {
            if (!(c[3].lo > 0.0))
                return false;

            points.push_back({c[0] / c[3], c[1] / c[3]});
            boxes.resize(spans.size(), points.back());
            for (int d = 0; d < 2; ++d)
                boxes.back()[d] = nurbs_interval::interval_hull(boxes.back()[d], points.back()[d]);
        }
    }

    const size_t n = spans.size();
    const double apart_tol = reach({1.0, 0.0}, tolerance).hi;

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const bool next = j == i + 1;
            const bool closing = i == 0 && j == n - 1;
            if (!next && !closing) {
                const bool separated =
                    (boxes[j][0] - boxes[i][0]).lo > apart_tol ||
                    (boxes[i][0] - boxes[j][0]).lo > apart_tol ||
                    (boxes[j][1] - boxes[i][1]).lo > apart_tol ||
                    (boxes[i][1] - boxes[j][1]).lo > apart_tol;
                if (separated)
                    continue;
            }

            size_t ix = i;
            size_t iy = j;
            if (closing) {
                ix = j;
                iy = i;
            }

            const std::vector<std::array<nurbs_interval::Interval, 2>>& x = spans[ix];
            const std::vector<std::array<nurbs_interval::Interval, 2>>& y = spans[iy];
            const std::array<double, 2> chord = {
                y.back()[0].lo - x.front()[0].lo,
                y.back()[1].lo - x.front()[1].lo,
            };
            const std::array<double, 2> centers = {
                boxes[j][0].lo + boxes[j][0].hi - boxes[i][0].lo - boxes[i][0].hi,
                boxes[j][1].lo + boxes[j][1].hi - boxes[i][1].lo - boxes[i][1].hi,
            };
            const std::array<std::array<double, 2>, 4> dirs = {{
                {1.0, 0.0},
                {0.0, 1.0},
                chord,
                centers,
            }};

            bool proved = false;
            for (const std::array<double, 2>& d : dirs) {
                std::vector<nurbs_interval::Interval> a;
                std::vector<nurbs_interval::Interval> b;
                append_projected_uv_intervals(x, d, a);
                append_projected_uv_intervals(y, d, b);

                if (next || closing) {
                    a.back() = nurbs_interval::interval_hull(a.back(), b.front());
                    a.insert(a.end(), b.begin() + 1, b.end());
                    proved = sense(a) != 0;
                } else {
                    nurbs_interval::Interval ha = a.front();
                    nurbs_interval::Interval hb = b.front();
                    for (const nurbs_interval::Interval& v : a)
                        ha = nurbs_interval::interval_hull(ha, v);
                    for (const nurbs_interval::Interval& v : b)
                        hb = nurbs_interval::interval_hull(hb, v);
                    const double gap = reach(d, tolerance).hi;
                    proved = (hb - ha).lo > gap || (ha - hb).lo > gap;
                }

                if (proved)
                    break;
            }

            if (!proved)
                return false;
        }
    }

    return true;
}

/// Evaluate coordinate k of control point i on curve as a dehomogenized interval.
nurbs_interval::Interval control_coord_interval(
    const NurbsCurve& curve,
    int i,
    int k
) {
    const double* cv = curve.cv(i);
    double w = 1.0;
    if (curve.is_rational())
        w = cv[curve.dimension()];

    return nurbs_interval::Interval(cv[k]) / nurbs_interval::Interval(w);
}

/// Return true when every control-polygon step of curve stays within 60 degrees of s * d.
bool steep(
    const NurbsCurve& curve,
    const std::array<double, 2>& d,
    int s
) {
    if (curve.is_rational() && curve.cv_count() != curve.order())
        return false;

    const nurbs_interval::Interval squared =
        nurbs_interval::Interval(d[0]) * nurbs_interval::Interval(d[0]) +
        nurbs_interval::Interval(d[1]) * nurbs_interval::Interval(d[1]);

    for (int i = 1; i < curve.cv_count(); ++i) {
        const nurbs_interval::Interval x =
            control_coord_interval(curve, i, 0) - control_coord_interval(curve, i - 1, 0);
        const nurbs_interval::Interval y =
            control_coord_interval(curve, i, 1) - control_coord_interval(curve, i - 1, 1);
        const nurbs_interval::Interval dot =
            (nurbs_interval::Interval(d[0]) * x + nurbs_interval::Interval(d[1]) * y) *
            nurbs_interval::Interval(s);
        const nurbs_interval::Interval lhs = nurbs_interval::Interval(4.0) * dot * dot;
        const nurbs_interval::Interval rhs = squared * (x * x + y * y);
        if (!(dot.lo > 0.0 && lhs.lo >= rhs.hi))
            return false;
    }

    return true;
}

/// Return true when 2D points p and q coincide with one of the shared endpoint nodes.
bool matches_shared_node(
    const std::vector<Point>& nodes,
    const Point& p,
    const Point& q
) {
    if (p[0] != q[0] || p[1] != q[1])
        return false;

    for (const Point& n : nodes) {
        if (n[0] == p[0] && n[1] == p[1])
            return true;
    }

    return false;
}

/// Return true when curves a and b are provably apart beyond tolerance except at shared nodes.
bool apart(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance,
    const std::vector<Point>& nodes
) {
    for (const std::array<double, 2>& d : directions(a, b)) {
        const std::vector<nurbs_interval::Interval> x = along(a, d);
        const std::vector<nurbs_interval::Interval> y = along(b, d);
        const int sx = sense(x);
        const int sy = sense(y);
        if (sx == 0 || sy == 0)
            continue;

        nurbs_interval::Interval x_lo = x.back();
        nurbs_interval::Interval x_hi = x.front();
        int ia_lo = a.cv_count() - 1;
        int ia_hi = 0;
        if (sx > 0) {
            x_lo = x.front();
            x_hi = x.back();
            ia_lo = 0;
            ia_hi = a.cv_count() - 1;
        }

        nurbs_interval::Interval y_lo = y.back();
        nurbs_interval::Interval y_hi = y.front();
        int ib_lo = b.cv_count() - 1;
        int ib_hi = 0;
        if (sy > 0) {
            y_lo = y.front();
            y_hi = y.back();
            ib_lo = 0;
            ib_hi = b.cv_count() - 1;
        }

        const double gap = reach(d, tolerance).hi;
        if ((y_lo - x_hi).lo > gap || (x_lo - y_hi).lo > gap)
            return true;

        if (!a.is_clamped() || !b.is_clamped() || !steep(a, d, sx) || !steep(b, d, sy))
            continue;

        const Point a_hi = a.get_cv(ia_hi);
        const Point a_lo = a.get_cv(ia_lo);
        const Point b_hi = b.get_cv(ib_hi);
        const Point b_lo = b.get_cv(ib_lo);
        if (matches_shared_node(nodes, a_hi, b_lo) || matches_shared_node(nodes, b_hi, a_lo))
            return true;
    }

    return false;
}

/// Record all 2D self-intersection and closed-endpoint events onto affected knot spans.
void self_events(
    std::vector<Span>& spans,
    const std::vector<Source>& sources,
    double tolerance
) {
    for (size_t source = 0; source < sources.size(); ++source) {
        const NurbsCurve& uv = sources[source].uv;
        const bool searchable = continuous(uv);
        if (searchable && simple(uv, tolerance))
            continue;

        curve_self_intersection::Result events;
        if (searchable && closed_simple(uv, tolerance))
            events.endpoints.push_back({
                uv.point_at_start(),
                uv.domain_start(),
                uv.domain_end(),
                false,
            });
        else
            events = curve_self_intersection::intersect(uv, tolerance);

        if (!events.complete) {
            throw SelfIntersectionError(
                sources[source].world,
                sources[source].uv,
                events,
                source,
                sources[source].edge,
                sources[source].section,
                tolerance
            );
        }

        const std::array<const std::vector<curve_intersection::Hit>*, 2> hit_lists = {
            &events.points,
            &events.endpoints,
        };
        for (const std::vector<curve_intersection::Hit>* hits : hit_lists) {
            for (const curve_intersection::Hit& hit : *hits) {
                for (Span& span : spans) {
                    if (span.source != source)
                        continue;

                    const std::array<double, 2> params = {hit.a, hit.b};
                    for (double parameter : params) {
                        if (parameter < span.a || parameter > span.b)
                            continue;

                        span.cuts.push_back(parameter);
                        span.events.push_back(parameter);
                        const Source& owner = sources[source];
                        const detail::EventSource original{
                            &owner.uv,
                            owner.edge >= 0,
                            owner.first_vertex,
                            owner.last_vertex,
                        };
                        if (hits == &events.endpoints &&
                            detail::closed_endpoint_pair(original, hit.a, hit.b)) {
                            double other_param = hit.a;
                            if (parameter == hit.a)
                                other_param = hit.b;

                            span.point_incidence.push_back({
                                source,
                                source,
                                parameter,
                                other_param,
                                owner.uv.domain_start(),
                                owner.uv.domain_end(),
                                owner.uv.domain_start(),
                                owner.uv.domain_end(),
                            });
                        } else {
                            span.nonpoint_events.push_back(parameter);
                        }
                    }
                }
            }
        }
    }
}

/// Return cached 2D trimmed curve of span, constructing it lazily on first access.
const NurbsCurve& span_curve(const Span& span, const std::vector<Source>& sources) {
    if (span.curve.m_cv.empty())
        span.curve = interval(sources[span.source].uv, span.a, span.b);

    return span.curve;
}

/// Translate curve control points in place by -origin when exact in floating-point arithmetic.
bool translate_curve_exact(NurbsCurve& curve, const Point& origin) {
    if (curve.dimension() < 1 || curve.dimension() > 3)
        return false;

    for (int i = 0; i < curve.cv_count(); ++i) {
        double* cv = curve.cv(i);
        double weight = 1.0;
        if (curve.is_rational())
            weight = cv[curve.dimension()];

        for (int d = 0; d < curve.dimension(); ++d) {
            const double product = origin[d] * weight;
            double local = 0.0;
            const bool prod_eq = nurbs_coincidence::exact_products_equal(
                origin[d],
                weight,
                product,
                1.0
            );
            if (!prod_eq || !nurbs_coincidence::exact_difference(cv[d], product, local))
                return false;
            cv[d] = local;
        }
    }

    return true;
}

/// Intersect 2D curves a and b for raw parameter events, shifting to local origin when exact.
curve_intersection::Result parameter_events(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance
) {
    const Point origin = a.get_cv(0);
    NurbsCurve first = a;
    NurbsCurve second = b;
    if (!translate_curve_exact(first, origin) || !translate_curve_exact(second, origin))
        return curve_intersection::intersect(a, b, tolerance);

    return curve_intersection::intersect(first, second, tolerance);
}

/// Return true when any overlap in overlaps spans more than one vertex tolerance ball on uv.
bool has_nonpoint_overlap(
    const NurbsCurve& uv,
    const std::vector<curve_intersection::Overlap>& overlaps,
    double tolerance
) {
    for (const curve_intersection::Overlap& overlap : overlaps) {
        const bool is_pt = vertex_interval(
            uv,
            std::min(overlap.a0, overlap.a1),
            std::max(overlap.a0, overlap.a1),
            uv.point_at(overlap.a0),
            tolerance
        );
        if (!is_pt)
            return true;
    }

    return false;
}

/// Partition all sources into knot spans and accumulate self and mutual intersection events.
std::vector<Span> compute_spans(
    const std::vector<Source>& sources,
    double tolerance,
    ArrangementDiagnostic* diagnostic,
    bool& placed
) {
    std::vector<Span> spans;
    for (size_t si = 0; si < sources.size(); ++si) {
        std::vector<double> knots = sources[si].uv.get_span_vector();
        if (knots.size() == 2 && sources[si].uv.is_closed()) {
            const double lo = knots.front();
            const double hi = knots.back();
            knots = {lo, lo + (hi - lo) * 0.25, (lo + hi) * 0.5, lo + (hi - lo) * 0.75, hi};
        }

        for (size_t i = 1; i < knots.size(); ++i) {
            require(spans.size() < WORK_LIMIT, "Face split spans exceed the bounded workload");
            spans.push_back({si, knots[i - 1], knots[i], {knots[i - 1], knots[i]}, NurbsCurve()});
        }
    }

    require(!spans.empty(), "Face split requires nonempty spans");
    if (placed) {
        for (Span& span : spans) {
            const std::array<double, 2> ends = {
                sources[span.source].uv.domain_start(),
                sources[span.source].uv.domain_end(),
            };
            for (double end : ends) {
                if (end == span.a || end == span.b)
                    span.events.push_back(end);
            }
        }
    }

    self_events(spans, sources, tolerance);
    const std::vector<std::pair<size_t, size_t>> candidates = span_candidates(
        sources,
        spans,
        tolerance,
        diagnostic
    );

    for (const std::pair<size_t, size_t>& pair : candidates) {
        const size_t i = pair.first;
        const size_t j = pair.second;
        if (spans[i].source == spans[j].source)
            continue;

        const Source& first = sources[spans[i].source];
        const Source& second = sources[spans[j].source];
        if (placed) {
            if (first.edge >= 0 || second.edge >= 0 || first.family != second.family)
                continue;

            const std::vector<Point> end_nodes = {
                first.uv.point_at_start(),
                first.uv.point_at_end(),
                second.uv.point_at_start(),
                second.uv.point_at_end(),
            };
            const bool is_apart = apart(
                span_curve(spans[i], sources),
                span_curve(spans[j], sources),
                tolerance,
                end_nodes
            );
            if (is_apart)
                continue;
        }

        const curve_intersection::Result events = parameter_events(
            span_curve(spans[i], sources),
            span_curve(spans[j], sources),
            tolerance
        );
        require(events.complete, events.failure);

        if (placed && has_nonpoint_overlap(first.uv, events.overlaps, tolerance)) {
            placed = false;
            return compute_spans(
                sources,
                tolerance,
                diagnostic,
                placed
            );
        }

        if (diagnostic != nullptr &&
            (sources[spans[i].source].edge < 0) != (sources[spans[j].source].edge < 0)) {
            ArrangementPairDiagnostic row;
            row.first_source = spans[i].source;
            row.second_source = spans[j].source;
            row.first = span_curve(spans[i], sources);
            row.second = span_curve(spans[j], sources);
            row.overlaps = events.overlaps.size();
            for (const curve_intersection::Hit& hit : events.points) {
                row.first_hits.push_back(hit.a);
                row.second_hits.push_back(hit.b);
            }
            diagnostic->boundary_cut_pairs.push_back(std::move(row));
        }

        for (const curve_intersection::Hit& hit : events.points) {
            spans[i].point_incidence.push_back({
                spans[i].source,
                spans[j].source,
                hit.a,
                hit.b,
                spans[i].a,
                spans[i].b,
                spans[j].a,
                spans[j].b,
            });
            spans[j].point_incidence.push_back({
                spans[j].source,
                spans[i].source,
                hit.b,
                hit.a,
                spans[j].a,
                spans[j].b,
                spans[i].a,
                spans[i].b,
            });
            spans[i].cuts.push_back(hit.a);
            spans[j].cuts.push_back(hit.b);
            if (spans[i].source != spans[j].source || hit.a != hit.b) {
                spans[i].events.push_back(hit.a);
                spans[j].events.push_back(hit.b);
            }
        }

        for (const curve_intersection::Overlap& overlap : events.overlaps) {
            spans[i].cuts.push_back(overlap.a0);
            spans[i].cuts.push_back(overlap.a1);
            spans[j].cuts.push_back(overlap.b0);
            spans[j].cuts.push_back(overlap.b1);
            spans[i].events.insert(spans[i].events.end(), {overlap.a0, overlap.a1});
            spans[j].events.insert(spans[j].events.end(), {overlap.b0, overlap.b1});
            spans[i].nonpoint_events.insert(
                spans[i].nonpoint_events.end(),
                {overlap.a0, overlap.a1}
            );
            spans[j].nonpoint_events.insert(
                spans[j].nonpoint_events.end(),
                {overlap.b0, overlap.b1}
            );
        }
    }

    return spans;
}

// ═══════════════════════════════════════════════════════════════════════════
// Planar arrangement graph and tangent-sector ordering
// ═══════════════════════════════════════════════════════════════════════════

/// Snap near-endpoint cut parameters of span to span endpoints and sort unique values.
std::vector<double> span_cuts(
    const Span& span,
    const NurbsCurve& curve,
    double tolerance
) {
    std::vector<double> cuts = span.cuts;
    for (double& t : cuts) {
        t = std::clamp(t, span.a, span.b);
        if (t != span.a &&
            vertex_interval(curve, span.a, t, curve.point_at(span.a), tolerance)) {
            t = span.a;
        } else if (t != span.a && t != span.b &&
                   vertex_interval(curve, t, span.b, curve.point_at(span.b), tolerance)) {
            t = span.b;
        }
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    return cuts;
}

/// Find existing graph node within 4*tolerance of point p or allocate a new node.
size_t node(
    Graph& graph,
    std::vector<Point>& vertices,
    const Point& p,
    double tolerance
) {
    for (size_t i = 0; i < vertices.size(); ++i) {
        if (p.distance(vertices[i]) <= tolerance * 4.0)
            return i;
    }

    vertices.push_back(p);
    graph.outgoing.emplace_back();
    graph.events.push_back(false);
    graph.point_incidence.emplace_back();
    graph.nonpoint_events.push_back(false);
    return vertices.size() - 1;
}

/// Return first nonzero one-sided derivative direction of run leaving its start vertex.
Vector run_direction(const std::vector<Source>& sources, const Run& run) {
    const NurbsCurve part = interval(
        sources[run.source].uv,
        std::min(run.a, run.b),
        std::max(run.a, run.b)
    );
    const bool forward = run.b > run.a;
    double parameter = part.domain_end();
    if (forward)
        parameter = part.domain_start();

    const std::vector<Vector> derivatives = part.evaluate(parameter, part.degree());
    for (size_t order = 1; order < derivatives.size(); ++order) {
        const Vector& direction = derivatives[order];
        const double length = std::hypot(direction[0], direction[1]);
        require(std::isfinite(length), "Trim occurrence has a nonfinite endpoint direction");
        if (length > 0.0) {
            double sign = -1.0;
            if (forward || order % 2 == 0)
                sign = 1.0;
            return direction * sign;
        }
    }

    throw std::invalid_argument("Trim occurrence has an unresolved endpoint direction");
}

/// Project homogeneous interval control point cv onto 2D direction.
nurbs_interval::Interval sector_projection(
    const nurbs_interval::Homogeneous& cv,
    const Vector& direction
) {
    return cv[0] * nurbs_interval::Interval(direction[0]) +
           cv[1] * nurbs_interval::Interval(direction[1]);
}

/// Return true when intervals a and b are identical degenerate point intervals.
bool sector_identical(nurbs_interval::Interval a, nurbs_interval::Interval b) {
    return a.lo == a.hi && b.lo == b.hi && a.lo == b.lo;
}

/// Extract exact degenerate 2D point from homogeneous control interval cv when exact.
bool sector_origin(const nurbs_interval::Homogeneous& cv, Point& point) {
    if (!(cv[3].lo > 0.0) || !nurbs_interval::finite(cv[3]))
        return false;

    for (int d = 0; d < 2; ++d) {
        const nurbs_interval::Interval value = cv[d] / cv[3];
        if (!nurbs_interval::finite(value) || value.lo != value.hi)
            return false;
        point[d] = value.lo;
    }

    point[2] = 0.0;
    return true;
}

/// Return true when homogeneous control sequence data advances monotonically along tangent.
bool sector_monotone(
    const std::vector<nurbs_interval::Homogeneous>& data,
    const Vector& tangent
) {
    bool strict = false;
    for (size_t i = 1; i < data.size(); ++i) {
        const nurbs_interval::Homogeneous& a = data[i - 1];
        const nurbs_interval::Homogeneous& b = data[i];
        if (!(a[3].lo > 0.0 && b[3].lo > 0.0) ||
            !nurbs_interval::finite(a[3]) ||
            !nurbs_interval::finite(b[3]))
            return false;

        const nurbs_interval::Interval first = sector_projection(a, tangent);
        const nurbs_interval::Interval second = sector_projection(b, tangent);
        const bool identical =
            sector_identical(a[0], b[0]) &&
            sector_identical(a[1], b[1]) &&
            sector_identical(a[3], b[3]);
        nurbs_interval::Interval difference;
        if (!identical && !(sector_identical(first, second) && sector_identical(a[3], b[3])))
            difference = second * a[3] - first * b[3];

        if (!nurbs_interval::finite(difference) || difference.lo < 0.0)
            return false;
        strict = strict || difference.lo > 0.0;
    }

    return strict;
}

/// Classify control polygon data relative to half-plane normal direction through origin.
int sector_sign(
    const std::vector<nurbs_interval::Homogeneous>& data,
    const Point& origin,
    const Vector& direction
) {
    bool positive = true;
    bool negative = true;
    bool strict_positive = false;
    bool strict_negative = false;

    for (nurbs_interval::Homogeneous cv : data) {
        for (int d = 0; d < 2; ++d)
            cv[d] = cv[d] - nurbs_interval::Interval(origin[d]) * cv[3];

        const nurbs_interval::Interval value = sector_projection(cv, direction);
        if (!nurbs_interval::finite(value))
            return 2;

        positive = positive && value.lo >= 0.0;
        negative = negative && value.hi <= 0.0;
        strict_positive = strict_positive || value.lo > 0.0;
        strict_negative = strict_negative || value.hi < 0.0;
    }

    if (positive && negative)
        return 0;
    if (positive && strict_positive)
        return 1;
    if (negative && strict_negative)
        return -1;
    return 2;
}

/// Compute 2D cross-product interval of vectors a and b.
nurbs_interval::Interval sector_cross(const Vector& a, const Vector& b) {
    return nurbs_interval::Interval(a[0]) * nurbs_interval::Interval(b[1]) -
           nurbs_interval::Interval(a[1]) * nurbs_interval::Interval(b[0]);
}

/// Prove counterclockwise side ordering of tangent cluster inside cone (left, right).
bool sector_sides(
    const std::vector<Source>& sources,
    const Graph& graph,
    const std::vector<size_t>& cluster,
    const Point& origin,
    const Vector& tangent,
    const Vector& left,
    const Vector& right,
    size_t& budget,
    std::vector<size_t>& ordered
) {
    if (cluster.empty() || cluster.size() > 3 ||
        !(sector_cross(left, right).lo > 0.0) ||
        !(sector_cross(left, tangent).lo > 0.0) ||
        !(sector_cross(tangent, right).lo > 0.0))
        return false;

    std::array<size_t, 3> slots;
    slots.fill(std::numeric_limits<size_t>::max());

    for (size_t edge : cluster) {
        Run prefix = graph.edges[edge].run;
        const NurbsCurve& curve = sources[prefix.source].uv;
        int side = 2;

        for (int depth = 0; depth <= 96; ++depth) {
            if (budget == 0)
                return false;
            --budget;

            std::vector<nurbs_interval::Homogeneous> data = nurbs_interval::curve_controls(
                curve,
                {std::min(prefix.a, prefix.b), std::max(prefix.a, prefix.b)},
                {0.0, 0.0, 0.0}
            );
            if (data.empty())
                return false;
            if (prefix.a > prefix.b)
                std::reverse(data.begin(), data.end());

            Point start;
            if (!sector_origin(data.front(), start))
                return false;
            if (start[0] != origin[0] || start[1] != origin[1])
                return false;

            if (sector_monotone(data, tangent) &&
                sector_sign(data, origin, {-left[1], left[0], 0.0}) == 1 &&
                sector_sign(data, origin, {right[1], -right[0], 0.0}) == 1) {
                side = sector_sign(data, origin, {-tangent[1], tangent[0], 0.0});
                if (side != 2)
                    break;
            }

            const double next = std::midpoint(prefix.a, prefix.b);
            if (next == prefix.a || next == prefix.b)
                return false;
            prefix.b = next;
        }

        if (side == 2 || slots[side + 1] != std::numeric_limits<size_t>::max())
            return false;
        slots[side + 1] = edge;
    }

    ordered.clear();
    for (size_t edge : slots) {
        if (edge != std::numeric_limits<size_t>::max())
            ordered.push_back(edge);
    }

    return true;
}

/// Candidate open angular cone enclosing one tangent-ambiguous half-edge cluster.
struct SectorCone {
    Vector tangent; // Normalized central tangent direction.
    Vector left; // Left cone boundary ray.
    Vector right; // Right cone boundary ray.
};

/// Return canonical angle in [-pi, pi) for 2D vector direction.
double sector_angle(const Vector& direction) {
    const double value = std::atan2(direction[1], direction[0]);
    if (value == std::acos(-1.0))
        return -value;
    if (value == 0.0)
        return 0.0;
    return value;
}

/// Return true when 2D tangent vectors a and b are angularly indistinguishable.
bool sector_ambiguous(const Vector& a, const Vector& b) {
    if (sector_angle(a) == sector_angle(b))
        return true;

    const nurbs_interval::Interval cross = sector_cross(a, b);
    const nurbs_interval::Interval dot =
        nurbs_interval::Interval(a[0]) * nurbs_interval::Interval(b[0]) +
        nurbs_interval::Interval(a[1]) * nurbs_interval::Interval(b[1]);
    const double size = std::hypot(a[0], a[1]) * std::hypot(b[0], b[1]);
    const bool cross_ambiguous =
        (cross.lo <= 0.0 && cross.hi >= 0.0) || std::abs(cross.lo) <= 1e-5 * size;
    return dot.lo > 0.0 && cross_ambiguous;
}

/// Evaluate 2D UV point along graph half-edge edge at parameter fraction in [0, 1].
Point eval_graph_edge_fraction(
    const std::vector<Source>& sources,
    const Graph& graph,
    size_t edge,
    double fraction
) {
    const Run& run = graph.edges[edge].run;
    return sources[run.source].uv.point_at(run.a + (run.b - run.a) * fraction);
}

/// Order tangent cluster counterclockwise by short-range secant chords when well-separated.
bool sector_chords(
    const std::vector<Source>& sources,
    const Graph& graph,
    std::vector<size_t>& cluster,
    const Vector& direction
) {
    double reach_dist = std::numeric_limits<double>::infinity();
    for (size_t edge : cluster) {
        const Point mid_pt = eval_graph_edge_fraction(
            sources,
            graph,
            edge,
            0.5
        );
        const Point start_pt = eval_graph_edge_fraction(
            sources,
            graph,
            edge,
            0.0
        );
        reach_dist = std::min(reach_dist, mid_pt.distance(start_pt) * 0.5);
    }

    const double scale = std::hypot(direction[0], direction[1]);
    if (!(reach_dist > 0.0) || !(scale > 0.0))
        return false;

    std::vector<std::pair<double, size_t>> sides;
    for (size_t edge : cluster) {
        const Point start = eval_graph_edge_fraction(
            sources,
            graph,
            edge,
            0.0
        );
        double fraction = 0.5;
        while (fraction > 1e-12) {
            const Point cur = eval_graph_edge_fraction(
                sources,
                graph,
                edge,
                fraction
            );
            if (cur.distance(start) <= reach_dist)
                break;
            fraction *= 0.5;
        }

        const Point end_pt = eval_graph_edge_fraction(
            sources,
            graph,
            edge,
            fraction
        );
        const Vector chord = end_pt - start;
        const double cross_sin =
            (direction[0] * chord[1] - direction[1] * chord[0]) / (scale * chord.magnitude());
        sides.push_back({cross_sin, edge});
    }

    std::sort(sides.begin(), sides.end());
    for (size_t i = 1; i < sides.size(); ++i) {
        if (sides[i].first - sides[i - 1].first <= 1e-12)
            return false;
    }

    for (size_t i = 0; i < sides.size(); ++i)
        cluster[i] = sides[i].second;

    return true;
}

/// Return true when 2D ray lies in the upper half-plane (including positive X axis).
bool sector_ray_upper(const Vector& ray) {
    return ray[1] > 0.0 || (ray[1] == 0.0 && ray[0] > 0.0);
}

/// Tagged cone boundary ray for cyclic disjointness verification.
struct SectorBoundary {
    Vector ray; // Boundary direction vector.
    size_t cone = 0; // Owning cone index.
    bool right = false; // True for right boundary ray, false for left.
};

/// Counterclockwise comparator over upper/lower half-plane cone boundary rays.
struct SectorBoundaryLess {

    /// Return true when boundary ray a precedes boundary ray b counterclockwise.
    bool operator()(const SectorBoundary& a, const SectorBoundary& b) const {
        const bool first = sector_ray_upper(a.ray);
        const bool second = sector_ray_upper(b.ray);
        if (first != second)
            return first;

        return sector_cross(a.ray, b.ray).lo > 0.0;
    }
};

/// Certify that candidate cones are pairwise disjoint and extract their cyclic order.
bool sector_cones(
    const std::vector<SectorCone>& cones,
    size_t& budget,
    std::vector<size_t>& order
) {
    std::vector<SectorBoundary> boundaries;
    for (size_t i = 0; i < cones.size(); ++i) {
        if (!(sector_cross(cones[i].left, cones[i].right).lo > 0.0))
            return false;
        boundaries.push_back({cones[i].left, i, false});
        boundaries.push_back({cones[i].right, i, true});
    }

    for (size_t i = 0; i < boundaries.size(); ++i) {
        for (size_t j = i + 1; j < boundaries.size(); ++j) {
            if (budget == 0)
                return false;
            --budget;

            if (sector_ray_upper(boundaries[i].ray) == sector_ray_upper(boundaries[j].ray)) {
                const nurbs_interval::Interval cross = sector_cross(
                    boundaries[i].ray,
                    boundaries[j].ray
                );
                if (!(cross.lo > 0.0 || cross.hi < 0.0))
                    return false;
            }
        }
    }

    std::sort(boundaries.begin(), boundaries.end(), SectorBoundaryLess{});
    order.clear();
    for (size_t i = 0; i < boundaries.size(); ++i) {
        const SectorBoundary& boundary = boundaries[i];
        if (boundary.right)
            continue;

        const SectorBoundary& next = boundaries[(i + 1) % boundaries.size()];
        if (!next.right || boundary.cone != next.cone)
            return false;
        order.push_back(boundary.cone);
    }

    return order.size() == cones.size();
}

/// Comparator sorting outgoing half-edge indices by canonical sector_angle.
struct SectorAngleLess {
    const std::vector<Vector>* dirs = nullptr; // Half-edge tangent directions.

    /// Return true when canonical angle of edge a precedes edge b.
    bool operator()(size_t a, size_t b) const {
        return sector_angle((*dirs)[a]) < sector_angle((*dirs)[b]);
    }
};

/// Return positive counterclockwise angle difference from first to second in (0, 2*pi].
double positive_angle_gap(
    double first,
    double second,
    double pi
) {
    const double value = second - first;
    if (value > 0.0)
        return value;
    return value + 2.0 * pi;
}

/// Build candidate separating cones around each tangent-ambiguous half-edge cluster.
std::vector<SectorCone> build_sector_cones(
    const std::vector<std::vector<size_t>>& clusters,
    const std::vector<Vector>& dirs
) {
    const double pi = std::acos(-1.0);
    std::vector<SectorCone> cones;
    for (size_t i = 0; i < clusters.size(); ++i) {
        const Vector& direction = dirs[clusters[i].front()];
        const double scale = std::max(std::abs(direction[0]), std::abs(direction[1]));
        const bool valid_dir = std::isfinite(scale) && scale > 0.0;
        require(valid_dir, "Tangent fan has an invalid candidate direction");

        const Vector tangent(direction[0] / scale, direction[1] / scale, 0.0);
        const double angle = sector_angle(direction);
        const size_t prev_idx = (i + clusters.size() - 1) % clusters.size();
        const size_t next_idx = (i + 1) % clusters.size();
        const double previous = sector_angle(dirs[clusters[prev_idx].front()]);
        const double next = sector_angle(dirs[clusters[next_idx].front()]);
        const double width = std::min({
            pi * 0.25,
            positive_angle_gap(previous, angle, pi) * 0.25,
            positive_angle_gap(angle, next, pi) * 0.25,
        });

        double height = 1.0;
        if (width != pi * 0.25)
            height = std::tan(width);
        const bool valid_cone = std::isfinite(height) && height > 0.0;
        require(valid_cone, "Tangent fan has no representable candidate cone");

        const Vector offset(-height * tangent[1], height * tangent[0], 0.0);
        cones.push_back({tangent, tangent - offset, tangent + offset});
    }

    return cones;
}

/// Resolve counterclockwise cyclic ordering of tangent-ambiguous outgoing half-edges.
void order_sector_fan(
    const std::vector<Source>& sources,
    const Graph& graph,
    const std::vector<Vector>& dirs,
    size_t& budget,
    std::vector<size_t>& choices
) {
    if (choices.size() < 2)
        return;

    std::vector<size_t> proposal = choices;
    std::sort(proposal.begin(), proposal.end(), SectorAngleLess{&dirs});

    std::vector<std::vector<size_t>> clusters;
    for (size_t edge : proposal) {
        if (clusters.empty() || !sector_ambiguous(dirs[clusters.back().back()], dirs[edge]))
            clusters.push_back({});
        clusters.back().push_back(edge);
    }

    if (clusters.size() > 1 &&
        sector_ambiguous(dirs[clusters.back().back()], dirs[clusters.front().front()])) {
        const std::vector<size_t> last = std::move(clusters.back());
        clusters.pop_back();
        clusters.front().insert(clusters.front().end(), last.begin(), last.end());
    }

    if (clusters.size() == choices.size())
        return;

    const Run& initial = graph.edges[proposal.front()].run;
    const std::vector<nurbs_interval::Homogeneous> data = nurbs_interval::curve_controls(
        sources[initial.source].uv,
        {std::min(initial.a, initial.b), std::max(initial.a, initial.b)},
        {0.0, 0.0, 0.0}
    );
    require(!data.empty(), "Tangent fan has no original-span endpoint enclosure");

    Point origin;
    nurbs_interval::Homogeneous end_cv = data.back();
    if (initial.a < initial.b)
        end_cv = data.front();
    require(sector_origin(end_cv, origin), "Tangent fan has an unresolved common endpoint");

    const std::vector<SectorCone> cones = build_sector_cones(clusters, dirs);
    std::vector<size_t> order;
    std::vector<size_t> result;
    bool proved = sector_cones(cones, budget, order);
    for (size_t i = 0; proved && i < order.size(); ++i) {
        std::vector<size_t> cluster;
        const SectorCone& cone = cones[order[i]];
        proved = sector_sides(
            sources,
            graph,
            clusters[order[i]],
            origin,
            cone.tangent,
            cone.left,
            cone.right,
            budget,
            cluster
        );
        result.insert(result.end(), cluster.begin(), cluster.end());
    }

    if (!proved) {
        result.clear();
        for (std::vector<size_t>& cluster : clusters) {
            const bool resolved =
                cluster.size() == 1 ||
                sector_chords(
                    sources,
                    graph,
                    cluster,
                    dirs[cluster.front()]
                );
            require(resolved, "Tangent fan has unresolved prefix order or endpoint identity");
            result.insert(result.end(), cluster.begin(), cluster.end());
        }
    }

    choices = std::move(result);
}

/// Return true when overlap intervals completely cover the parameter domain of curve.
bool covers_interval(
    const NurbsCurve& curve,
    const std::vector<curve_intersection::Overlap>& overlaps,
    bool second,
    bool exact = false
) {
    std::vector<std::pair<double, double>> intervals;
    for (const curve_intersection::Overlap& overlap : overlaps) {
        double a = overlap.a0;
        double b = overlap.a1;
        if (second) {
            a = overlap.b0;
            b = overlap.b1;
        }
        if (exact && (!std::isfinite(a) || !std::isfinite(b)))
            return false;
        intervals.push_back({std::min(a, b), std::max(a, b)});
    }

    std::sort(intervals.begin(), intervals.end());
    double last = curve.domain_start();
    double epsilon = 0.0;
    if (!exact) {
        const double scale = std::max({
            std::abs(last),
            std::abs(curve.domain_end()),
            curve.domain_end() - last,
        });
        epsilon = 128.0 * std::numeric_limits<double>::epsilon() * scale;
    }

    for (const std::pair<double, double>& iv : intervals) {
        if (iv.first > last + epsilon)
            return false;
        last = std::max(last, iv.second);
    }

    return last >= curve.domain_end() - epsilon;
}

/// Return true when run duplicates an existing graph arc between nodes a and b within tolerance.
bool common_arc(
    const Graph& graph,
    const std::vector<Source>& sources,
    size_t a,
    size_t b,
    const Run& run,
    double tolerance,
    size_t& budget,
    bool boundary_only = false
) {
    for (size_t index : graph.outgoing[a]) {
        const Directed& edge = graph.edges[index];
        if (boundary_only && sources[edge.run.source].edge < 0)
            continue;
        if (edge.b != b)
            continue;

        require(budget > 0, "Common trim intervals exceed the bounded workload");
        --budget;

        const NurbsCurve first = interval(
            sources[run.source].uv,
            std::min(run.a, run.b),
            std::max(run.a, run.b)
        );
        const Run& previous = edge.run;
        const NurbsCurve second = interval(
            sources[previous.source].uv,
            std::min(previous.a, previous.b),
            std::max(previous.a, previous.b)
        );
        const curve_intersection::Result events = curve_intersection::intersect(
            first,
            second,
            tolerance
        );
        require(events.complete, events.failure);

        bool positive = !boundary_only;
        for (const curve_intersection::Overlap& ov : events.overlaps) {
            if (ov.a0 != ov.a1 && ov.b0 != ov.b1)
                positive = true;
        }

        const bool cov1 = covers_interval(
            first,
            events.overlaps,
            false,
            boundary_only
        );
        const bool cov2 = covers_interval(
            second,
            events.overlaps,
            true,
            boundary_only
        );
        if (positive && cov1 && cov2)
            return true;
    }

    return false;
}

/// Certify whether boundary-classified sub-interval [lo, hi] belongs to single event vertex a.
std::optional<ArrangementVertexOwnership> boundary_vertex_interval(
    const Span& span,
    const std::vector<Source>& sources,
    const std::vector<detail::EventSource>& original,
    const Graph& graph,
    const std::vector<Point>& vertices,
    size_t a,
    size_t b,
    double lo,
    double hi,
    double tolerance,
    size_t& budget
) {
    if (a != b || !graph.events[a])
        return std::nullopt;

    bool nonpoint = graph.nonpoint_events[a];
    for (double parameter : span.nonpoint_events) {
        if (parameter >= lo && parameter <= hi)
            nonpoint = true;
    }

    const std::optional<std::pair<size_t, double>> key = detail::boundary_vertex_key(
        span_curve(span, sources),
        span.source,
        original,
        graph.point_incidence[a],
        span.events,
        nonpoint,
        lo,
        hi,
        vertices[a],
        tolerance,
        budget,
        vertex_interval
    );
    if (!key)
        return std::nullopt;

    ArrangementVertexOwnership receipt;
    receipt.node = a;
    receipt.source = span.source;
    receipt.boundary_source = key->first;
    receipt.source_edge = sources[span.source].edge;
    receipt.section = sources[span.source].section;
    receipt.first = lo;
    receipt.last = hi;
    receipt.boundary_parameter = key->second;
    receipt.vertex = vertices[a];
    for (double parameter : span.cuts) {
        if (parameter >= lo && parameter <= hi)
            receipt.raw_parameters.push_back(parameter);
    }
    receipt.incidences = graph.point_incidence[a];
    return receipt;
}

/// Comparator sorting outgoing half-edge indices by precomputed atan2 angle.
struct OutgoingAngleLess {
    const std::vector<double>* angles = nullptr; // Precomputed half-edge angles.

    /// Return true when angle of half-edge a precedes angle of half-edge b.
    bool operator()(size_t a, size_t b) const {
        return (*angles)[a] < (*angles)[b];
    }
};

/// Seed graph vertex nodes and incidence flags from all span event parameters.
void seed_graph_event_nodes(
    const std::vector<Span>& spans,
    const std::vector<Source>& sources,
    double tolerance,
    Graph& graph,
    std::vector<Point>& vertices
) {
    for (const Span& span : spans) {
        for (double parameter : span.events) {
            const Point pt = sources[span.source].uv.point_at(parameter);
            const size_t index = node(
                graph,
                vertices,
                pt,
                tolerance
            );
            graph.events[index] = true;
        }
    }

    for (const Span& span : spans) {
        for (const ArrangementPointIncidence& incidence : span.point_incidence) {
            const Point pt = sources[span.source].uv.point_at(incidence.parameter);
            const size_t index = node(
                graph,
                vertices,
                pt,
                tolerance
            );
            graph.point_incidence[index].push_back(incidence);
        }

        for (double parameter : span.nonpoint_events) {
            const Point pt = sources[span.source].uv.point_at(parameter);
            const size_t index = node(
                graph,
                vertices,
                pt,
                tolerance
            );
            graph.nonpoint_events[index] = true;
        }
    }
}

/// Sort outgoing half-edges counterclockwise around every graph vertex.
void sort_graph_outgoing(
    const std::vector<Source>& sources,
    Graph& graph
) {
    std::vector<Vector> directions;
    std::vector<double> angles;
    for (const Directed& edge : graph.edges) {
        directions.push_back(run_direction(sources, edge.run));
        const Vector& direction = directions.back();
        angles.push_back(std::atan2(direction[1], direction[0]));
    }

    size_t sector_budget = WORK_LIMIT;
    for (std::vector<size_t>& choices : graph.outgoing) {
        std::sort(choices.begin(), choices.end(), OutgoingAngleLess{&angles});
        order_sector_fan(
            sources,
            graph,
            directions,
            sector_budget,
            choices
        );
    }
}

/// Build the planar half-edge graph of cut spans inside the original face boundary loops.
Graph compute_graph(
    const std::vector<Span>& spans,
    const std::vector<Source>& sources,
    const brep_face_boundary::Result& boundary,
    double tolerance,
    ArrangementDiagnostic* diagnostic,
    bool placed
) {
    Graph graph;
    std::vector<Point> vertices;
    size_t common_budget = WORK_LIMIT;
    std::vector<detail::EventSource> original;
    original.reserve(sources.size());
    for (const Source& source : sources) {
        original.push_back({
            &source.uv,
            source.edge >= 0,
            source.first_vertex,
            source.last_vertex,
        });
    }

    seed_graph_event_nodes(
        spans,
        sources,
        tolerance,
        graph,
        vertices
    );

    for (const Span& span : spans) {
        const Source& source = sources[span.source];
        const std::vector<double> cuts = span_cuts(span, source.uv, tolerance);

        for (size_t i = 1; i < cuts.size(); ++i) {
            const double lo = cuts[i - 1];
            const double hi = cuts[i];

            brep_classify::State state = brep_classify::State::Inside;
            Point query;
            if (source.edge < 0 && !placed) {
                query = source.uv.point_at(std::midpoint(lo, hi));
                state = brep_classify::face_uv(boundary, query, tolerance);
                if (state == brep_classify::State::Unknown) {
                    throw DomainError(
                        span.source,
                        source.edge,
                        source.section,
                        lo,
                        hi,
                        query,
                        state,
                        source.world.domain(),
                        source.uv.domain(),
                        "Cutter midpoint face classification is unresolved"
                    );
                }
                if (state == brep_classify::State::Outside)
                    continue;
            }

            const size_t a = node(
                graph,
                vertices,
                source.uv.point_at(lo),
                tolerance
            );
            const size_t b = node(
                graph,
                vertices,
                source.uv.point_at(hi),
                tolerance
            );

            if (state == brep_classify::State::Boundary) {
                std::optional<ArrangementVertexOwnership> owned = boundary_vertex_interval(
                    span,
                    sources,
                    original,
                    graph,
                    vertices,
                    a,
                    b,
                    lo,
                    hi,
                    tolerance,
                    common_budget
                );
                if (owned) {
                    graph.vertex_owned_intervals.push_back(std::move(*owned));
                    if (diagnostic)
                        diagnostic->vertex_owned_intervals.push_back(
                            graph.vertex_owned_intervals.back()
                        );
                    continue;
                }

                const bool is_common_boundary = common_arc(
                    graph,
                    sources,
                    a,
                    b,
                    {span.source, lo, hi},
                    tolerance,
                    common_budget,
                    true
                );
                if (!is_common_boundary) {
                    throw DomainError(
                        span.source,
                        source.edge,
                        source.section,
                        lo,
                        hi,
                        query,
                        state,
                        source.world.domain(),
                        source.uv.domain(),
                        "Cutter midpoint is on the boundary without established overlap ownership"
                    );
                }
                continue;
            }

            const bool collapsed = a == b && vertex_interval(
                source.uv,
                lo,
                hi,
                vertices[a],
                tolerance * 4.0
            );
            if (collapsed)
                continue;

            const bool duplicate_arc = !placed && common_arc(
                graph,
                sources,
                a,
                b,
                {span.source, lo, hi},
                tolerance,
                common_budget
            );
            if (duplicate_arc)
                continue;

            const size_t index = graph.edges.size();
            graph.edges.push_back({b, {span.source, lo, hi}});
            graph.edges.push_back({a, {span.source, hi, lo}});
            graph.outgoing[a].push_back(index);
            graph.outgoing[b].push_back(index + 1);
        }
    }

    sort_graph_outgoing(sources, graph);
    return graph;
}

/// Compute signed shoelace area of a closed polygon in the XY plane.
double signed_area(const std::vector<Point>& points) {
    double area = 0.0;

    for (size_t i = 0; i < points.size(); ++i) {
        const Point& a = points[i];
        const Point& b = points[(i + 1) % points.size()];
        area += (a[0] * b[1] - b[0] * a[1]) * 0.5;
    }

    return area;
}

/// Return true when two runs continue one original curve across a degree-2 non-event knot vertex.
bool continuation(
    const Graph& graph,
    size_t vertex,
    const Run& previous,
    const Run& next
) {
    return !graph.events[vertex] &&
           graph.outgoing[vertex].size() == 2 &&
           previous.source == next.source &&
           previous.b == next.a &&
           (previous.b > previous.a) == (next.b > next.a);
}

/// Return cached Gauss-Legendre nodes and weights on [-1, 1] of the requested order.
const std::vector<std::array<double, 2>>& gauss(int count) {
    static thread_local std::map<int, std::vector<std::array<double, 2>>> rules;
    std::vector<std::array<double, 2>>& rule = rules[count];

    for (int i = static_cast<int>(rule.size()); i < count; ++i) {
        double x = std::cos(std::acos(-1.0) * (i + 0.75) / (count + 0.5));
        double slope = 1.0;
        for (int step = 0; step < 64; ++step) {
            double previous = 1.0;
            double value = x;
            for (int k = 2; k <= count; ++k) {
                const double next_val = ((2 * k - 1) * x * value - (k - 1) * previous) / k;
                previous = std::exchange(value, next_val);
            }
            slope = count * (x * value - previous) / (x * x - 1.0);
            const double next = x - value / slope;
            if (next == x)
                break;
            x = next;
        }
        rule.push_back({x, 2.0 / ((1.0 - x * x) * slope * slope)});
    }

    return rule;
}

/// Integrate u*dv - v*du and quadrature error bounds span-by-span along a curve interval.
Swept swept(
    const NurbsCurve& curve,
    double lo,
    double hi,
    double slack
) {
    Swept result;
    result.first = curve.point_at(lo);
    result.last = curve.point_at(hi);
    const std::vector<double> spans = curve.get_span_vector();
    int primary_count = std::max(1, curve.degree());
    size_t pass_count = 1;
    if (curve.is_rational()) {
        primary_count = 16;
        pass_count = 2;
    }
    const std::array<int, 2> counts = {primary_count, 12};
    const bool inexact = curve.is_rational() || curve.degree() > 5;

    for (size_t i = 1; i < spans.size(); ++i) {
        const double a = std::max(lo, spans[i - 1]);
        const double b = std::min(hi, spans[i]);
        if (!(a < b))
            continue;

        std::array<double, 2> sums = {0.0, 0.0};
        double length = 0.0;
        for (size_t pass = 0; pass < pass_count; ++pass) {
            for (const std::array<double, 2>& node : gauss(counts[pass])) {
                const std::vector<Vector> d = curve.evaluate(0.5 * (a + b + node[0] * (b - a)), 1);
                sums[pass] += node[1] * (d[0][0] * d[1][1] - d[0][1] * d[1][0]);
                if (pass == 0) {
                    const double abs_cross =
                        std::abs(d[0][0] * d[1][1]) + std::abs(d[0][1] * d[1][0]);
                    result.gross += node[1] * abs_cross * 0.5 * (b - a);
                    length += node[1] * std::hypot(d[1][0], d[1][1]) * 0.5 * (b - a);
                }
            }
        }
        result.area += sums[0] * 0.5 * (b - a);
        result.length += length;
        if (curve.is_rational())
            result.defect += std::abs(sums[0] - sums[1]) * 0.5 * (b - a);
        if (inexact)
            result.defect += slack * length;
    }

    return result;
}

/// Extract oriented UV NURBS curve fragments for each half-edge run of a cycle.
void cut_pieces(Cycle& cycle, const std::vector<Source>& sources) {
    for (size_t i = cycle.curves.size(); i < cycle.runs.size(); ++i) {
        const Run& run = cycle.runs[i];
        NurbsCurve part = interval(
            sources[run.source].uv,
            std::min(run.a, run.b),
            std::max(run.a, run.b)
        );
        if (run.b < run.a)
            require(part.reverse(), "Kernel refused to reverse a trim fragment");

        cycle.curves.push_back(std::move(part));
    }
}

/// Sample a cycle into a flat polygon and refine its signed area from polygon plus chord caps.
void sample(Cycle& cycle, const std::vector<Source>& sources, double tolerance) {
    if (!cycle.points.empty())
        return;

    cut_pieces(cycle, sources);
    double chords = 0.0;
    for (const NurbsCurve& part : cycle.curves) {
        const std::vector<Point> poly = polygon(part, tolerance, chords);
        cycle.points.insert(cycle.points.end(), poly.begin(), poly.end());
    }

    cycle.area = signed_area(cycle.points) + chords;
    cycle.margin = 0.0;
}

/// Return the starting point of a cycle's sampled polygon without materializing the full polygon.
Point first_point(Cycle& cycle, const std::vector<Source>& sources, double tolerance) {
    if (!cycle.points.empty())
        return cycle.points[0];

    cut_pieces(cycle, sources);
    const NurbsCurve& curve = cycle.curves[0];
    tolerance = std::max(tolerance, Bounds(curve).diagonal() * 1e-4);
    const std::vector<double> spans = curve.get_span_vector();
    NurbsCurve part = interval(curve, spans[0], spans[1]);
    for (int depth = 0; !flat(part, tolerance * 0.25); ++depth) {
        require(depth < 40, "Trim sampling exceeds parameter precision");
        const double mid = (part.domain_start() + part.domain_end()) * 0.5;
        part = interval(part, part.domain_start(), mid);
    }

    return part.point_at_start();
}

/// Trace a closed face cycle from one half-edge by taking the previous outgoing turn at vertices.
Cycle trace_cycle(
    const Graph& graph,
    const std::vector<Swept>& areas,
    size_t initial,
    std::vector<bool>& used
) {
    Cycle cycle{0.0, 0.0, {}, {}, {}, {}, {}};
    size_t edge = initial;

    while (!used[edge]) {
        used[edge] = true;
        cycle.edges.push_back(edge / 2);
        const Directed& item = graph.edges[edge];
        const Run& run = item.run;
        const size_t vertex = graph.edges[edge ^ 1].b;
        const bool continues = !cycle.loop.empty() && continuation(
            graph,
            vertex,
            cycle.loop.back(),
            run
        );
        if (!continues)
            cycle.loop.push_back(run);
        else
            cycle.loop.back().b = run.b;

        cycle.runs.push_back(run);
        const Swept& part = areas[edge / 2];
        if (run.b < run.a)
            cycle.area += -part.area;
        else
            cycle.area += part.area;
        cycle.margin += 1e-9 * part.gross + part.defect;

        const std::vector<size_t>& options = graph.outgoing[item.b];
        const std::vector<size_t>::const_iterator at =
            std::find(options.begin(), options.end(), edge ^ 1);
        require(at != options.end(), "Invalid trim graph adjacency");
        const size_t slot = static_cast<size_t>(at - options.begin());
        edge = options[(slot + options.size() - 1) % options.size()];

        Point from = part.last;
        if (run.b < run.a)
            from = part.first;

        const Swept& next = areas[edge / 2];
        Point to = next.first;
        if (graph.edges[edge].run.b < graph.edges[edge].run.a)
            to = next.last;

        cycle.area += from[0] * to[1] - from[1] * to[0];
        cycle.margin += from.distance(to) * part.length;
    }

    require(edge == initial, "Invalid trim graph cycle");
    if (cycle.loop.size() > 1) {
        const bool wraps = continuation(
            graph,
            graph.edges[initial ^ 1].b,
            cycle.loop.back(),
            cycle.loop.front()
        );
        if (wraps) {
            cycle.loop.front().a = cycle.loop.back().a;
            cycle.loop.pop_back();
        }
    }

    cycle.area *= 0.5;
    std::sort(cycle.edges.begin(), cycle.edges.end());
    return cycle;
}

/// Return a UV probe point eight tolerances to the left of a regular knot-span interior of run.
Point left_of(const std::vector<Source>& sources, const Run& run, double tolerance) {
    const NurbsCurve& curve = sources[run.source].uv;
    const double first = std::min(run.a, run.b);
    const double last = std::max(run.a, run.b);
    const std::vector<double> spans = curve.get_span_vector();
    double sign = -1.0;
    if (run.b > run.a)
        sign = 1.0;

    for (size_t i = 1; i < spans.size(); ++i) {
        const double a = std::max(first, spans[i - 1]);
        const double b = std::min(last, spans[i]);
        if (a >= b)
            continue;

        const double t = std::midpoint(a, b);
        require(t > a && t < b, "Trim span has no representable interior probe");
        const Vector d = curve.evaluate(t, 1)[1];
        const double length = std::hypot(d[0], d[1]);
        require(std::isfinite(length), "Trim probe has a nonfinite tangent");
        if (length <= EPSILON)
            continue;

        const Point p = curve.point_at(t);
        const double u = p[0] - sign * d[1] / length * tolerance * 8.0;
        const double v = p[1] + sign * d[0] / length * tolerance * 8.0;
        return Point(u, v, 0.0);
    }

    throw std::invalid_argument("Cannot orient a degenerate trim fragment");
}

/// Record cycle classification disposition and probe telemetry into arrangement diagnostics.
void record_cycle_diagnostic(
    const Cycle& cycle,
    bool small,
    bool accepted,
    bool probe_evaluated,
    const Point& probe,
    ArrangementDiagnostic& diagnostic
) {
    ArrangementCycleDiagnostic observed;
    observed.points = cycle.points;
    observed.edges = cycle.edges;
    observed.area = cycle.area;
    observed.runs = cycle.loop.size();
    observed.first_source = cycle.loop[0].source;
    observed.first_parameter = cycle.loop[0].a;
    observed.last_parameter = cycle.loop[0].b;
    observed.probe_evaluated = probe_evaluated;
    observed.probe = probe;
    if (accepted)
        observed.disposition = "retained";
    else if (small)
        observed.disposition = "area_tolerance";
    else
        observed.disposition = "outside_original_loops";

    diagnostic.cycles.push_back(observed);
    if (!accepted && diagnostic.first_discarded_reason.empty()) {
        diagnostic.first_discarded_reason = observed.disposition;
        diagnostic.first_discarded_uv = cycle.points;
    }
}

/// Extract non-degenerate graph cycles whose interiors lie inside the original face loops.
std::vector<Cycle> compute_cycles(
    const Graph& graph,
    const std::vector<Source>& sources,
    const std::vector<std::vector<NurbsCurve>>& original_loops,
    double tolerance,
    ArrangementDiagnostic* diagnostic
) {
    std::vector<Cycle> cycles;
    std::vector<bool> used(graph.edges.size(), false);
    std::vector<Swept> areas;
    std::vector<double> slack;

    for (const Source& source : sources)
        slack.push_back(std::max(tolerance, Bounds(source.uv).diagonal() * 1e-4));

    for (size_t edge = 0; edge < graph.edges.size(); edge += 2) {
        const Run& run = graph.edges[edge].run;
        areas.push_back(swept(
            sources[run.source].uv,
            run.a,
            run.b,
            slack[run.source]
        ));
    }

    for (size_t initial = 0; initial < graph.edges.size(); ++initial) {
        if (used[initial])
            continue;

        Cycle cycle = trace_cycle(
            graph,
            areas,
            initial,
            used
        );
        if (diagnostic || !(std::abs(cycle.area) > tolerance * tolerance + cycle.margin))
            sample(cycle, sources, tolerance);

        const bool small = std::abs(cycle.area) <= tolerance * tolerance;
        bool accepted = false;
        bool probe_evaluated = false;
        Point probe;
        if (!small) {
            probe = left_of(sources, cycle.loop[0], tolerance);
            accepted = inside_loops(probe, original_loops, tolerance);
            probe_evaluated = true;
        }

        if (accepted)
            cycles.push_back(cycle);
        if (diagnostic) {
            record_cycle_diagnostic(
                cycle,
                small,
                accepted,
                probe_evaluated,
                probe,
                *diagnostic
            );
        }
    }

    return cycles;
}

/// Return true when two sorted cycle edge lists share at least one undirected graph edge.
bool shared_edge(const Cycle& first, const Cycle& second) {
    size_t a = 0;
    size_t b = 0;
    while (a < first.edges.size() && b < second.edges.size()) {
        if (first.edges[a] == second.edges[b])
            return true;
        if (first.edges[a] < second.edges[b])
            ++a;
        else
            ++b;
    }

    return false;
}

/// Return true when an area comparison gap falls within the combined quadrature margins.
bool area_gap_undecided(double gap, const Cycle& outer, const Cycle& other) {
    return std::abs(gap) <= outer.margin + other.margin;
}

/// Nest negative-area hole cycles inside the smallest enclosing positive-area outer loop.
std::vector<std::vector<std::vector<Run>>> nest_cycles(
    std::vector<Cycle>& cycles,
    const std::vector<Source>& sources,
    double tolerance,
    ArrangementDiagnostic* diagnostic
) {
    std::vector<std::vector<std::vector<Run>>> result;
    std::vector<size_t> positive;

    for (size_t i = 0; i < cycles.size(); ++i) {
        if (cycles[i].area > 0.0) {
            positive.push_back(i);
            result.push_back({cycles[i].loop});
        }
    }

    for (Cycle& cycle : cycles) {
        if (cycle.area >= 0.0)
            continue;

        size_t parent = result.size();
        for (size_t i = 0; i < positive.size(); ++i) {
            Cycle& outer = cycles[positive[i]];
            const bool shared = shared_edge(cycle, outer);
            const double hole_gap = outer.area - std::abs(cycle.area) - tolerance * tolerance;
            bool needs_sample = area_gap_undecided(hole_gap, outer, cycle);
            if (!needs_sample && parent < result.size()) {
                const Cycle& best_parent = cycles[positive[parent]];
                const double parent_gap = outer.area - best_parent.area;
                needs_sample = area_gap_undecided(parent_gap, outer, best_parent);
            }

            if (!shared && needs_sample) {
                sample(outer, sources, tolerance);
                sample(cycle, sources, tolerance);
                if (parent < result.size())
                    sample(cycles[positive[parent]], sources, tolerance);
            }

            const bool smaller_than_parent =
                parent == result.size() || outer.area < cycles[positive[parent]].area;
            const bool eligible =
                !shared &&
                outer.area > std::abs(cycle.area) + tolerance * tolerance &&
                smaller_than_parent;
            if (eligible)
                cut_pieces(outer, sources);

            const bool contained =
                eligible && inside(first_point(cycle, sources, tolerance), outer.curves, tolerance);
            if (diagnostic) {
                const size_t cycle_idx = static_cast<size_t>(&cycle - cycles.data());
                diagnostic->parent_tests.push_back({
                    cycle_idx,
                    positive[i],
                    shared,
                    eligible,
                    eligible,
                    contained,
                });
            }
            if (contained)
                parent = i;
        }

        require(parent < result.size(), "Unowned interior trim loop");
        result[parent].push_back(cycle.loop);
    }

    return result;
}

/// Return true when uv lies within reach of an original boundary corner matching vertex.
bool matches_boundary_corner(
    const std::vector<std::pair<Point, int>>& corners,
    const Point& uv,
    int vertex,
    double reach
) {
    for (const std::pair<Point, int>& item : corners) {
        if ((vertex < 0 || item.second == vertex) && item.first.distance(uv) <= reach)
            return true;
    }

    return false;
}

/// Return true when pre-placed cutter endpoints agree with boundary vertices and shared nodes.
bool placed_ends(
    const std::vector<Source>& sources,
    const std::vector<FaceCut>& cutters,
    const brep_face_boundary::Result& boundary,
    double tolerance
) {
    const double reach = tolerance * 4.0;
    std::vector<std::pair<Point, int>> corners;
    std::vector<std::pair<Point, int>> inner;

    for (size_t i = 0; i + cutters.size() < sources.size(); ++i) {
        corners.push_back({sources[i].uv.point_at_start(), sources[i].first_vertex});
        corners.push_back({sources[i].uv.point_at_end(), sources[i].last_vertex});
    }

    for (size_t i = 0; i < cutters.size(); ++i) {
        const FaceCut& cut = cutters[i];
        if (!cut.placed)
            return false;

        const bool loop =
            cut.vertices[0] < 0 &&
            cut.vertices[1] < 0 &&
            cut.nodes[0] < 0 &&
            cut.nodes[1] < 0;
        for (int end = 0; end < 2; ++end) {
            Point uv = cut.pcurve.point_at_start();
            if (end != 0)
                uv = cut.pcurve.point_at_end();

            if (cut.vertices[end] >= 0) {
                if (!matches_boundary_corner(
                        corners,
                        uv,
                        cut.vertices[end],
                        reach
                    ))
                    return false;
            } else {
                if (matches_boundary_corner(
                        corners,
                        uv,
                        -1,
                        reach
                    ))
                    return false;
            }

            if (cut.vertices[end] < 0 && (loop || cut.nodes[end] >= 0)) {
                int node_id = cut.nodes[end];
                if (loop)
                    node_id = -1 - static_cast<int>(i);
                inner.push_back({uv, node_id});
            } else if (cut.vertices[end] < 0) {
                return false;
            }
        }
    }

    for (size_t i = 0; i < inner.size(); ++i) {
        bool met = false;
        for (size_t j = 0; j < inner.size(); ++j) {
            if (i == j)
                continue;

            const bool near = inner[i].first.distance(inner[j].first) <= reach;
            if (near != (inner[i].second == inner[j].second))
                return false;
            met = met || near;
        }

        const brep_classify::State state =
            brep_classify::face_uv(boundary, inner[i].first, tolerance);
        if (!met || state != brep_classify::State::Inside)
            return false;
    }

    return true;
}

/// Compute nested regions of the planar UV arrangement of sources inside original_loops.
std::vector<std::vector<std::vector<Run>>> arrange(
    const std::vector<Source>& sources,
    const std::vector<std::vector<NurbsCurve>>& original_loops,
    const brep_face_boundary::Result& boundary,
    double tolerance,
    ArrangementDiagnostic* diagnostic,
    bool& placed
) {
    const std::vector<Span> spans = compute_spans(
        sources,
        tolerance,
        diagnostic,
        placed
    );
    const Graph graph = compute_graph(
        spans,
        sources,
        boundary,
        tolerance,
        diagnostic,
        placed
    );
    if (diagnostic)
        diagnostic->vertex_owned_intervals = graph.vertex_owned_intervals;

    std::vector<Cycle> cycles = compute_cycles(
        graph,
        sources,
        original_loops,
        tolerance,
        diagnostic
    );
    const std::vector<std::vector<std::vector<Run>>> regions = nest_cycles(
        cycles,
        sources,
        tolerance,
        diagnostic
    );
    if (diagnostic) {
        diagnostic->sources = sources.size();
        diagnostic->spans = spans.size();
        diagnostic->nodes = graph.outgoing.size();
        diagnostic->half_edges = graph.edges.size();
        diagnostic->retained_cycles = cycles.size();
        diagnostic->regions = regions.size();
        diagnostic->uv_tolerance = tolerance;
    }

    return regions;
}

// ═══════════════════════════════════════════════════════════════════════════
// BRep assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Return index of an existing BRep vertex within tolerance or add a new vertex.
int vertex(BRep& result, const Point& p, double tolerance) {
    for (size_t i = 0; i < result.m_vertices.size(); ++i) {
        const double dist = result.m_vertices[i].point.distance(p);
        if (dist <= std::max(tolerance, result.m_vertices[i].tolerance)) {
            result.m_vertices[i].tolerance = std::max(
                result.m_vertices[i].tolerance,
                std::min(tolerance, dist)
            );
            return static_cast<int>(i);
        }
    }

    return result.add_vertex(p, tolerance);
}

/// Return the maximum of tolerance and the operand edge's own tolerance when valid.
double own_tolerance(const BRep& brep, int edge, double tolerance) {
    if (edge >= 0 && edge < static_cast<int>(brep.m_edges.size()))
        return std::max(tolerance, brep.m_edges[edge].tolerance);

    return tolerance;
}

/// Return world-space distance from p to the surface point evaluated at pcurve parameter t.
double lifted_gap(
    const NurbsSurface& surface,
    const NurbsCurve& uv,
    const Point& p,
    double t
) {
    const Point q = uv.point_at(t);
    return surface.point_at(q[0], q[1]).distance(p);
}

/// Find pcurve parameter whose lifted surface point meets world point p via ternary search.
double lifted_parameter(
    const NurbsSurface& surface,
    const NurbsCurve& uv,
    const Point& p,
    double expected,
    double tolerance
) {
    const double lo = uv.domain_start();
    const double hi = uv.domain_end();
    if (lifted_gap(
            surface,
            uv,
            p,
            expected
        ) <= tolerance)
        return expected;

    double best = expected;
    double d = lifted_gap(
        surface,
        uv,
        p,
        best
    );
    int index = 0;

    for (int i = 0; i <= 128; ++i) {
        const double t = lo + (hi - lo) * i / 128.0;
        const double value = lifted_gap(
            surface,
            uv,
            p,
            t
        );
        if (value < d) {
            d = value;
            best = t;
            index = i;
        }
    }

    double a = lo + (hi - lo) * std::max(0, index - 1) / 128.0;
    double b = lo + (hi - lo) * std::min(128, index + 1) / 128.0;

    for (int k = 0; k < 60; ++k) {
        const double x = a + (b - a) / 3.0;
        const double y = b - (b - a) / 3.0;
        const double gx = lifted_gap(
            surface,
            uv,
            p,
            x
        );
        const double gy = lifted_gap(
            surface,
            uv,
            p,
            y
        );
        if (gx < gy)
            b = y;
        else
            a = x;
    }

    const double mid = (a + b) * 0.5;
    if (lifted_gap(
            surface,
            uv,
            p,
            mid
        ) < d)
        best = mid;

    const double final_gap = lifted_gap(
        surface,
        uv,
        p,
        best
    );
    require(
        final_gap <= tolerance * 4.0,
        "Cannot keep an adjacent trim on its original shared edge"
    );
    return best;
}

/// Return world curve parameter and distance for surface point p, trying proportional guess first.
std::pair<double, double> world_parameter(
    const Source& source,
    double t,
    const Point& p,
    double tolerance
) {
    const double lo = source.world.domain_start();
    const double hi = source.world.domain_end();
    const double a = source.uv.domain_start();
    const double b = source.uv.domain_end();
    double expected = lo + (t - a) / (b - a) * (hi - lo);
    if (lo == a && hi == b)
        expected = t;

    const double gap = source.world.point_at(expected).distance(p);
    if (gap <= tolerance)
        return {expected, gap};

    return closest(source.world, p);
}

/// Return world curve parameters of both run endpoints with periodic seam disambiguation.
std::pair<double, double> world_run(
    const NurbsSurface& surface,
    const Source& source,
    const Run& run,
    double tolerance
) {
    const Point qa = source.uv.point_at(run.a);
    const Point qb = source.uv.point_at(run.b);
    double wa = 0.0;
    double wb = 0.0;
    double da = 0.0;
    double db = 0.0;
    std::tie(wa, da) = world_parameter(
        source,
        run.a,
        surface.point_at(qa[0], qa[1]),
        tolerance
    );
    std::tie(wb, db) = world_parameter(
        source,
        run.b,
        surface.point_at(qb[0], qb[1]),
        tolerance
    );
    const bool on_surface = da <= tolerance * 4.0 && db <= tolerance * 4.0;
    require(on_surface, "Cutter is not on the selected surface");

    const double w0 = source.world.domain_start();
    const double w1 = source.world.domain_end();
    const double c0 = source.uv.domain_start();
    const double c1 = source.uv.domain_end();

    if (source.world.is_closed()) {
        if (std::abs(wa - w0) < (w1 - w0) * EPSILON && run.a > (c0 + c1) * 0.5)
            wa = w1;
        if (std::abs(wb - w0) < (w1 - w0) * EPSILON && run.b > (c0 + c1) * 0.5)
            wb = w1;
    }

    return {wa, wb};
}

/// Trim curve to [first, last] and throw EdgeEventError if the raw domain bounds change.
NurbsCurve required_interval(
    const NurbsCurve& curve,
    double first,
    double last,
    int edge,
    double world_first,
    double world_last
) {
    try {
        NurbsCurve part = interval(curve, first, last);
        if (part.domain() != std::make_pair(first, last)) {
            throw EdgeEventError(
                edge,
                world_first,
                world_last,
                "A required interval changed its original raw boundary"
            );
        }
        return part;
    } catch (const EdgeEventError&) {
        throw;
    } catch (const std::exception& error) {
        throw EdgeEventError(
            edge,
            world_first,
            world_last,
            std::string("Cannot represent a required raw interval: ") + error.what()
        );
    }
}

/// Map world parameter t linearly onto pcurve domain pd, preserving exact required endpoints.
double map_world_to_pcurve_param(
    double t,
    const std::pair<double, double>& wd,
    const std::pair<double, double>& pd,
    bool required
) {
    if (required && t == wd.first)
        return pd.first;
    if (required && t == wd.second)
        return pd.second;

    return pd.first + (t - wd.first) / (wd.second - wd.first) * (pd.second - pd.first);
}

/// Compute pcurve parameter range matching piece [lo, hi] under required or lifted trim law.
std::pair<double, double> shared_pcurve_range(
    const Source& source,
    const Piece& piece,
    const NurbsCurve& world,
    const NurbsCurve& uv,
    const NurbsSurface& surface,
    double tolerance,
    bool required
) {
    const std::pair<double, double> wd = source.world.domain();
    const std::pair<double, double> pd = uv.domain();
    double first = map_world_to_pcurve_param(
        piece.lo,
        wd,
        pd,
        required
    );
    double last = map_world_to_pcurve_param(
        piece.hi,
        wd,
        pd,
        required
    );
    if (required) {
        std::string diagnostic;
        const bool valid_domains =
            std::isfinite(wd.second - wd.first) &&
            (wd.second > wd.first) &&
            std::isfinite(pd.second - pd.first) &&
            (pd.second > pd.first);
        const bool valid_range =
            std::isfinite(first) &&
            std::isfinite(last) &&
            first >= pd.first &&
            last <= pd.second &&
            (last > first);
        const bool matched =
            valid_domains &&
            valid_range &&
            curve_surface_intersection::same_parameter(
                source.world,
                uv,
                surface,
                tolerance,
                &diagnostic
            ) == curve_surface_intersection::ParameterMatch::Matched;
        if (!matched) {
            throw EdgeEventError(
                source.edge,
                piece.lo,
                piece.hi,
                "Required edge event lacks an original raw curve/trim law: " + diagnostic
            );
        }
    } else {
        first = lifted_parameter(
            surface,
            uv,
            world.point_at_start(),
            first,
            tolerance
        );
        last = lifted_parameter(
            surface,
            uv,
            world.point_at_end(),
            last,
            tolerance
        );
    }

    return {first, last};
}

/// Cut and attach 2D pcurves on every adjacent face support for a split shared BRep edge piece.
void add_shared_pcurves(
    BRep& result,
    const BRep& brep,
    const Source& source,
    const Piece& piece,
    const NurbsCurve& world,
    double tolerance,
    bool required = false
) {
    for (const BRepCurveOnSurface& pc : brep.m_edges[source.edge].pcurves) {
        const NurbsSurface& surface = brep.m_surfaces[pc.surface_index].nurbs();
        const std::array<int, 2> sides = {pc.curve_2d_index, pc.curve_2d_index_2};
        std::array<int, 2> ids = {-1, -1};

        for (size_t at = 0; at < 2; ++at) {
            if (sides[at] < 0)
                continue;

            const NurbsCurve& c = brep.m_curves_2d[sides[at]].nurbs();
            const std::pair<double, double> range = shared_pcurve_range(
                source,
                piece,
                world,
                c,
                surface,
                tolerance,
                required
            );
            const double ca = range.first;
            const double cb = range.second;
            require(cb > ca, "A split crosses an unsupported periodic trim seam");

            NurbsCurve trim;
            if (required) {
                trim = required_interval(
                    c,
                    ca,
                    cb,
                    source.edge,
                    piece.lo,
                    piece.hi
                );
            } else {
                trim = interval(c, ca, cb);
            }

            if (required) {
                const curve_surface_intersection::ParameterMatch match =
                    curve_surface_intersection::same_parameter(
                        world,
                        trim,
                        surface,
                        tolerance
                    );
                if (match != curve_surface_intersection::ParameterMatch::Matched) {
                    throw EdgeEventError(
                        source.edge,
                        piece.lo,
                        piece.hi,
                        "A required edge event changed its raw trim boundary or failed the "
                        "whole-piece certificate"
                    );
                }
            }
            ids[at] = result.add_curve_2d(trim);
        }

        result.add_pcurve(
            piece.edge,
            pc.surface_index,
            ids[0],
            ids[1]
        );
    }
}

/// Add or reuse an oriented BRep edge corresponding to a single UV cycle run.
BRepRef add_run_edge(
    BRep& result,
    std::vector<Piece>& pieces,
    const BRep& brep,
    int surface_index,
    const std::vector<Source>& sources,
    const Run& run,
    double tolerance
) {
    const Source& source = sources[run.source];
    const bool degenerated = source.edge >= 0 && brep.m_edges[source.edge].degenerated;
    tolerance = own_tolerance(brep, source.edge, tolerance);

    double wa = 0.0;
    double wb = 0.0;
    std::tie(wa, wb) = world_run(
        brep.m_surfaces[surface_index].nurbs(),
        source,
        run,
        tolerance
    );
    const double lo = std::min(wa, wb);
    const double hi = std::max(wa, wb);
    require(hi > lo, "Split would create a collapsed edge");

    BRepOrientation orientation = REVERSED;
    if (wa < wb)
        orientation = FORWARD;

    for (const Piece& piece : pieces) {
        bool same = piece.source == run.source;
        if (source.edge >= 0)
            same = sources[piece.source].edge == source.edge;
        if (!same)
            continue;

        const bool exact_match = lo == piece.lo && hi == piece.hi;
        const bool ball_match =
            !degenerated &&
            vertex_interval(
                source.world,
                lo,
                piece.lo,
                source.world.point_at(lo),
                tolerance * 4.0
            ) &&
            vertex_interval(
                source.world,
                hi,
                piece.hi,
                source.world.point_at(hi),
                tolerance * 4.0
            );
        if (exact_match || ball_match)
            return {piece.edge, orientation};
    }

    const NurbsCurve world = interval(source.world, lo, hi);
    const int a = vertex(result, world.point_at_start(), tolerance * 4.0);
    const int b = vertex(result, world.point_at_end(), tolerance * 4.0);
    int curve_3d_id = -1;
    if (!degenerated)
        curve_3d_id = result.add_curve_3d(world);

    const int edge = result.add_edge(
        curve_3d_id,
        a,
        b,
        tolerance
    );
    const Piece piece = {run.source, lo, hi, edge};

    if (source.edge >= 0) {
        add_shared_pcurves(
            result,
            brep,
            source,
            piece,
            world,
            tolerance
        );
    } else {
        NurbsCurve pc = interval(
            source.uv,
            std::min(run.a, run.b),
            std::max(run.a, run.b)
        );
        if ((wb - wa) * (run.b - run.a) < 0.0)
            require(pc.reverse(), "Kernel refused to reverse a cutter trim");

        result.add_pcurve(edge, surface_index, result.add_curve_2d(pc));
    }

    pieces.push_back(piece);
    return {edge, orientation};
}

/// Extract oriented UV trim loops of a face while appending every boundary edge to sources.
std::vector<std::vector<NurbsCurve>> boundary_loops(
    const BRep& brep,
    const brep_face_boundary::Result& boundary,
    double uv_tolerance,
    std::vector<Source>& sources
) {
    std::vector<std::vector<NurbsCurve>> loops;
    require(boundary.complete, boundary.failure);

    for (const brep_face_boundary::Wire& wire : boundary.wires) {
        std::vector<NurbsCurve> curves;
        size_t corners = 0;

        for (const brep_face_boundary::Use& use : wire.uses) {
            const BRepRef& er = use.edge;
            const BRepEdge& edge = brep.m_edges[er.index];
            const int ci = use.pcurve;
            require(ci >= 0, "Face has no source UV boundary");
            NurbsCurve uv = brep.m_curves_2d[ci].nurbs();
            check_curve(uv);

            NurbsCurve world;
            if (edge.degenerated) {
                world = NurbsCurve(
                    3,
                    false,
                    2,
                    2
                );
                require(
                    world.set_nurbsknot(0, uv.domain_start()),
                    "Invalid degenerated world start knot"
                );
                require(
                    world.set_nurbsknot(1, uv.domain_end()),
                    "Invalid degenerated world end knot"
                );
                require(
                    world.set_cv(0, brep.m_vertices[edge.start_vertex].point),
                    "Invalid degenerated world start control point"
                );
                require(
                    world.set_cv(1, brep.m_vertices[edge.end_vertex].point),
                    "Invalid degenerated world end control point"
                );
            } else {
                world = brep.m_curves_3d[edge.curve_3d_index].nurbs();
            }
            check_curve(world);
            sources.push_back({
                er.index,
                world,
                uv,
                -1,
                edge.start_vertex,
                edge.end_vertex,
            });

            if (er.orientation == REVERSED)
                require(uv.reverse(), "Kernel refused to reverse a face trim");

            if (flat(uv, uv_tolerance * 0.25))
                corners += 1;
            else
                corners += 3;
            curves.push_back(std::move(uv));
        }

        require(corners >= 3, "Face has an invalid boundary");
        loops.push_back(std::move(curves));
    }

    return loops;
}

/// Replace every reference to a split boundary edge across the first wires of result.
void replace_wires(
    BRep& result,
    const BRep& brep,
    const std::vector<Source>& sources,
    const std::vector<Piece>& pieces,
    size_t wires
) {
    std::map<int, std::vector<std::pair<double, int>>> replacements;
    for (const Piece& piece : pieces) {
        if (sources[piece.source].edge >= 0)
            replacements[sources[piece.source].edge].push_back({piece.lo, piece.edge});
    }

    for (size_t wi = 0; wi < wires; ++wi) {
        std::vector<BRepRef> refs;
        for (const BRepRef& er : brep.m_wires[wi].edges) {
            if (!replacements.contains(er.index)) {
                refs.push_back(er);
                continue;
            }

            std::vector<std::pair<double, int>> items = replacements.at(er.index);
            std::sort(items.begin(), items.end());
            items.erase(std::unique(items.begin(), items.end()), items.end());

            if (er.orientation == REVERSED)
                std::reverse(items.begin(), items.end());

            for (const std::pair<double, int>& item : items)
                refs.push_back({item.second, er.orientation});
        }

        result.m_wires[wi].edges = refs;
    }
}

/// Assign the first split region to face_index and append sibling faces into every owning shell.
void add_faces(
    BRep& result,
    const BRepFace& face,
    int face_index,
    const std::vector<std::vector<BRepRef>>& new_wires
) {
    result.m_faces[face_index].wires = new_wires[0];
    std::vector<int> added;

    for (size_t i = 1; i < new_wires.size(); ++i) {
        BRepFace next = face;
        next.wires = new_wires[i];
        added.push_back(result.face_count());
        result.m_faces.push_back(next);
    }

    for (BRepShell& shell : result.m_shells) {
        std::vector<BRepRef> refs;
        for (const BRepRef& fr : shell.faces) {
            refs.push_back(fr);
            if (fr.index == face_index) {
                for (int index : added)
                    refs.push_back({index, fr.orientation});
            }
        }

        shell.faces = refs;
    }
}

/// Verify that every face boundary wire forms a closed vertex-to-vertex loop.
void check_wires(const BRep& result) {
    for (const BRepFace& face : result.m_faces) {
        for (const BRepRef& wr : face.wires) {
            const std::vector<BRepRef> edges = result.wire_edges(wr);
            for (size_t i = 0; i < edges.size(); ++i) {
                const BRepEdge& a = result.m_edges[edges[i].index];
                const BRepRef& next = edges[(i + 1) % edges.size()];
                const BRepEdge& b = result.m_edges[next.index];

                int tail = a.end_vertex;
                if (edges[i].orientation == REVERSED)
                    tail = a.start_vertex;

                int head = b.start_vertex;
                if (next.orientation == REVERSED)
                    head = b.end_vertex;

                require(tail == head, "Split produced an open face boundary");
            }
        }
    }
}

/// Certify same-parameter agreement between world curve and UV pcurve or throw CurveError.
void validate_trim(
    const NurbsCurve& world,
    const NurbsCurve& uv,
    const NurbsSurface& surface,
    double tolerance
) {
    std::string diagnostic;
    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            world,
            uv,
            surface,
            tolerance,
            &diagnostic
        );
    if (match == curve_surface_intersection::ParameterMatch::Matched)
        return;

    double parameter = uv.domain_start();
    double distance = 0.0;
    for (int k = 0; k <= 32; ++k) {
        const double t = uv.domain_start() + (uv.domain_end() - uv.domain_start()) * k / 32.0;
        const double w =
            world.domain_start() + (world.domain_end() - world.domain_start()) * k / 32.0;
        const Point q = uv.point_at(t);
        const double gap = world.point_at(w).distance(surface.point_at(q[0], q[1]));
        if (gap > distance) {
            parameter = t;
            distance = gap;
        }
    }

    std::string status = "is unresolved: ";
    if (match == curve_surface_intersection::ParameterMatch::Mismatched)
        status = "is mismatched: ";

    throw CurveError(
        world,
        uv,
        surface,
        parameter,
        distance,
        tolerance,
        status + diagnostic
    );
}

/// Append a JSONL diagnostic snapshot of a failed face split to path.
void observe_failed_split(
    const std::string& path,
    const BRep& input,
    const BRep& partial,
    int face,
    const std::vector<FaceCut>& cuts,
    const std::vector<Source>& sources,
    const std::vector<Piece>& pieces,
    const std::vector<std::vector<std::vector<Run>>>& regions,
    double tolerance,
    double uv_tolerance,
    const std::string& failure
) {
    nlohmann::ordered_json row = {
        {"failure", failure},
        {"face", face},
        {"tolerance", tolerance},
        {"uv_tolerance", uv_tolerance},
        {"input", input.jsondump()},
        {"partial", partial.jsondump()},
        {"cuts", nlohmann::ordered_json::array()},
        {"sources", nlohmann::ordered_json::array()},
        {"pieces", nlohmann::ordered_json::array()},
        {"regions", nlohmann::ordered_json::array()},
    };
    for (const FaceCut& cut : cuts) {
        row["cuts"].push_back({
            {"world", cut.world.jsondump()},
            {"pcurve", cut.pcurve.jsondump()},
            {"section", cut.section},
        });
    }
    for (const Source& source : sources) {
        row["sources"].push_back({
            {"edge", source.edge},
            {"section", source.section},
            {"world", source.world.jsondump()},
            {"pcurve", source.uv.jsondump()},
        });
    }
    for (const Piece& piece : pieces) {
        row["pieces"].push_back({
            {"source", piece.source},
            {"edge", piece.edge},
            {"first", piece.lo},
            {"last", piece.hi},
        });
    }
    for (const std::vector<std::vector<Run>>& region : regions) {
        nlohmann::ordered_json wires = nlohmann::ordered_json::array();
        for (const std::vector<Run>& wire : region) {
            nlohmann::ordered_json runs = nlohmann::ordered_json::array();
            for (const Run& run : wire)
                runs.push_back({{"source", run.source}, {"first", run.a}, {"last", run.b}});
            wires.push_back(std::move(runs));
        }
        row["regions"].push_back(std::move(wires));
    }

    std::ofstream output(path, std::ios::app | std::ios::binary);
    if (!output || !(output << row.dump() << '\n'))
        throw std::runtime_error("Cannot write split failure observation: " + path);
    output.flush();
    if (!output)
        throw std::runtime_error("Cannot flush split failure observation: " + path);
    output.close();
    if (!output)
        throw std::runtime_error("Cannot close split failure observation: " + path);
}

/// Record which shells in brep are initially closed before face or edge splitting.
std::vector<bool> closed_shells(const BRep& brep) {
    std::vector<bool> closed;
    for (size_t s = 0; s < brep.m_shells.size(); ++s)
        closed.push_back(brep.is_closed(static_cast<int>(s)));

    return closed;
}

/// Certify BRep validity, shell closure preservation, wire connectivity, and trim tolerances.
void validate(
    const BRep& result,
    const std::vector<bool>& closed,
    double tolerance,
    size_t first_edge = 0
) {
    require(result.is_valid(), "Split produced invalid BRep references");

    for (size_t s = 0; s < closed.size(); ++s) {
        if (closed[s])
            require(result.is_closed(static_cast<int>(s)), "Split would open a joined shell");
    }

    check_wires(result);

    for (size_t index = first_edge; index < result.m_edges.size(); ++index) {
        const BRepEdge& edge = result.m_edges[index];
        if (edge.degenerated)
            continue;

        const NurbsCurve& world = result.m_curves_3d[edge.curve_3d_index].nurbs();
        const Point& start_pt = result.m_vertices[edge.start_vertex].point;
        const Point& end_pt = result.m_vertices[edge.end_vertex].point;
        const double start = world.point_at_start().distance(start_pt);
        const double end = world.point_at_end().distance(end_pt);
        const double reach = std::max({
            tolerance,
            edge.tolerance,
            result.m_vertices[edge.start_vertex].tolerance,
            result.m_vertices[edge.end_vertex].tolerance,
        }) * 4.0;
        require(start <= reach && end <= reach, "Split edge does not meet its vertices");

        for (const BRepCurveOnSurface& pc : edge.pcurves) {
            for (int ci : {pc.curve_2d_index, pc.curve_2d_index_2}) {
                if (ci < 0)
                    continue;

                const NurbsCurve& uv = result.m_curves_2d[ci].nurbs();
                const NurbsSurface& surf = result.m_surfaces[pc.surface_index].nurbs();
                const double limit = std::max(tolerance, edge.tolerance) * 8.0;
                const curve_surface_intersection::ParameterMatch match =
                    curve_surface_intersection::same_parameter(
                        world,
                        uv,
                        surf,
                        tolerance
                    );
                if (match != curve_surface_intersection::ParameterMatch::Matched) {
                    validate_trim(
                        world,
                        uv,
                        surf,
                        limit
                    );
                }
            }
        }
    }
}

/// Convert world-space tolerance into surface UV parameter-space tolerance.
double surface_uv_tolerance(const NurbsSurface& surface, double tolerance) {
    return tolerance / nurbs_bounds::surface_metric(surface);
}

/// Build BRep wires for every split region, adding or reusing BRep edges per run.
std::vector<std::vector<BRepRef>> region_wires(
    BRep& result,
    std::vector<Piece>& pieces,
    const BRep& brep,
    int surface_index,
    const std::vector<Source>& sources,
    const std::vector<std::vector<std::vector<Run>>>& regions,
    double tolerance
) {
    std::vector<std::vector<BRepRef>> new_wires;

    for (const std::vector<std::vector<Run>>& region : regions) {
        std::vector<BRepRef> wires;
        for (const std::vector<Run>& loop : region) {
            std::vector<BRepRef> refs;
            for (const Run& run : loop) {
                refs.push_back(add_run_edge(
                    result,
                    pieces,
                    brep,
                    surface_index,
                    sources,
                    run,
                    tolerance
                ));
            }
            wires.push_back({result.add_wire(refs), FORWARD});
        }
        new_wires.push_back(wires);
    }

    return new_wires;
}

/// Collect all oriented face uses composing the combined boundary of solid.
BRepShell event_solid_boundary(const BRep& brep, const BRepSolid& solid) {
    BRepShell boundary;
    for (const BRepRef& shell : solid.shells) {
        for (const BRepRef& face : brep.m_shells[shell.index].faces) {
            const BRepOrientation composed = brep_compose(shell.orientation, face.orientation);
            boundary.faces.push_back({face.index, composed});
        }
    }

    return boundary;
}

/// Return true when every non-degenerate edge in boundary has two opposite-oriented uses.
bool regular_event_edges(const BRep& brep, const BRepShell& boundary) {
    std::map<int, std::pair<int, int>> uses;
    for (const BRepRef& face : boundary.faces) {
        for (const BRepRef& wire : brep.m_faces[face.index].wires) {
            for (const BRepRef& use : brep.wire_edges(wire)) {
                if (brep.m_edges[use.index].degenerated)
                    continue;

                const BRepOrientation orientation = brep_compose(face.orientation, use.orientation);
                if (orientation == FORWARD) {
                    ++uses[use.index].first;
                    ++uses[use.index].second;
                } else if (orientation == REVERSED) {
                    ++uses[use.index].first;
                    --uses[use.index].second;
                }
            }
        }
    }

    for (const std::pair<const int, std::pair<int, int>>& entry : uses) {
        if (entry.second.first != 2 || entry.second.second != 0)
            return false;
    }

    return !uses.empty();
}

/// Require manifold edge uses and matched vertex links across solids before and after splitting.
void require_event_vertex_links(const BRep& original, const BRep& result) {
    for (size_t i = 0; i < original.m_solids.size(); ++i) {
        const BRepShell before = event_solid_boundary(original, original.m_solids[i]);
        const BRepShell after = event_solid_boundary(result, result.m_solids[i]);
        const bool ok =
            regular_event_edges(original, before) &&
            regular_event_edges(result, after) &&
            brep_acceptance::shell_vertex_links(original, before) ==
                brep_acceptance::VertexLinks::Matched &&
            brep_acceptance::shell_vertex_links(result, after) ==
                brep_acceptance::VertexLinks::Matched;
        if (!ok) {
            throw EdgeEventError(
                -1,
                0,
                0,
                "Required edge events need regular original and result solid edge uses "
                "and vertex links"
            );
        }
    }
}

/// Collect and validate all faces incident to required split edges.
std::vector<int> required_event_faces(
    const BRep& brep,
    const std::map<int, std::vector<EdgeEvent>>& grouped
) {
    std::vector<int> faces;
    std::map<int, bool> consumed;
    for (const std::pair<const int, std::vector<EdgeEvent>>& item : grouped)
        consumed[item.first] = false;

    for (int i = 0; i < brep.face_count(); ++i) {
        int owner = -1;
        for (const BRepRef& wire : brep.m_faces[i].wires) {
            for (const BRepRef& use : brep.wire_edges(wire)) {
                if (grouped.contains(use.index)) {
                    owner = use.index;
                    consumed[owner] = true;
                }
            }
        }
        if (owner < 0)
            continue;

        const brep_face_boundary::Result boundary = brep_face_boundary::extract(brep, i);
        if (!boundary.complete) {
            const double param = grouped.at(owner).front().parameter;
            throw EdgeEventError(
                owner,
                param,
                param,
                "Required edge face incidence is unresolved: " + boundary.failure
            );
        }
        faces.push_back(i);
    }

    for (const std::pair<const int, bool>& entry : consumed) {
        if (!entry.second) {
            throw EdgeEventError(
                entry.first,
                0,
                0,
                "Required edge has no owning face-boundary consumer"
            );
        }
    }

    return faces;
}

/// Reject required edges that carry conflicting duplicate pcurve slots on one surface support.
void require_event_associations(const Source& source, const BRep& brep) {
    std::map<int, std::pair<int, int>> associations;
    for (const BRepCurveOnSurface& image : brep.m_edges[source.edge].pcurves) {
        const std::pair<int, int> slots =
            std::make_pair(image.curve_2d_index, image.curve_2d_index_2);
        const std::pair<std::map<int, std::pair<int, int>>::iterator, bool> inserted =
            associations.emplace(image.surface_index, slots);
        if (!inserted.second && inserted.first->second != slots) {
            throw EdgeEventError(
                source.edge,
                source.world.domain_start(),
                source.world.domain_end(),
                "Required edge has incompatible duplicate pcurve associations on one support"
            );
        }
    }
}

/// Lexicographic comparator sorting edge events by parameter then vertex index.
struct EdgeEventLess {

    /// Return true when edge event a precedes edge event b.
    bool operator()(const EdgeEvent& a, const EdgeEvent& b) const {
        return a.parameter < b.parameter || (a.parameter == b.parameter && a.vertex < b.vertex);
    }
};

/// Sort and deduplicate raw edge events while rejecting out-of-domain or conflicting vertices.
std::vector<EdgeEvent> ordered_edge_events(
    const Source& source,
    std::vector<EdgeEvent> events,
    const BRepEdge& edge
) {
    const std::pair<double, double> domain = source.world.domain();
    for (const EdgeEvent& event : events) {
        const bool in_domain =
            std::isfinite(event.parameter) &&
            event.parameter >= domain.first &&
            event.parameter <= domain.second;
        if (!in_domain) {
            throw EdgeEventError(
                source.edge,
                event.parameter,
                event.parameter,
                "Required edge event is outside the original world domain"
            );
        }
    }

    events.push_back({source.edge, domain.first, edge.start_vertex});
    events.push_back({source.edge, domain.second, edge.end_vertex});
    std::sort(events.begin(), events.end(), EdgeEventLess{});

    std::vector<EdgeEvent> result;
    for (const EdgeEvent& event : events) {
        const bool in_domain =
            std::isfinite(event.parameter) &&
            event.parameter >= domain.first &&
            event.parameter <= domain.second;
        if (!in_domain) {
            throw EdgeEventError(
                source.edge,
                event.parameter,
                event.parameter,
                "Required edge event is outside the original world domain"
            );
        }

        if (!result.empty() && result.back().parameter == event.parameter) {
            if (event.vertex >= 0) {
                if (result.back().vertex >= 0 && result.back().vertex != event.vertex) {
                    throw EdgeEventError(
                        source.edge,
                        event.parameter,
                        event.parameter,
                        "One required edge parameter has conflicting original vertex identities"
                    );
                }
                result.back().vertex = event.vertex;
            }
        } else {
            result.push_back(event);
        }
    }

    return result;
}

/// Resolve or allocate a certified BRep vertex for one required raw edge event.
int required_edge_vertex(
    BRep& result,
    const BRep& original,
    const Source& source,
    const EdgeEvent& event,
    double tolerance
) {
    Point point;
    if (event.vertex >= 0) {
        if (event.vertex >= original.vertex_count()) {
            throw EdgeEventError(
                source.edge,
                event.parameter,
                event.parameter,
                "Required edge event references a vertex outside its original owner"
            );
        }
        point = original.m_vertices[event.vertex].point;
    } else {
        point = source.world.point_at(event.parameter);
    }

    const bool certified = nurbs_interval::curve_within_ball(
        source.world,
        {event.parameter, event.parameter},
        {point[0], point[1], point[2]},
        tolerance
    );
    if (!certified) {
        throw EdgeEventError(
            source.edge,
            event.parameter,
            event.parameter,
            "Required edge event lacks an actual canonical vertex ball certificate"
        );
    }

    if (event.vertex >= 0)
        return event.vertex;

    return result.add_vertex(point, tolerance);
}

/// Subdivide a required edge at certified ordered events and emit its trimmed 3D/2D pieces.
void required_edge_pieces(
    BRep& result,
    const BRep& original,
    const Source& source,
    size_t index,
    const std::vector<EdgeEvent>& events,
    std::vector<Piece>& pieces,
    std::vector<EdgeEvent>& resolved,
    double tolerance
) {
    const Piece full{index, events.front().parameter, events.back().parameter, source.edge};
    tolerance = own_tolerance(original, source.edge, tolerance);

    for (const BRepCurveOnSurface& image : original.m_edges[source.edge].pcurves) {
        require(image.curve_2d_index >= 0, "Required edge has no primary original pcurve");
        for (int pc : {image.curve_2d_index, image.curve_2d_index_2}) {
            if (pc >= 0) {
                (void)shared_pcurve_range(
                    source,
                    full,
                    source.world,
                    original.m_curves_2d[pc].nurbs(),
                    original.m_surfaces[image.surface_index].nurbs(),
                    tolerance,
                    true
                );
            }
        }
    }

    std::vector<int> vertices;
    for (const EdgeEvent& event : events) {
        const int v = required_edge_vertex(
            result,
            original,
            source,
            event,
            tolerance
        );
        vertices.push_back(v);
        resolved.push_back({source.edge, event.parameter, v});
    }

    if (events.size() == 2) {
        pieces.push_back({index, events.front().parameter, events.back().parameter, source.edge});
        return;
    }

    for (size_t i = 1; i < events.size(); ++i) {
        const double lo = events[i - 1].parameter;
        const double hi = events[i].parameter;
        require(pieces.size() < WORK_LIMIT, "Required edge pieces exceed the bounded workload");
        const NurbsCurve world = required_interval(
            source.world,
            lo,
            hi,
            source.edge,
            lo,
            hi
        );
        const double edge_tol = std::max(tolerance, original.m_edges[source.edge].tolerance);
        const int edge = result.add_edge(
            result.add_curve_3d(world),
            vertices[i - 1],
            vertices[i],
            edge_tol
        );
        const Piece piece{index, lo, hi, edge};
        add_shared_pcurves(
            result,
            original,
            source,
            piece,
            world,
            tolerance,
            true
        );
        pieces.push_back(piece);
    }
}

/// Read an environment variable as std::string, returning empty string when unset.
std::string env_string(const std::string& name) {
    if (std::getenv(name.c_str()) == nullptr)
        return "";

    return std::string(std::getenv(name.c_str()));
}

/// Record a best-effort JSONL failure snapshot when observation_path is non-empty.
void capture_split_failure_observation(
    const std::string& observation_path,
    const BRep& before,
    const BRep& partial,
    int face_index,
    const std::vector<FaceCut>& cutters,
    const std::vector<Source>& sources,
    const std::vector<Piece>& pieces,
    const std::vector<std::vector<std::vector<Run>>>& regions,
    double tolerance,
    double uv_tolerance,
    const std::string& failure_reason
) {
    if (observation_path.empty())
        return;

    try {
        observe_failed_split(
            observation_path,
            before,
            partial,
            face_index,
            cutters,
            sources,
            pieces,
            regions,
            tolerance,
            uv_tolerance,
            failure_reason
        );
    } catch (...) {
        return;
    }
}

/// Partition face_index inside brep by paired 3D/UV cutters and validate resulting topology.
FaceSplit split_face(
    BRep& brep,
    const BRep* before,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance,
    ArrangementDiagnostic* diagnostic,
    bool validated
) {
    if (diagnostic)
        *diagnostic = ArrangementDiagnostic{};

    check_tolerance(tolerance);
    require(brep.is_valid(), "Split requires a valid BRep");
    require(face_index >= 0 && face_index < brep.face_count(), "Select one BRep face to split");
    require(!cutters.empty(), "Select at least one cutter");
    const BRepFace face = brep.m_faces[face_index];
    const NurbsSurface& surface = brep.m_surfaces[face.surface_index].nurbs();
    check_surface(surface);

    const double uv_tolerance = surface_uv_tolerance(surface, tolerance);
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(brep, face_index);
    require(boundary.complete, boundary.failure);

    std::vector<Source> sources;
    const std::vector<std::vector<NurbsCurve>> original_loops = boundary_loops(
        brep,
        boundary,
        uv_tolerance,
        sources
    );
    for (const FaceCut& cutter : cutters) {
        check_curve(cutter.world);
        check_curve(cutter.pcurve);
        sources.push_back({
            -1,
            cutter.world,
            cutter.pcurve,
            cutter.section,
            -1,
            -1,
            cutter.family,
        });
    }

    bool placed = !diagnostic && placed_ends(
        sources,
        cutters,
        boundary,
        uv_tolerance
    );
    const std::vector<std::vector<std::vector<Run>>> regions = arrange(
        sources,
        original_loops,
        boundary,
        uv_tolerance,
        diagnostic,
        placed
    );

    FaceSplit split;
    split.faces.push_back(face_index);
    split.placed = placed;
    if (regions.size() < 2)
        return split;

    const std::string observation = env_string("LAIKA_SPLIT_FAILURE_OBSERVATION");
    std::optional<BRep> kept;
    if (!before && !observation.empty())
        before = &kept.emplace(brep);

    const std::vector<bool> closed = closed_shells(brep);
    const size_t edges = brep.m_edges.size();
    const size_t wires = brep.m_wires.size();
    const int faces = brep.face_count();
    std::vector<Piece> pieces;
    const std::vector<std::vector<BRepRef>> new_wires = region_wires(
        brep,
        pieces,
        brep,
        face.surface_index,
        sources,
        regions,
        tolerance
    );
    replace_wires(
        brep,
        brep,
        sources,
        pieces,
        wires
    );
    add_faces(
        brep,
        face,
        face_index,
        new_wires
    );

    size_t first_validated_edge = 0;
    if (validated)
        first_validated_edge = edges;

    try {
        validate(
            brep,
            closed,
            tolerance,
            first_validated_edge
        );
    } catch (const std::exception& failure) {
        if (before != nullptr) {
            capture_split_failure_observation(
                observation,
                *before,
                brep,
                face_index,
                cutters,
                sources,
                pieces,
                regions,
                tolerance,
                uv_tolerance,
                failure.what()
            );
        }
        throw;
    }

    for (int i = faces; i < brep.face_count(); ++i)
        split.faces.push_back(i);
    for (const Piece& piece : pieces) {
        split.edges.push_back({
            sources[piece.source].edge,
            sources[piece.source].section,
            piece.edge,
            piece.lo,
            piece.hi,
        });
    }

    return split;
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════════
// Split
// ═══════════════════════════════════════════════════════════════════════════

/// Split a NURBS curve at every point intersection with cutter curves within tolerance.
std::vector<NurbsCurve> split_curve_by_curves(
    const NurbsCurve& curve,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
) {
    check_tolerance(tolerance);
    check_curve(curve);
    require(!cutters.empty(), "Select at least one cutter");
    const double lo = curve.domain_start();
    const double hi = curve.domain_end();
    std::vector<double> cuts = {lo, hi};
    bool cut_at_seam = false;
    size_t budget = WORK_LIMIT;

    for (const NurbsCurve& cutter : cutters) {
        check_curve(cutter);
        const std::vector<std::pair<double, double>> hits = intersections(
            curve,
            cutter,
            tolerance,
            budget
        );

        for (const std::pair<double, double>& hit : hits) {
            const double a = hit.first;
            const double seam_tol = (hi - lo) * EPSILON * 16.0;
            if (std::abs(a - lo) <= seam_tol || std::abs(a - hi) <= seam_tol)
                cut_at_seam = true;

            cuts.push_back(a);
        }
    }

    cuts = unique_parameters(cuts, lo, hi);
    if (cuts.size() == 2)
        return {curve};

    std::vector<NurbsCurve> result;
    for (size_t i = 1; i < cuts.size(); ++i) {
        NurbsCurve piece = interval(curve, cuts[i - 1], cuts[i]);
        piece.arrowhead = arrowhead_piece(curve.arrowhead, i == 1, i + 1 == cuts.size());
        result.push_back(std::move(piece));
    }

    if (curve.is_closed() && result.size() > 1 && !cut_at_seam) {
        const std::vector<NurbsCurve> joined =
            NurbsCurve::join({result.back(), result.front()}, tolerance);
        require(joined.size() == 1, "Cannot join the uncut seam of a closed curve");
        result.front() = joined[0];
        result.pop_back();
    }

    return result;
}

/// Split one BRep face by 3D cutter curves pulled back to its supporting surface.
BRep split_brep_face_by_curves(
    const BRep& brep,
    int face_index,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
) {
    check_tolerance(tolerance);
    require(brep.is_valid(), "Split requires a valid BRep");
    require(face_index >= 0 && face_index < brep.face_count(), "Select one BRep face to split");
    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[face_index].surface_index].nurbs();

    std::vector<FaceCut> paired;
    for (const NurbsCurve& cutter : cutters) {
        check_curve(cutter);
        for (const NurbsCurve& uv : pullback(surface, cutter, tolerance))
            paired.push_back({cutter, uv, -1});
    }

    return split_brep_face_by_pcurves(
        brep,
        face_index,
        paired,
        tolerance
    ).brep;
}

/// Split BRep edges at certified raw parameter events while preserving pcurve associations.
FaceSplit split_brep_edges_at_events(
    const BRep& brep,
    const std::vector<EdgeEvent>& events,
    double tolerance
) {
    check_tolerance(tolerance);
    require(brep.is_valid(), "Required edge splitting needs a valid owning BRep");
    require(events.size() < WORK_LIMIT, "Required edge events exceed the bounded workload");
    if (events.empty())
        return {brep, {}, {}};

    std::map<int, std::vector<EdgeEvent>> grouped;
    for (const EdgeEvent& event : events) {
        if (event.edge < 0 || event.edge >= brep.edge_count() || event.vertex < -1) {
            throw EdgeEventError(
                event.edge,
                event.parameter,
                event.parameter,
                "Required edge event has invalid ownership"
            );
        }
        grouped[event.edge].push_back(event);
    }

    FaceSplit split{brep, required_event_faces(brep, grouped), {}};
    std::vector<Source> sources;
    std::vector<Piece> pieces;
    for (const std::pair<const int, std::vector<EdgeEvent>>& entry : grouped) {
        const int edge = entry.first;
        const std::vector<EdgeEvent>& required = entry.second;
        const BRepEdge& original = brep.m_edges[edge];
        if (original.degenerated) {
            throw EdgeEventError(
                edge,
                0,
                0,
                "Degenerate edge events require explicit UV incidence ownership"
            );
        }

        Source source{edge, brep.m_curves_3d[original.curve_3d_index].nurbs(), {}};
        check_curve(source.world);
        const std::pair<double, double> domain = source.world.domain();
        const bool valid_domain =
            std::isfinite(domain.second - domain.first) &&
            (domain.second > domain.first) &&
            !original.pcurves.empty();
        if (!valid_domain) {
            throw EdgeEventError(
                edge,
                domain.first,
                domain.second,
                "Required edge lacks a finite raw domain or pcurves"
            );
        }

        require_event_associations(source, brep);
        const std::vector<EdgeEvent> ordered = ordered_edge_events(source, required, original);
        sources.push_back(source);
        required_edge_pieces(
            split.brep,
            brep,
            sources.back(),
            sources.size() - 1,
            ordered,
            pieces,
            split.edge_events,
            tolerance
        );
    }

    replace_wires(
        split.brep,
        brep,
        sources,
        pieces,
        brep.m_wires.size()
    );
    validate(split.brep, closed_shells(brep), tolerance);
    require_event_vertex_links(brep, split.brep);

    for (const Piece& piece : pieces)
        split.edges.push_back({sources[piece.source].edge, -1, piece.edge, piece.lo, piece.hi});
    for (int face : split.faces) {
        const brep_face_boundary::Result boundary = brep_face_boundary::extract(split.brep, face);
        if (!boundary.complete) {
            throw EdgeEventError(
                -1,
                0,
                0,
                "Required edge result lost a face incidence: " + boundary.failure
            );
        }
    }

    return split;
}

/// Split one BRep face by paired 3D and UV pcurve cutters, returning the modified BRep and indices.
FaceSplit split_brep_face_by_pcurves(
    const BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance
) {
    return split_brep_face_by_pcurves(
        brep,
        face_index,
        cutters,
        tolerance,
        nullptr
    );
}

/// Split one BRep face by paired 3D and UV pcurve cutters while recording arrangement diagnostics.
FaceSplit split_brep_face_by_pcurves(
    const BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance,
    ArrangementDiagnostic* diagnostic
) {
    BRep result = brep;
    FaceSplit split = split_face(
        result,
        &brep,
        face_index,
        cutters,
        tolerance,
        diagnostic,
        false
    );
    split.brep = std::move(result);
    return split;
}

/// Split one BRep face in place inside brep by paired 3D and UV pcurve cutters.
FaceSplit split_brep_face_in_place(
    BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance,
    bool validated
) {
    return split_face(
        brep,
        nullptr,
        face_index,
        cutters,
        tolerance,
        nullptr,
        validated
    );
}

/// Wrap an untrimmed NURBS surface in a single-face BRep and split it by 3D cutter curves.
BRep split_surface_by_curves(
    const NurbsSurface& surface,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
) {
    check_tolerance(tolerance);
    check_surface(surface);

    BRep result;
    const int si = result.add_surface(surface);
    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = surface.domain(0);
    std::tie(v0, v1) = surface.domain(1);
    const std::vector<Point> uv = {
        Point(u0, v0, 0.0),
        Point(u1, v0, 0.0),
        Point(u1, v1, 0.0),
        Point(u0, v1, 0.0),
    };
    const std::array<double, 4> at = {v0, u1, v1, u0};
    std::vector<BRepRef> edges;

    for (int i = 0; i < 4; ++i) {
        NurbsCurve curve = surface.iso_curve(i % 2, at[i]);
        if (i >= 2)
            require(curve.reverse(), "Kernel refused to reverse a natural boundary");

        const int a = vertex(result, curve.point_at_start(), tolerance);
        const int b = vertex(result, curve.point_at_end(), tolerance);
        require(a != b, "Closed or pole boundaries need a BRep with explicit seam topology");
        const int edge = result.add_edge(
            result.add_curve_3d(curve),
            a,
            b,
            tolerance
        );
        const NurbsCurve pc = NurbsCurve::create(false, 1, {uv[i], uv[(i + 1) % 4]});
        result.add_pcurve(edge, si, result.add_curve_2d(pc));
        edges.push_back({edge, FORWARD});
    }

    result.add_face(si, {{result.add_wire(edges), FORWARD}});
    return split_brep_face_by_curves(
        result,
        0,
        cutters,
        tolerance
    );
}

/// Split a Line segment at every intersection with cutter NURBS curves within tolerance.
std::vector<Line> split_line_by_curves(
    const Line& line,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
) {
    NurbsCurve curve = NurbsCurve::create(false, 1, {line.point_at(0), line.point_at(1)});
    curve.arrowhead = line.arrowhead;
    std::vector<Line> result;

    for (const NurbsCurve& piece : split_curve_by_curves(curve, cutters, tolerance)) {
        Line next = Line::from_points(piece.point_at_start(), piece.point_at_end());
        next.name = line.name;
        next.width = line.width;
        next.dash = line.dash;
        next.linecolor = line.linecolor;
        next.arrowhead = piece.arrowhead;
        result.push_back(std::move(next));
    }

    return result;
}

/// Split a Polyline at every intersection with cutter NURBS curves within tolerance.
std::vector<Polyline> split_polyline_by_curves(
    const Polyline& polyline,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
) {
    NurbsCurve curve = NurbsCurve::create(false, 1, polyline.get_points());
    curve.arrowhead = polyline.arrowhead;
    std::vector<Polyline> result;

    for (const NurbsCurve& piece : split_curve_by_curves(curve, cutters, tolerance)) {
        std::vector<Point> points;
        for (double t : piece.get_span_vector())
            points.push_back(piece.point_at(t));

        Polyline next(points);
        next.name = polyline.name;
        next.width = polyline.width;
        next.dash = polyline.dash;
        next.linecolor = polyline.linecolor;
        next.arrowhead = piece.arrowhead;
        result.push_back(std::move(next));
    }

    return result;
}

} // namespace laika_cpp::split
