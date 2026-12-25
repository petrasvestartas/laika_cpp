#include "brep_classify.h"
#include "brep_face_boundary.h"
#include "closest.h"
#include "intersection_analytic.h"
#include "nurbs_memo.h"
#include "surface_ray.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace laika_cpp::brep_classify {

// ═══════════════════════════════════════════════════════════════════════════
// UV curve winding and face trim classification
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Subdivided NURBS pcurve piece and recursion depth on explicit work stack.
struct CurvePart {
    NurbsCurve curve; // Subdivided NURBS segment.
    int depth = 0; // Bisection depth from root curve.
};

/// Ray origin, direction, and 3D tolerance bundle.
struct RayFrame {
    Point origin; // Ray origin point.
    Vector direction; // Ray direction vector.
    double tolerance = 0.0; // World-space classification tolerance.
};

/// BVH callback collecting indices of active faces.
struct ActiveFaceCollector {
    const std::vector<Face>& faces; // Prepared face table.
    std::vector<int>& out; // Output candidate face indices.

    /// Record face index when face participates in solid boundary.
    void operator()(int face) const {
        if (faces[face].active)
            out.push_back(face);
    }
};

/// Comparator ordering RayHit entries by increasing ray distance.
struct RayHitDistanceOrder {

    /// Return true when hit a precedes hit b along the ray.
    bool operator()(const RayHit& a, const RayHit& b) const {
        return a.distance < b.distance;
    }
};

/// Throw invalid_argument when tolerance is not finite and strictly positive.
void check_tolerance(double tolerance) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("BRep classification requires a finite positive tolerance");
}

/// Return true when all three coordinates of p are finite.
bool finite(const xyz& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}

/// Return Euclidean distance from point p to segment [a, b].
double segment_distance(const xyz& p, const xyz& a, const xyz& b) {
    const xyz delta = b - a;
    const double squared = delta.dot(delta);
    double t = 0.0;
    if (squared > 0.0)
        t = std::clamp((p - a).dot(delta) / squared, 0.0, 1.0);

    return p.distance(a + delta * t);
}

/// Return signed +X ray crossing (+1, -1, or 0) of segment [a, b] from query.
int crossing(const xyz& a, const xyz& b, const xyz& query) {
    if ((a[1] > query[1]) == (b[1] > query[1]))
        return 0;

    const double t = (query[1] - a[1]) / (b[1] - a[1]);
    if (a[0] + t * (b[0] - a[0]) <= query[0])
        return 0;

    if (b[1] > a[1])
        return 1;
    return -1;
}

/// Extract dehomogenized 3D control point at index from curve.
xyz control(const NurbsCurve& curve, int index) {
    const double* cv = curve.cv(index);
    const int dim = curve.dimension();
    double weight = 1.0;
    if (curve.is_rational())
        weight = cv[dim];
    if (weight == 0.0)
        return {0.0, 0.0, 0.0};

    double y = 0.0;
    if (dim > 1)
        y = cv[1] / weight;
    double z = 0.0;
    if (dim > 2)
        z = cv[2] / weight;

    return {cv[0] / weight, y, z};
}

/// Compute 2D control-point bounding box and maximum deviation from chord [a, b].
bool chord_hull(
    const NurbsCurve& curve,
    const xyz& a,
    const xyz& b,
    xyz& lo,
    xyz& hi,
    double& error
) {
    lo = a;
    hi = a;
    error = 0.0;
    for (int i = 0; i < curve.cv_count(); ++i) {
        const xyz p = control(curve, i);
        const double w = curve.weight(i);
        if (!finite(p) || !std::isfinite(w) || !(w > 0.0))
            return false;

        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
        error = std::max(error, segment_distance(p, a, b));
    }

    return true;
}

/// Fast-path winding and boundary check for a two-CV degree-1 curve segment.
bool straight_curve_winding(
    const NurbsCurve& curve,
    const xyz& query,
    const xyz& ray_pt,
    double tolerance,
    bool checked,
    int& winding,
    State& out
) {
    if (curve.order() != 2 || curve.cv_count() != 2)
        return false;

    const bool plain = !curve.is_rational() && (checked || curve.is_valid());
    xyz a;
    xyz b;
    if (plain) {
        a = control(curve, 0);
        b = control(curve, 1);
    } else {
        a = curve.point(curve.domain_start());
        b = curve.point(curve.domain_end());
    }

    xyz lo;
    xyz hi;
    double error = 0.0;
    if (!chord_hull(
            curve,
            a,
            b,
            lo,
            hi,
            error
        )) {
        out = State::Unknown;
        return true;
    }

    const bool misses = hi[0] < query[0] - tolerance ||
        hi[1] < query[1] - tolerance || lo[1] > query[1] + tolerance;
    if (misses) {
        out = State::Outside;
        return true;
    }

    const bool near_chord = segment_distance(query, a, b) <= tolerance + error;
    if (lo[0] <= query[0] + tolerance && error <= tolerance * 0.125 && near_chord) {
        out = State::Boundary;
        return true;
    }

    if (lo[0] > query[0] + tolerance || error <= tolerance * 0.125) {
        winding += crossing(a, b, ray_pt);
        out = State::Outside;
        return true;
    }

    return false;
}

/// Accumulate +X ray winding contribution or detect boundary hit on 2D pcurve.
State curve_winding(
    const NurbsCurve& curve,
    const xyz& query,
    double height,
    double tolerance,
    int& winding,
    bool checked
) {
    const xyz ray_pt{query[0], height, 0.0};
    State fast_out = State::Unknown;
    if (straight_curve_winding(
            curve,
            query,
            ray_pt,
            tolerance,
            checked,
            winding,
            fast_out
        )) {
        return fast_out;
    }

    std::vector<CurvePart> work;
    CurvePart held;
    const NurbsCurve* part = &curve;
    int depth = 0;

    for (size_t iteration = 0; iteration < 100000; ++iteration) {
        const xyz a = part->point(part->domain_start());
        const xyz b = part->point(part->domain_end());
        xyz lo;
        xyz hi;
        double error = 0.0;
        if (!chord_hull(
                *part,
                a,
                b,
                lo,
                hi,
                error
            )) {
            return State::Unknown;
        }

        const bool misses = hi[0] < query[0] - tolerance ||
            hi[1] < query[1] - tolerance || lo[1] > query[1] + tolerance;
        if (!misses) {
            if (lo[0] > query[0] + tolerance) {
                winding += crossing(a, b, ray_pt);
            } else if (error <= tolerance * 0.125) {
                if (segment_distance(query, a, b) <= tolerance + error)
                    return State::Boundary;
                winding += crossing(a, b, ray_pt);
            } else {
                const double middle = std::midpoint(part->domain_start(), part->domain_end());
                NurbsCurve left;
                NurbsCurve right;
                if (depth >= 64 || !part->split(middle, left, right))
                    return State::Unknown;

                work.push_back({std::move(right), depth + 1});
                work.push_back({std::move(left), depth + 1});
            }
        }

        if (work.empty())
            return State::Outside;

        held = std::move(work.back());
        work.pop_back();
        part = &held.curve;
        depth = held.depth;
    }

    return State::Unknown;
}

/// Evaluate start or end point of a 2D pcurve, reading exact CVs on non-rational lines.
xyz end_point(const NurbsCurve& curve, bool last, bool checked) {
    const bool plain = curve.order() == 2 && curve.cv_count() == 2 && !curve.is_rational() &&
        curve.dimension() > 1 && (checked || curve.is_valid());
    if (plain) {
        int cv_idx = 0;
        if (last)
            cv_idx = 1;
        return control(curve, cv_idx);
    }

    if (last)
        return curve.point(curve.domain_end());
    return curve.point(curve.domain_start());
}

/// Return V coordinates of both endpoints of a 2D pcurve.
std::array<double, 2> end_heights(const NurbsCurve& curve, bool checked) {
    return {end_point(curve, false, checked)[1], end_point(curve, true, checked)[1]};
}

/// Return true when candidate ray height clears every endpoint V coordinate in ends.
bool height_clears_ends(const std::vector<std::array<double, 2>>& ends, double candidate) {
    const double scale = std::max(1.0, std::abs(candidate));
    const double margin = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    for (const std::array<double, 2>& end : ends) {
        if (std::abs(end[0] - candidate) <= margin || std::abs(end[1] - candidate) <= margin)
            return false;
    }

    return true;
}

/// Pick +X parity-ray V height near height avoiding all endpoint heights in ends.
double clear_height(
    const std::vector<std::array<double, 2>>& ends,
    double height,
    double tolerance
) {
    for (double share : {0.0, 0.25, -0.25, 0.125, -0.125, 0.1875, -0.1875, 0.0625, -0.0625}) {
        const double candidate = height + share * tolerance;
        if (height_clears_ends(ends, candidate))
            return candidate;
    }

    return height;
}

/// Return the pcurve of a use over its active interval.
const NurbsCurve& use_curve(
    const BRep& brep,
    const Loop& loop,
    size_t use,
    int pcurve
) {
    if (use < loop.cuts.size() && loop.cuts[use].cv_count() > 0)
        return loop.cuts[use];
    return brep.m_curves_2d[pcurve].nurbs();
}

/// Cut the pcurves of a loop that their edges use over a part of their domain only.
std::vector<NurbsCurve> wire_cuts(
    const BRep& brep,
    int face,
    const brep_face_boundary::Wire& wire
) {
    std::vector<NurbsCurve> cuts(wire.uses.size());
    const int n_c2 = static_cast<int>(brep.m_curves_2d.size());
    for (size_t i = 0; i < wire.uses.size(); ++i) {
        const brep_face_boundary::Use& use = wire.uses[i];
        const BRepCurveOnSurface* image =
            brep.find_pcurve(use.edge.index, brep.m_faces[face].surface_index);
        if (image == nullptr || use.pcurve < 0 || use.pcurve >= n_c2)
            continue;

        const bool second = image->use_second(use.edge.orientation);
        const std::pair<double, double> range = brep.pcurve_range(*image, second);
        const std::pair<double, double> whole = brep.m_curves_2d[use.pcurve].domain();
        if (range.first > whole.first || range.second < whole.second)
            cuts[i] = brep.pcurve_nurbs(*image, second);
    }

    return cuts;
}

/// Collect cut pcurves and endpoint V heights for all pcurves around wire.
Loop lay_loop(
    const BRep& brep,
    int face,
    const brep_face_boundary::Wire& wire,
    bool checked
) {
    Loop loop;
    loop.cuts = wire_cuts(brep, face, wire);
    const int n_c2 = static_cast<int>(brep.m_curves_2d.size());
    for (size_t i = 0; i < wire.uses.size(); ++i) {
        const int ci = wire.uses[i].pcurve;
        if (ci >= 0 && ci < n_c2)
            loop.ends.push_back(end_heights(use_curve(
                brep,
                loop,
                i,
                ci
            ), checked));
    }

    return loop;
}

/// Classify UV point against a single trimming wire.
State wire_state(
    const BRep& brep,
    const brep_face_boundary::Wire& wire,
    const Loop& loop,
    bool checked,
    const Point& uv,
    double tolerance
) {
    const std::vector<std::array<double, 2>>& ends = loop.ends;
    const double height = clear_height(ends, uv[1], tolerance);
    int winding = 0;

    for (size_t u = 0; u < wire.uses.size(); ++u) {
        const brep_face_boundary::Use& use = wire.uses[u];
        const BRepRef& edge = use.edge;
        const bool non_boundary = edge.orientation == BRepOrientation::Internal ||
            edge.orientation == BRepOrientation::External;
        if (non_boundary)
            continue;

        const int ci = use.pcurve;
        if (ci < 0 || ci >= static_cast<int>(brep.m_curves_2d.size()))
            return State::Unknown;

        int contribution = 0;
        const State state = curve_winding(
            use_curve(
                brep,
                loop,
                u,
                ci
            ),
            uv,
            height,
            tolerance,
            contribution,
            checked
        );
        if (state == State::Boundary || state == State::Unknown)
            return state;

        if (edge.orientation == BRepOrientation::Reversed)
            winding -= contribution;
        else
            winding += contribution;
    }

    std::vector<size_t> active;
    for (size_t i = 0; i < wire.uses.size() && ends.size() == wire.uses.size(); ++i) {
        const BRepOrientation ori = wire.uses[i].edge.orientation;
        if (ori == BRepOrientation::Forward || ori == BRepOrientation::Reversed)
            active.push_back(i);
    }

    for (size_t k = 0; k < active.size(); ++k) {
        const size_t i = active[k];
        const size_t j = active[(k + 1) % active.size()];
        const bool from = wire.uses[i].edge.orientation == BRepOrientation::Forward;
        const bool to = wire.uses[j].edge.orientation == BRepOrientation::Reversed;
        int from_idx = 0;
        if (from)
            from_idx = 1;
        int to_idx = 0;
        if (to)
            to_idx = 1;
        if ((ends[i][from_idx] > height) != (ends[j][to_idx] > height)) {
            const NurbsCurve& nc_i = use_curve(
                brep,
                loop,
                i,
                wire.uses[i].pcurve
            );
            const NurbsCurve& nc_j = use_curve(
                brep,
                loop,
                j,
                wire.uses[j].pcurve
            );
            const xyz p_from = end_point(nc_i, from, checked);
            const xyz p_to = end_point(nc_j, to, checked);
            winding += crossing(p_from, p_to, {uv[0], height, 0.0});
        }
    }

    if (winding == 0)
        return State::Outside;
    return State::Inside;
}

/// Extract face boundary wires and precompute endpoint heights for face index.
void lay_out(const BRep& brep, int index, Face& face) {
    face.boundary = brep_face_boundary::extract(brep, index);
    for (size_t wire = 0; face.boundary.complete && wire < face.boundary.wires.size(); ++wire)
        face.loops.push_back(lay_loop(
            brep,
            index,
            face.boundary.wires[wire],
            true
        ));
}

/// Classify UV point against one wire of a face boundary, laid out here unless prepared.
State loop_state(
    const brep_face_boundary::Result& boundary,
    const std::vector<Loop>* loops,
    size_t wire,
    const Point& uv,
    double tolerance
) {
    const BRep& brep = *boundary.owner;
    if (loops != nullptr) {
        return wire_state(
            brep,
            boundary.wires[wire],
            (*loops)[wire],
            true,
            uv,
            tolerance
        );
    }

    const Loop found = lay_loop(
        brep,
        boundary.face,
        boundary.wires[wire],
        false
    );
    return wire_state(
        brep,
        boundary.wires[wire],
        found,
        false,
        uv,
        tolerance
    );
}

/// Classify UV point against outer wire and inner hole wires of a face boundary.
State face_state(
    const brep_face_boundary::Result& boundary,
    const std::vector<Loop>* loops,
    const Point& uv,
    double tolerance
) {
    check_tolerance(tolerance);
    if (!finite(uv))
        throw std::invalid_argument("BRep classification requires a finite UV point");

    const bool invalid = !boundary.complete || boundary.owner == nullptr ||
        boundary.wires.empty() || boundary.face < 0 ||
        boundary.face >= boundary.owner->face_count();
    if (invalid)
        return State::Unknown;

    const State outer = loop_state(
        boundary,
        loops,
        0,
        uv,
        tolerance
    );
    if (outer != State::Inside)
        return outer;

    for (size_t i = 1; i < boundary.wires.size(); ++i) {
        const State hole = loop_state(
            boundary,
            loops,
            i,
            uv,
            tolerance
        );
        if (hole == State::Unknown || hole == State::Boundary)
            return hole;
        if (hole == State::Inside)
            return State::Outside;
    }

    return State::Inside;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic bounding boxes and native surface-ray helpers
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Return true when an identical oriented crossing on face within tolerance was already recorded.
bool crossed(
    const RayResult& result,
    int face,
    int crossing_dir,
    const Point& point,
    double tolerance
) {
    for (const RayHit& h : result.hits) {
        if (h.face == face && h.crossing == crossing_dir && h.point.distance(point) <= tolerance)
            return true;
    }

    return false;
}

/// Classify NURBS surface-ray root against face trim and append interior/boundary hit.
bool append_hit(
    RayResult& result,
    const Solid& solid,
    int face,
    const surface_ray::Root& root,
    const RayFrame& frame
) {
    const BRep& brep = solid.brep;
    std::array<xyz, 6> values;
    const NurbsSurface& ns = brep.m_surfaces[brep.m_faces[face].surface_index].nurbs();
    if (!ns.jet(
            root.u,
            root.v,
            1,
            values
        )) {
        return false;
    }

    const double speed = std::max(values[1].length(), values[2].length());
    if (!std::isfinite(speed) || !(speed > 0.0))
        return false;

    const double infinity = std::numeric_limits<double>::infinity();
    const double u_err = std::max(
        std::abs(root.u - root.enclosure[0]),
        std::abs(root.u - root.enclosure[1])
    );
    const double v_err = std::max(
        std::abs(root.v - root.enclosure[2]),
        std::abs(root.v - root.enclosure[3])
    );
    const double du = std::nextafter(u_err, infinity);
    const double dv = std::nextafter(v_err, infinity);
    const double radius = std::nextafter(std::hypot(du, dv), infinity);
    const double uv_tol = std::nextafter(frame.tolerance / speed + radius, infinity);
    if (!std::isfinite(uv_tol))
        return false;

    const State trim = face_uv(
        solid,
        face,
        {root.u, root.v, 0.0},
        uv_tol
    );
    if (trim == State::Unknown)
        return false;
    if (trim == State::Outside)
        return true;

    int crossing_dir = root.crossing;
    if (solid.faces[face].orientation == BRepOrientation::Reversed)
        crossing_dir = -root.crossing;

    if (!crossed(
            result,
            face,
            crossing_dir,
            root.point,
            frame.tolerance
        )) {
        result.hits.push_back({
            root.point,
            root.distance,
            root.u,
            root.v,
            face,
            crossing_dir,
            trim,
            root.distance_enclosure
        });
    }

    return true;
}

/// Return true when kind is one of the five elementary analytic surface kinds.
bool is_analytic_surface(Surface::Kind kind) {
    return kind >= Surface::Kind::Plane && kind <= Surface::Kind::Torus;
}

/// Validate closed 2-manifold edge balance of one shell in fast_solid.
bool fast_shell_valid(const BRep& b, const BRepRef& sr) {
    if (sr.index < 0 || sr.index >= b.shell_count() || b.m_shells[sr.index].faces.empty())
        return false;

    std::vector<int> uses(b.m_edges.size(), 0);
    std::vector<int> bal(b.m_edges.size(), 0);
    const int n_srf = static_cast<int>(b.m_surfaces.size());
    const int n_c3 = static_cast<int>(b.m_curves_3d.size());

    for (const BRepRef& fr : b.m_shells[sr.index].faces) {
        if (fr.index < 0 || fr.index >= b.face_count())
            return false;
        const int si = b.m_faces[fr.index].surface_index;
        if (si < 0 || si >= n_srf)
            return false;

        for (const BRepRef& wr : b.m_faces[fr.index].wires) {
            if (wr.index < 0 || wr.index >= b.wire_count())
                return false;
            for (const BRepRef& er : b.wire_edges(wr)) {
                if (er.index < 0 || er.index >= b.edge_count())
                    return false;
                const BRepEdge& edge = b.m_edges[er.index];
                if (edge.start_vertex < 0 || edge.start_vertex >= b.vertex_count())
                    return false;
                if (edge.end_vertex < 0 || edge.end_vertex >= b.vertex_count())
                    return false;
                if (!edge.degenerated && (edge.curve_3d_index < 0 || edge.curve_3d_index >= n_c3))
                    return false;

                const BRepOrientation o = brep_compose(fr.orientation, er.orientation);
                const bool non_boundary = o == BRepOrientation::Internal ||
                    o == BRepOrientation::External;
                if (edge.degenerated || non_boundary)
                    continue;

                ++uses[er.index];
                if (o == BRepOrientation::Forward)
                    bal[er.index] += 1;
                else
                    bal[er.index] -= 1;
            }
        }
    }

    for (size_t e = 0; e < uses.size(); ++e) {
        if (uses[e] % 2 != 0 || bal[e] != 0)
            return false;
    }

    return true;
}

/// Fast topological solid check verifying closed balanced edge uses across all shells.
bool fast_solid(const BRep& b) {
    if (b.m_solids.empty() || b.m_faces.empty())
        return false;

    for (const BRepSolid& body : b.m_solids) {
        if (body.shells.empty())
            return false;
        for (const BRepRef& sr : body.shells) {
            if (!fast_shell_valid(b, sr))
                return false;
        }
    }

    return true;
}

/// Lazily build and return native UV loop classifier for face.
const bop::Region& ensure_region(const Solid& solid, int face) {
    Face& prepared = solid.faces[face];
    if (!prepared.region)
        prepared.region = bop::face_region(solid.brep, face, solid.tol);

    return *prepared.region;
}

/// Classify UV point against native sampled Region scaled by speeds su and sv.
State native_region_uv(
    const bop::Region& r,
    const Point& uv,
    double su,
    double sv,
    double tol
) {
    if (r.loops.empty())
        return State::Unknown;

    const int state = r.state(
        uv,
        su,
        sv,
        tol
    );
    if (state > 0)
        return State::Inside;
    if (state < 0)
        return State::Outside;
    return State::Boundary;
}

/// Expand [b_lo, b_hi] box to include point p padded by pad.
void expand_xyz_box(
    const Point& p,
    double pad,
    xyz& b_lo,
    xyz& b_hi
) {
    for (int d = 0; d < 3; ++d) {
        b_lo[d] = std::min(b_lo[d], p[d] - pad);
        b_hi[d] = std::max(b_hi[d], p[d] + pad);
    }
}

/// Append angle wrapped modulo 2*pi into [a, b] when it lands inside [a, b].
void push_wrapped_angle(
    std::vector<double>& list,
    double a,
    double b,
    double ang
) {
    const double two_pi = 2.0 * std::numbers::pi;
    const double shifted = a + std::fmod(std::fmod(ang - a, two_pi) + two_pi, two_pi);
    if (shifted <= b)
        list.push_back(shifted);
}

/// Compute tight 3D bounding box of elementary analytic surface s over UV region r.
bool analytic_region_box(
    const Surface& s,
    const bop::Region& r,
    double grow,
    std::array<xyz, 2>& out
) {
    if (r.loops.empty() || !is_analytic_surface(s.kind()))
        return false;

    const double half_pi = 0.5 * std::numbers::pi;
    const Surface::Kind kind = s.kind();
    std::array<double, 2> lo{};
    std::array<double, 2> hi{};
    for (int d = 0; d < 2; ++d) {
        const double pad = 0.02 * (r.hi[d] - r.lo[d]);
        const double period = s.period(d);
        double a = r.lo[d] - pad;
        double b = r.hi[d] + pad;
        if (period > 0.0 && b - a >= period) {
            a = r.lo[d];
            b = a + period;
        }
        if (kind == Surface::Kind::Sphere && d == 1) {
            a = std::max(a, -half_pi);
            b = std::min(b, half_pi);
        }
        lo[d] = a;
        hi[d] = b;
    }

    xyz b_lo{1e300, 1e300, 1e300};
    xyz b_hi{-1e300, -1e300, -1e300};
    if (kind == Surface::Kind::Plane) {
        for (double u : {lo[0], hi[0]}) {
            for (double v : {lo[1], hi[1]}) {
                expand_xyz_box(
                    s.point_at(u, v),
                    grow,
                    b_lo,
                    b_hi
                );
            }
        }
        out = {b_lo, b_hi};
        return true;
    }

    std::vector<double> us = {lo[0], hi[0]};
    const Vector sx = s.x();
    const Vector sy = s.y();
    const Vector sz = s.z();
    for (int d = 0; d < 3; ++d) {
        if (std::hypot(sx[d], sy[d]) > 1e-15) {
            const double ang = std::atan2(sy[d], sx[d]);
            push_wrapped_angle(
                us,
                lo[0],
                hi[0],
                ang
            );
            push_wrapped_angle(
                us,
                lo[0],
                hi[0],
                ang + std::numbers::pi
            );
        }
    }

    if (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone) {
        for (double u : us) {
            for (double v : {lo[1], hi[1]}) {
                expand_xyz_box(
                    s.point_at(u, v),
                    grow,
                    b_lo,
                    b_hi
                );
            }
        }
        out = {b_lo, b_hi};
        return true;
    }

    std::array<double, 3> w_lo{1e300, 1e300, 1e300};
    std::array<double, 3> w_hi{-1e300, -1e300, -1e300};
    for (double u : us) {
        const Vector w = sx * std::cos(u) + sy * std::sin(u);
        for (int d = 0; d < 3; ++d) {
            w_lo[d] = std::min(w_lo[d], w[d]);
            w_hi[d] = std::max(w_hi[d], w[d]);
        }
    }

    const Point o = s.origin();
    const double major_r = s.radius();
    double minor_r = major_r;
    if (kind == Surface::Kind::Torus)
        minor_r = s.minor();

    for (int d = 0; d < 3; ++d) {
        for (double c : {w_lo[d], w_hi[d]}) {
            std::vector<double> vs = {lo[1], hi[1]};
            if (std::hypot(c, sz[d]) > 1e-15) {
                const double ang = std::atan2(sz[d], c);
                push_wrapped_angle(
                    vs,
                    lo[1],
                    hi[1],
                    ang
                );
                push_wrapped_angle(
                    vs,
                    lo[1],
                    hi[1],
                    ang + std::numbers::pi
                );
            }

            double base = 0.0;
            if (kind == Surface::Kind::Torus)
                base = major_r * c;

            for (double v : vs) {
                const double val = o[d] + base + minor_r * (c * std::cos(v) + sz[d] * std::sin(v));
                b_lo[d] = std::min(b_lo[d], val - grow);
                b_hi[d] = std::max(b_hi[d], val + grow);
            }
        }
    }

    out = {b_lo, b_hi};
    return true;
}

/// Accumulate 3D edge and vertex bounding box and maximum tolerance across face wires.
void collect_face_edge_box(
    const BRep& brep,
    int fi,
    double& loose,
    xyz& e_lo,
    xyz& e_hi
) {
    for (const BRepRef& wr : brep.m_faces[fi].wires) {
        for (const BRepRef& er : brep.wire_edges(wr)) {
            const BRepEdge& e = brep.m_edges[er.index];
            const BRepVertex& v_start = brep.m_vertices[e.start_vertex];
            const BRepVertex& v_end = brep.m_vertices[e.end_vertex];
            loose = std::max({loose, e.tolerance, v_start.tolerance, v_end.tolerance});
            expand_xyz_box(
                v_start.point,
                e.tolerance + v_start.tolerance,
                e_lo,
                e_hi
            );
            expand_xyz_box(
                v_end.point,
                e.tolerance + v_end.tolerance,
                e_lo,
                e_hi
            );
            if (e.degenerated || e.curve_3d_index < 0)
                continue;

            const Curve& c = brep.m_curves_3d[e.curve_3d_index];
            const std::pair<double, double> range = brep.edge_range(er.index);
            if (c.kind() == Curve::Kind::Line) {
                expand_xyz_box(
                    c.point_at(range.first),
                    e.tolerance,
                    e_lo,
                    e_hi
                );
                expand_xyz_box(
                    c.point_at(range.second),
                    e.tolerance,
                    e_lo,
                    e_hi
                );
            } else if (c.kind() == Curve::Kind::Circle || c.kind() == Curve::Kind::Ellipse) {
                double r2 = c.radius();
                if (c.kind() != Curve::Kind::Circle)
                    r2 = c.minor();
                for (int d = 0; d < 3; ++d) {
                    const double rad_ext = std::hypot(c.radius() * c.x()[d], r2 * c.y()[d]);
                    const double reach = rad_ext + e.tolerance;
                    e_lo[d] = std::min(e_lo[d], c.origin()[d] - reach);
                    e_hi[d] = std::max(e_hi[d], c.origin()[d] + reach);
                }
            } else if (c.kind() == Curve::Kind::Nurbs) {
                const NurbsCurve& nc = c.nurbs();
                for (int k = 0; k < nc.cv_count(); ++k) {
                    const xyz p = control(nc, k);
                    for (int d = 0; d < 3; ++d) {
                        e_lo[d] = std::min(e_lo[d], p[d] - e.tolerance);
                        e_hi[d] = std::max(e_hi[d], p[d] + e.tolerance);
                    }
                }
            } else {
                const double chord = c.point_at(range.first).distance(c.point_at(range.second));
                const double pad = e.tolerance + 0.05 * chord;
                for (int k = 0; k <= 16; ++k) {
                    const double t = range.first + (range.second - range.first) * k / 16;
                    expand_xyz_box(
                        c.point_at(t),
                        pad,
                        e_lo,
                        e_hi
                    );
                }
            }
        }
    }
}

/// Compute conservative 3D bounding box for elementary analytic face fi.
std::array<xyz, 2> fast_analytic_face_box(const Solid& solid, int fi) {
    const BRep& brep = solid.brep;
    const Surface& s = brep.m_surfaces[brep.m_faces[fi].surface_index];
    xyz e_lo{1e300, 1e300, 1e300};
    xyz e_hi{-1e300, -1e300, -1e300};
    double loose = std::max(solid.tol, brep.m_faces[fi].tolerance);
    collect_face_edge_box(
        brep,
        fi,
        loose,
        e_lo,
        e_hi
    );

    const double grow = loose + solid.tol;
    const Surface::Kind kind = s.kind();
    if (kind == Surface::Kind::Plane && e_lo[0] <= e_hi[0]) {
        for (int d = 0; d < 3; ++d) {
            e_lo[d] -= grow;
            e_hi[d] += grow;
        }
        return {e_lo, e_hi};
    }

    double diag = 0.0;
    if (e_lo[0] <= e_hi[0])
        diag = e_lo.distance(e_hi);
    if (!(e_lo[0] <= e_hi[0]) || s.radius() > 2.0 * std::max(diag, grow)) {
        std::array<xyz, 2> tight;
        if (analytic_region_box(
                s,
                ensure_region(solid, fi),
                grow,
                tight
            )) {
            return tight;
        }
    }

    const Point& o = s.origin();
    const Vector& sx = s.x();
    const Vector& sy = s.y();
    const Vector& sz = s.z();
    const double major_r = s.radius();
    if (kind == Surface::Kind::Sphere) {
        const double ext = major_r + grow;
        return {
            xyz{o[0] - ext, o[1] - ext, o[2] - ext},
            xyz{o[0] + ext, o[1] + ext, o[2] + ext}
        };
    }

    if (kind == Surface::Kind::Torus) {
        const double r = s.minor();
        xyz lo;
        xyz hi;
        for (int d = 0; d < 3; ++d) {
            const double reach = major_r * std::hypot(sx[d], sy[d]) + r + grow;
            lo[d] = o[d] - reach;
            hi[d] = o[d] + reach;
        }
        return {lo, hi};
    }

    double h_lo = 0.0;
    double h_hi = 0.0;
    for (int d = 0; d < 3; ++d) {
        double min_c = e_hi[d];
        double max_c = e_lo[d];
        if (sz[d] >= 0.0) {
            min_c = e_lo[d];
            max_c = e_hi[d];
        }
        h_lo += (min_c - o[d]) * sz[d];
        h_hi += (max_c - o[d]) * sz[d];
    }

    double ca = 1.0;
    double sa = 0.0;
    if (kind == Surface::Kind::Cone) {
        ca = std::max(std::cos(s.minor()), 1e-12);
        sa = std::sin(s.minor());
    }

    const double v0 = h_lo / ca - grow / ca;
    const double v1 = h_hi / ca + grow / ca;
    xyz lo{1e300, 1e300, 1e300};
    xyz hi{-1e300, -1e300, -1e300};
    for (double v : {v0, v1}) {
        const double rho = std::abs(major_r + v * sa);
        const double h = v * ca;
        for (int d = 0; d < 3; ++d) {
            const double c = o[d] + h * sz[d];
            const double reach = rho * std::hypot(sx[d], sy[d]) + grow;
            lo[d] = std::min(lo[d], c - reach);
            hi[d] = std::max(hi[d], c + reach);
        }
    }

    return {lo, hi};
}

/// Evaluate or retrieve cached NURBS surface-ray roots for support key and advance.
const surface_ray::Result& query_nurbs_surface_ray(
    const Solid& solid,
    const NurbsSurface& surface,
    int key,
    const RayFrame& frame,
    const Vector& unit_dir,
    double advance,
    std::map<std::pair<int, double>, surface_ray::Result>& met
) {
    surface_ray::Options options;
    options.include_origin = true;
    options.form = &solid.forms[key];

    const std::pair<std::map<std::pair<int, double>, surface_ray::Result>::iterator, bool> ins =
        met.try_emplace({key, advance});
    surface_ray::Result& intersections = ins.first->second;
    if (ins.second) {
        if (surface.m_is_rat || surface.m_order[0] != 2 || surface.m_order[1] != 2) {
            nurbs_memo::Recognised* kept = nurbs_memo::recognised(surface, frame.tolerance);
            if (kept != nullptr) {
                options.form = &kept->form;
                options.layout = &kept->surface;
            }
        }

        Point start_origin = frame.origin;
        if (advance > 0.0)
            start_origin = frame.origin + unit_dir * advance;

        intersections = surface_ray::intersect(
            surface,
            start_origin,
            frame.direction,
            frame.tolerance,
            options
        );
        for (surface_ray::Root& root : intersections.roots) {
            root.distance += advance;
            root.distance_enclosure[0] += advance;
            root.distance_enclosure[1] += advance;
        }
    }

    return intersections;
}

/// Intersect ray with certified NURBS face and classify hit UV coordinates.
void intersect_face(
    RayResult& result,
    const Solid& solid,
    int face,
    const RayFrame& frame,
    std::map<std::pair<int, double>, surface_ray::Result>& met,
    const Vector* grazed = nullptr
) {
    const BRep& brep = solid.brep;
    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[face].surface_index].nurbs();
    const int key = solid.canonical_support[brep.m_faces[face].surface_index];

    Vector unit = frame.direction;
    const bool has_unit = unit.normalize_self();
    double advance = 0.0;
    if (grazed != nullptr) {
        double across = 0.0;
        if (has_unit)
            across = std::abs(unit.dot(*grazed));
        if (across < 0.1) {
            result.complete = false;
            result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
            result.unresolved_face = face;
            return;
        }
        advance = 64.0 * frame.tolerance / across;
    }

    const surface_ray::Result& intersections = query_nurbs_surface_ray(
        solid,
        surface,
        key,
        frame,
        unit,
        advance,
        met
    );

    if (!intersections.complete) {
        result.complete = false;
        result.failure =
            "Unresolved ray on face " + std::to_string(face) + ": " + intersections.failure;
        result.unresolved_face = face;
        result.unresolved_domain = {
            surface.domain(0).first,
            surface.domain(0).second,
            surface.domain(1).first,
            surface.domain(1).second
        };
    }

    for (const surface_ray::Root& root : intersections.roots) {
        if (!append_hit(
                result,
                solid,
                face,
                root,
                frame
            )) {
            result.complete = false;
            result.failure = "Unresolved ray trim on face " + std::to_string(face);
            result.unresolved_face = face;
            result.unresolved_domain = root.enclosure;
        }
    }
}

/// Return true when point lies farther than distance outside curve control-hull box.
bool beyond(const NurbsCurve& curve, const xyz& point, double distance) {
    xyz lo = control(curve, 0);
    xyz hi = lo;
    for (int i = 0; i < curve.cv_count(); ++i) {
        const xyz p = control(curve, i);
        if (!finite(p) || !(curve.weight(i) > 0.0))
            return false;

        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    }

    for (int d = 0; d < 3; ++d) {
        const double max_c = std::max(std::abs(lo[d]), std::abs(hi[d]));
        const double margin = distance + 64.0 * std::numeric_limits<double>::epsilon() * max_c;
        if (point[d] < lo[d] - margin || point[d] > hi[d] + margin)
            return true;
    }

    return false;
}

/// Return true when a point surely lies farther than distance from another, by one coordinate.
bool apart_by_axis(const Point& p, const Point& q, double distance) {
    const double epsilon = std::numeric_limits<double>::epsilon();
    for (int d = 0; d < 3; ++d) {
        const double margin = 64.0 * epsilon * std::max(std::abs(p[d]), std::abs(q[d]));
        if (std::abs(p[d] - q[d]) > distance + margin)
            return true;
    }

    return false;
}

/// Return true when a conic surely runs farther than distance from point, by its plane and radii.
bool conic_beyond(const Curve& c, const xyz& point, double distance) {
    const xyz d = point - xyz(c.origin());
    const xyz x = c.x();
    const xyz y = c.y();
    const double u = d.dot(x);
    const double v = d.dot(y);
    const double h = d.dot(x.cross(y));
    const double radius = std::abs(c.radius());
    const double minor = std::abs(c.minor());
    const double sign = std::copysign(1.0, c.radius());
    double in_plane = 0.0;
    if (c.kind() == Curve::Kind::Circle)
        in_plane = std::abs(std::sqrt(u * u + v * v) - radius);
    else if (c.kind() == Curve::Kind::Ellipse)
        in_plane = std::sqrt(u * u + v * v) - std::max(radius, minor);
    else if (c.kind() == Curve::Kind::Hyperbola)
        in_plane = radius - u * sign;
    else
        in_plane = -u * sign;
    in_plane = std::max(0.0, in_plane);

    const double bound = std::sqrt(h * h + in_plane * in_plane);
    const double margin =
        64.0 * std::numeric_limits<double>::epsilon() * (d.length() + radius + minor);
    return bound > distance + margin;
}

/// Return true when query lies within tolerance of any native 3D edge or vertex of face.
bool near_edge_native(
    const BRep& brep,
    int face,
    const Point& query,
    double tolerance
) {
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        for (const BRepRef& use : brep.m_wires[wire.index].edges) {
            const BRepEdge& edge = brep.m_edges[use.index];
            const Point& start = brep.m_vertices[edge.start_vertex].point;
            const Point& end = brep.m_vertices[edge.end_vertex].point;
            if ((!apart_by_axis(start, query, tolerance) && start.distance(query) <= tolerance) ||
                (!apart_by_axis(end, query, tolerance) && end.distance(query) <= tolerance)) {
                return true;
            }
            if (edge.degenerated || edge.curve_3d_index < 0)
                continue;

            const Curve& c = brep.m_curves_3d[edge.curve_3d_index];
            const std::pair<double, double> range = brep.edge_range(use.index);
            if (c.kind() == Curve::Kind::Line) {
                const double proj = (query - c.origin()).dot(c.x());
                const double t = std::clamp(proj, range.first, range.second);
                if (c.point_at(t).distance(query) <= tolerance)
                    return true;
            } else if (c.kind() != Curve::Kind::Nurbs) {
                if (conic_beyond(c, query, tolerance))
                    continue;
                const double t = bop::parameter(
                    c,
                    query,
                    range.first,
                    range.second
                );
                if (c.point_at(t).distance(query) <= tolerance)
                    return true;
            } else {
                const NurbsCurve& nc = c.nurbs();
                if (beyond(nc, query, 2.0 * tolerance))
                    continue;
                const double t = Closest::curve_point(
                    nc,
                    query,
                    range.first,
                    range.second
                ).first;
                if (nc.point_at(t).distance(query) <= tolerance)
                    return true;
            }
        }
    }

    return false;
}

/// Intersect ray with elementary analytic face in native mode and append hits.
void intersect_analytic_face_native(
    RayResult& result,
    const Solid& solid,
    int face,
    int support,
    const Surface& s,
    const RayFrame& frame,
    const Vector& unit_dir,
    std::map<int, intersection_analytic::Result>& ana_met,
    const Vector* grazed
) {
    double grazed_skip = 0.0;
    if (grazed != nullptr) {
        const double across = std::abs(unit_dir.dot(*grazed));
        if (across < 0.05) {
            result.complete = false;
            result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
            result.unresolved_face = face;
            return;
        }
        grazed_skip = 16.0 * frame.tolerance / across;
    }

    const std::pair<std::map<int, intersection_analytic::Result>::iterator, bool> ins =
        ana_met.try_emplace(solid.canonical_support[support]);
    if (ins.second) {
        const Curve ray_line = Curve::line(
            frame.origin,
            unit_dir,
            0.0,
            1.0
        );
        ins.first->second = intersection_analytic::curve_surface(ray_line, s, frame.tolerance);
    }

    const intersection_analytic::Result& ana = ins.first->second;
    if (!ana.done || ana.coincident != 0) {
        result.complete = false;
        result.unresolved_face = face;
        return;
    }
    if (ana.points.empty())
        return;

    const bop::Region& region = ensure_region(solid, face);
    if (region.loops.empty()) {
        result.complete = false;
        result.unresolved_face = face;
        return;
    }

    const BRep& brep = solid.brep;
    for (const intersection_analytic::Hit& h : ana.points) {
        if (grazed != nullptr && std::abs(h.t) <= grazed_skip)
            continue;
        if (h.t < -frame.tolerance)
            continue;

        const double u = h.uv_a.first;
        const double v = h.uv_a.second;
        const std::vector<Vector> d = s.evaluate(u, v, 1);
        const double su = d[2].magnitude();
        const double sv = d[1].magnitude();
        Vector n = d[2].cross(d[1]);
        if (!n.normalize_self()) {
            if (near_edge_native(
                    brep,
                    face,
                    h.point,
                    2.0 * frame.tolerance
                )) {
                result.complete = false;
                result.unresolved_face = face;
            }
            continue;
        }

        const double nd = n.dot(unit_dir);
        const double abs_nd = std::abs(nd);
        const double hit_tol = frame.tolerance / std::max(abs_nd, 1e-3);
        State trim = native_region_uv(
            region,
            Point(u, v, 0.0),
            su,
            sv,
            hit_tol
        );
        if (trim == State::Inside && near_edge_native(
                brep,
                face,
                h.point,
                hit_tol
            )) {
            trim = State::Boundary;
        }
        if (trim == State::Outside && !near_edge_native(
                brep,
                face,
                h.point,
                hit_tol
            )) {
            continue;
        }

        if (trim != State::Inside || h.tangent || abs_nd < 1e-3) {
            const bool origin_edge = near_edge_native(
                brep,
                face,
                frame.origin,
                frame.tolerance
            );
            if (std::abs(h.t) <= frame.tolerance && (trim == State::Inside || origin_edge)) {
                result.hits.push_back({
                    h.point,
                    h.t,
                    u,
                    v,
                    face,
                    0,
                    State::Boundary,
                    {std::min(0.0, h.t), std::max(0.0, h.t)}
                });
            } else {
                result.complete = false;
                result.unresolved_face = face;
            }
            continue;
        }

        const double eps = std::numeric_limits<double>::epsilon();
        const double err = 64.0 * eps * (1.0 + std::abs(h.t) + s.radius()) / abs_nd;
        int raw = -1;
        if (nd > 0.0)
            raw = 1;
        int crossing_dir = raw;
        if (solid.faces[face].orientation == BRepOrientation::Reversed)
            crossing_dir = -raw;

        result.hits.push_back({
            h.point,
            h.t,
            u,
            v,
            face,
            crossing_dir,
            State::Inside,
            {h.t - err, h.t + err}
        });
    }
}

/// Intersect ray with analytic, swept, or NURBS face using native UV region trim checks.
void intersect_face_native(
    RayResult& result,
    const Solid& solid,
    int face,
    const RayFrame& frame,
    std::map<std::pair<int, double>, surface_ray::Result>& met,
    std::map<int, intersection_analytic::Result>& ana_met,
    const Vector* grazed
) {
    const BRep& brep = solid.brep;
    const int support = brep.m_faces[face].surface_index;
    const Surface& s = brep.m_surfaces[support];
    Vector unit_dir = frame.direction;
    if (!unit_dir.normalize_self())
        return;

    if (is_analytic_surface(s.kind())) {
        intersect_analytic_face_native(
            result,
            solid,
            face,
            support,
            s,
            frame,
            unit_dir,
            ana_met,
            grazed
        );
        return;
    }

    const int key = solid.canonical_support[support];
    const NurbsSurface& surface = s.nurbs();
    double advance = 0.0;
    if (grazed != nullptr) {
        const double across = std::abs(unit_dir.dot(*grazed));
        if (across < 0.1) {
            result.complete = false;
            result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
            result.unresolved_face = face;
            return;
        }
        advance = 64.0 * frame.tolerance / across;
    }

    const surface_ray::Result& intersections = query_nurbs_surface_ray(
        solid,
        surface,
        key,
        frame,
        unit_dir,
        advance,
        met
    );
    if (!intersections.complete) {
        result.complete = false;
        result.failure =
            "Unresolved ray on face " + std::to_string(face) + ": " + intersections.failure;
        result.unresolved_face = face;
        result.unresolved_domain = {
            surface.domain(0).first,
            surface.domain(0).second,
            surface.domain(1).first,
            surface.domain(1).second
        };
    }
    if (intersections.roots.empty())
        return;

    const bop::Region& region = ensure_region(solid, face);
    double param_scale = 2.0;
    if (s.kind() == Surface::Kind::Nurbs)
        param_scale = 1.0;

    for (const surface_ray::Root& root : intersections.roots) {
        const Point uv = bop::true_parameters(s, root.u, root.v);
        const std::vector<Vector> d = s.evaluate(uv[0], uv[1], 1);
        const double su = d[2].magnitude();
        const double sv = d[1].magnitude();
        if (!std::isfinite(su + sv) || !(std::max(su, sv) > 0.0)) {
            result.complete = false;
            result.unresolved_face = face;
            continue;
        }

        const double u_rad = std::max(
            std::abs(root.u - root.enclosure[0]),
            std::abs(root.u - root.enclosure[1])
        );
        const double v_rad = std::max(
            std::abs(root.v - root.enclosure[2]),
            std::abs(root.v - root.enclosure[3])
        );
        const double du = u_rad * param_scale;
        const double dv = v_rad * param_scale;
        const double err_3d = frame.tolerance + std::hypot(su * du, sv * dv);
        State trim = native_region_uv(
            region,
            uv,
            su,
            sv,
            err_3d
        );
        if (trim == State::Unknown) {
            result.complete = false;
            result.unresolved_face = face;
            continue;
        }
        if (trim == State::Inside && near_edge_native(
                brep,
                face,
                root.point,
                frame.tolerance
            )) {
            trim = State::Boundary;
        }
        if (trim == State::Outside)
            continue;

        int crossing_dir = root.crossing;
        if (solid.faces[face].orientation == BRepOrientation::Reversed)
            crossing_dir = -root.crossing;

        if (!crossed(
                result,
                face,
                crossing_dir,
                root.point,
                frame.tolerance
            )) {
            result.hits.push_back({
                root.point,
                root.distance,
                uv[0],
                uv[1],
                face,
                crossing_dir,
                trim,
                root.distance_enclosure
            });
        }
    }
}

/// Cast ray against all BVH-intersected active faces of solid and sort resulting hits.
RayResult cast(
    const Solid& solid,
    const RayFrame& frame,
    const std::vector<std::pair<int, Vector>>& grazed = {}
) {
    RayResult result;
    std::map<std::pair<int, double>, surface_ray::Result> met;
    std::map<int, intersection_analytic::Result> ana_met;
    std::vector<int> candidates;
    solid.bvh.query_ray(
        frame.origin,
        frame.direction,
        64.0 * frame.tolerance,
        ActiveFaceCollector{solid.faces, candidates}
    );
    std::sort(candidates.begin(), candidates.end());

    for (int face : candidates) {
        const Vector* g = nullptr;
        for (const std::pair<int, Vector>& item : grazed) {
            if (item.first == face) {
                g = &item.second;
                break;
            }
        }

        const Surface& face_srf = solid.brep.m_surfaces[solid.brep.m_faces[face].surface_index];
        if (solid.native || face_srf.kind() != Surface::Kind::Nurbs) {
            intersect_face_native(
                result,
                solid,
                face,
                frame,
                met,
                ana_met,
                g
            );
        } else {
            intersect_face(
                result,
                solid,
                face,
                frame,
                met,
                g
            );
        }
    }

    std::sort(result.hits.begin(), result.hits.end(), RayHitDistanceOrder{});
    return result;
}

/// Deduce 3D point classification state from sorted ray hits and crossing parity.
State ray_state(const RayResult& result, double tolerance) {
    for (const RayHit& hit : result.hits) {
        if (hit.distance_enclosure[1] <= tolerance)
            return State::Boundary;
        if (hit.distance_enclosure[0] <= tolerance)
            return State::Unknown;
    }
    if (!result.complete)
        return State::Unknown;

    int winding = 0;
    int last = 0;
    double previous = -std::numeric_limits<double>::infinity();
    for (const RayHit& hit : result.hits) {
        const double separated = std::nextafter(
            previous + tolerance,
            std::numeric_limits<double>::infinity()
        );
        const bool bad_hit = hit.trim != State::Inside || hit.crossing == 0 ||
            hit.crossing == last || hit.distance_enclosure[0] <= separated;
        if (bad_hit)
            return State::Unknown;

        last = hit.crossing;
        previous = hit.distance_enclosure[1];
        winding += hit.crossing;
    }

    if (winding == 0)
        return State::Outside;
    return State::Inside;
}

/// Return true when query lies within tolerance of any NURBS 3D edge or vertex of face.
bool near_edge(
    const BRep& brep,
    int face,
    const Point& query,
    double tolerance
) {
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        for (const BRepRef& use : brep.wire_edges(wire)) {
            const BRepEdge& edge = brep.m_edges[use.index];
            if (brep.m_vertices[edge.start_vertex].point.distance(query) <= tolerance)
                return true;
            if (edge.degenerated)
                continue;

            const NurbsCurve& curve = brep.m_curves_3d[edge.curve_3d_index].nurbs();
            if (beyond(curve, query, 2.0 * tolerance))
                continue;

            const double parameter = Closest::curve_point(curve, query).first;
            if (curve.point_at(parameter).distance(query) <= tolerance)
                return true;
        }
    }

    return false;
}

/// Project query onto surface s and return 3D distance to the closest surface point.
double closest_surface_uv(
    const Surface& s,
    const Point& query,
    const xyz& q,
    double& u,
    double& v
) {
    if (s.kind() == Surface::Kind::Nurbs) {
        const NurbsSurface& ns = s.nurbs();
        const std::tuple<double, double, double> nearest = Closest::surface_point(ns, query);
        u = std::get<0>(nearest);
        v = std::get<1>(nearest);
        return ns.point(u, v).distance(q);
    }

    const std::pair<double, double> uv = s.closest_parameters(query);
    u = uv.first;
    v = uv.second;
    return s.point_at(u, v).distance(query);
}

/// Test one candidate face in native mode for boundary hit or grazed untrimmed support.
State check_native_face_boundary(
    const Solid& solid,
    int face,
    const Surface& s,
    const Point& query,
    const xyz& q,
    double tolerance,
    std::vector<std::pair<int, Vector>>& grazed
) {
    double u = 0.0;
    double v = 0.0;
    const double dist = closest_surface_uv(
        s,
        query,
        q,
        u,
        v
    );
    const bool on_edge = near_edge_native(
        solid.brep,
        face,
        query,
        tolerance
    );
    if (dist > tolerance) {
        if (on_edge)
            return State::Boundary;
        return State::Outside;
    }

    const std::vector<Vector> d = s.evaluate(u, v, 1);
    const double su = d[2].magnitude();
    const double sv = d[1].magnitude();
    if (!(std::max(su, sv) > 0.0)) {
        if (on_edge)
            return State::Boundary;
        return State::Unknown;
    }

    const State trim = native_region_uv(
        ensure_region(solid, face),
        Point(u, v, 0.0),
        su,
        sv,
        tolerance
    );
    if (trim == State::Inside || on_edge)
        return State::Boundary;
    if (trim == State::Unknown)
        return State::Unknown;

    Vector normal = d[2].cross(d[1]);
    if (normal.normalize_self())
        grazed.push_back({face, normal});

    return State::Outside;
}

/// Test one candidate NURBS face in certified mode for boundary hit or grazed support.
State check_nurbs_face_boundary(
    const Solid& solid,
    int face,
    const NurbsSurface& surface,
    const Point& query,
    const xyz& q,
    double tolerance,
    std::vector<std::pair<int, Vector>>& grazed
) {
    const std::tuple<double, double, double> nearest = Closest::surface_point(surface, query);
    const double u = std::get<0>(nearest);
    const double v = std::get<1>(nearest);
    const bool on_edge = near_edge(
        solid.brep,
        face,
        query,
        tolerance
    );
    if (surface.point(u, v).distance(q) > tolerance) {
        if (on_edge)
            return State::Boundary;
        return State::Outside;
    }

    std::array<xyz, 6> values;
    if (!surface.jet(
            u,
            v,
            1,
            values
        )) {
        return State::Unknown;
    }

    const double speed = std::max(values[1].length(), values[2].length());
    if (!(speed > 0.0)) {
        if (on_edge)
            return State::Boundary;
        return State::Unknown;
    }

    const State trim = face_uv(
        solid,
        face,
        {u, v, 0.0},
        tolerance / speed
    );
    if (trim == State::Inside || on_edge)
        return State::Boundary;
    if (trim == State::Unknown)
        return State::Unknown;

    Vector normal(values[1].cross(values[2]));
    if (normal.normalize_self())
        grazed.push_back({face, normal});

    return State::Outside;
}

/// Test whether query lies within tolerance of any solid boundary face or edge.
State boundary_state(
    const Solid& solid,
    const Point& query,
    double tolerance,
    std::vector<std::pair<int, Vector>>& grazed
) {
    const BRep& brep = solid.brep;
    const xyz q = query;
    const std::array<double, 3> qp{q[0], q[1], q[2]};
    std::vector<int> candidates;
    solid.bvh.query_box(
        qp,
        qp,
        tolerance,
        ActiveFaceCollector{solid.faces, candidates}
    );
    std::sort(candidates.begin(), candidates.end());

    for (int face : candidates) {
        const Surface& s = brep.m_surfaces[brep.m_faces[face].surface_index];
        State res = State::Outside;
        if (solid.native || s.kind() != Surface::Kind::Nurbs) {
            res = check_native_face_boundary(
                solid,
                face,
                s,
                query,
                q,
                tolerance,
                grazed
            );
        } else {
            res = check_nurbs_face_boundary(
                solid,
                face,
                s.nurbs(),
                query,
                q,
                tolerance,
                grazed
            );
        }
        if (res != State::Outside)
            return res;
    }

    return State::Outside;
}

/// Resolve Solid::solid flag according to trusted_solid mode.
bool resolve_is_solid(const BRep& model, bool trusted_solid) {
    if (trusted_solid)
        return fast_solid(model);
    return model.is_solid();
}

/// Resolve Solid::valid flag according to is_solid and trusted_solid mode.
bool resolve_is_valid(const BRep& model, bool is_solid, bool trusted_solid) {
    if (is_solid)
        return true;
    if (trusted_solid)
        return !model.m_faces.empty();
    return model.is_valid();
}

/// Return true when two NURBS surfaces share identical layout, knots, and control values.
bool same_nurbs_geometry(const NurbsSurface& a, const NurbsSurface& b) {
    const bool same_layout = a.m_dim == b.m_dim && a.m_is_rat == b.m_is_rat &&
        a.m_order[0] == b.m_order[0] && a.m_order[1] == b.m_order[1] &&
        a.m_cv_count[0] == b.m_cv_count[0] && a.m_cv_count[1] == b.m_cv_count[1] &&
        a.m_cv_stride[0] == b.m_cv_stride[0] && a.m_cv_stride[1] == b.m_cv_stride[1];
    if (!same_layout)
        return false;

    return a.m_nurbsknot[0] == b.m_nurbsknot[0] &&
        a.m_nurbsknot[1] == b.m_nurbsknot[1] && a.m_cv == b.m_cv;
}

/// Populate per-face active flags and composed shell orientations on faces.
void init_face_orientations(const BRep& brep, std::vector<Face>& faces) {
    std::vector<bool> oriented(faces.size(), false);
    for (const BRepSolid& body : brep.m_solids) {
        for (const BRepRef& shell : body.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation ori = brep_compose(shell.orientation, face.orientation);
                if (ori != BRepOrientation::Internal && ori != BRepOrientation::External)
                    faces[face.index].active = true;
                if (!oriented[face.index])
                    faces[face.index].orientation = ori;
                oriented[face.index] = true;
            }
        }
    }

    for (const BRepShell& shell : brep.m_shells) {
        for (const BRepRef& face : shell.faces) {
            if (!oriented[face.index])
                faces[face.index].orientation = face.orientation;
            oriented[face.index] = true;
        }
    }
}

/// The parameters of an elementary surface as a key, empty for the other kinds.
std::vector<double> elementary_key(const Surface& s) {
    std::vector<double> key;
    if (s.kind() < Surface::Kind::Plane || s.kind() > Surface::Kind::Torus)
        return key;

    key.push_back(static_cast<double>(s.kind()));
    for (int d = 0; d < 3; ++d) {
        key.push_back(s.origin()[d]);
        key.push_back(s.x()[d]);
        key.push_back(s.y()[d]);
        key.push_back(s.z()[d]);
    }
    for (int d = 0; d < 2; ++d) {
        key.push_back(s.domain(d).first);
        key.push_back(s.domain(d).second);
    }
    key.push_back(s.radius());
    key.push_back(s.minor());

    return key;
}

/// Compute control-point bounding box of NURBS surface ns.
std::array<xyz, 2> compute_nurbs_control_box(const NurbsSurface& ns) {
    xyz lo = ns.control(0, 0);
    xyz hi = lo;
    for (int u = 0; u < ns.cv_count(0); ++u) {
        for (int v = 0; v < ns.cv_count(1); ++v) {
            const xyz p = ns.control(u, v);
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
    }

    return {lo, hi};
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public Solid constructors and classification queries
// ═══════════════════════════════════════════════════════════════════════════

Solid::Solid(const BRep& model, double tolerance, bool trusted_solid)
    : brep(model),
      solid(resolve_is_solid(model, trusted_solid)),
      valid(resolve_is_valid(model, solid, trusted_solid)),
      native(true),
      tol(std::max(tolerance, 1e-12)) {
    if (!valid)
        return;

    faces.resize(brep.face_count());
    init_face_orientations(brep, faces);

    boxes.resize(brep.m_surfaces.size());
    canonical_support.resize(boxes.size());
    std::iota(canonical_support.begin(), canonical_support.end(), 0);
    forms.resize(boxes.size());

    std::vector<bool> has_box(boxes.size(), false);
    std::vector<int> nurbs_supports;
    std::map<std::vector<double>, int> elementary_supports;
    std::vector<FlatBvh::Item> items;
    items.reserve(brep.face_count());

    for (int i = 0; i < brep.face_count(); ++i) {
        Face& face = faces[i];
        face.active = face.active || brep.m_solids.empty();
        const int support = brep.m_faces[i].surface_index;
        const Surface& s = brep.m_surfaces[support];
        std::array<xyz, 2> b;
        if (is_analytic_surface(s.kind())) {
            const std::vector<double> key = elementary_key(s);
            if (!key.empty()) {
                const std::pair<std::map<std::vector<double>, int>::iterator, bool> kept =
                    elementary_supports.try_emplace(key, support);
                canonical_support[support] = kept.first->second;
            }
            b = fast_analytic_face_box(*this, i);
        } else {
            if (!has_box[support]) {
                has_box[support] = true;
                const NurbsSurface& ns = s.nurbs();
                for (int prev : nurbs_supports) {
                    if (same_nurbs_geometry(ns, brep.m_surfaces[prev].nurbs())) {
                        canonical_support[support] = prev;
                        break;
                    }
                }
                if (canonical_support[support] == support) {
                    nurbs_supports.push_back(support);
                    boxes[support] = compute_nurbs_control_box(ns);
                } else {
                    boxes[support] = boxes[canonical_support[support]];
                }
            }
            b = boxes[support];
            const double pad = brep.m_faces[i].tolerance;
            for (int d = 0; d < 3; ++d) {
                b[0][d] -= pad;
                b[1][d] += pad;
            }
        }
        items.push_back({{b[0][0], b[0][1], b[0][2]}, {b[1][0], b[1][1], b[1][2]}, i});
    }

    bvh.build(std::move(items));
}

Solid::Solid(const BRep& model, bool boundaries) : Solid(model, 1e-7, false) {
    native = false;
    for (int i = 0; boundaries && valid && i < brep.face_count(); ++i)
        lay_out(brep, i, faces[i]);
}

double clear_ray_height(
    const std::vector<const NurbsCurve*>& loop,
    double height,
    double tolerance
) {
    std::vector<std::array<double, 2>> ends;
    for (const NurbsCurve* curve : loop)
        ends.push_back(end_heights(*curve, false));

    return clear_height(ends, height, tolerance);
}

State face_uv(
    const BRep& brep,
    int face,
    const Point& uv,
    double tolerance
) {
    check_tolerance(tolerance);
    if (face < 0 || face >= brep.face_count() || !finite(uv) || !brep.is_valid()) {
        throw std::invalid_argument(
            "BRep classification requires a valid face and finite UV point"
        );
    }

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(brep, face);
    if (!boundary.complete)
        return State::Unknown;

    return face_state(
        boundary,
        nullptr,
        uv,
        tolerance
    );
}

State face_uv(
    const brep_face_boundary::Result& boundary,
    const Point& uv,
    double tolerance
) {
    return face_state(
        boundary,
        nullptr,
        uv,
        tolerance
    );
}

State face_uv(
    const Solid& solid,
    int face,
    const Point& uv,
    double tolerance
) {
    check_tolerance(tolerance);
    if (face < 0 || face >= static_cast<int>(solid.faces.size()) || !finite(uv)) {
        throw std::invalid_argument(
            "BRep classification requires a valid face and finite UV point"
        );
    }

    if (solid.native) {
        return native_region_uv(
            ensure_region(solid, face),
            uv,
            1.0,
            1.0,
            tolerance
        );
    }

    Face& prepared = solid.faces[face];
    if (prepared.boundary.owner == nullptr)
        lay_out(solid.brep, face, prepared);
    if (!prepared.boundary.complete)
        return State::Unknown;

    return face_state(
        prepared.boundary,
        &prepared.loops,
        uv,
        tolerance
    );
}

RayResult ray(
    const BRep& brep,
    const Point& origin,
    const Vector& direction,
    double tolerance
) {
    check_tolerance(tolerance);
    return ray(
        Solid(brep, false),
        origin,
        direction,
        tolerance
    );
}

RayResult ray(
    const Solid& solid,
    const Point& origin,
    const Vector& direction,
    double tolerance
) {
    check_tolerance(tolerance);
    const bool dir_finite = std::isfinite(direction[0]) &&
        std::isfinite(direction[1]) && std::isfinite(direction[2]);
    const double max_dir = std::max({
        std::abs(direction[0]),
        std::abs(direction[1]),
        std::abs(direction[2])
    });
    if (!finite(origin) || !dir_finite || max_dir == 0.0 || !solid.valid) {
        throw std::invalid_argument(
            "BRep ray requires valid geometry and a finite nonzero direction"
        );
    }

    return cast(solid, {origin, direction, tolerance});
}

State point(const BRep& brep, const Point& query, double tolerance) {
    check_tolerance(tolerance);
    return point(Solid(brep, false), query, tolerance);
}

State point(const Solid& solid, const Point& query, double tolerance) {
    check_tolerance(tolerance);
    if (!finite(query))
        throw std::invalid_argument("BRep classification requires a finite point");
    if (solid.brep.m_faces.empty() && solid.brep.m_solids.empty())
        return State::Outside;
    if (!solid.solid)
        throw std::invalid_argument("BRep solid classification requires closed oriented solids");

    const double max_coord = std::max({
        std::abs(query[0]),
        std::abs(query[1]),
        std::abs(query[2])
    });
    if (tolerance < std::numeric_limits<double>::epsilon() * max_coord)
        return State::Unknown;

    std::vector<std::pair<int, Vector>> grazed;
    const State boundary = boundary_state(
        solid,
        query,
        tolerance,
        grazed
    );
    if (boundary != State::Outside)
        return boundary;

    const std::array<Vector, 7> directions = {
        Vector(1.0, 0.371, 0.529),
        Vector(-0.217, 1.0, 0.413),
        Vector(0.319, -0.271, 1.0),
        Vector(-1.0, 0.723, -0.219),
        Vector(0.613, -1.0, -0.417),
        Vector(-0.531, -0.337, -1.0),
        Vector(1.0, 1.0, 1.0)
    };

    int inside = 0;
    int outside = 0;
    for (const Vector& direction : directions) {
        const RayResult res = cast(solid, {query, direction, tolerance}, grazed);
        const State current = ray_state(res, tolerance);
        if (current == State::Boundary)
            return current;
        if (current == State::Inside)
            ++inside;
        if (current == State::Outside)
            ++outside;
        if (std::max(inside, outside) == 2)
            break;
    }

    if (inside == outside)
        return State::Unknown;
    if (inside > outside)
        return State::Inside;
    return State::Outside;
}

}
