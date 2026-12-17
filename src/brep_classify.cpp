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
namespace {

struct CurvePart {
    NurbsCurve curve;
    int depth = 0;
};

struct RayFrame {
    Point origin;
    Vector direction;
    double tolerance;
};

void check_tolerance(double tolerance) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("BRep classification requires a finite positive tolerance");
}

bool finite(const xyz& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}

double segment_distance(const xyz& p, const xyz& a, const xyz& b) {
    const xyz delta = b - a;
    const double squared = delta.dot(delta);
    const double t = squared > 0.0 ? std::clamp((p - a).dot(delta) / squared, 0.0, 1.0) : 0.0;
    return p.distance(a + delta * t);
}

int crossing(const xyz& a, const xyz& b, const xyz& query) {
    if ((a[1] > query[1]) == (b[1] > query[1]))
        return 0;
    const double t = (query[1] - a[1]) / (b[1] - a[1]);
    if (a[0] + t * (b[0] - a[0]) <= query[0])
        return 0;
    return b[1] > a[1] ? 1 : -1;
}

/// The control point NurbsCurve::get_cv returns.
xyz control(const NurbsCurve& curve, int index) {
    const double* cv = curve.cv(index);
    const int dim = curve.dimension();
    const double weight = curve.is_rational() ? cv[dim] : 1.0;
    if (weight == 0.0)
        return {0.0, 0.0, 0.0};
    return {cv[0] / weight, dim > 1 ? cv[1] / weight : 0.0, dim > 2 ? cv[2] / weight : 0.0};
}

/// The box of the control points of a piece with ends a and b and their largest distance from its chord; false where a control is not finite with a positive weight.
bool chord_hull(const NurbsCurve& curve, const xyz& a, const xyz& b, xyz& lo, xyz& hi, double& error) {
    lo = hi = a;
    error = 0.0;
    for (int i = 0; i < curve.cv_count(); ++i) {
        const xyz p = control(curve, i);
        if (!finite(p) || !std::isfinite(curve.weight(i)) || !(curve.weight(i) > 0.0))
            return false;
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
        error = std::max(error, segment_distance(p, a, b));
    }
    return true;
}

/// checked: the owner of the curve is known to be valid.
State curve_winding(const NurbsCurve& curve, const xyz& query, double height, double tolerance, int& winding, bool checked) {
    const xyz ray{query[0], height, 0.0};
    xyz lo, hi;
    double error;
    // A straight piece is the first pass of the loop below, taken on the curve itself.
    if (curve.order() == 2 && curve.cv_count() == 2) {
        // Without weights the ends of a valid straight piece are its two control points to the bit.
        const bool plain = !curve.is_rational() && (checked || curve.is_valid());
        const xyz a = plain ? control(curve, 0) : curve.point(curve.domain_start());
        const xyz b = plain ? control(curve, 1) : curve.point(curve.domain_end());
        if (!chord_hull(curve, a, b, lo, hi, error))
            return State::Unknown;
        if (hi[0] < query[0] - tolerance || hi[1] < query[1] - tolerance || lo[1] > query[1] + tolerance)
            return State::Outside;
        if (lo[0] <= query[0] + tolerance && error <= tolerance * 0.125 && segment_distance(query, a, b) <= tolerance + error)
            return State::Boundary;
        if (lo[0] > query[0] + tolerance || error <= tolerance * 0.125) {
            winding += crossing(a, b, ray);
            return State::Outside;
        }
    }
    // The curve itself is the first part; only its pieces are held.
    std::vector<CurvePart> work;
    CurvePart held;
    const NurbsCurve* part = &curve;
    int depth = 0;
    for (size_t iteration = 0; iteration < 100000; ++iteration) {
        const xyz a = part->point(part->domain_start());
        const xyz b = part->point(part->domain_end());
        if (!chord_hull(*part, a, b, lo, hi, error))
            return State::Unknown;
        if (hi[0] < query[0] - tolerance || hi[1] < query[1] - tolerance || lo[1] > query[1] + tolerance) {
        } else if (lo[0] > query[0] + tolerance) {
            winding += crossing(a, b, ray);
        } else if (error <= tolerance * 0.125) {
            if (segment_distance(query, a, b) <= tolerance + error)
                return State::Boundary;
            winding += crossing(a, b, ray);
        } else {
            const double middle = std::midpoint(part->domain_start(), part->domain_end());
            NurbsCurve left;
            NurbsCurve right;
            if (depth >= 64 || !part->split(middle, left, right))
                return State::Unknown;
            work.push_back({std::move(right), depth + 1});
            work.push_back({std::move(left), depth + 1});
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

/// The first or last end of a pcurve; checked: its owner is known to be valid.
xyz end_point(const NurbsCurve& curve, bool last, bool checked) {
    // The ends of a valid straight piece without weights are its two control points to the bit.
    const bool plain = curve.order() == 2 && curve.cv_count() == 2 && !curve.is_rational() &&
        curve.dimension() > 1 && (checked || curve.is_valid());
    return plain ? control(curve, last ? 1 : 0) : curve.point(last ? curve.domain_end() : curve.domain_start());
}

std::array<double, 2> end_heights(const NurbsCurve& curve, bool checked) {
    return {end_point(curve, false, checked)[1], end_point(curve, true, checked)[1]};
}

double clear_height(const std::vector<std::array<double, 2>>& ends, double height, double tolerance) {
    const auto clear = [&ends](double candidate) {
        const double margin = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(candidate));
        for (const std::array<double, 2>& end : ends)
            if (std::abs(end[0] - candidate) <= margin || std::abs(end[1] - candidate) <= margin)
                return false;
        return true;
    };
    for (double share : {0.0, 0.25, -0.25, 0.125, -0.125, 0.1875, -0.1875, 0.0625, -0.0625})
        if (clear(height + share * tolerance))
            return height + share * tolerance;
    return height;
}

std::vector<std::array<double, 2>> wire_ends(const BRep& brep, const brep_face_boundary::Wire& wire, bool checked) {
    std::vector<std::array<double, 2>> ends;
    for (const auto& use : wire.uses)
        if (use.pcurve >= 0 && use.pcurve < static_cast<int>(brep.m_curves_2d.size()))
            ends.push_back(end_heights(brep.m_curves_2d[use.pcurve].nurbs(), checked));
    return ends;
}

/// known: the ends of the wire's pcurves, of a valid owner; without them they are found here.
State wire_state(const BRep& brep, const brep_face_boundary::Wire& wire, const std::vector<std::array<double, 2>>* known,
    const Point& uv, double tolerance) {
    std::vector<std::array<double, 2>> found;
    if (!known)
        found = wire_ends(brep, wire, false);
    const double height = clear_height(known ? *known : found, uv[1], tolerance);
    int winding = 0;
    for (const auto& use : wire.uses) {
        const auto& edge = use.edge;
        if (edge.orientation == BRepOrientation::Internal || edge.orientation == BRepOrientation::External)
            continue;
        const int ci = use.pcurve;
        if (ci < 0 || ci >= static_cast<int>(brep.m_curves_2d.size()))
            return State::Unknown;
        int contribution = 0;
        const State state = curve_winding(brep.m_curves_2d[ci].nurbs(), uv, height, tolerance, contribution, known != nullptr);
        if (state == State::Boundary || state == State::Unknown)
            return state;
        winding += edge.orientation == BRepOrientation::Reversed ? -contribution : contribution;
    }
    // Pcurves meet within their edges' tolerance, not to the bit: the ray also crosses the gaps between them.
    const std::vector<std::array<double, 2>>& ends = known ? *known : found;
    std::vector<size_t> active;
    for (size_t i = 0; i < wire.uses.size() && ends.size() == wire.uses.size(); ++i)
        if (wire.uses[i].edge.orientation == BRepOrientation::Forward || wire.uses[i].edge.orientation == BRepOrientation::Reversed)
            active.push_back(i);
    for (size_t k = 0; k < active.size(); ++k) {
        const size_t i = active[k], j = active[(k + 1) % active.size()];
        const bool from = wire.uses[i].edge.orientation == BRepOrientation::Forward;
        const bool to = wire.uses[j].edge.orientation == BRepOrientation::Reversed;
        if ((ends[i][from] > height) != (ends[j][to] > height))
            winding += crossing(end_point(brep.m_curves_2d[wire.uses[i].pcurve].nurbs(), from, known != nullptr),
                end_point(brep.m_curves_2d[wire.uses[j].pcurve].nurbs(), to, known != nullptr), {uv[0], height, 0.0});
    }
    return winding == 0 ? State::Outside : State::Inside;
}

/// The boundary of a face of a valid model and the ends of its pcurves.
void lay_out(const BRep& brep, int index, Face& face) {
    face.boundary = brep_face_boundary::extract(brep, index);
    for (size_t wire = 0; face.boundary.complete && wire < face.boundary.wires.size(); ++wire)
        face.ends.push_back(wire_ends(brep, face.boundary.wires[wire], true));
}

State face_state(const brep_face_boundary::Result& boundary, const std::vector<std::vector<std::array<double, 2>>>* ends,
    const Point& uv, double tolerance) {
    check_tolerance(tolerance);
    if (!finite(uv))
        throw std::invalid_argument("BRep classification requires a finite UV point");
    if (!boundary.complete || !boundary.owner || boundary.wires.empty() ||
        boundary.face < 0 || boundary.face >= boundary.owner->face_count())
        return State::Unknown;
    const BRep& brep = *boundary.owner;
    const State outer = wire_state(brep, boundary.wires[0], ends ? &(*ends)[0] : nullptr, uv, tolerance);
    if (outer != State::Inside)
        return outer;
    for (size_t i = 1; i < boundary.wires.size(); ++i) {
        const State hole = wire_state(brep, boundary.wires[i], ends ? &(*ends)[i] : nullptr, uv, tolerance);
        if (hole == State::Unknown || hole == State::Boundary)
            return hole;
        if (hole == State::Inside)
            return State::Outside;
    }
    return State::Inside;
}

bool append_hit(RayResult& result, const Solid& solid, int face,
    const surface_ray::Root& root, const RayFrame& frame) {
    const BRep& brep = solid.brep;
    std::array<xyz, 6> values;
    if (!brep.m_surfaces[brep.m_faces[face].surface_index].nurbs().jet(root.u, root.v, 1, values))
        return false;
    const double speed = std::max(values[1].length(), values[2].length());
    if (!std::isfinite(speed) || !(speed > 0.0))
        return false;
    const double infinity = std::numeric_limits<double>::infinity();
    const double du = std::nextafter(std::max(std::abs(root.u - root.enclosure[0]),
        std::abs(root.u - root.enclosure[1])), infinity);
    const double dv = std::nextafter(std::max(std::abs(root.v - root.enclosure[2]),
        std::abs(root.v - root.enclosure[3])), infinity);
    const double radius = std::nextafter(std::hypot(du, dv), infinity);
    const double tolerance = std::nextafter(frame.tolerance / speed + radius, infinity);
    if (!std::isfinite(tolerance))
        return false;
    const State trim = face_uv(solid, face, {root.u, root.v, 0.0}, tolerance);
    if (trim == State::Unknown)
        return false;
    if (trim == State::Outside)
        return true;
    const int crossing = solid.faces[face].orientation == BRepOrientation::Reversed ? -root.crossing : root.crossing;
    result.hits.push_back({root.point, root.distance, root.u, root.v, face, crossing, trim, root.distance_enclosure});
    return true;
}

// Roots of one ray on the surfaces it has met, by surface index and advance: faces split from one face share their surface.
using SurfaceRoots = std::map<std::pair<int, double>, surface_ray::Result>;
using AnalyticRoots = std::map<int, intersection_analytic::Result>;

bool is_analytic_surface(Surface::Kind kind) {
    return kind >= Surface::Kind::Plane && kind <= Surface::Kind::Torus;
}

bool fast_solid(const BRep& b) {
    if (b.m_solids.empty() || b.m_faces.empty())
        return false;
    for (const BRepSolid& body : b.m_solids) {
        if (body.shells.empty())
            return false;
        for (const BRepRef& sr : body.shells) {
            if (sr.index < 0 || sr.index >= b.shell_count() || b.m_shells[sr.index].faces.empty())
                return false;
            std::vector<int> uses(b.m_edges.size(), 0), bal(b.m_edges.size(), 0);
            for (const BRepRef& fr : b.m_shells[sr.index].faces) {
                if (fr.index < 0 || fr.index >= b.face_count() || b.m_faces[fr.index].surface_index < 0
                    || b.m_faces[fr.index].surface_index >= static_cast<int>(b.m_surfaces.size()))
                    return false;
                for (const BRepRef& wr : b.m_faces[fr.index].wires) {
                    if (wr.index < 0 || wr.index >= b.wire_count())
                        return false;
                    for (const BRepRef& er : b.wire_edges(wr)) {
                        if (er.index < 0 || er.index >= b.edge_count())
                            return false;
                        const BRepEdge& edge = b.m_edges[er.index];
                        if (edge.start_vertex < 0 || edge.start_vertex >= b.vertex_count()
                            || edge.end_vertex < 0 || edge.end_vertex >= b.vertex_count())
                            return false;
                        if (!edge.degenerated && (edge.curve_3d_index < 0 || edge.curve_3d_index >= static_cast<int>(b.m_curves_3d.size())))
                            return false;
                        const BRepOrientation o = brep_compose(fr.orientation, er.orientation);
                        if (edge.degenerated || o == BRepOrientation::Internal || o == BRepOrientation::External)
                            continue;
                        ++uses[er.index];
                        bal[er.index] += o == BRepOrientation::Forward ? 1 : -1;
                    }
                }
            }
            for (size_t e = 0; e < uses.size(); ++e)
                if (uses[e] % 2 != 0 || bal[e] != 0)
                    return false;
        }
    }
    return true;
}

const bop::Region& ensure_region(const Solid& solid, int face) {
    Face& prepared = solid.faces[face];
    if (!prepared.region)
        prepared.region = bop::face_region(solid.brep, face, solid.tol);
    return *prepared.region;
}

State native_region_uv(const bop::Region& r, const Point& uv, double su, double sv, double tol) {
    if (r.loops.empty())
        return State::Unknown;
    const auto metric_seg = [&](const Point& p, const Point& a, const Point& b) {
        const double px = (p[0] - a[0]) * su, py = (p[1] - a[1]) * sv;
        const double dx = (b[0] - a[0]) * su, dy = (b[1] - a[1]) * sv;
        const double len2 = dx * dx + dy * dy;
        const double s = len2 > 0.0 ? std::clamp((px * dx + py * dy) / len2, 0.0, 1.0) : 0.0;
        return std::hypot(px - s * dx, py - s * dy);
    };
    const double max_s = std::max(su, sv);
    if (const int axis = r.band(); axis >= 0) {
        const int other = 1 - axis;
        const double s_other = other == 0 ? su : sv;
        const double pad_other = s_other > 1e-30 ? tol / s_other : 1e300;
        Point q = uv;
        q[axis] -= std::floor((q[axis] - r.lo[axis]) / r.period[axis]) * r.period[axis];
        if (q[other] < r.lo[other] - pad_other || q[other] > r.hi[other] + pad_other)
            return State::Outside;
        bool inside = false;
        for (size_t l = 0; l < r.loops.size(); ++l)
            for (size_t k = 0; k + (r.winds[l] >= 0 ? 1 : 0) < r.loops[l].size(); ++k)
                for (int copy = -1; copy <= 1; ++copy) {
                    Point a = r.loops[l][k], b = r.loops[l][(k + 1) % r.loops[l].size()];
                    a[axis] += copy * r.period[axis];
                    b[axis] += copy * r.period[axis];
                    if (k >= r.arcs[l].size() || !r.arcs[l][k].curve || r.arcs[l][k].bulge <= 0.0
                        || metric_seg(q, a, b) > 2.0 * max_s * r.arcs[l][k].bulge + tol) {
                        if (metric_seg(q, a, b) <= tol)
                            return State::Boundary;
                        if ((a[axis] > q[axis]) != (b[axis] > q[axis])
                            && q[other] < a[other] + (q[axis] - a[axis]) / (b[axis] - a[axis]) * (b[other] - a[other]))
                            inside = !inside;
                        continue;
                    }
                    const bop::Region::Arc& arc = r.arcs[l][k];
                    Vector shift = arc.turn;
                    shift[axis] += copy * r.period[axis];
                    Point from = a;
                    for (int s = 1; s <= 64; ++s) {
                        const Point to = s == 64 ? b : arc.curve->point_at(arc.t0 + (arc.t1 - arc.t0) * s / 64) + shift;
                        if (metric_seg(q, from, to) <= tol)
                            return State::Boundary;
                        if ((from[axis] > q[axis]) != (to[axis] > q[axis])
                            && q[other] < from[other] + (q[axis] - from[axis]) / (to[axis] - from[axis]) * (to[other] - from[other]))
                            inside = !inside;
                        from = to;
                    }
                }
        return inside ? State::Inside : State::Outside;
    }
    Point base = uv;
    for (int d = 0; d < 2 && r.whole; ++d)
        if (r.period[d] > 0.0 && r.lo[d] <= r.hi[d])
            base[d] -= std::floor((base[d] - r.lo[d]) / r.period[d]) * r.period[d];
    const double pad_u = su > 1e-30 ? tol / su : 1e300, pad_v = sv > 1e-30 ? tol / sv : 1e300;
    bool any_inside = false;
    for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j) {
            if ((i && !(r.period[0] > 0.0)) || (j && !(r.period[1] > 0.0)))
                continue;
            const Point q(base[0] + i * r.period[0], base[1] + j * r.period[1], 0.0);
            if (q[0] < r.lo[0] - pad_u || q[0] > r.hi[0] + pad_u || q[1] < r.lo[1] - pad_v || q[1] > r.hi[1] + pad_v)
                continue;
            bool inside = false;
            for (size_t l = 0; l < r.loops.size(); ++l) {
                const auto& loop = r.loops[l];
                for (size_t k = 0; k < loop.size(); ++k) {
                    const Point& a = loop[k];
                    const Point& b = loop[(k + 1) % loop.size()];
                    if (k >= r.arcs[l].size() || !r.arcs[l][k].curve || r.arcs[l][k].bulge <= 0.0
                        || metric_seg(q, a, b) > 2.0 * max_s * r.arcs[l][k].bulge + tol) {
                        if (metric_seg(q, a, b) <= tol)
                            return State::Boundary;
                        if ((a[1] > q[1]) != (b[1] > q[1]) && q[0] < a[0] + (q[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]))
                            inside = !inside;
                        continue;
                    }
                    const bop::Region::Arc& arc = r.arcs[l][k];
                    Point from = a;
                    for (int s = 1; s <= 64; ++s) {
                        const Point to = s == 64 ? b : arc.curve->point_at(arc.t0 + (arc.t1 - arc.t0) * s / 64) + arc.turn;
                        if (metric_seg(q, from, to) <= tol)
                            return State::Boundary;
                        if ((from[1] > q[1]) != (to[1] > q[1]) && q[0] < from[0] + (q[1] - from[1]) / (to[1] - from[1]) * (to[0] - from[0]))
                            inside = !inside;
                        from = to;
                    }
                }
            }
            if (inside)
                any_inside = true;
        }
    return any_inside ? State::Inside : State::Outside;
}

bool analytic_region_box(const Surface& s, const bop::Region& r, double grow, std::array<xyz, 2>& out) {
    if (r.loops.empty() || !is_analytic_surface(s.kind()))
        return false;
    constexpr double two_pi = 2.0 * std::numbers::pi, half_pi = 0.5 * std::numbers::pi;
    const auto kind = s.kind();
    std::array<double, 2> lo, hi;
    for (int d = 0; d < 2; ++d) {
        const double pad = 0.02 * (r.hi[d] - r.lo[d]), period = s.period(d);
        double a = r.lo[d] - pad, b = r.hi[d] + pad;
        if (period > 0.0 && b - a >= period)
            a = r.lo[d], b = a + period;
        if (kind == Surface::Kind::Sphere && d == 1)
            a = std::max(a, -half_pi), b = std::min(b, half_pi);
        lo[d] = a, hi[d] = b;
    }
    xyz b_lo{1e300, 1e300, 1e300}, b_hi{-1e300, -1e300, -1e300};
    const auto grow_pt = [&](const Point& p) {
        for (int d = 0; d < 3; ++d) {
            b_lo[d] = std::min(b_lo[d], p[d] - grow);
            b_hi[d] = std::max(b_hi[d], p[d] + grow);
        }
    };
    if (kind == Surface::Kind::Plane) {
        for (double u : {lo[0], hi[0]})
            for (double v : {lo[1], hi[1]})
                grow_pt(s.point_at(u, v));
        out = {b_lo, b_hi};
        return true;
    }
    std::vector<double> us = {lo[0], hi[0]};
    const Vector sx = s.x(), sy = s.y(), sz = s.z();
    const auto add_angle = [&](std::vector<double>& list, double a, double b, double ang) {
        const double shifted = a + std::fmod(std::fmod(ang - a, two_pi) + two_pi, two_pi);
        if (shifted <= b)
            list.push_back(shifted);
    };
    for (int d = 0; d < 3; ++d)
        if (std::hypot(sx[d], sy[d]) > 1e-15) {
            const double ang = std::atan2(sy[d], sx[d]);
            add_angle(us, lo[0], hi[0], ang);
            add_angle(us, lo[0], hi[0], ang + 0.5 * two_pi);
        }
    if (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone) {
        for (double u : us)
            for (double v : {lo[1], hi[1]})
                grow_pt(s.point_at(u, v));
        out = {b_lo, b_hi};
        return true;
    }
    std::array<double, 3> w_lo{1e300, 1e300, 1e300}, w_hi{-1e300, -1e300, -1e300};
    for (double u : us) {
        const Vector w = sx * std::cos(u) + sy * std::sin(u);
        for (int d = 0; d < 3; ++d)
            w_lo[d] = std::min(w_lo[d], w[d]), w_hi[d] = std::max(w_hi[d], w[d]);
    }
    const Point o = s.origin();
    const double R = s.radius(), rad = kind == Surface::Kind::Torus ? s.minor() : R;
    for (int d = 0; d < 3; ++d)
        for (double c : {w_lo[d], w_hi[d]}) {
            std::vector<double> vs = {lo[1], hi[1]};
            if (std::hypot(c, sz[d]) > 1e-15) {
                const double ang = std::atan2(sz[d], c);
                add_angle(vs, lo[1], hi[1], ang);
                add_angle(vs, lo[1], hi[1], ang + 0.5 * two_pi);
            }
            const double base = kind == Surface::Kind::Torus ? R * c : 0.0;
            for (double v : vs) {
                const double val = o[d] + base + rad * (c * std::cos(v) + sz[d] * std::sin(v));
                b_lo[d] = std::min(b_lo[d], val - grow);
                b_hi[d] = std::max(b_hi[d], val + grow);
            }
        }
    out = {b_lo, b_hi};
    return true;
}

std::array<xyz, 2> fast_analytic_face_box(const Solid& solid, int fi) {
    const BRep& brep = solid.brep;
    const Surface& s = brep.m_surfaces[brep.m_faces[fi].surface_index];
    xyz e_lo{1e300, 1e300, 1e300}, e_hi{-1e300, -1e300, -1e300};
    double loose = std::max(solid.tol, brep.m_faces[fi].tolerance);
    const auto add_pt = [&](const Point& p, double pad) {
        for (int d = 0; d < 3; ++d) {
            e_lo[d] = std::min(e_lo[d], p[d] - pad);
            e_hi[d] = std::max(e_hi[d], p[d] + pad);
        }
    };
    for (const BRepRef& wr : brep.m_faces[fi].wires)
        for (const BRepRef& er : brep.wire_edges(wr)) {
            const BRepEdge& e = brep.m_edges[er.index];
            loose = std::max({loose, e.tolerance, brep.m_vertices[e.start_vertex].tolerance, brep.m_vertices[e.end_vertex].tolerance});
            add_pt(brep.m_vertices[e.start_vertex].point, e.tolerance + brep.m_vertices[e.start_vertex].tolerance);
            add_pt(brep.m_vertices[e.end_vertex].point, e.tolerance + brep.m_vertices[e.end_vertex].tolerance);
            if (e.degenerated || e.curve_3d_index < 0)
                continue;
            const Curve& c = brep.m_curves_3d[e.curve_3d_index];
            const auto [t0, t1] = brep.edge_range(er.index);
            if (c.kind() == Curve::Kind::Line) {
                add_pt(c.point_at(t0), e.tolerance);
                add_pt(c.point_at(t1), e.tolerance);
            } else if (c.kind() == Curve::Kind::Circle || c.kind() == Curve::Kind::Ellipse) {
                const double r2 = c.kind() == Curve::Kind::Circle ? c.radius() : c.minor();
                for (int d = 0; d < 3; ++d) {
                    const double reach = std::hypot(c.radius() * c.x()[d], r2 * c.y()[d]) + e.tolerance;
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
                const double pad = e.tolerance + 0.05 * c.point_at(t0).distance(c.point_at(t1));
                for (int k = 0; k <= 16; ++k)
                    add_pt(c.point_at(t0 + (t1 - t0) * k / 16), pad);
            }
        }
    const double grow = loose + solid.tol;
    const auto kind = s.kind();
    if (kind == Surface::Kind::Plane && e_lo[0] <= e_hi[0]) {
        for (int d = 0; d < 3; ++d) {
            e_lo[d] -= grow;
            e_hi[d] += grow;
        }
        return {e_lo, e_hi};
    }
    const double diag = e_lo[0] <= e_hi[0] ? e_lo.distance(e_hi) : 0.0;
    if (!(e_lo[0] <= e_hi[0]) || s.radius() > 2.0 * std::max(diag, grow)) {
        std::array<xyz, 2> tight;
        if (analytic_region_box(s, ensure_region(solid, fi), grow, tight))
            return tight;
    }
    const Point& o = s.origin();
    const Vector &sx = s.x(), &sy = s.y(), &sz = s.z();
    const double R = s.radius();
    if (kind == Surface::Kind::Sphere) {
        return {xyz{o[0] - R - grow, o[1] - R - grow, o[2] - R - grow}, xyz{o[0] + R + grow, o[1] + R + grow, o[2] + R + grow}};
    }
    if (kind == Surface::Kind::Torus) {
        const double r = s.minor();
        xyz lo, hi;
        for (int d = 0; d < 3; ++d) {
            const double reach = R * std::hypot(sx[d], sy[d]) + r + grow;
            lo[d] = o[d] - reach;
            hi[d] = o[d] + reach;
        }
        return {lo, hi};
    }
    double h_lo = 0.0, h_hi = 0.0;
    for (int d = 0; d < 3; ++d) {
        h_lo += ((sz[d] >= 0.0 ? e_lo[d] : e_hi[d]) - o[d]) * sz[d];
        h_hi += ((sz[d] >= 0.0 ? e_hi[d] : e_lo[d]) - o[d]) * sz[d];
    }
    const double ca = kind == Surface::Kind::Cone ? std::max(std::cos(s.minor()), 1e-12) : 1.0;
    const double sa = kind == Surface::Kind::Cone ? std::sin(s.minor()) : 0.0;
    const double v0 = h_lo / ca - grow / ca, v1 = h_hi / ca + grow / ca;
    xyz lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (double v : {v0, v1}) {
        const double rho = std::abs(R + v * sa), h = v * ca;
        for (int d = 0; d < 3; ++d) {
            const double c = o[d] + h * sz[d], reach = rho * std::hypot(sx[d], sy[d]) + grow;
            lo[d] = std::min(lo[d], c - reach);
            hi[d] = std::max(hi[d], c + reach);
        }
    }
    return {lo, hi};
}

void intersect_face(RayResult& result, const Solid& solid, int face, const RayFrame& frame, SurfaceRoots& met,
    const Vector* grazed = nullptr) {
    const BRep& brep = solid.brep;
    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[face].surface_index].nurbs();
    surface_ray::Options options;
    options.include_origin = true;
    options.form = &solid.forms[brep.m_faces[face].surface_index];
    // The origin lies on this face's surface outside its trim: that root is no hit, and at distance zero it can not be isolated. The ray starts where it has left the surface, unless it runs too flat along it to say where that is.
    double advance = 0.0;
    if (grazed) {
        Vector unit = frame.direction;
        const double across = unit.normalize_self() ? std::abs(unit.dot(*grazed)) : 0.0;
        if (across < 0.1) {
            result.complete = false;
            result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
            result.unresolved_face = face;
            return;
        }
        advance = 64.0 * frame.tolerance / across;
    }
    const auto [found, fresh] = met.try_emplace({brep.m_faces[face].surface_index, advance});
    surface_ray::Result& intersections = found->second;
    if (fresh) {
        // Inside a Boolean a curved surface's form is laid out once for every model holding the same bytes; four flat corners are settled without one.
        if (surface.m_is_rat || surface.m_order[0] != 2 || surface.m_order[1] != 2)
            if (nurbs_memo::Recognised* kept = nurbs_memo::recognised(surface, frame.tolerance)) {
                options.form = &kept->form;
                options.layout = &kept->surface;
            }
        Vector step = frame.direction;
        step.normalize_self();
        intersections = surface_ray::intersect(surface, advance > 0.0 ? frame.origin + step * advance : frame.origin,
            frame.direction, frame.tolerance, options);
        for (auto& root : intersections.roots) {
            root.distance += advance;
            root.distance_enclosure[0] += advance;
            root.distance_enclosure[1] += advance;
        }
    }
    if (!intersections.complete) {
        result.complete = false;
        result.failure = "Unresolved ray on face " + std::to_string(face) + ": " + intersections.failure;
        result.unresolved_face = face;
        result.unresolved_domain = {surface.domain(0).first, surface.domain(0).second,
            surface.domain(1).first, surface.domain(1).second};
    }
    for (const auto& root : intersections.roots)
        if (!append_hit(result, solid, face, root, frame)) {
            result.complete = false;
            result.failure = "Unresolved ray trim on face " + std::to_string(face);
            result.unresolved_face = face;
            result.unresolved_domain = root.enclosure;
        }
}

bool beyond(const NurbsCurve& curve, const xyz& point, double distance);

bool near_edge_native(const BRep& brep, int face, const Point& query, double tolerance) {
    for (const BRepRef& wire : brep.m_faces[face].wires)
        for (const BRepRef& use : brep.wire_edges(wire)) {
            const BRepEdge& edge = brep.m_edges[use.index];
            if (brep.m_vertices[edge.start_vertex].point.distance(query) <= tolerance
                || brep.m_vertices[edge.end_vertex].point.distance(query) <= tolerance)
                return true;
            if (edge.degenerated || edge.curve_3d_index < 0)
                continue;
            const Curve& c = brep.m_curves_3d[edge.curve_3d_index];
            const auto [t0, t1] = brep.edge_range(use.index);
            if (c.kind() == Curve::Kind::Line) {
                const double t = std::clamp((query - c.origin()).dot(c.x()), t0, t1);
                if (c.point_at(t).distance(query) <= tolerance)
                    return true;
            } else if (c.kind() != Curve::Kind::Nurbs) {
                const double t = bop::parameter(c, query, t0, t1);
                if (c.point_at(t).distance(query) <= tolerance)
                    return true;
            } else {
                const NurbsCurve& nc = c.nurbs();
                if (beyond(nc, query, 2.0 * tolerance))
                    continue;
                const double t = Closest::curve_point(nc, query, t0, t1).first;
                if (nc.point_at(t).distance(query) <= tolerance)
                    return true;
            }
        }
    return false;
}

void intersect_face_native(RayResult& result, const Solid& solid, int face, const RayFrame& frame,
    SurfaceRoots& met, AnalyticRoots& ana_met, const Vector* grazed) {
    const BRep& brep = solid.brep;
    const int support = brep.m_faces[face].surface_index;
    const Surface& s = brep.m_surfaces[support];
    Vector unit_dir = frame.direction;
    if (!unit_dir.normalize_self())
        return;
    if (is_analytic_surface(s.kind())) {
        double grazed_skip = 0.0;
        if (grazed) {
            const double across = std::abs(unit_dir.dot(*grazed));
            if (across < 0.05) {
                result.complete = false;
                result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
                result.unresolved_face = face;
                return;
            }
            grazed_skip = 16.0 * frame.tolerance / across;
        }
        auto [it, fresh] = ana_met.try_emplace(support);
        if (fresh)
            it->second = intersection_analytic::curve_surface(Curve::line(frame.origin, unit_dir, 0.0, 1.0), s, frame.tolerance);
        const intersection_analytic::Result& ana = it->second;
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
        for (const intersection_analytic::Hit& h : ana.points) {
            if (grazed && std::abs(h.t) <= grazed_skip)
                continue;
            if (h.t < -frame.tolerance)
                continue;
            const auto [u, v] = h.uv_a;
            const std::vector<Vector> d = s.evaluate(u, v, 1);
            const double su = d[2].magnitude(), sv = d[1].magnitude();
            Vector n = d[2].cross(d[1]);
            if (!n.normalize_self()) {
                if (near_edge_native(brep, face, h.point, 2.0 * frame.tolerance)) {
                    result.complete = false;
                    result.unresolved_face = face;
                }
                continue;
            }
            const double nd = n.dot(unit_dir), abs_nd = std::abs(nd);
            const double hit_tol = frame.tolerance / std::max(abs_nd, 1e-3);
            State trim = native_region_uv(region, Point(u, v, 0.0), su, sv, hit_tol);
            if (trim == State::Inside && near_edge_native(brep, face, h.point, hit_tol))
                trim = State::Boundary;
            if (trim == State::Outside && !near_edge_native(brep, face, h.point, hit_tol))
                continue;
            if (trim != State::Inside || h.tangent || abs_nd < 1e-3) {
                if (std::abs(h.t) <= frame.tolerance && (trim == State::Inside || near_edge_native(brep, face, frame.origin, frame.tolerance))) {
                    result.hits.push_back({h.point, h.t, u, v, face, 0, State::Boundary, {std::min(0.0, h.t), std::max(0.0, h.t)}});
                } else {
                    result.complete = false;
                    result.unresolved_face = face;
                }
                continue;
            }
            const double err = 64.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(h.t) + s.radius()) / abs_nd;
            const int raw = nd > 0.0 ? 1 : -1;
            const int crossing = solid.faces[face].orientation == BRepOrientation::Reversed ? -raw : raw;
            result.hits.push_back({h.point, h.t, u, v, face, crossing, State::Inside, {h.t - err, h.t + err}});
        }
        return;
    }
    const NurbsSurface& surface = s.nurbs();
    surface_ray::Options options;
    options.include_origin = true;
    options.form = &solid.forms[support];
    double advance = 0.0;
    if (grazed) {
        const double across = std::abs(unit_dir.dot(*grazed));
        if (across < 0.1) {
            result.complete = false;
            result.failure = "Unresolved ray along the surface of face " + std::to_string(face);
            result.unresolved_face = face;
            return;
        }
        advance = 64.0 * frame.tolerance / across;
    }
    const auto [found, fresh] = met.try_emplace({support, advance});
    surface_ray::Result& intersections = found->second;
    if (fresh) {
        if (surface.m_is_rat || surface.m_order[0] != 2 || surface.m_order[1] != 2)
            if (nurbs_memo::Recognised* kept = nurbs_memo::recognised(surface, frame.tolerance)) {
                options.form = &kept->form;
                options.layout = &kept->surface;
            }
        intersections = surface_ray::intersect(surface, advance > 0.0 ? frame.origin + unit_dir * advance : frame.origin,
            frame.direction, frame.tolerance, options);
        for (auto& root : intersections.roots) {
            root.distance += advance;
            root.distance_enclosure[0] += advance;
            root.distance_enclosure[1] += advance;
        }
    }
    if (!intersections.complete) {
        result.complete = false;
        result.failure = "Unresolved ray on face " + std::to_string(face) + ": " + intersections.failure;
        result.unresolved_face = face;
        result.unresolved_domain = {surface.domain(0).first, surface.domain(0).second,
            surface.domain(1).first, surface.domain(1).second};
    }
    if (intersections.roots.empty())
        return;
    const bop::Region& region = ensure_region(solid, face);
    const double param_scale = s.kind() == Surface::Kind::Nurbs ? 1.0 : 2.0;
    for (const auto& root : intersections.roots) {
        const Point uv = bop::true_parameters(s, root.u, root.v);
        const std::vector<Vector> d = s.evaluate(uv[0], uv[1], 1);
        const double su = d[2].magnitude(), sv = d[1].magnitude();
        if (!std::isfinite(su + sv) || !(std::max(su, sv) > 0.0)) {
            result.complete = false;
            result.unresolved_face = face;
            continue;
        }
        const double du = std::max(std::abs(root.u - root.enclosure[0]), std::abs(root.u - root.enclosure[1])) * param_scale;
        const double dv = std::max(std::abs(root.v - root.enclosure[2]), std::abs(root.v - root.enclosure[3])) * param_scale;
        const double err_3d = frame.tolerance + std::hypot(su * du, sv * dv);
        State trim = native_region_uv(region, uv, su, sv, err_3d);
        if (trim == State::Unknown) {
            result.complete = false;
            result.unresolved_face = face;
            continue;
        }
        if (trim == State::Inside && near_edge_native(brep, face, root.point, frame.tolerance))
            trim = State::Boundary;
        if (trim == State::Outside)
            continue;
        const int crossing = solid.faces[face].orientation == BRepOrientation::Reversed ? -root.crossing : root.crossing;
        result.hits.push_back({root.point, root.distance, uv[0], uv[1], face, crossing, trim, root.distance_enclosure});
    }
}

/// The ray on a checked model; grazed: faces on whose surfaces the origin lies outside their trims, with their normals there.
RayResult cast(const Solid& solid, const RayFrame& frame, const std::vector<std::pair<int, Vector>>& grazed = {}) {
    RayResult result;
    SurfaceRoots met;
    AnalyticRoots ana_met;
    std::vector<int> candidates;
    solid.bvh.query_ray(frame.origin, frame.direction, 64.0 * frame.tolerance, [&](int face) {
        if (solid.faces[face].active)
            candidates.push_back(face);
    });
    std::sort(candidates.begin(), candidates.end());
    for (int face : candidates) {
        const auto found = std::find_if(grazed.begin(), grazed.end(), [face](const auto& item) { return item.first == face; });
        const Vector* g = found == grazed.end() ? nullptr : &found->second;
        if (solid.native)
            intersect_face_native(result, solid, face, frame, met, ana_met, g);
        else
            intersect_face(result, solid, face, frame, met, g);
    }
    std::sort(result.hits.begin(), result.hits.end(), [](const RayHit& a, const RayHit& b) {
        return a.distance < b.distance;
    });
    return result;
}

State ray_state(const RayResult& result, double tolerance) {
    for (const RayHit& hit : result.hits) {
        if (hit.distance_enclosure[1] <= tolerance)
            return State::Boundary;
        if (hit.distance_enclosure[0] <= tolerance)
            return State::Unknown;
    }
    if (!result.complete)
        return State::Unknown;
    int winding = 0, last = 0;
    double previous = -std::numeric_limits<double>::infinity();
    // Along a ray a closed shell is entered and left in turn: two crossings the same way prove a face oriented against its shell.
    for (const RayHit& hit : result.hits) {
        const double separated = std::nextafter(previous + tolerance, std::numeric_limits<double>::infinity());
        if (hit.trim != State::Inside || hit.crossing == 0 || hit.crossing == last || hit.distance_enclosure[0] <= separated)
            return State::Unknown;
        last = hit.crossing;
        previous = hit.distance_enclosure[1];
        winding += hit.crossing;
    }
    return winding == 0 ? State::Outside : State::Inside;
}

/// Whether a point lies more than a distance outside the box of a curve's controls, which holds every point the curve evaluates to where its weights are positive.
bool beyond(const NurbsCurve& curve, const xyz& point, double distance) {
    xyz lo = control(curve, 0), hi = lo;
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
        const double margin = distance + 64.0 * std::numeric_limits<double>::epsilon() * std::max(std::abs(lo[d]), std::abs(hi[d]));
        if (point[d] < lo[d] - margin || point[d] > hi[d] + margin)
            return true;
    }
    return false;
}

bool near_edge(const BRep& brep, int face, const Point& query, double tolerance) {
    for (const BRepRef& wire : brep.m_faces[face].wires)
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
    return false;
}

State boundary_state(const Solid& solid, const Point& query, double tolerance, std::vector<std::pair<int, Vector>>& grazed) {
    const BRep& brep = solid.brep;
    const xyz q = query;
    const std::array<double, 3> qp{q[0], q[1], q[2]};
    std::vector<int> candidates;
    solid.bvh.query_box(qp, qp, tolerance, [&](int face) {
        if (solid.faces[face].active)
            candidates.push_back(face);
    });
    std::sort(candidates.begin(), candidates.end());
    for (int face : candidates) {
        const int support = brep.m_faces[face].surface_index;
        if (solid.native) {
            const Surface& s = brep.m_surfaces[support];
            double u = 0.0, v = 0.0;
            if (s.kind() == Surface::Kind::Nurbs) {
                const NurbsSurface& ns = s.nurbs();
                const std::tuple<double, double, double> nearest = Closest::surface_point(ns, query);
                u = std::get<0>(nearest);
                v = std::get<1>(nearest);
                if (ns.point(u, v).distance(q) > tolerance)
                    continue;
            } else {
                const std::pair<double, double> uv = s.closest_parameters(query);
                u = uv.first;
                v = uv.second;
                if (s.point_at(u, v).distance(query) > tolerance)
                    continue;
            }
            const std::vector<Vector> d = s.evaluate(u, v, 1);
            const double su = d[2].magnitude(), sv = d[1].magnitude();
            if (!(std::max(su, sv) > 0.0))
                return near_edge_native(brep, face, query, tolerance) ? State::Boundary : State::Unknown;
            const State trim = native_region_uv(ensure_region(solid, face), Point(u, v, 0.0), su, sv, tolerance);
            if (trim == State::Inside || near_edge_native(brep, face, query, tolerance))
                return State::Boundary;
            if (trim == State::Unknown)
                return State::Unknown;
            Vector normal = d[2].cross(d[1]);
            if (normal.normalize_self())
                grazed.push_back({face, normal});
            continue;
        }
        const NurbsSurface& surface = brep.m_surfaces[support].nurbs();
        const std::tuple<double, double, double> nearest = Closest::surface_point(surface, query);
        const double u = std::get<0>(nearest);
        const double v = std::get<1>(nearest);
        if (surface.point(u, v).distance(q) > tolerance)
            continue;
        std::array<xyz, 6> values;
        surface.jet(u, v, 1, values);
        const double speed = std::max(values[1].length(), values[2].length());
        if (!(speed > 0.0))
            return near_edge(brep, face, query, tolerance) ? State::Boundary : State::Unknown;
        const State trim = face_uv(solid, face, {u, v, 0.0}, tolerance / speed);
        if (trim == State::Inside || near_edge(brep, face, query, tolerance))
            return State::Boundary;
        if (trim == State::Unknown)
            return State::Unknown;
        Vector normal(values[1].cross(values[2]));
        if (normal.normalize_self())
            grazed.push_back({face, normal});
    }
    return State::Outside;
}

}

Solid::Solid(const BRep& model, double tolerance, bool trusted_solid)
    : brep(model),
      solid(trusted_solid ? fast_solid(model) : model.is_solid()),
      valid(solid || (trusted_solid ? !model.m_faces.empty() : model.is_valid())),
      native(true),
      tol(std::max(tolerance, 1e-12)) {
    if (!valid)
        return;
    faces.resize(brep.face_count());
    std::vector<bool> oriented(faces.size(), false);
    for (const BRepSolid& body : brep.m_solids)
        for (const BRepRef& shell : body.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation = brep_compose(shell.orientation, face.orientation);
                if (orientation != BRepOrientation::Internal && orientation != BRepOrientation::External)
                    faces[face.index].active = true;
                if (!oriented[face.index])
                    faces[face.index].orientation = orientation;
                oriented[face.index] = true;
            }
    for (const BRepShell& shell : brep.m_shells)
        for (const BRepRef& face : shell.faces) {
            if (!oriented[face.index])
                faces[face.index].orientation = face.orientation;
            oriented[face.index] = true;
        }
    boxes.resize(brep.m_surfaces.size());
    forms.resize(boxes.size());
    std::vector<bool> has_box(boxes.size(), false);
    std::vector<FlatBvh::Item> items;
    items.reserve(brep.face_count());
    for (int i = 0; i < brep.face_count(); ++i) {
        Face& face = faces[i];
        face.active = face.active || brep.m_solids.empty();
        const int support = brep.m_faces[i].surface_index;
        const Surface& s = brep.m_surfaces[support];
        std::array<xyz, 2> b;
        if (is_analytic_surface(s.kind())) {
            b = fast_analytic_face_box(*this, i);
        } else {
            if (!has_box[support]) {
                has_box[support] = true;
                const NurbsSurface& ns = s.nurbs();
                xyz lo = ns.control(0, 0), hi = lo;
                for (int u = 0; u < ns.cv_count(0); ++u)
                    for (int v = 0; v < ns.cv_count(1); ++v) {
                        const xyz p = ns.control(u, v);
                        for (int d = 0; d < 3; ++d) {
                            lo[d] = std::min(lo[d], p[d]);
                            hi[d] = std::max(hi[d], p[d]);
                        }
                    }
                boxes[support] = {lo, hi};
            }
            b = boxes[support];
        }
        items.push_back({{b[0][0], b[0][1], b[0][2]}, {b[1][0], b[1][1], b[1][2]}, i});
    }
    bvh.build(std::move(items));
}

Solid::Solid(const BRep& model, bool boundaries) : brep(model), solid(model.is_solid()), valid(solid || model.is_valid()) {
    if (!valid)
        return;
    faces.resize(brep.face_count());
    // The orientation BRep::face_orientation finds: the first use in a solid's shell, else the first in any shell.
    std::vector<bool> oriented(faces.size(), false);
    for (const BRepSolid& body : brep.m_solids)
        for (const BRepRef& shell : body.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation = brep_compose(shell.orientation, face.orientation);
                if (orientation != BRepOrientation::Internal && orientation != BRepOrientation::External)
                    faces[face.index].active = true;
                if (!oriented[face.index])
                    faces[face.index].orientation = orientation;
                oriented[face.index] = true;
            }
    for (const BRepShell& shell : brep.m_shells)
        for (const BRepRef& face : shell.faces) {
            if (!oriented[face.index])
                faces[face.index].orientation = face.orientation;
            oriented[face.index] = true;
        }
    boxes.resize(brep.m_surfaces.size());
    forms.resize(boxes.size());
    for (size_t k = 0; k < boxes.size(); ++k) {
        const NurbsSurface& surface = brep.m_surfaces[k].nurbs();
        xyz lo = surface.control(0, 0), hi = lo;
        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j) {
                const xyz p = surface.control(i, j);
                for (int d = 0; d < 3; ++d) {
                    lo[d] = std::min(lo[d], p[d]);
                    hi[d] = std::max(hi[d], p[d]);
                }
            }
        boxes[k] = {lo, hi};
    }
    std::vector<FlatBvh::Item> items;
    items.reserve(brep.face_count());
    for (int i = 0; i < brep.face_count(); ++i) {
        Face& face = faces[i];
        face.active = face.active || brep.m_solids.empty();
        if (boundaries)
            lay_out(brep, i, face);
        const auto& b = boxes[brep.m_faces[i].surface_index];
        items.push_back({{b[0][0], b[0][1], b[0][2]}, {b[1][0], b[1][1], b[1][2]}, i});
    }
    bvh.build(std::move(items));
}

double clear_ray_height(const std::vector<const NurbsCurve*>& loop, double height, double tolerance) {
    std::vector<std::array<double, 2>> ends;
    for (const NurbsCurve* curve : loop)
        ends.push_back(end_heights(*curve, false));
    return clear_height(ends, height, tolerance);
}

State face_uv(const BRep& brep, int face, const Point& uv, double tolerance) {
    check_tolerance(tolerance);
    if (face < 0 || face >= brep.face_count() || !finite(uv) || !brep.is_valid())
        throw std::invalid_argument("BRep classification requires a valid face and finite UV point");
    const auto boundary = brep_face_boundary::extract(brep, face);
    if (!boundary.complete)
        return State::Unknown;
    return face_state(boundary, nullptr, uv, tolerance);
}

State face_uv(const brep_face_boundary::Result& boundary, const Point& uv, double tolerance) {
    return face_state(boundary, nullptr, uv, tolerance);
}

State face_uv(const Solid& solid, int face, const Point& uv, double tolerance) {
    check_tolerance(tolerance);
    if (face < 0 || face >= static_cast<int>(solid.faces.size()) || !finite(uv))
        throw std::invalid_argument("BRep classification requires a valid face and finite UV point");
    if (solid.native)
        return native_region_uv(ensure_region(solid, face), uv, 1.0, 1.0, tolerance);
    Face& prepared = solid.faces[face];
    if (!prepared.boundary.owner)
        lay_out(solid.brep, face, prepared);
    if (!prepared.boundary.complete)
        return State::Unknown;
    return face_state(prepared.boundary, &prepared.ends, uv, tolerance);
}

RayResult ray(const BRep& brep, const Point& origin, const Vector& direction, double tolerance) {
    check_tolerance(tolerance);
    return ray(Solid(brep, false), origin, direction, tolerance);
}

RayResult ray(const Solid& solid, const Point& origin, const Vector& direction, double tolerance) {
    check_tolerance(tolerance);
    if (!finite(origin) || !std::isfinite(direction[0]) || !std::isfinite(direction[1]) ||
        !std::isfinite(direction[2]) || std::max({std::abs(direction[0]), std::abs(direction[1]),
            std::abs(direction[2])}) == 0.0 || !solid.valid)
        throw std::invalid_argument("BRep ray requires valid geometry and a finite nonzero direction");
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
    std::vector<std::pair<int, Vector>> grazed;
    const State boundary = boundary_state(solid, query, tolerance, grazed);
    if (boundary != State::Outside)
        return boundary;
    const std::array<Vector, 7> directions = {
        Vector(1.0, 0.371, 0.529), Vector(-0.217, 1.0, 0.413), Vector(0.319, -0.271, 1.0),
        Vector(-1.0, 0.723, -0.219), Vector(0.613, -1.0, -0.417), Vector(-0.531, -0.337, -1.0), Vector(1.0, 1.0, 1.0)
    };
    // Two rays must agree: one alone can slip between the faces a loose edge joins and miss the crossing there.
    int inside = 0, outside = 0;
    for (const Vector& direction : directions) {
        const State current = ray_state(cast(solid, {query, direction, tolerance}, grazed), tolerance);
        if (current == State::Boundary)
            return current;
        inside += current == State::Inside;
        outside += current == State::Outside;
        if (std::max(inside, outside) == 2)
            break;
    }
    return inside == outside ? State::Unknown : inside > outside ? State::Inside : State::Outside;
}

}
