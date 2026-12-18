#include "bop_ff.h"
#include "bop_ds.h"
#include "closest.h"
#include "curve_intersection.h"
#include "flat_bvh.h"
#include "intersection_analytic.h"
#include "nurbs_coincidence.h"
#include "nurbs_implicit.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <unordered_map>

namespace laika_cpp::bop_ff {
namespace {

using X = std::array<double, 4>;
using P3 = laika_cpp::Point;
constexpr double infinity = std::numeric_limits<double>::infinity();

// The most |Su|, |Sv|, |Suu|, |Suv| and |Svv| reach over each span of a NURBS surface.
struct Paces {
    std::array<std::vector<double>, 2> knots;
    std::vector<std::array<double, 5>> most;
};

struct Side {
    const Surface* raw = nullptr;
    mutable const NurbsSurface* full = nullptr;
    mutable NurbsSurface surface;
    mutable bool has_surface = false;
    mutable double hull_flat = -1.0;
    mutable Paces paces;
    Surface form; // an analytic surface over the box of the face, `surface` its NURBS
    bool analytic = false;
    std::array<double, 4> box{};
    std::array<bool, 2> closed{};
    nurbs_implicit::Implicit implicit;
    double size = 0.0;
    const NurbsSurface& full_nurbs() const {
        if (!full)
            full = &raw->nurbs();
        return *full;
    }
    const NurbsSurface& nurbs() const {
        if (!has_surface) {
            surface = form.nurbs();
            has_surface = true;
        }
        return surface;
    }
    double flatness() const {
        if (hull_flat >= 0.0)
            return hull_flat;
        const NurbsSurface& a = full_nurbs();
        const P3 origin = a.get_cv(0, 0);
        Vector axis;
        for (int i = 0; i < a.cv_count(0); ++i)
            for (int j = 0; j < a.cv_count(1); ++j) {
                const Vector cand = a.get_cv(i, j) - origin;
                if (cand.magnitude() > axis.magnitude())
                    axis = cand;
            }
        Vector normal;
        for (int i = 0; i < a.cv_count(0); ++i)
            for (int j = 0; j < a.cv_count(1); ++j) {
                const Vector cand = axis.cross(a.get_cv(i, j) - origin);
                if (cand.magnitude() > normal.magnitude())
                    normal = cand;
            }
        if (!normal.normalize_self())
            return hull_flat = infinity;
        double worst = 0.0;
        for (int i = 0; i < a.cv_count(0); ++i)
            for (int j = 0; j < a.cv_count(1); ++j) {
                const double d = std::abs((a.get_cv(i, j) - origin).dot(normal));
                if (!(a.weight(i, j) > 0.0) || !std::isfinite(d))
                    return hull_flat = infinity;
                worst = std::max(worst, d);
            }
        return hull_flat = worst;
    }
    bool elementary() const { return analytic && form.kind() <= Surface::Kind::Torus; }
    /// The true parameters under (u, v) of `surface`
    P3 true_uv(double u, double v) const { return analytic ? bop::true_parameters(form, u, v) : P3(u, v, 0); }
    /// The point at true parameters
    P3 at(const P3& uv) const { return analytic ? form.point_at(uv[0], uv[1]) : full_nurbs().point_at(uv[0], uv[1]); }
};

struct Jet {
    xyz p, du, dv;
};

struct Node {
    X x;
    xyz p;
};

struct Context {
    const Side& a;
    const Side& b;
    double tol, size, eps, h0, hmin, hmax;
    double flat = 1e-6;
    std::vector<xyz> through{};
};

struct Constraint {
    int k = -2; // -2 none, -1 plane (p - origin).dir = h, else parameter k held at value (and k2 at value2 when >= 0)
    double value = 0.0;
    xyz origin{}, dir{};
    double h = 0.0;
    int k2 = -1;
    double value2 = 0.0;
};

Jet jet(const NurbsSurface& s, double u, double v) {
    std::array<xyz, 6> d{};
    s.jet(u, v, 1, d);
    return {d[0], d[2], d[1]}; // jet writes S, Sv, Su
}

xyz unit(const xyz& v) {
    const double l = v.length();
    return l > 0 ? v / l : v;
}

// The diagonal of the control net's box.
double diagonal(const NurbsSurface& s) {
    std::array<double, 6> hull = {infinity, -infinity, infinity, -infinity, infinity, -infinity};
    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j) {
            const P3 q = s.get_cv(i, j);
            for (int k = 0; k < 3; ++k) {
                hull[2 * k] = std::min(hull[2 * k], q[k]);
                hull[2 * k + 1] = std::max(hull[2 * k + 1], q[k]);
            }
        }
    return std::hypot(hull[1] - hull[0], hull[3] - hull[2], hull[5] - hull[4]);
}

// The range of one coordinate of a pcurve: its control points for a polyline, else samples refined at both extremes.
std::pair<double, double> extent(const NurbsCurve& c, int d) {
    std::pair<double, double> range = {infinity, -infinity};
    if (c.degree() == 1) {
        for (int i = 0; i < c.cv_count(); ++i)
            range = {std::min(range.first, c.get_cv(i)[d]), std::max(range.second, c.get_cv(i)[d])};
        return range;
    }
    // A face's box is asked for every pair the face is in: the ranges found are kept, of a curve that is the same knot by knot and control point by control point.
    struct Kept {
        std::array<int, 6> layout;
        std::vector<double> knots, cv;
        std::pair<double, double> range;
    };
    thread_local std::unordered_map<std::uint64_t, std::vector<Kept>> kept;
    const std::array<int, 6> layout = {c.m_dim, static_cast<int>(c.m_is_rat), c.m_order, c.m_cv_count, c.m_cv_stride, d};
    std::uint64_t hash = 1469598103934665603ull;
    for (int v : layout)
        hash = (hash ^ static_cast<std::uint64_t>(v)) * 1099511628211ull;
    for (const std::vector<double>* values : {&c.m_nurbsknot, &c.m_cv})
        for (double v : *values)
            hash = (hash ^ std::bit_cast<std::uint64_t>(v)) * 1099511628211ull;
    if (kept.size() > 8192)
        kept.clear();
    std::vector<Kept>& same = kept[hash];
    for (const Kept& k : same)
        if (k.layout == layout && k.knots == c.m_nurbsknot && k.cv == c.m_cv)
            return k.range;
    const int n = 8 * c.span_count();
    const double t0 = c.domain_start(), dt = (c.domain_end() - t0) / n, golden = 0.5 * (std::sqrt(5.0) - 1.0);
    for (double sign : {-1.0, 1.0}) {
        int at = 0;
        for (int i = 1; i <= n; ++i)
            if (sign * c.point_at(t0 + i * dt)[d] > sign * c.point_at(t0 + at * dt)[d])
                at = i;
        double lo = t0 + std::max(at - 1, 0) * dt, hi = t0 + std::min(at + 1, n) * dt;
        for (int it = 0; it < 40; ++it) {
            const double m1 = hi - golden * (hi - lo), m2 = lo + golden * (hi - lo);
            const bool left = sign * c.point_at(m1)[d] > sign * c.point_at(m2)[d];
            (left ? hi : lo) = left ? m2 : m1;
        }
        const double value = c.point_at(0.5 * (lo + hi))[d];
        range = {std::min(range.first, value), std::max(range.second, value)};
    }
    same.push_back({layout, c.m_nurbsknot, c.m_cv, range});
    return range;
}

// BRepTools::UVBounds: the box of the face's pcurves, the whole domain where they leave it (a face across a seam). Not grown as
// CorrectSurfaceBoundaries grows it: a section then ends on the edge it meets, not a tolerance past it.
std::pair<double, double> span_extent(const bop::Span& p, int d, double cur_lo, double cur_hi) {
    const laika_cpp::Curve& c = *p.curve;
    if (c.kind() == laika_cpp::Curve::Kind::Line) {
        const double a = p.at(0.0)[d], b = p.at(1.0)[d];
        return {std::min(a, b), std::max(a, b)};
    }
    if (c.kind() == laika_cpp::Curve::Kind::Circle || c.kind() == laika_cpp::Curve::Kind::Ellipse) {
        constexpr double two_pi = 6.28318530717958647692;
        const double lo_t = std::min(p.t0, p.t1), hi_t = std::max(p.t0, p.t1);
        const double a0 = c.point_at(lo_t)[d] + p.shift[d], a1 = c.point_at(hi_t)[d] + p.shift[d];
        std::pair<double, double> r{std::min(a0, a1), std::max(a0, a1)};
        const double rx = c.radius() * c.x()[d], ry = (c.kind() == laika_cpp::Curve::Kind::Ellipse ? c.minor() : c.radius()) * c.y()[d];
        if (std::hypot(rx, ry) > 1e-15) {
            const double ang = std::atan2(ry, rx);
            for (double cand : {ang, ang + 0.5 * two_pi}) {
                const double t = lo_t + std::fmod(std::fmod(cand - lo_t, two_pi) + two_pi, two_pi);
                if (t <= hi_t) {
                    const double v = c.point_at(t)[d] + p.shift[d];
                    r = {std::min(r.first, v), std::max(r.second, v)};
                }
            }
        }
        return r;
    }
    const NurbsCurve& nc = c.nurbs();
    double h_lo = infinity, h_hi = -infinity;
    for (int i = 0; i < nc.cv_count(); ++i) {
        const double v = nc.get_cv(i)[d] + p.shift[d];
        h_lo = std::min(h_lo, v), h_hi = std::max(h_hi, v);
    }
    if (h_lo >= cur_lo && h_hi <= cur_hi)
        return {h_lo, h_hi};
    const double lo_t = std::min(p.t0, p.t1), hi_t = std::max(p.t0, p.t1);
    if (std::abs(lo_t - nc.domain_start()) + std::abs(hi_t - nc.domain_end()) <= 1e-12 * std::max(1.0, nc.domain_end() - nc.domain_start())) {
        const auto r = extent(nc, d);
        return {r.first + p.shift[d], r.second + p.shift[d]};
    }
    return extent(p.copy().nurbs(), d);
}

nurbs_implicit::Implicit analytic_implicit(const Surface& s) {
    const P3 o = s.origin();
    const Vector z = s.z().normalized();
    switch (s.kind()) {
    case Surface::Kind::Plane: return {1, {o[0], o[1], o[2]}, {z[0], z[1], z[2]}, 0.0, 0.0};
    case Surface::Kind::Sphere: return {2, {o[0], o[1], o[2]}, {z[0], z[1], z[2]}, s.radius(), 0.0};
    case Surface::Kind::Cylinder: return {3, {o[0], o[1], o[2]}, {z[0], z[1], z[2]}, s.radius(), 0.0};
    case Surface::Kind::Cone: {
        const P3 apex = o - z * (s.radius() / std::tan(s.minor()));
        return {4, {apex[0], apex[1], apex[2]}, {z[0], z[1], z[2]}, std::abs(s.minor()), 0.0};
    }
    case Surface::Kind::Torus:
        return s.radius() >= s.minor() ? nurbs_implicit::Implicit{5, {o[0], o[1], o[2]}, {z[0], z[1], z[2]}, s.radius(), s.minor()} : nurbs_implicit::Implicit{};
    default: return {};
    }
}

std::array<double, 4> uv_box(const BRep& brep, int face) {
    const BRepFace& f = brep.m_faces[face];
    if (const Surface& form = brep.m_surfaces[f.surface_index]; form.kind() != Surface::Kind::Nurbs) {
        // An analytic surface is whole: the box of the pcurves over their ranges, wherever it lies; an angle over no more than its turn.
        std::array<double, 4> box = {infinity, -infinity, infinity, -infinity};
        for (const BRepRef& w : f.wires)
            for (const BRepRef& e : brep.m_wires[w.index].edges) {
                const bop::Span pf = bop::pcurve_span(brep, e.index, face, BRepOrientation::Forward);
                const bop::Span pr = bop::pcurve_span(brep, e.index, face, BRepOrientation::Reversed);
                const bool same = pf.curve && pr.curve && pf.curve.get() == pr.curve.get() && pf.shift == pr.shift
                    && std::minmax(pf.t0, pf.t1) == std::minmax(pr.t0, pr.t1);
                for (const bop::Span* p : {&pf, &pr}) {
                    if (!p->curve || (same && p == &pr))
                        continue;
                    for (int d = 0; d < 2; ++d) {
                        const std::pair<double, double> range = span_extent(*p, d, box[2 * d], box[2 * d + 1]);
                        box[2 * d] = std::min(box[2 * d], range.first), box[2 * d + 1] = std::max(box[2 * d + 1], range.second);
                    }
                }
            }
        for (int d = 0; d < 2; ++d) {
            if (!(box[2 * d + 1] - box[2 * d] > 1e-12))
                box[2 * d] = form.domain(d).first, box[2 * d + 1] = form.domain(d).second;
            if (form.period(d) > 0.0 && box[2 * d + 1] - box[2 * d] > form.period(d) * (1.0 - 1e-9))
                box[2 * d + 1] = box[2 * d] + form.period(d);
        }
        return box;
    }
    const NurbsSurface& s = brep.m_surfaces[f.surface_index].nurbs();
    std::array<double, 4> box = {s.domain(0).first, s.domain(0).second, s.domain(1).first, s.domain(1).second};
    std::array<double, 4> found = {infinity, -infinity, infinity, -infinity};
    for (const BRepRef& w : f.wires)
        for (const BRepRef& e : brep.m_wires[w.index].edges)
            for (const BRepCurveOnSurface& on : brep.m_edges[e.index].pcurves)
                if (on.surface_index == f.surface_index)
                    for (int index : {on.curve_2d_index, on.curve_2d_index_2})
                        if (index >= 0)
                            for (int d = 0; d < 2; ++d) {
                                const std::pair<double, double> range = extent(brep.m_curves_2d[index].nurbs(), d);
                                found[2 * d] = std::min(found[2 * d], range.first);
                                found[2 * d + 1] = std::max(found[2 * d + 1], range.second);
                            }
    for (int d = 0; d < 2; ++d) {
        const double span = box[2 * d + 1] - box[2 * d], lo = found[2 * d], hi = found[2 * d + 1];
        if (!(hi - lo > 1e-9 * span) || lo < box[2 * d] - 0.01 * span || hi > box[2 * d + 1] + 0.01 * span)
            continue;
        box[2 * d] = std::max(box[2 * d], lo);
        box[2 * d + 1] = std::min(box[2 * d + 1], hi);
    }
    return box;
}

double analytic_diagonal(const Surface& s, const std::array<double, 4>& box) {
    constexpr double two_pi = 6.28318530717958647692;
    const auto kind = s.kind();
    P3 lo(infinity, infinity, infinity), hi(-infinity, -infinity, -infinity);
    const auto add_pt = [&](const P3& p) {
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], p[d]), hi[d] = std::max(hi[d], p[d]);
    };
    if (kind == Surface::Kind::Plane) {
        for (double u : {box[0], box[1]})
            for (double v : {box[2], box[3]})
                add_pt(s.point_at(u, v));
        return lo.distance(hi);
    }
    std::vector<double> us = {box[0], box[1]};
    const Vector sx = s.x(), sy = s.y(), sz = s.z();
    const auto add_angle = [&](std::vector<double>& list, double a, double b, double ang) {
        const double shifted = a + std::fmod(std::fmod(ang - a, two_pi) + two_pi, two_pi);
        if (shifted <= b)
            list.push_back(shifted);
    };
    for (int d = 0; d < 3; ++d)
        if (std::hypot(sx[d], sy[d]) > 1e-15) {
            const double ang = std::atan2(sy[d], sx[d]);
            add_angle(us, box[0], box[1], ang);
            add_angle(us, box[0], box[1], ang + 0.5 * two_pi);
        }
    if (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone) {
        for (double u : us)
            for (double v : {box[2], box[3]})
                add_pt(s.point_at(u, v));
        return lo.distance(hi);
    }
    std::array<double, 3> w_lo{infinity, infinity, infinity}, w_hi{-infinity, -infinity, -infinity};
    for (double u : us) {
        const Vector w = sx * std::cos(u) + sy * std::sin(u);
        for (int d = 0; d < 3; ++d)
            w_lo[d] = std::min(w_lo[d], w[d]), w_hi[d] = std::max(w_hi[d], w[d]);
    }
    const P3 o = s.origin();
    const double major = kind == Surface::Kind::Torus ? s.radius() : 0.0;
    const double minor = kind == Surface::Kind::Torus ? s.minor() : s.radius();
    for (int d = 0; d < 3; ++d)
        for (double c : {w_lo[d], w_hi[d]}) {
            std::vector<double> vs = {box[2], box[3]};
            if (std::hypot(c, sz[d]) > 1e-15) {
                const double ang = std::atan2(sz[d], c);
                add_angle(vs, box[2], box[3], ang);
                add_angle(vs, box[2], box[3], ang + 0.5 * two_pi);
            }
            for (double v : vs) {
                const double val = o[d] + major * c + minor * (c * std::cos(v) + sz[d] * std::sin(v));
                lo[d] = std::min(lo[d], val), hi[d] = std::max(hi[d], val);
            }
        }
    return lo.distance(hi);
}

Side make_side_from_box(const BRep& brep, int face, const std::array<double, 4>& box, double tol, bool recognize = true) {
    Side side;
    const Surface& form = brep.m_surfaces[brep.m_faces[face].surface_index];
    side.raw = &form;
    side.analytic = form.kind() != Surface::Kind::Nurbs;
    const bool elementary = side.analytic && form.kind() >= Surface::Kind::Plane && form.kind() <= Surface::Kind::Torus;
    if (elementary) {
        side.form = form;
        for (int d = 0; d < 2; ++d) {
            side.form.set_domain(d, box[2 * d], box[2 * d + 1]);
            side.closed[d] = form.period(d) > 0.0 && box[2 * d + 1] - box[2 * d] >= form.period(d) * (1.0 - 1e-9);
        }
        side.box = box;
        side.implicit = analytic_implicit(form);
        side.size = analytic_diagonal(side.form, box);
        if (!side.implicit.kind && recognize)
            side.implicit = nurbs_implicit::recognize(side.nurbs(), tol);
        return side;
    }
    side.full = &form.nurbs();
    if (side.analytic) {
        side.form = form;
        for (int d = 0; d < 2; ++d) {
            side.form.set_domain(d, box[2 * d], box[2 * d + 1]);
            const std::pair<double, double> domain = side.full->domain(d);
            side.closed[d] = form.period(d) > 0.0 ? box[2 * d + 1] - box[2 * d] >= form.period(d) * (1.0 - 1e-9)
                                                  : box[2 * d] <= domain.first && box[2 * d + 1] >= domain.second && side.full->is_closed(d);
        }
        side.surface = side.form.nurbs();
        side.has_surface = true;
        side.box = box;
        side.implicit = analytic_implicit(form);
    } else {
        side.surface = *side.full;
        side.has_surface = true;
        for (int d = 0; d < 2; ++d) {
            const std::pair<double, double> domain = side.full->domain(d);
            const bool whole = box[2 * d] <= domain.first && box[2 * d + 1] >= domain.second;
            NurbsSurface trimmed = side.surface;
            if (!whole && trimmed.trim(d, {box[2 * d], box[2 * d + 1]}))
                side.surface = trimmed;
            side.box[2 * d] = side.surface.domain(d).first;
            side.box[2 * d + 1] = side.surface.domain(d).second;
            side.closed[d] = whole && side.full->is_closed(d);
        }
    }
    if (!side.implicit.kind && recognize)
        side.implicit = nurbs_implicit::recognize(side.surface, tol);
    side.size = diagonal(side.surface);
    return side;
}

// The distance from p to the plane, sphere, cylinder, cone or torus.
double implicit_gap(const nurbs_implicit::Implicit& f, const xyz& p) {
    const xyz axis{f.axis[0], f.axis[1], f.axis[2]};
    const xyz d = p - xyz{f.point[0], f.point[1], f.point[2]};
    const double z = d.dot(axis), rho = (d - axis * z).length();
    switch (f.kind) {
    case 1: return std::abs(z);
    case 2: return std::abs(d.length() - f.radius);
    case 3: return std::abs(rho - f.radius);
    case 4: return d.length() * std::abs(std::sin(std::min(std::atan2(rho, std::abs(z)) - f.radius, Tolerance::PI / 2)));
    default: return std::min(std::abs(std::hypot(rho - f.radius, z) - f.minor), std::abs(std::hypot(rho + f.radius, z) - f.minor));
    }
}

// Samples of a box of a against b: how many lie within tol of b inside its box, -1 once one lies farther.
int covered(const Side& a, const std::array<double, 4>& box, const Side& b, double tol) {
    const int n = 9;
    int inside = 0;
    const bool a_elem = a.analytic && a.form.kind() >= Surface::Kind::Plane && a.form.kind() <= Surface::Kind::Torus;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const int si = (i + n / 2) % n, sj = (j + n / 2) % n;
            const double u_s = box[0] + (si + 0.5) / n * (box[1] - box[0]), v_s = box[2] + (sj + 0.5) / n * (box[3] - box[2]);
            const xyz p = a_elem ? xyz(a.form.point_at(u_s, v_s)) : a.nurbs().point(u_s, v_s);
            if (b.implicit.kind) {
                if (implicit_gap(b.implicit, p) > tol)
                    return -1;
                ++inside;
                continue;
            }
            const auto [u, v, gap] = Closest::surface_point(b.nurbs(), P3(p));
            const double eu = 1e-9 * (b.box[1] - b.box[0]), ev = 1e-9 * (b.box[3] - b.box[2]);
            if (u <= b.box[0] + eu || u >= b.box[1] - eu || v <= b.box[2] + ev || v >= b.box[3] - ev)
                continue;
            if (gap > tol)
                return -1;
            ++inside;
        }
    return inside;
}

// IntPatch TangentFaces: one surface within tol of the other wherever the faces' boxes lie over each other.
bool same_domain(const Side& a, const Side& b, double tol) {
    if (a.implicit.kind && b.implicit.kind) {
        if (a.implicit.kind != b.implicit.kind)
            return false;
        if (a.analytic && b.analytic)
            return covered(a, a.box, b, tol) > 0;
    }
    const NurbsSurface &fa = a.full_nurbs(), &fb = b.full_nurbs();
    nurbs_coincidence::ParameterMap mapping;
    const bool same_dom = fa.domain(0) == fb.domain(0) && fa.domain(1) == fb.domain(1);
    const bool mid_near = same_dom && (fa.point(0.5 * (fa.domain(0).first + fa.domain(0).second), 0.5 * (fa.domain(1).first + fa.domain(1).second))
        - fb.point(0.5 * (fb.domain(0).first + fb.domain(0).second), 0.5 * (fb.domain(1).first + fb.domain(1).second))).length() <= tol;
    if (nurbs_coincidence::same_parameters(fa, fb, tol) || nurbs_coincidence::parameter_mapping(fa, fb, tol, mapping)
        || (mid_near && nurbs_coincidence::common_basis_agreement(fa, fb, tol))
        || (a.flatness() <= 0.125 * tol && b.flatness() <= 0.125 * tol && nurbs_coincidence::coplanar(fa, fb, tol)))
        return true;
    if (a.implicit.kind && b.implicit.kind)
        return covered(a, a.box, b, tol) > 0;
    const int ab = covered(a, a.box, b, tol), ba = ab < 0 ? -1 : covered(b, b.box, a, tol);
    return ab >= 0 && ba >= 0 && std::max(ab, ba) >= 9;
}

// Into the boxes; around the seam of a closed face when wrap is set.
void clamp(const Context& c, X& x, bool wrap = false) {
    for (int k = 0; k < 4; ++k) {
        const Side& s = k < 2 ? c.a : c.b;
        const double lo = s.box[2 * (k % 2)], hi = s.box[2 * (k % 2) + 1];
        x[k] = wrap && s.closed[k % 2] ? lo + std::fmod(std::fmod(x[k] - lo, hi - lo) + (hi - lo), hi - lo) : std::clamp(x[k], lo, hi);
    }
}

// Midway between the two surfaces, and how far that is from each.
xyz point(const Context& c, const X& x) {
    return (c.a.nurbs().point(x[0], x[1]) + c.b.nurbs().point(x[2], x[3])) * 0.5;
}

double half_gap(const Context& c, const X& x) {
    return 0.5 * (c.a.nurbs().point(x[0], x[1]) - c.b.nurbs().point(x[2], x[3])).length();
}

// The length on its surface of a step dk of parameter k.
double travel(const Context& c, const X& x, int k, double dk) {
    const Jet j = k < 2 ? jet(c.a.nurbs(), x[0], x[1]) : jet(c.b.nurbs(), x[2], x[3]);
    return (k % 2 ? j.dv : j.du).length() * std::abs(dk);
}

// The unit section direction na x nb and the sine of the angle between the surfaces.
xyz tangent(const Context& c, const X& x, double& sine) {
    const Jet ja = jet(c.a.nurbs(), x[0], x[1]), jb = jet(c.b.nurbs(), x[2], x[3]);
    const xyz t = unit(ja.du.cross(ja.dv)).cross(unit(jb.du.cross(jb.dv)));
    sine = t.length();
    return unit(t);
}

double residual(const Context& c, const X& x, const Constraint& con, std::array<double, 4>& r, std::array<X, 4>& J) {
    const Jet ja = jet(c.a.nurbs(), x[0], x[1]), jb = jet(c.b.nurbs(), x[2], x[3]);
    const xyz f = ja.p - jb.p;
    const std::array<xyz, 4> columns = {ja.du, ja.dv, -jb.du, -jb.dv};
    for (int i = 0; i < 3; ++i) {
        r[i] = f[i];
        for (int j = 0; j < 4; ++j)
            J[i][j] = columns[j][i];
    }
    r[3] = 0.0;
    J[3] = {0, 0, 0, 0};
    if (con.k == -1) {
        r[3] = (ja.p - con.origin).dot(con.dir) - con.h;
        J[3] = {ja.du.dot(con.dir), ja.dv.dot(con.dir), 0, 0};
    } else if (con.k >= 0) {
        const double speed = std::max(columns[con.k].length(), 1e-12 * c.size);
        r[3] = (x[con.k] - con.value) * speed;
        J[3][con.k] = speed;
    }
    return f.length();
}

double bound(const Context& c, int k, int end) {
    return (k < 2 ? c.a : c.b).box[2 * (k % 2) + end];
}

bool solve(std::array<std::array<double, 5>, 4>& m, X& out) {
    for (int i = 0; i < 4; ++i) {
        int pivot = i;
        for (int k = i + 1; k < 4; ++k)
            if (std::abs(m[k][i]) > std::abs(m[pivot][i]))
                pivot = k;
        if (!(std::abs(m[pivot][i]) > 1e-300))
            return false;
        std::swap(m[i], m[pivot]);
        for (int k = i + 1; k < 4; ++k) {
            const double f = m[k][i] / m[i][i];
            for (int j = i; j < 5; ++j)
                m[k][j] -= f * m[i][j];
        }
    }
    for (int i = 3; i >= 0; --i) {
        double s = m[i][4];
        for (int j = i + 1; j < 4; ++j)
            s -= m[i][j] * out[j];
        out[i] = s / m[i][i];
    }
    return std::isfinite(out[0] + out[1] + out[2] + out[3]);
}

// Levenberg-Marquardt on Sa(u, v) = Sb(s, t) and the constraint; gap is the distance left between the surfaces.
bool correct(const Context& c, X& x, const Constraint& con, double& gap, bool wrap = false) {
    if (con.k2 >= 0)
        x[con.k2] = con.value2;
    std::array<double, 4> r{};
    std::array<X, 4> J{};
    gap = residual(c, x, con, r, J);
    double norm = r[0] * r[0] + r[1] * r[1] + r[2] * r[2] + r[3] * r[3], lambda = 1e-9;
    for (int it = 0; it < 60 && norm > 0.0; ++it) {
        if (norm <= c.eps * c.eps) {
            const xyz na = unit(xyz{J[0][0], J[1][0], J[2][0]}.cross(xyz{J[0][1], J[1][1], J[2][1]}));
            const xyz nb = unit(xyz{J[0][2], J[1][2], J[2][2]}.cross(xyz{J[0][3], J[1][3], J[2][3]}));
            if (con.k < 0 || na.cross(nb).length() >= 1e-2)
                break;
        }
        // A parameter on its box bound that the step would push out stays there (active set).
        std::array<bool, 4> held{};
        if (con.k2 >= 0)
            held[con.k2] = true;
        X dx{};
        bool solved = false;
        for (int pass = 0; pass < 4; ++pass) {
            std::array<std::array<double, 5>, 4> m{};
            double scale = 0.0;
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 4; ++j)
                    for (int k = 0; k < 4; ++k)
                        m[i][j] += held[i] || held[j] ? 0.0 : J[k][i] * J[k][j];
                for (int k = 0; k < 4; ++k)
                    m[i][4] -= held[i] ? 0.0 : J[k][i] * r[k];
                scale = std::max(scale, m[i][i]);
            }
            for (int i = 0; i < 4; ++i)
                m[i][i] = held[i] ? 1.0 : m[i][i] + lambda * (m[i][i] + 1e-12 * scale);
            if (!(solved = solve(m, dx)))
                break;
            bool more = false;
            for (int k = 0; k < 4; ++k)
                if (!held[k] && !(wrap && (k < 2 ? c.a : c.b).closed[k % 2])
                    && ((x[k] <= bound(c, k, 0) && dx[k] < 0) || (x[k] >= bound(c, k, 1) && dx[k] > 0)))
                    held[k] = more = true;
            if (!more)
                break;
        }
        if (!solved) {
            if (norm <= c.eps * c.eps)
                break;
            lambda *= 10;
            continue;
        }
        X y = {x[0] + dx[0], x[1] + dx[1], x[2] + dx[2], x[3] + dx[3]};
        clamp(c, y, wrap);
        std::array<double, 4> r2{};
        std::array<X, 4> J2{};
        double gap2 = residual(c, y, con, r2, J2);
        double norm2 = r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2] + r2[3] * r2[3];
        // A step along a curved tangent valley bends off the tangent plane; one orthogonal Gauss-Newton step brings it back onto the floor.
        if (norm2 >= norm && lambda <= 1e-5 && gap <= 1e-2 * c.size) {
            const xyz na = unit(xyz{J[0][0], J[1][0], J[2][0]}.cross(xyz{J[0][1], J[1][1], J[2][1]}));
            const xyz nb = unit(xyz{J[0][2], J[1][2], J[2][2]}.cross(xyz{J[0][3], J[1][3], J[2][3]}));
            X step{}, w{};
            double denom = 0.0, scale = 0.0;
            std::array<std::array<double, 5>, 4> m{};
            for (int i = 0; i < 4 && na.cross(nb).length() < 0.1; ++i) {
                const Side& s = i < 2 ? c.a : c.b;
                step[i] = wrap && s.closed[i % 2] ? dx[i] : y[i] - x[i];
                for (int j = 0; j < 4; ++j)
                    for (int k = 0; k < 4; ++k)
                        m[i][j] += held[i] || held[j] ? 0.0 : J2[k][i] * J2[k][j];
                for (int k = 0; k < 4; ++k)
                    m[i][4] -= held[i] ? 0.0 : J2[k][i] * r2[k];
                w[i] = m[i][i] * step[i];
                denom += w[i] * step[i];
                scale = std::max(scale, m[i][i]);
            }
            if (denom > 0.0) {
                const double mu = std::min(lambda, 1e-9);
                for (int i = 0; i < 4; ++i) {
                    if (held[i]) {
                        m[i][i] = 1.0;
                        continue;
                    }
                    for (int j = 0; j < 4; ++j)
                        if (!held[j])
                            m[i][j] += w[i] * w[j] / denom;
                    m[i][i] += mu * (m[i][i] + 1e-12 * scale);
                }
                X dx2{};
                if (solve(m, dx2)) {
                    X z = {y[0] + dx2[0], y[1] + dx2[1], y[2] + dx2[2], y[3] + dx2[3]};
                    clamp(c, z, wrap);
                    std::array<double, 4> r3{};
                    std::array<X, 4> J3{};
                    const double gap3 = residual(c, z, con, r3, J3);
                    const double norm3 = r3[0] * r3[0] + r3[1] * r3[1] + r3[2] * r3[2] + r3[3] * r3[3];
                    if (norm3 < norm)
                        y = z, r2 = r3, J2 = J3, gap2 = gap3, norm2 = norm3;
                }
            }
        }
        if (norm2 < norm) {
            bool still = true;
            for (int k = 0; k < 4; ++k) {
                const Side& s = k < 2 ? c.a : c.b;
                still = still && std::abs(y[k] - x[k]) <= 1e-15 * (s.box[2 * (k % 2) + 1] - s.box[2 * (k % 2)]);
            }
            x = y, r = r2, J = J2, norm = norm2, gap = gap2;
            lambda = std::max(lambda * 0.1, 1e-15);
            if (still)
                break;
        } else if (norm <= c.eps * c.eps || (lambda *= 10) > 1e10) {
            break;
        }
    }
    return gap <= c.tol && std::abs(r[3]) <= c.tol;
}

// Where the surfaces are nearly tangent on a box bound k and a second bound lies within reach, holding both pins the corner they share.
void snap_corner(const Context& c, int k, X& y, double& gap, const xyz* from = nullptr, const xyz* dir = nullptr) {
    double sine = 0.0;
    tangent(c, y, sine);
    if (sine >= 1e-2)
        return;
    const xyz py = point(c, y);
    for (int i = 0; i < 4; ++i)
        for (int end = 0; end < 2; ++end) {
            if (i == k)
                continue;
            const double b = bound(c, i, end);
            if (travel(c, y, i, b - y[i]) > std::sqrt(c.tol * c.size))
                continue;
            X z = y;
            double gap2 = 0.0;
            if (!correct(c, z, {k, y[k], {}, {}, 0.0, i, b}, gap2) || gap2 > std::max(2.0 * gap, 100.0 * c.eps))
                continue;
            if (from && dir && (point(c, z) - *from).cross(*dir).length() > (py - *from).cross(*dir).length() + c.tol)
                continue;
            y = z, gap = gap2;
            return;
        }
}

// The parameter steps that move both surfaces by the 3D step, first order.
X predict(const Context& c, const X& x, const xyz& step) {
    X y = x;
    for (int s = 0; s < 2; ++s) {
        const Jet j = s ? jet(c.b.nurbs(), x[2], x[3]) : jet(c.a.nurbs(), x[0], x[1]);
        const double e = j.du.dot(j.du), f = j.du.dot(j.dv), g = j.dv.dot(j.dv), det = e * g - f * f;
        if (!(det > 1e-30 * e * g))
            continue;
        const double p = j.du.dot(step), q = j.dv.dot(step);
        y[2 * s] += (g * p - f * q) / det;
        y[2 * s + 1] += (e * q - f * p) / det;
    }
    return y;
}


// The first box bound the straight move from x to y crosses: its fraction of the move, or 2 with k = -1.
double crossing(const Context& c, const X& x, const X& y, int& k, double& value) {
    double first = 2.0;
    k = -1;
    for (int i = 0; i < 4; ++i)
        for (int end = 0; end < 2; ++end) {
            const double b = bound(c, i, end);
            if (end ? y[i] > b : y[i] < b) {
                const double f = (b - x[i]) / (y[i] - x[i]);
                if (f < first)
                    first = std::max(f, 0.0), k = i, value = b;
            }
        }
    return first;
}

// The bound y reached from x, -1 when it reached none.
int touched(const Context& c, const X& x, const X& y) {
    for (int k = 0; k < 4; ++k)
        for (int end = 0; end < 2; ++end) {
            const double b = bound(c, k, end), e = 1e-12 * std::abs(bound(c, k, 1) - bound(c, k, 0));
            if (std::abs(y[k] - b) <= e && std::abs(x[k] - b) > e)
                return k;
        }
    return -1;
}

enum class Stop { Stuck, Closed, Exit };

Node midpoint(const Context& c, const Node& a, const Node& b, bool* on = nullptr, double f = 0.5);
bool level(const Context& c, const X& x, double sine);
bool touch(const Context& c, Node& n);

// IntWalk_PWalking: march from nodes.back() along dir until a box bound, back to loop's start, or no step converges.
Stop walk(const Context& c, std::vector<Node>& nodes, xyz dir, const Node* loop, int& exit, xyz& last) {
    double h = c.h0;
    const xyz start_dir = dir;
    while (nodes.size() < 20000) {
        const Node cur = nodes.back();
        double sine = 0.0;
        xyz t = tangent(c, cur.x, sine);
        const bool against = t.dot(dir) < 0;
        // Beside a flat crossing of two branches a direction well off the chord walked so far is the other branch's.
        if (level(c, cur.x, sine) || (sine < c.flat && std::abs(t.dot(dir)) < 0.98))
            t = dir;
        else if (against)
            t = -t;
        bool moved = false;
        while (!moved && h >= c.hmin) {
            X guess = predict(c, cur.x, t * h);
            // A step along a bound stays on it: only one that heads out of the box, or at any angle over a seam, ends the line there.
            const auto heading = [&](int i) { return (i < 2 ? c.a : c.b).closed[i % 2] ? 1e-6 : 1e-2; };
            for (int i = 0; i < 4; ++i)
                if ((guess[i] < bound(c, i, 0) || guess[i] > bound(c, i, 1)) && travel(c, cur.x, i, guess[i] - cur.x[i]) <= heading(i) * h)
                    guess[i] = std::clamp(guess[i], bound(c, i, 0), bound(c, i, 1));
            // The cross product of the normals keeps its sense along a branch of the section and has the other sense on the branch that passes it where the surfaces all but touch, with no point of the section between the two. A step that landed there is cut back to the last point of its own branch, found by halving, and the section turns from it; where the two meet, the surfaces touch and the section runs on through. 0 for a step along its branch, 1 for one to retry shorter, 2 where the walk moved to the cut.
            const auto cut_back = [&](const X& y, const xyz& p) {
                double s2 = 0.0, sm = 0.0;
                const xyz t2 = tangent(c, y, s2);
                if (sine < c.flat || s2 < c.flat || (t2.dot(t) < 0) == against)
                    return 0;
                Node own = cur, other{y, p};
                bool apart = true;
                for (int it = 0; it < 48 && (other.p - own.p).length() > c.eps; ++it) {
                    const Node mid = midpoint(c, own, other);
                    const xyz tm = tangent(c, mid.x, sm);
                    const bool on = half_gap(c, mid.x) <= 1e3 * c.eps;
                    apart = apart && (!on || sm >= c.flat);
                    (on && (tm.dot(t) < 0) == against ? own : other) = mid;
                }
                if (Node at = own; touch(c, at) && (at.p - cur.p).dot(t) > c.hmin) {
                    last = unit(at.p - cur.p), dir = last * (2 * t.dot(last)) - t, moved = true;
                    nodes.push_back(at);
                    return 2;
                }
                if (!apart)
                    return 0;
                // Between two branches so near the halving stops off its own by its residue over a small sine: straight across the branch it lands on it.
                X on = own.x;
                if (double left = 0.0; correct(c, on, {-1, 0.0, own.p, tangent(c, own.x, sm), 0.0}, left))
                    own = {on, point(c, on)};
                if ((own.p - cur.p).length() <= c.hmin)
                    return 1;
                const xyz to = tangent(c, own.x, sm);
                nodes.push_back(own);
                dir = against ? -to : to, last = unit(own.p - cur.p), moved = true;
                h = std::max(c.hmin, std::min(h, (other.p - own.p).length()));
                return 2;
            };
            int k = -1;
            double value = 0.0, gap = 0.0;
            const double f = crossing(c, cur.x, guess, k, value);
            if (k >= 0) {
                X y = {cur.x[0] + f * (guess[0] - cur.x[0]), cur.x[1] + f * (guess[1] - cur.x[1]),
                       cur.x[2] + f * (guess[2] - cur.x[2]), cur.x[3] + f * (guess[3] - cur.x[3])};
                clamp(c, y);
                if (correct(c, y, {k, value}, gap)) {
                    // Next to a second bound the one the section crosses more squarely places the end: a bound it only touches leaves the end loose along it.
                    // IntWalk_PWalking::TestArret ends the line on a bound its step reaches: a point of the second bound off the way the section runs at the end is where another branch crosses it, as beside the corner of two seams where two branches cross.
                    const auto pace = [&](int i) { return travel(c, y, i, predict(c, y, t)[i] - y[i]); };
                    const auto along = [&](const X& x) {
                        double sine = 0.0;
                        const xyz to = tangent(c, y, sine), d = point(c, x) - point(c, y);
                        return d.length() <= c.tol || std::abs(unit(d).dot(sine < c.flat ? t : to)) >= 0.98;
                    };
                    for (int i = 0; i < 4; ++i)
                        for (int end = 0; end < 2; ++end) {
                            X z = y;
                            z[i] = bound(c, i, end);
                            double left = 0.0;
                            if (i != k && travel(c, y, i, z[i] - y[i]) <= std::sqrt(c.tol * c.size) && pace(i) > pace(k) && correct(c, z, {i, z[i]}, left) && left <= std::max(2.0 * gap, 100.0 * c.eps) && along(z))
                                y = z, k = i, gap = left;
                        }
                    snap_corner(c, k, y, gap, &cur.p, &t);
                    const xyz p = point(c, y), d = p - cur.p;
                    if (d.dot(t) > 0.5 * d.length() && d.length() <= 2 * h && d.length() > 0) {
                        if (const int cut = cut_back(y, p)) {
                            h *= cut == 1 ? 0.5 : 1.0;
                            continue;
                        }
                        nodes.push_back({y, p});
                        exit = k, last = unit(d);
                        return Stop::Exit;
                    }
                }
                h *= 0.5;
                continue;
            }
            X y = guess;
            const bool stepped = correct(c, y, {-1, 0.0, cur.p, t, h}, gap);
            // A step that came onto a bound keeps its length there, and flat surfaces part too little to tell: the section ends where it crosses the bound.
            if (const int on = stepped ? touched(c, cur.x, y) : -1; !stepped || (on >= 0 && !correct(c, y, {on, y[on]}, gap))) {
                h *= 0.5;
                continue;
            }
            const xyz p = point(c, y), d = p - cur.p;
            const double len = d.length();
            if (!(len > 0) || d.dot(t) < 0.98 * len) {
                h *= 0.5;
                continue;
            }
            if (const int cut = cut_back(y, p)) {
                h *= cut == 1 ? 0.5 : 1.0;
                continue;
            }
            double s2 = 0.0;
            xyz t2 = tangent(c, y, s2);
            if (!level(c, y, s2)) {
                if (t2.dot(t) < 0)
                    t2 = -t2;
                if (t2.dot(t) < 0.98) {
                    h *= 0.5;
                    continue;
                }
            } else {
                t2 = d / len;
            }
            if (loop && nodes.size() > 2 && start_dir.dot(d) > 0) {
                const double along = (loop->p - cur.p).dot(d) / (len * len);
                if (along >= 0 && along <= 1 && (cur.p + d * along - loop->p).length() <= 0.05 * len + 2 * c.tol) {
                    nodes.push_back(*loop);
                    return Stop::Closed;
                }
            }
            nodes.push_back({y, p});
            dir = t2, last = d / len, moved = true;
            const int kb = touched(c, cur.x, y);
            if (kb >= 0 && travel(c, cur.x, kb, y[kb] - cur.x[kb]) > heading(kb) * len) {
                exit = kb;
                return Stop::Exit;
            }
            if (t2.dot(t) > 0.995)
                h = std::min(1.5 * h, c.hmax);
        }
        if (!moved)
            return Stop::Stuck;
    }
    return Stop::Stuck;
}

double segment_gap(const xyz& p, const xyz& a, const xyz& b) {
    const xyz ab = b - a;
    const double l2 = ab.dot(ab);
    const double f = l2 > 0 ? std::clamp((p - a).dot(ab) / l2, 0.0, 1.0) : 0.0;
    return (a + ab * f - p).length();
}

struct MarchedLine {
    std::vector<Node> nodes;
    mutable std::vector<std::optional<xyz>> mids{};
    bool bridge = false;
};

// Whether a point of the section lies on one of the known lines; `own` where it must be a point of the line itself: another branch may pass nearer than its step tells, or begin beside its end.
bool on_lines(const Context& c, const std::vector<MarchedLine>& lines, const xyz& p, double reach = infinity, bool own = false) {
    for (const MarchedLine& ml : lines) {
        const std::vector<Node>& line = ml.nodes;
        for (size_t i = 1; i < line.size(); ++i) {
            const xyz a = line[i - 1].p, ab = line[i].p - a;
            const double length = ab.length(), gap = segment_gap(p, a, line[i].p), near = 0.05 * std::min(length, reach) + std::min(2 * c.tol, 0.25 * reach);
            if (gap <= (own && gap <= 0.25 * length ? 2 * c.tol : near))
                return true;
            // A bent step's chord is off the line by more than that: the parabola through the line's own point between the two nodes instead.
            if (gap <= 0.25 * length) {
                if (ml.mids.size() < line.size())
                    ml.mids.resize(line.size());
                if (!ml.mids[i])
                    ml.mids[i] = midpoint(c, line[i - 1], line[i]).p;
                const double f = std::clamp((p - a).dot(ab) / (length * length), 0.0, 1.0);
                const double off = (a + ab * f + (*ml.mids[i] - a - ab * 0.5) * (4 * f * (1 - f)) - p).length();
                if (off <= (own ? 2 * c.tol + 1e-3 * length : near))
                    return true;
                if (own && std::min(gap, off) <= near) {
                    bool on = false;
                    const Node at = midpoint(c, line[i - 1], line[i], &on, f);
                    if (on ? (at.p - p).length() <= 2 * c.tol : gap <= near)
                        return true;
                }
            }
        }
    }
    return false;
}

// From the control vectors of the homogeneous derivatives about the middle of a span's control points, by the quotient rule.
const Paces& paces(const Side& side) {
    Paces& out = side.paces;
    if (!out.most.empty())
        return out;
    using H = std::array<double, 4>;
    const NurbsSurface& s = side.nurbs();
    const std::array<int, 2> n = {s.cv_count(0), s.cv_count(1)}, p = {s.degree(0), s.degree(1)};
    // The control points, then the control vectors of Su, Sv, Suu, Suv and Svv, net k made from net (k - 1) / 2.
    constexpr std::array<std::array<int, 2>, 6> order = {{{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}}};
    std::array<std::vector<H>, 6> nets;
    nets.fill(std::vector<H>(n[0] * n[1]));
    for (int i = 0; i < n[0]; ++i)
        for (int j = 0; j < n[1]; ++j) {
            const double* cv = s.m_cv.data() + i * s.m_cv_stride[0] + j * s.m_cv_stride[1];
            nets[0][i * n[1] + j] = {cv[0], cv[1], cv[2], s.m_is_rat ? cv[3] : 1.0};
        }
    for (int k = 1; k < 6; ++k) {
        const int d = k == 1 || k == 3 ? 0 : 1, times = order[k][d] - 1;
        for (int i = 0; i < n[0] - order[k][0]; ++i)
            for (int j = 0; j < n[1] - order[k][1]; ++j) {
                const double* knot = s.m_nurbsknot[d].data() + (d ? j : i);
                const double span = knot[p[d]] - knot[times], f = span > 0.0 ? (p[d] - times) / span : 0.0;
                const H &lo = nets[(k - 1) / 2][i * n[1] + j], &hi = nets[(k - 1) / 2][(d ? i : i + 1) * n[1] + (d ? j + 1 : j)];
                for (int l = 0; l < 4; ++l)
                    nets[k][i * n[1] + j][l] = (hi[l] - lo[l]) * f;
            }
    }
    std::array<std::vector<int>, 2> spans;
    for (int d = 0; d < 2; ++d)
        for (int i = 0; i + p[d] < n[d]; ++i)
            if (const double* knot = s.m_nurbsknot[d].data() + i + p[d]; knot[0] > knot[-1]) {
                if (spans[d].empty())
                    out.knots[d].push_back(knot[-1]);
                out.knots[d].push_back(knot[0]);
                spans[d].push_back(i);
            }
    for (int i0 : spans[0])
        for (int j0 : spans[1]) {
            const auto each = [&](int k, const auto& visit) {
                for (int i = i0; i <= i0 + p[0] - order[k][0]; ++i)
                    for (int j = j0; j <= j0 + p[1] - order[k][1]; ++j)
                        visit(xyz{nets[k][i * n[1] + j][0], nets[k][i * n[1] + j][1], nets[k][i * n[1] + j][2]}, nets[k][i * n[1] + j][3]);
            };
            xyz o{};
            double least = infinity, r = 0.0;
            each(0, [&](const xyz& h, double w) { o += h / (w * (p[0] + 1) * (p[1] + 1)), least = std::min(least, w); });
            each(0, [&](const xyz& h, double w) { r = std::max(r, (h / w - o).length()); });
            std::array<double, 6> a{}, w{};
            for (int k = 1; k < 6; ++k)
                each(k, [&](const xyz& h, double hw) { a[k] = std::max(a[k], (h - o * hw).length() + r * std::abs(hw)), w[k] = std::max(w[k], std::abs(hw)); });
            const double su = a[1] / least, sv = a[2] / least;
            out.most.push_back({su, sv, (a[3] + 2.0 * w[1] * su) / least, (a[4] + w[1] * sv + w[2] * su) / least, (a[5] + 2.0 * w[2] * sv) / least});
            if (!(least > 0.0))
                out.most.back().fill(infinity);
        }
    return out;
}

// A piece of a patch: no farther than bend[0] + bend[1] from the parallelogram p + a d[0] + b d[1], |a|, |b| <= 1.
struct Piece {
    std::array<double, 4> box;
    xyz p;
    std::array<xyz, 2> d{};
    std::array<double, 2> bend{};
};

Piece piece(const Side& side, const std::array<double, 4>& box) {
    const double hu = 0.5 * (box[1] - box[0]), hv = 0.5 * (box[3] - box[2]);
    std::array<double, 5> most{};
    std::array<xyz, 6> j{};
    bool smooth = true;
    if (side.elementary()) {
        const Surface& f = side.form;
        const double r = std::abs(f.radius()), q = std::abs(f.minor()), s = std::sin(f.minor()), rho = std::max(std::abs(f.radius() + box[2] * s), std::abs(f.radius() + box[3] * s));
        switch (f.kind()) {
        case Surface::Kind::Plane: most = {1, 1, 0, 0, 0}; break;
        case Surface::Kind::Cylinder: most = {r, 1, r, 0, 0}; break;
        case Surface::Kind::Cone: most = {rho, 1, rho, std::abs(s), 0}; break;
        case Surface::Kind::Sphere: most = {r, r, r, r, r}; break;
        default: most = {r + q, q, r + q, q, q}; break;
        }
        f.jet(box[0] + hu, box[2] + hv, 1, j);
    } else {
        const Paces& own = paces(side);
        std::array<std::pair<size_t, size_t>, 2> over;
        for (int d = 0; d < 2; ++d) {
            const std::vector<double>& k = own.knots[d];
            over[d].first = std::clamp<ptrdiff_t>(std::upper_bound(k.begin(), k.end(), box[2 * d]) - k.begin() - 1, 0, k.size() - 2);
            over[d].second = std::clamp<ptrdiff_t>(std::lower_bound(k.begin(), k.end(), box[2 * d + 1]) - k.begin() - 1, over[d].first, k.size() - 2);
            smooth = smooth && over[d].first == over[d].second;
        }
        for (size_t a = over[0].first; a <= over[0].second; ++a)
            for (size_t b = over[1].first; b <= over[1].second; ++b)
                for (int k = 0; k < 5; ++k)
                    most[k] = std::max(most[k], own.most[a * (own.knots[1].size() - 1) + b][k]);
        side.nurbs().jet(box[0] + hu, box[2] + hv, 1, j);
    }
    const double twist = 0.5 * most[3] * hu * hv;
    const std::array<double, 2> bend = {0.5 * most[2] * hu * hu + twist, 0.5 * most[4] * hv * hv + twist}, ball = {most[0] * hu, most[1] * hv};
    if (smooth && bend[0] + bend[1] < 0.5 * (ball[0] + ball[1]))
        return {box, j[0], {j[2] * hu, j[1] * hv}, bend};
    return {box, j[0], {}, ball};
}

// Certified: the two patches over these boxes stay farther apart than `clear`. A pair of pieces is parted along the line between
// their middles or across one of them; what is not is halved where it reaches farthest along the best of these, the nearer half
// first. False where `budget` halvings do not settle it.
bool apart(const Context& c, const std::array<double, 4>& box_a, const std::array<double, 4>& box_b, double clear, int budget) {
    struct Pair {
        std::array<Piece, 2> pieces;
        xyz axis;
        double gap;
    };
    const std::array<const Side*, 2> sides = {&c.a, &c.b};
    std::vector<Pair> open;
    const auto meet = [&](const std::array<Piece, 2>& pieces) {
        const auto& [a, b] = pieces;
        const xyz between = b.p - a.p;
        Pair pair{pieces, {}, -infinity};
        for (const xyz& n : {between, a.d[0].cross(a.d[1]), b.d[0].cross(b.d[1])})
            if (const double l = std::sqrt(n.length_squared()); l > 0.0) {
                const double reach = std::abs(n.dot(a.d[0])) + std::abs(n.dot(a.d[1])) + std::abs(n.dot(b.d[0])) + std::abs(n.dot(b.d[1]));
                const double gap = (std::abs(n.dot(between)) - reach) / l - a.bend[0] - a.bend[1] - b.bend[0] - b.bend[1];
                if (gap > clear)
                    return;
                if (gap > pair.gap)
                    pair.gap = gap, pair.axis = n / l;
            }
        open.push_back(pair);
    };
    meet({piece(c.a, box_a), piece(c.b, box_b)});
    while (!open.empty()) {
        const Pair pair = open.back();
        open.pop_back();
        double size = 0.0, most = 0.0;
        int s = 0, d = 0;
        for (int i = 0; i < 4; ++i) {
            const Piece& own = pair.pieces[i / 2];
            const double length = std::sqrt(own.d[i % 2].length_squared()), reach = std::abs(pair.axis.dot(own.d[i % 2])) + own.bend[i % 2] + 0.1 * length;
            size += length + own.bend[i % 2];
            if (reach > most)
                most = reach, s = i / 2, d = i % 2;
        }
        if (--budget < 0 || !(size > std::max(4.0 * clear, 1e-3 * c.size)) || !std::isfinite(size))
            return false;
        // At the knot nearest the middle, else there.
        std::array<double, 4> box = pair.pieces[s].box;
        const double lo = box[2 * d], hi = box[2 * d + 1];
        double cut = lo;
        for (double knot : sides[s]->paces.knots[d])
            if (knot > lo && knot < hi && std::abs(knot - 0.5 * (lo + hi)) < std::abs(cut - 0.5 * (lo + hi)))
                cut = knot;
        if (cut == lo)
            cut = 0.5 * (lo + hi);
        const size_t before = open.size();
        for (int half = 0; half < 2; ++half) {
            std::array<Piece, 2> pieces = pair.pieces;
            box[2 * d] = half ? cut : lo, box[2 * d + 1] = half ? hi : cut;
            pieces[s] = piece(*sides[s], box);
            meet(pieces);
        }
        if (open.size() == before + 2 && open[before].gap < open[before + 1].gap)
            std::swap(open[before], open[before + 1]);
    }
    return true;
}

// Seeds, IntPolyh in short: on a grid of each face, every grid line against the other surface near the cell holding its point,
// and every cell centre to its nearest point of the other surface.
std::vector<std::pair<Node, double>> seeds(const Context& c) {
    struct Grid {
        std::array<int, 2> n;
        std::vector<std::array<double, 6>> boxes;
        std::vector<X> centres;
    };
    std::array<Grid, 2> grids;
    const auto line = [](const Side& side, int d, int i, int n) { return side.box[2 * d] + i * (side.box[2 * d + 1] - side.box[2 * d]) / n; };
    for (int s = 0; s < 2; ++s) {
        const Side& side = s ? c.b : c.a;
        const NurbsSurface& ns = side.nurbs();
        Grid& g = grids[s];
        std::array<double, 2> size{};
        for (int d = 0; d < 2; ++d) {
            g.n[d] = std::clamp(2 * ns.span_count(d) + 4, 6, 16);
            X at{0.5 * (side.box[0] + side.box[1]), 0.5 * (side.box[2] + side.box[3]), 0, 0};
            for (int i = 0; i <= 8; ++i) {
                const xyz before = ns.point(at[0], at[1]);
                at[d] = line(side, d, i, 8);
                size[d] += i ? (ns.point(at[0], at[1]) - before).length() / g.n[d] : 0.0;
            }
        }
        // A strip's cells are kept no longer than four times their width: two thin faces cross in a piece shorter than a long cell, and no start from its middle reaches it.
        for (int d = 0; d < 2; ++d)
            if (size[d] > 4 * size[1 - d] && size[1 - d] > 0)
                g.n[d] = std::min(64, static_cast<int>(std::ceil(g.n[d] * size[d] / (4 * size[1 - d]))));
        for (int i = 0; i < g.n[0]; ++i)
            for (int j = 0; j < g.n[1]; ++j) {
                const double u0 = line(side, 0, i, g.n[0]), u1 = line(side, 0, i + 1, g.n[0]);
                const double v0 = line(side, 1, j, g.n[1]), v1 = line(side, 1, j + 1, g.n[1]);
                std::array<double, 6> box = {infinity, -infinity, infinity, -infinity, infinity, -infinity};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        const xyz p = ns.point(u0 + 0.5 * a * (u1 - u0), v0 + 0.5 * b * (v1 - v0));
                        for (int k = 0; k < 3; ++k)
                            box[2 * k] = std::min(box[2 * k], p[k]), box[2 * k + 1] = std::max(box[2 * k + 1], p[k]);
                    }
                const double grow = 0.25 * std::hypot(box[1] - box[0], box[3] - box[2], box[5] - box[4]) + c.tol;
                for (int k = 0; k < 3; ++k)
                    box[2 * k] -= grow, box[2 * k + 1] += grow;
                g.boxes.push_back(box);
                g.centres.push_back({0.5 * (u0 + u1), 0.5 * (v0 + v1), 0, 0});
            }
    }
    // The cells of the other grid whose boxes hold p, nearest centre first: a surface that passes p in several sheets (a helicoid's turns) holds it in cells apart.
    const auto near = [&](int s, const xyz& p) {
        std::vector<std::pair<double, int>> cells;
        for (size_t i = 0; i < grids[s].boxes.size(); ++i) {
            const std::array<double, 6>& b = grids[s].boxes[i];
            double d2 = 0.0;
            bool inside = true;
            for (int k = 0; k < 3; ++k) {
                inside = inside && b[2 * k] <= p[k] && p[k] <= b[2 * k + 1];
                const double m = p[k] - 0.5 * (b[2 * k] + b[2 * k + 1]);
                d2 += m * m;
            }
            if (inside)
                cells.push_back({d2, static_cast<int>(i)});
        }
        std::sort(cells.begin(), cells.end());
        return cells;
    };
    std::vector<std::pair<Node, double>> found;
    // A start that fails is tried again only from a cell that is no neighbour of one tried; false where no cell holds it.
    const auto attempt = [&](int s, const X& own, const Constraint& con) {
        const Side& side = s ? c.b : c.a;
        const Grid& g = grids[1 - s];
        std::vector<int> tried;
        for (const auto& [unused, cell] : near(1 - s, side.nurbs().point(own[0], own[1]))) {
            if (std::any_of(tried.begin(), tried.end(), [&](int t) { return std::abs(cell / g.n[1] - t / g.n[1]) <= 1 && std::abs(cell % g.n[1] - t % g.n[1]) <= 1; }))
                continue;
            tried.push_back(cell);
            const X& other = g.centres[cell];
            X x = s ? X{other[0], other[1], own[0], own[1]} : X{own[0], own[1], other[0], other[1]};
            double gap = 0.0, sine = 0.0;
            if (!correct(c, x, con, gap, true))
                continue;
            if (con.k >= 0 && (con.value == bound(c, con.k, 0) || con.value == bound(c, con.k, 1)))
                snap_corner(c, con.k, x, gap);
            const xyz p = point(c, x);
            if (std::any_of(found.begin(), found.end(), [&](const auto& f) { return (f.first.p - p).length() <= 1e-9 * c.size; }))
                break;
            tangent(c, x, sine);
            found.push_back({{x, p}, sine});
            break;
        }
        return !tried.empty();
    };
    for (int s = 0; s < 2; ++s) {
        const Side& side = s ? c.b : c.a;
        const Grid& g = grids[s];
        for (const X& centre : g.centres)
            attempt(s, centre, {});
        for (int d = 0; d < 2; ++d)
            for (int i = 0; i <= g.n[d]; ++i) {
                X own{side.box[0], side.box[2], 0, 0};
                own[d] = line(side, d, i, g.n[d]);
                // A start that closes lies within tol of the line and of the other surface.
                std::array<double, 4> on = side.box;
                on[2 * d] = on[2 * d + 1] = side.elementary() ? side.true_uv(own[0], own[1])[d] : own[d];
                if (apart(c, s ? c.a.box : on, s ? on : c.b.box, 3.0 * c.tol + 1e-9 * c.size, 4 * g.n[1 - d]))
                    continue;
                const int last = g.n[1 - d] - 1;
                for (int j = 0; j <= last; ++j) {
                    own[1 - d] = line(side, 1 - d, j, last + 1) + 0.5 * (side.box[3 - 2 * d] - side.box[2 - 2 * d]) / (last + 1);
                    if (attempt(s, own, {2 * s + d, own[d]}) || (j > 0 && j < last))
                        continue;
                    // Both faces may end beside a section, one to either side of it: only the ends of their lines lie near it.
                    own[1 - d] = side.box[2 - 2 * d + (j > 0)];
                    attempt(s, own, {2 * s + d, own[d]});
                }
            }
    }
    std::stable_sort(found.begin(), found.end(), [](const auto& l, const auto& r) { return l.second > r.second; });
    return found;
}

// SMLib's classes of a tangent point by the second fundamental forms: over the common tangent plane the gap between the surfaces
// is half of D11 x x + 2 D12 x y + D22 y y; its principal values and directions, false where a surface is singular.
struct Contact {
    double l1 = 0.0, l2 = 0.0;
    xyz v1{}, v2{};
};

bool contact(const Context& c, const X& x, Contact& k) {
    std::array<xyz, 6> ja{}, jb{};
    if (!c.a.nurbs().jet(x[0], x[1], 2, ja) || !c.b.nurbs().jet(x[2], x[3], 2, jb))
        return false;
    const xyz n = unit(ja[3].cross(ja[1])), e1 = unit(ja[3]), e2 = n.cross(e1);
    std::array<double, 3> D{};
    for (int s = 0; s < 2; ++s) {
        const std::array<xyz, 6>& j = s ? jb : ja; // S, Sv, Svv, Su, Suv, Suu
        const double e = j[3].dot(j[3]), f = j[3].dot(j[1]), g = j[1].dot(j[1]), det = e * g - f * f;
        if (!(det > 1e-30 * e * g))
            return false;
        std::array<std::array<double, 2>, 2> w{};
        for (int i = 0; i < 2; ++i) {
            const double p = j[3].dot(i ? e2 : e1), q = j[1].dot(i ? e2 : e1);
            w[i] = {(g * p - f * q) / det, (e * q - f * p) / det};
        }
        const auto form = [&](int i, int m) {
            return n.dot(j[5]) * w[i][0] * w[m][0] + n.dot(j[4]) * (w[i][0] * w[m][1] + w[i][1] * w[m][0]) + n.dot(j[2]) * w[i][1] * w[m][1];
        };
        D[0] += (s ? -1 : 1) * form(0, 0), D[1] += (s ? -1 : 1) * form(0, 1), D[2] += (s ? -1 : 1) * form(1, 1);
    }
    const double angle = 0.5 * std::atan2(2 * D[1], D[0] - D[2]), cs = std::cos(angle), sn = std::sin(angle);
    k.v1 = e1 * cs + e2 * sn, k.v2 = e2 * cs - e1 * sn;
    k.l1 = D[0] * cs * cs + 2 * D[1] * cs * sn + D[2] * sn * sn, k.l2 = D[0] * sn * sn - 2 * D[1] * cs * sn + D[2] * cs * cs;
    return true;
}

// The point where the surfaces touch and two branches of the section cross, by Newton on their distance from a node within the tolerance of there; false where they part.
bool touch(const Context& c, Node& n) {
    X& x = n.x;
    for (int it = 0; it < 5; ++it) {
        Contact k;
        if (!contact(c, x, k) || !(k.l1 * k.l2 < 0))
            return false;
        const Jet j = jet(c.b.nurbs(), x[2], x[3]);
        const xyz nb = unit(j.du.cross(j.dv));
        const double w = nb.dot(k.v1.cross(k.v2)), g1 = nb.dot(k.v1) / w, g2 = nb.dot(k.v2) / w;
        if (it == 0 && !(std::max(std::abs(g1 * g1 / k.l1), std::abs(g2 * g2 / k.l2)) <= 2 * c.tol))
            return false;
        x = predict(c, x, k.v1 * (-g1 / k.l1) - k.v2 * (g2 / k.l2));
        const X foot = predict(c, x, c.a.nurbs().point(x[0], x[1]) - c.b.nurbs().point(x[2], x[3]));
        x[2] = foot[2], x[3] = foot[3];
    }
    X in = x;
    clamp(c, in);
    double sine = 0.0;
    tangent(c, x, sine);
    n.p = point(c, x);
    return in == x && sine < c.flat && half_gap(c, x) <= 1e3 * c.eps;
}

// Whether a section has no direction of its own at a point: the surfaces meet so flat that a hundredth of a step on their bend parts them, not their angle.
bool level(const Context& c, const X& x, double sine) {
    Contact k;
    return sine < c.flat && (!contact(c, x, k) || sine <= 0.01 * c.h0 * std::max(std::abs(k.l1), std::abs(k.l2)));
}

// Where the form is indefinite the section crosses itself along its two null directions; otherwise only its weak axis can carry
// a tangent curve, and no step shorter than `reach` tells one from the tolerance band of a point.
std::vector<xyz> branches(const Context& c, const X& x, double& reach) {
    Contact k;
    reach = 0.0;
    if (!contact(c, x, k))
        return {};
    const double weak = std::min(std::abs(k.l1), std::abs(k.l2)), strong = std::max(std::abs(k.l1), std::abs(k.l2));
    // Surfaces that part over the first step by their angle rather than by their bend cross there, however flat.
    double sine = 0.0;
    const xyz along = tangent(c, x, sine);
    if (sine > 0.25 * c.h0 * strong)
        return {along};
    if (k.l1 * k.l2 < 0 && weak > 1e-6 * strong) {
        const std::vector<xyz> both = {unit(k.v1 * std::sqrt(std::abs(k.l2)) + k.v2 * std::sqrt(std::abs(k.l1))), unit(k.v1 * std::sqrt(std::abs(k.l2)) - k.v2 * std::sqrt(std::abs(k.l1)))};
        // They cross about sine / strong away: from a point of one short of there, a walk along the other starts off the section.
        for (const xyz& dir : both)
            if (sine > 0.01 * c.h0 * strong && std::abs(dir.dot(along)) > 0.99)
                return {dir};
        return both;
    }
    reach = weak > 0 ? std::sqrt(8 * c.tol / weak) : 0.0;
    return {std::abs(k.l1) < std::abs(k.l2) ? k.v1 : k.v2};
}

// A step from a tangent seed along dir that stays on both surfaces, tried at shrinking lengths not below reach.
bool leaves(const Context& c, const Node& seed, const xyz& dir, double reach, Node& out) {
    for (double h = 0.25 * c.h0; h >= 1e-3 * c.h0; h *= 0.25) {
        X y = predict(c, seed.x, dir * h);
        clamp(c, y);
        double gap = 0.0;
        if (correct(c, y, {-1, 0.0, seed.p, dir, h}, gap)) {
            out = {y, point(c, y)};
            return true;
        }
        if (0.25 * h < reach)
            break;
    }
    return false;
}

// GeomLib_CheckCurveOnSurface: the largest distance between the curve and the surface along its pcurve, sampled and refined.
double deviation(const laika_cpp::Curve& c3d, const Curve2d& on, const Side& side) {
    const auto [t0, t1] = c3d.domain();
    const auto [p0, p1] = on.domain();
    const auto gap = [&](double t) {
        const xyz uv = on.point(p0 + (t - t0) / (t1 - t0) * (p1 - p0));
        return c3d.point(t).distance(side.analytic ? side.form.point(uv.x, uv.y) : xyz(side.full_nurbs().point_at(uv.x, uv.y)));
    };
    // Under an analytic curve the pcurve may be the one with the pieces.
    const auto cvs = [](const laika_cpp::Curve& cv) {
        return cv.kind() == laika_cpp::Curve::Kind::Line ? 2 : cv.kind() != laika_cpp::Curve::Kind::Nurbs ? 9 : cv.nurbs().cv_count();
    };
    const int n = std::clamp(16 * (c3d.kind() == laika_cpp::Curve::Kind::Nurbs ? cvs(c3d) : std::max(cvs(c3d), cvs(on))), 64, 2048);
    const double h = (t1 - t0) / n;
    double worst = -1.0, lo = t0, hi = t1;
    const auto probe = [&](double t, double a, double b) {
        const double d = gap(t);
        if (d > worst)
            worst = d, lo = std::max(t0, a), hi = std::min(t1, b);
    };
    for (int i = 0; i <= n; ++i) {
        const double t = t0 + (t1 - t0) * i / n;
        probe(t, t - h, t + h);
    }
    const auto probe_spans = [&](const laika_cpp::Curve& cv, double s0, double s1) {
        if (cv.kind() != laika_cpp::Curve::Kind::Nurbs || s1 == s0)
            return;
        const std::vector<double> sp = cv.nurbs().get_span_vector();
        for (size_t k = 0; k + 1 < sp.size(); ++k) {
            const double a = t0 + (sp[k] - s0) / (s1 - s0) * (t1 - t0);
            const double b = t0 + (sp[k + 1] - s0) / (s1 - s0) * (t1 - t0);
            const double left = std::max(t0, std::min(a, b)), right = std::min(t1, std::max(a, b));
            if (right <= left)
                continue;
            for (double q : {0.25, 0.5, 0.75})
                probe(left + (right - left) * q, left, right);
            probe(right, left, right);
        }
    };
    probe_spans(c3d, t0, t1);
    probe_spans(on, p0, p1);
    const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
    for (int it = 0; it < 40; ++it) {
        const double m1 = hi - golden * (hi - lo), m2 = lo + golden * (hi - lo);
        if (gap(m1) > gap(m2))
            hi = m2;
        else
            lo = m1;
    }
    return std::max(worst, gap(0.5 * (lo + hi)));
}

// IntTools_FaceFace::ComputeTolReached3d with IntTools_Tools::ComputeTolerance: the curve's tolerance grows to the largest
// deviation from either surface along its pcurve, with OCCT's margin of 1e-5 for later trimming.
Curve make_curve(const Context& c, laika_cpp::Curve c3d, Curve2d on_a, Curve2d on_b) {
    Curve curve{std::move(c3d), std::move(on_a), std::move(on_b), c.eps, false};
    for (const auto& [on, side] : {std::pair{&curve.pcurve_a, &c.a}, std::pair{&curve.pcurve_b, &c.b}})
        curve.tolerance = std::max(curve.tolerance, (1.0 + 1e-5) * deviation(curve.curve, *on, *side));
    curve.closed = curve.curve.point_at(curve.curve.domain().first).distance(curve.curve.point_at(curve.curve.domain().second)) <= std::max(curve.tolerance, 1e-7);
    return curve;
}

// gp_Pln of an affine planar patch: S(u, v) = o + u U + v V.
struct Plane3 {
    xyz o, u, v, n;
};

bool analytic_plane(const Surface& form, Plane3& plane) {
    if (form.kind() != Surface::Kind::Plane)
        return false;
    plane.o = xyz(form.origin());
    plane.u = xyz(form.x());
    plane.v = xyz(form.y());
    plane.n = unit(plane.u.cross(plane.v));
    return plane.n.length() > 0;
}

bool affine_plane(const Side& side, Plane3& plane) {
    if (side.analytic)
        return analytic_plane(side.form, plane);
    const NurbsSurface& s = side.nurbs();
    if (side.implicit.kind != 1 || s.degree(0) != 1 || s.degree(1) != 1 || s.cv_count(0) != 2 || s.cv_count(1) != 2)
        return false;
    if (s.is_rational() && (s.weight(0, 0) != s.weight(1, 0) || s.weight(0, 0) != s.weight(0, 1) || s.weight(0, 0) != s.weight(1, 1)))
        return false;
    const auto [u0, u1] = s.domain(0);
    const auto [v0, v1] = s.domain(1);
    const xyz p00 = s.point(u0, v0), p10 = s.point(u1, v0), p01 = s.point(u0, v1), p11 = s.point(u1, v1);
    plane.u = (p10 - p00) / (u1 - u0), plane.v = (p01 - p00) / (v1 - v0);
    plane.o = p00 - plane.u * u0 - plane.v * v0;
    plane.n = unit(plane.u.cross(plane.v));
    return plane.n.length() > 0 && (p11 - p10 - p01 + p00).length() <= 1e-12 * ((p10 - p00).length() + (p01 - p00).length());
}

// ProjLib_Plane: the (u, v) of a point and of a direction in the plane.
std::array<double, 2> plane_uv(const Plane3& plane, const xyz& d) {
    const double e = plane.u.dot(plane.u), f = plane.u.dot(plane.v), g = plane.v.dot(plane.v), det = e * g - f * f;
    const double p = plane.u.dot(d), q = plane.v.dot(d);
    return {(g * p - f * q) / det, (e * q - f * p) / det};
}

// ClassifyLin2d: the parameters [p1, p2] of the line uv(s) = origin + s dir between its two crossings of the face's uv box, a side
// both of whose corners lie within tol of the line taken whole; false where it misses the box or holds no more than tol of it.
bool classify_lin2d(const std::array<double, 4>& box, const Plane3& plane, const std::array<double, 2>& origin, const std::array<double, 2>& dir,
                    double tol, double& p1, double& p2) {
    const xyz along = plane.u * dir[0] + plane.v * dir[1], across = plane.n.cross(along);
    const double a = plane.u.dot(across), b = plane.v.dot(across);
    const std::array<std::array<double, 2>, 4> corner = {{{box[0], box[2]}, {box[0], box[3]}, {box[1], box[3]}, {box[1], box[2]}}};
    const auto gap = [&](int i) { return a * (corner[i % 4][0] - origin[0]) + b * (corner[i % 4][1] - origin[1]); };
    const auto at = [&](int i) { return (plane.u * (corner[i % 4][0] - origin[0]) + plane.v * (corner[i % 4][1] - origin[1])).dot(along); };
    double par[2] = {0.0, 0.0};
    int n = 0;
    for (int i = 0; i < 4 && n < 2; ++i) {
        const double d1 = gap(i), d2 = gap(i + 1);
        const bool on1 = std::abs(d1) <= tol, on2 = std::abs(d2) <= tol;
        if (i && on1)
            continue;
        if (on1 && on2)
            par[0] = at(i), par[1] = at(i + 1), n = 2;
        else if (on1 || on2 || (d1 < 0) != (d2 < 0))
            par[n++] = (corner[i][i % 2] - origin[i % 2]) / dir[i % 2];
    }
    p1 = std::min(par[0], par[1]), p2 = std::max(par[0], par[1]);
    return n == 2 && p2 - p1 > tol;
}

// PerformPlanes: IntAna_QuadQuadGeo on two planes (same within TolAng and TolTang, else parallel and apart, else a line), the
// line kept where it crosses both faces' uv boxes, its tolerance the larger face tolerance.
void perform_planes(const std::array<double, 4>& box_a, bool analytic_a, const Plane3& pa,
                    const std::array<double, 4>& box_b, bool analytic_b, const Plane3& pb,
                    double tol_f1, double tol_f2, Result& result) {
    const double tol_ang = 1e-8, tol_tang = tol_f1 + tol_f2;
    const xyz cross = pa.n.cross(pb.n);
    if (cross.length() <= tol_ang) {
        result.same_domain = std::abs((pb.o - pa.o).dot(pa.n)) <= tol_tang;
        return;
    }
    const xyz ref = pa.o + pa.u * (0.5 * (box_a[0] + box_a[1])) + pa.v * (0.5 * (box_a[2] + box_a[3]));
    const double cosine = pa.n.dot(pb.n), h1 = pa.n.dot(pa.o - ref), h2 = pb.n.dot(pb.o - ref), det = 1.0 - cosine * cosine;
    const xyz dir = unit(cross), origin = ref + pa.n * ((h1 - h2 * cosine) / det) + pb.n * ((h2 - h1 * cosine) / det);
    const std::array<double, 2> ua = plane_uv(pa, origin - pa.o), da = plane_uv(pa, dir), ub = plane_uv(pb, origin - pb.o), db = plane_uv(pb, dir);
    double p11 = 0, p12 = 0, p21 = 0, p22 = 0;
    if (!classify_lin2d(box_a, pa, ua, da, tol_tang, p11, p12) || !classify_lin2d(box_b, pb, ub, db, tol_tang, p21, p22) || p21 >= p12 || p22 <= p11)
        return;
    const double pmin = std::max(p11, p21), pmax = std::min(p12, p22);
    if (pmax - pmin <= tol_tang)
        return;
    // Lines as such where the planes are analytic: the parameter is the length along the section, on the pcurves too.
    const auto line = [&](const P3& p, const P3& q, bool exact) {
        if (exact)
            return laika_cpp::Curve::line(p + (p - q) * (pmin / (pmax - pmin)), q - p, pmin, pmax);
        NurbsCurve curve = NurbsCurve::create(false, 1, {p, q});
        curve.set_domain(pmin, pmax);
        return laika_cpp::Curve(curve);
    };
    Curve curve{line(P3(origin + dir * pmin), P3(origin + dir * pmax), analytic_a && analytic_b),
                line(P3(ua[0] + pmin * da[0], ua[1] + pmin * da[1], 0), P3(ua[0] + pmax * da[0], ua[1] + pmax * da[1], 0), analytic_a),
                line(P3(ub[0] + pmin * db[0], ub[1] + pmin * db[1], 0), P3(ub[0] + pmax * db[0], ub[1] + pmax * db[1], 0), analytic_b),
                std::max(tol_f1, tol_f2), false};
    // Its tangential tolerance (IntTools_Tools::ComputeIntRange): how far along the faces the section may lie where the planes meet at a shallow angle.
    const double angle = std::atan2(cross.length(), std::abs(cosine)), dt = angle > 0.5 * Tolerance::PI - 1e-12 ? tol_f2 : tol_f1 / std::tan(angle) + tol_f2 / std::sin(angle);
    curve.tangential = std::hypot(dt, tol_f1);
    result.curves.push_back(std::move(curve));
    result.certified = true;
}

// The node halfway between two nodes of a line, corrected onto both surfaces.
Node midpoint(const Context& c, const Node& a, const Node& b, bool* on, double f) {
    X x;
    for (int k = 0; k < 4; ++k)
        x[k] = (1.0 - f) * a.x[k] + f * b.x[k];
    const xyz chord = b.p - a.p;
    double gap = 0.0;
    const bool found = correct(c, x, {-1, 0.0, a.p, unit(chord), f * chord.length()}, gap);
    if (on)
        *on = found;
    return {x, point(c, x)};
}

bool interpolate(const Context& c, const std::vector<Node>& nodes, std::vector<double>& t, NurbsCurve& c3d, NurbsCurve& on_a, NurbsCurve& on_b) {
    std::vector<P3> p3, pa, pb;
    t = {0.0};
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (i)
            t.push_back(t.back() + (nodes[i].p - nodes[i - 1].p).length());
        p3.push_back(P3(nodes[i].p));
        pa.push_back(c.a.true_uv(nodes[i].x[0], nodes[i].x[1]));
        pb.push_back(c.b.true_uv(nodes[i].x[2], nodes[i].x[3]));
    }
    c3d = NurbsCurve::create_interpolated(p3, t), on_a = NurbsCurve::create_interpolated(pa, t), on_b = NurbsCurve::create_interpolated(pb, t);
    return c3d.is_valid() && on_a.is_valid() && on_b.is_valid();
}

// GeomInt_WLApprox in short: cubic interpolation of the walked points, one chord-length parameter for the curve and both pcurves,
// with points added where the curve leaves the surfaces by more than the target.
bool line_curve(const Context& c, const std::vector<Node>& nodes, Curve& out) {
    // A point held at a bound of the box may lie off the section by the tolerance: beside a point of the section as near it only turns the line.
    const auto off = [&](size_t i, size_t next) { return half_gap(c, nodes[i].x) > 1e3 * c.eps && half_gap(c, nodes[next].x) <= 1e3 * c.eps && (nodes[next].p - nodes[i].p).length() <= c.tol; };
    size_t from = 0, to = nodes.size();
    from += to > 2 && off(0, 1);
    to -= to - from > 2 && off(to - 1, to - 2);
    std::vector<Node> kept = {nodes[from]};
    for (size_t i = from + 1; i < to; ++i)
        if (i + 1 == to || ((nodes[i].p - kept.back().p).length() > 1e-9 * c.size && !off(i, i - 1) && !off(i, i + 1)))
            kept.push_back(nodes[i]);
    if (kept.size() < 2 || ((kept.back().p - kept.front().p).length() <= 1e-9 * c.size && kept.size() < 4))
        return false;
    if ((kept[kept.size() - 1].p - kept[kept.size() - 2].p).length() <= 1e-9 * c.size)
        kept.erase(kept.end() - 2);
    while (kept.size() < 5) {
        std::vector<Node> more = {kept.front()};
        for (size_t i = 1; i < kept.size(); ++i)
            more.push_back(midpoint(c, kept[i - 1], kept[i])), more.push_back(kept[i]);
        kept = std::move(more);
    }
    const double target = std::min(0.1 * c.tol, 1e-7 * std::max(1.0, c.size));
    NurbsCurve c3d, on_a, on_b;
    std::vector<double> t;
    if (!interpolate(c, kept, t, c3d, on_a, on_b))
        return false;
    for (int round = 0; round < 8; ++round) {
        std::vector<Node> more = {kept.front()};
        for (size_t i = 1; i < kept.size(); ++i) {
            const double m = 0.5 * (t[i - 1] + t[i]);
            const P3 p = c3d.point_at(m), ua = on_a.point_at(m), ub = on_b.point_at(m);
            const double apart = std::max(half_gap(c, kept[i - 1].x), half_gap(c, kept[i].x));
            // Between two points of a step the section may leave a face's box: a midpoint the surfaces do not meet at is no point of it.
            bool on = false;
            if (kept.size() + more.size() < 8000 && std::max(p.distance(c.a.at(ua)), p.distance(c.b.at(ub))) > target + apart)
                if (const Node mid = midpoint(c, kept[i - 1], kept[i], &on); on)
                    more.push_back(mid);
            more.push_back(kept[i]);
        }
        if (more.size() == kept.size())
            break;
        kept = std::move(more);
        if (!interpolate(c, kept, t, c3d, on_a, on_b))
            return false;
    }
    out = make_curve(c, c3d, on_a, on_b);
    for (int round = 0; round < 12 && (c.a.implicit.kind == 1 || c.b.implicit.kind == 1) && out.tolerance > std::max(10.0 * c.tol, 1e-5); ++round) {
        std::vector<std::pair<double, size_t>> bad;
        for (size_t i = 1; i < kept.size(); ++i) {
            const double apart = std::max(half_gap(c, kept[i - 1].x), half_gap(c, kept[i].x));
            double worst = 0.0;
            for (double f : {0.25, 0.5, 0.75}) {
                const double m = t[i - 1] + f * (t[i] - t[i - 1]);
                const P3 p = c3d.point_at(m);
                worst = std::max({worst, p.distance(c.a.at(on_a.point_at(m))), p.distance(c.b.at(on_b.point_at(m)))});
            }
            if (worst > std::max(target + apart, 0.2 * out.tolerance))
                bad.push_back({worst, i});
        }
        if (bad.empty())
            break;
        if (bad.size() > 8) {
            std::partial_sort(bad.begin(), bad.begin() + 8, bad.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            bad.resize(8);
        }
        std::vector<bool> chosen(kept.size(), false);
        for (const auto& [w, idx] : bad)
            chosen[idx] = true;
        std::vector<Node> more = {kept.front()};
        for (size_t i = 1; i < kept.size(); ++i) {
            bool on = false;
            if (chosen[i] && kept.size() + more.size() < 8000)
                if (const Node mid = midpoint(c, kept[i - 1], kept[i], &on);
                    on && (mid.p - kept[i - 1].p).length() > 1e-11 * c.size && (kept[i].p - mid.p).length() > 1e-11 * c.size)
                    more.push_back(mid);
            more.push_back(kept[i]);
        }
        if (more.size() == kept.size() || !interpolate(c, more, t, c3d, on_a, on_b))
            break;
        kept = std::move(more);
        Curve cand = make_curve(c, c3d, on_a, on_b);
        if (cand.tolerance < out.tolerance)
            out = std::move(cand);
    }
    return true;
}

// IntPatch_Restriction: a line beside one bound of a face's box, where the surfaces are tangent and that bound itself lies on
// the other surface, is an edge of the face lying on the other, the edge/face interference's to find.
bool restriction(const Context& c, const std::vector<Node>& nodes) {
    for (int k = 0; k < 4; ++k) {
        const Side& side = k < 2 ? c.a : c.b;
        for (int end = 0; end < 2 && !side.closed[k % 2]; ++end) {
            const double b = bound(c, k, end);
            bool beside = true;
            for (size_t i = 0; i < nodes.size() && beside; i += std::max<size_t>(1, nodes.size() / 16)) {
                X y = nodes[i].x;
                y[k] = b;
                double sine = 0.0, gap = 0.0;
                tangent(c, nodes[i].x, sine);
                beside = sine < 1e-3 && correct(c, y, {k, b}, gap) && (point(c, y) - nodes[i].p).length() <= c.h0;
            }
            if (beside)
                return true;
        }
    }
    return false;
}

// Faces on one surface that share only a part of their boxes: a's samples over the box of the seeds lie on b, and the surfaces
// curve alike there, so that the box is no band of a tangent curve or point. Freeform surfaces that lie on each other past the
// tolerance cross in ripples: where their normals are parallel to 0.999999999 at every seed (IntImp_ComputeTangence) and a's samples
// over the box lie as near b as that angle keeps them, IntWalk_PWalking starts no line and they have no section (`rippled`).
bool overlap(const Context& c, const std::vector<std::pair<Node, double>>& found, bool& rippled) {
    rippled = false;
    if (found.size() < 3)
        return false;
    std::array<double, 4> box = {infinity, -infinity, infinity, -infinity};
    for (const auto& [n, sine] : found)
        for (int d = 0; d < 2; ++d)
            box[2 * d] = std::min(box[2 * d], n.x[d]), box[2 * d + 1] = std::max(box[2 * d + 1], n.x[d]);
    const double um = 0.5 * (box[0] + box[1]), vm = 0.5 * (box[2] + box[3]);
    const xyz middle = c.a.nurbs().point(um, vm);
    const double along = (c.a.nurbs().point(box[0], vm) - middle).length() + (c.a.nurbs().point(box[1], vm) - middle).length();
    const double across = (c.a.nurbs().point(um, box[2]) - middle).length() + (c.a.nurbs().point(um, box[3]) - middle).length();
    double strong = 0.0;
    for (size_t i : {size_t(0), found.size() / 2, found.size() - 1}) {
        Contact k;
        if (contact(c, found[i].first.x, k))
            strong = std::max({strong, std::abs(k.l1), std::abs(k.l2)});
    }
    if (std::min(along, across) <= 1000 * c.tol)
        return false;
    if (strong * (along * along + across * across) < 2 * c.tol && covered(c.a, box, c.b, c.tol) >= 9)
        return true;
    rippled = !c.a.analytic && !c.b.analytic && std::all_of(found.begin(), found.end(), [](const auto& seed) { return seed.second < 4.5e-5; })
        && covered(c.a, box, c.b, 4.5e-5 * std::hypot(along, across)) >= 9;
    return false;
}

// IntPolyh_Intersection::AnalyzeIntersection: two freeform faces as triangles over a grid, a cell per knot span and degree, nine to twenty-four a side. Where more than 200 pairs of triangles meet and those within cos 0.996 of parallel are as many as one face has triangles, the surfaces run along each other and IntPatch starts no line.
bool parallel(const Context& c) {
    if (c.a.analytic || c.b.analytic)
        return false;
    struct Facet {
        std::array<xyz, 3> p;
        std::array<double, 3> lo, hi;
        xyz normal, centre;
        double reach;
    };
    std::array<std::vector<Facet>, 2> mesh;
    for (int s = 0; s < 2; ++s) {
        const Side& side = s ? c.b : c.a;
        const NurbsSurface& ns = side.nurbs();
        const int nu = std::clamp(ns.span_count(0) * ns.degree(0), 9, 24), nv = std::clamp(ns.span_count(1) * ns.degree(1), 9, 24);
        std::vector<xyz> grid;
        grid.reserve((nu + 1) * (nv + 1));
        for (int i = 0; i <= nu; ++i)
            for (int j = 0; j <= nv; ++j)
                grid.push_back(ns.point(side.box[0] + i * (side.box[1] - side.box[0]) / nu, side.box[2] + j * (side.box[3] - side.box[2]) / nv));
        mesh[s].reserve(2 * nu * nv);
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j)
                for (int half = 0; half < 2; ++half) {
                    const int k = i * (nv + 1) + j;
                    const std::array<xyz, 3> p = {grid[k], grid[half ? k + nv + 2 : k + nv + 1], grid[half ? k + 1 : k + nv + 2]};
                    const std::array<double, 3> lo = {std::min({p[0][0], p[1][0], p[2][0]}), std::min({p[0][1], p[1][1], p[2][1]}), std::min({p[0][2], p[1][2], p[2][2]})};
                    const std::array<double, 3> hi = {std::max({p[0][0], p[1][0], p[2][0]}), std::max({p[0][1], p[1][1], p[2][1]}), std::max({p[0][2], p[1][2], p[2][2]})};
                    const xyz centre = (p[0] + p[1] + p[2]) * (1.0 / 3.0);
                    mesh[s].push_back({p, lo, hi, (p[1] - p[0]).cross(p[2] - p[0]), centre, std::max({(p[0] - centre).length(), (p[1] - centre).length(), (p[2] - centre).length()})});
                }
    }
    const auto pierces = [](const xyz& p, const xyz& q, const Facet& t) {
        const double a = t.normal.dot(p - t.p[0]), b = t.normal.dot(q - t.p[0]);
        if (a * b > 0 || a == b)
            return false;
        const xyz x = p + (q - p) * (a / (a - b));
        for (int i = 0; i < 3; ++i)
            if ((t.p[(i + 1) % 3] - t.p[i]).cross(x - t.p[i]).dot(t.normal) < 0)
                return false;
        return true;
    };
    std::vector<FlatBvh::Item> items;
    items.reserve(mesh[1].size());
    for (size_t i = 0; i < mesh[1].size(); ++i)
        items.push_back({mesh[1][i].lo, mesh[1][i].hi, static_cast<int>(i)});
    FlatBvh bvh;
    bvh.build(std::move(items));
    size_t couples = 0, alike = 0;
    for (const Facet& s : mesh[0])
        bvh.query_box(s.lo, s.hi, 0.0, [&](int tid) {
            const Facet& t = mesh[1][tid];
            bool meet = false;
            for (int i = 0; i < 3 && !meet && (s.centre - t.centre).length() <= s.reach + t.reach; ++i)
                meet = pierces(s.p[i], s.p[(i + 1) % 3], t) || pierces(t.p[i], t.p[(i + 1) % 3], s);
            couples += meet;
            alike += meet && std::abs(s.normal.dot(t.normal)) > 0.996 * s.normal.length() * t.normal.length();
        });
    return couples > 200 && alike >= std::min(mesh[0].size(), mesh[1].size());
}

// IntPatch_PrmPrmIntersection: walk every seed not yet on a line, both ways, across seams of closed faces; seeds where the surfaces only touch are points.
void march(const Context& c, const std::vector<std::pair<Node, double>>& found, Result& result) {
    std::vector<MarchedLine> lines;
    std::vector<Node> touching;
    struct Start {
        Node node;
        xyz dir;
        bool both;
    };
    std::vector<Start> queue;
    const auto wrap = [&](const Node& end, int k, const xyz& dir) {
        const Side& s = k < 2 ? c.a : c.b;
        if (k < 0 || !s.closed[k % 2])
            return;
        Node next = end;
        const double lo = bound(c, k, 0), hi = bound(c, k, 1);
        next.x[k] = std::abs(end.x[k] - lo) < std::abs(end.x[k] - hi) ? hi : lo;
        queue.push_back({next, dir, false});
    };
    for (const auto& [seed, sine] : found) {
        double s = 0.0, reach = 0.0;
        if (sine >= c.flat) {
            if (on_lines(c, lines, seed.p, infinity, true))
                continue;
            queue.push_back({seed, tangent(c, seed.x, s), true});
        } else {
            for (const xyz& dir : branches(c, seed.x, reach)) {
                Node ahead, behind;
                const bool forward = leaves(c, seed, dir, reach, ahead) && !on_lines(c, lines, ahead.p);
                const bool backward = leaves(c, seed, -dir, reach, behind) && !on_lines(c, lines, behind.p);
                if (forward || backward)
                    queue.push_back({seed, forward ? dir : -dir, forward && backward});
            }
            if (queue.empty() && !on_lines(c, lines, seed.p))
                touching.push_back(seed);
        }
        while (!queue.empty() && lines.size() < 512) {
            const Start start = queue.back();
            queue.pop_back();
            std::vector<Node> forward = {start.node}, backward = {start.node};
            int kf = -1, kb = -1;
            xyz lf = start.dir, lb = -start.dir;
            const Stop sf = walk(c, forward, start.dir, start.both ? &start.node : nullptr, kf, lf);
            Stop sb = Stop::Stuck;
            if (sf != Stop::Closed && start.both)
                sb = walk(c, backward, -start.dir, nullptr, kb, lb);
            std::vector<Node> nodes(backward.rbegin(), backward.rend());
            nodes.insert(nodes.end(), forward.begin() + 1, forward.end());
            std::vector<double> at = {0.0};
            for (size_t i = 1; i < nodes.size(); ++i)
                at.push_back(at.back() + (nodes[i].p - nodes[i - 1].p).length());
            // Two points by its length tell a line from the known ones: its ends are other lines' ends, its nodes crowd where it turns, and another line may cross it at one point.
            const auto known = [&](double f) {
                const size_t i = std::lower_bound(at.begin() + 1, at.end() - 1, f * at.back()) - at.begin();
                return on_lines(c, lines, midpoint(c, nodes[i - 1], nodes[i], nullptr, (f * at.back() - at[i - 1]) / (at[i] - at[i - 1])).p, at.back());
            };
            if (!(at.back() > 0.0) || (known(0.5) && known(0.25)))
                continue;
            const bool bridge = sf == Stop::Exit && (!start.both || sb == Stop::Exit);
            lines.push_back({std::move(nodes), {}, bridge});
            if (sf == Stop::Exit)
                wrap(forward.back(), kf, lf);
            if (sb == Stop::Exit)
                wrap(backward.back(), kb, lb);
        }
    }
    std::vector<MarchedLine> kept;
    for (MarchedLine& ml : lines) {
        const std::vector<Node>& line = ml.nodes;
        double length = 0.0;
        for (size_t i = 1; i < line.size(); ++i)
            length += (line[i].p - line[i - 1].p).length();
        const bool edge = restriction(c, line);
        Curve curve;
        // A line shorter than a touch can be told from is one where it is known to pass, or a seam-to-bound bridge.
        bool known = false;
        for (const xyz& p : c.through)
            for (const Node& n : line)
                known = known || (n.p - p).length() <= std::max(10 * c.tol, 1e-5 * c.size);
        if (length < std::max(10 * c.tol, 1e-5 * c.size) && !((known || ml.bridge) && length > 2 * c.tol)) {
            if (!edge)
                touching.push_back(line[line.size() / 2]);
            continue;
        }
        if (!edge && line_curve(c, line, curve))
            result.curves.push_back(std::move(curve));
        kept.push_back(std::move(ml));
    }
    lines = std::move(kept);
    for (const Node& n : touching) {
        double sine = 0.0;
        tangent(c, n.x, sine);
        if (sine > 1e-2 || on_lines(c, lines, n.p))
            continue;
        const double gap = (c.a.nurbs().point(n.x[0], n.x[1]) - c.b.nurbs().point(n.x[2], n.x[3])).length();
        bool seen = false;
        for (Point& q : result.points)
            if ((xyz(q.point) - n.p).length() <= 1e-4 * c.size + c.tol) {
                seen = true;
                if (gap < q.tolerance)
                    q = {P3(n.p), c.a.true_uv(n.x[0], n.x[1]), c.b.true_uv(n.x[2], n.x[3]), (1.0 + 1e-5) * gap};
            }
        if (!seen)
            result.points.push_back({P3(n.p), c.a.true_uv(n.x[0], n.x[1]), c.b.true_uv(n.x[2], n.x[3]), (1.0 + 1e-5) * gap});
    }
}

// The (u, v) of a point of the section on a face's surface: Newton from the parameters of the point before it, which keeps the
// side of a seam, else from the nearest point of a grid of the surface and around its seams.
std::array<double, 2> locate(const Side& side, const P3& p, const std::array<double, 2>* near, double tol) {
    const NurbsSurface& ns = side.nurbs();
    std::array<double, 2> uv{};
    for (int attempt = near ? 0 : 1; attempt < 2; ++attempt) {
        if (attempt == 0)
            uv = *near;
        else {
            const int nu = 8 * ns.span_count(0), nv = 8 * ns.span_count(1);
            double best = infinity;
            for (int i = 0; i <= nu; ++i)
                for (int k = 0; k <= nv; ++k) {
                    const double u = side.box[0] + i * (side.box[1] - side.box[0]) / nu, v = side.box[2] + k * (side.box[3] - side.box[2]) / nv;
                    const double d = (ns.point(u, v) - xyz(p)).length();
                    if (d < best)
                        best = d, uv = {u, v};
                }
        }
        for (int it = 0; it < 30; ++it) {
            const Jet j = jet(ns, uv[0], uv[1]);
            const xyz r = xyz(p) - j.p;
            const double e = j.du.dot(j.du), f = j.du.dot(j.dv), g = j.dv.dot(j.dv), det = e * g - f * f;
            if (!(det > 1e-30 * e * g))
                break;
            const double du = (g * j.du.dot(r) - f * j.dv.dot(r)) / det, dv = (e * j.dv.dot(r) - f * j.du.dot(r)) / det;
            uv = {uv[0] + du, uv[1] + dv};
            for (int d = 0; d < 2; ++d) {
                const double lo = side.box[2 * d], hi = side.box[2 * d + 1];
                uv[d] = attempt && side.closed[d] ? lo + std::fmod(std::fmod(uv[d] - lo, hi - lo) + (hi - lo), hi - lo) : std::clamp(uv[d], lo, hi);
            }
            if (std::abs(du) <= 1e-15 * (side.box[1] - side.box[0]) && std::abs(dv) <= 1e-15 * (side.box[3] - side.box[2]))
                break;
        }
        if ((ns.point(uv[0], uv[1]) - xyz(p)).length() <= tol)
            break;
    }
    return uv;
}

// The true parameters of a point of a section on a side: by closed form on an analytic surface, on the turn of the point before it or else in the box of the face.
P3 uv_at(const Side& side, const P3& p, std::array<double, 2>* near, double tol) {
    if (!side.analytic) {
        const std::array<double, 2> uv = locate(side, p, near, tol);
        if (near)
            *near = uv;
        return P3(uv[0], uv[1], 0);
    }
    std::pair<double, double> uv = side.form.closest_parameters(p);
    const std::vector<Vector> d = side.form.evaluate(uv.first, uv.second, 1);
    if (near && d[2].magnitude() <= 1e-9 * d[1].magnitude())
        uv.first = (*near)[0];
    uv = near ? side.form.adjusted(uv.first, uv.second, {(*near)[0], (*near)[0], (*near)[1], (*near)[1]}) : side.form.adjusted(uv.first, uv.second, side.box);
    for (int d = 0; d < 2 && near; ++d)
        if (side.closed[d] && !(side.form.period(d) > 0.0)) {
            const double lo = side.box[2 * d], hi = side.box[2 * d + 1], span = hi - lo;
            double& val = d ? uv.second : uv.first;
            val = std::clamp(val - std::round((val - (*near)[d]) / span) * span, lo, hi);
        }
    if (near)
        *near = {uv.first, uv.second};
    return P3(uv.first, uv.second, 0);
}

// The piece [a, b] of a closed-form pcurve, moved by whole periods into the box of its face; false where a fitted pcurve does not reach.
bool pcurve_piece(const Curve2d& whole, const Side& side, double a, double b, Curve2d& out) {
    const auto [d0, d1] = whole.domain();
    const double e = 1e-12 * std::max(1.0, d1 - d0);
    out = whole;
    if (whole.kind() == laika_cpp::Curve::Kind::Nurbs) {
        if (a < d0 - e || b > d1 + e)
            return false;
        if ((a > d0 + e || b < d1 - e) && !out.set_domain(std::max(a, d0), std::min(b, d1)))
            return false;
    } else if (!out.set_domain(a, b))
        return false;
    const P3 mid = out.point_at(0.5 * (out.domain().first + out.domain().second));
    const std::pair<double, double> in = side.form.adjusted(mid[0], mid[1], side.box);
    if (in.first != mid[0] || in.second != mid[1])
        out = out.shifted(in.first - mid[0], in.second - mid[1]);
    return true;
}

// The pcurves of an exact section on both faces in the curve's own parameter: as given by the closed form, else interpolated through the surface parameters of its
// points, with points added where a pcurve leaves the curve by more than the target.
bool exact_curve(const Context& c, const laika_cpp::Curve& c3d, const std::array<const Curve2d*, 2>& given, double fit, Curve& out) {
    if (given[0] && given[1]) {
        out = make_curve(c, c3d, *given[0], *given[1]);
        return true;
    }
    const std::vector<double> spans = c3d.nurbs().get_span_vector();
    std::vector<double> t = {spans.front()};
    for (size_t i = 0; i + 1 < spans.size(); ++i)
        for (int k = 1; k <= 4; ++k)
            if (spans[i] + 0.25 * k * (spans[i + 1] - spans[i]) > t.back() + 1e-9 * (spans.back() - spans.front()))
                t.push_back(spans[i] + 0.25 * k * (spans[i + 1] - spans[i]));
    t.back() = spans.back();
    const double target = std::min(0.1 * c.tol, 1e-9 * c.size) + 2.0 * fit;
    std::array<Curve2d, 2> on;
    for (int s = 0; s < 2; ++s)
        if (given[s])
            on[s] = *given[s];
    for (int round = 0; round < 25 && !(given[0] && given[1]); ++round) {
        const size_t n = t.size(), mid = n / 2;
        for (int s = 0; s < 2; ++s) {
            if (given[s])
                continue;
            const Side& side = s ? c.b : c.a;
            const double limit = std::max(c.tol, 1e-6 * c.size) + 2.0 * fit;
            std::vector<P3> uv(n);
            const P3 p_mid = c3d.point_at(t[mid]);
            const P3 first = uv_at(side, p_mid, nullptr, c.tol);
            if (!side.analytic && p_mid.distance(side.at(first)) > limit)
                return false;
            std::array<double, 2> last = {first[0], first[1]};
            const std::array<double, 2> middle = last;
            for (size_t i = mid; i < n; ++i) {
                const P3 p = c3d.point_at(t[i]);
                uv[i] = uv_at(side, p, &last, c.tol);
                if (!side.analytic && p.distance(side.at(uv[i])) > limit)
                    return false;
            }
            last = middle;
            for (size_t i = mid; i-- > 0;) {
                const P3 p = c3d.point_at(t[i]);
                uv[i] = uv_at(side, p, &last, c.tol);
                if (!side.analytic && p.distance(side.at(uv[i])) > limit)
                    return false;
            }
            const NurbsCurve fitted = NurbsCurve::create_interpolated(uv, t);
            if (!fitted.is_valid())
                return false;
            on[s] = fitted;
        }
        std::vector<double> more = {t.front()};
        for (size_t i = 1; i < n; ++i) {
            const double m = 0.5 * (t[i - 1] + t[i]);
            const P3 p = c3d.point_at(m);
            double apart = 0.0;
            for (int s = 0; s < 2; ++s)
                if (!given[s])
                    apart = std::max(apart, p.distance((s ? c.b : c.a).at(on[s].point_at(m))));
            if (n + more.size() < 4000 && apart > target)
                more.push_back(m);
            more.push_back(t[i]);
        }
        if (more.size() == n)
            break;
        t = std::move(more);
    }
    out = make_curve(c, c3d, std::move(on[0]), std::move(on[1]));
    return true;
}

// IntAna_IntQuadQuad: whether the section of a cylinder or cone with a quadric is there at every angle of it, the discriminant of the line at an angle against the quadric nowhere negative. Only then does the sweep start and end at the angle origin; else it starts at a root and runs on through it.
bool all_around(const Surface& own, const nurbs_implicit::Implicit& f) {
    const xyz centre{f.point[0], f.point[1], f.point[2]}, axis{f.axis[0], f.axis[1], f.axis[2]};
    const double c2 = f.kind == 4 ? std::cos(f.radius) * std::cos(f.radius) : 0.0;
    const auto discriminant = [&](double angle) {
        const xyz p(own.point_at(angle, 0.0)), d = xyz(own.point_at(angle, 1.0)) - p, w = p - centre;
        if (f.kind == 2)
            return w.dot(d) * w.dot(d) - d.dot(d) * (w.dot(w) - f.radius * f.radius);
        const double a = d.dot(axis) * d.dot(axis) - c2 * d.dot(d), b = w.dot(axis) * d.dot(axis) - c2 * w.dot(d), c = w.dot(axis) * w.dot(axis) - c2 * w.dot(w);
        return b * b - a * c;
    };
    const int n = 360;
    for (int k = 0; k < n; ++k) {
        const double h = 2.0 * Tolerance::PI / n, y0 = discriminant((k - 1) * h), y1 = discriminant(k * h), y2 = discriminant((k + 1) * h);
        if (y1 < 0.0 || (y1 <= y0 && y1 <= y2 && y0 + y2 > 2.0 * y1 && y1 < (y2 - y0) * (y2 - y0) / (8.0 * (y0 + y2 - 2.0 * y1)) - 1e-12 * std::max(y0, y2)))
            return false;
    }
    return true;
}

// Whether a walked section is cut at the angle origin of a side's face where it passes it. Two quadrics (IntAna_IntQuadQuad, IntPatch_ALineToWLine): only where the sweep over the angle of the cylinder, of the first of two cones or of the cone beside a sphere starts there (all_around), wherever the faces' own domains start. Two cylinders (IntPatch_ImpImpIntersection_6): both. Any other pair: a face that runs all the way around (IntPatch cuts a walking line at u = 0 and v = 0 of a periodic surface).
bool origin_cut(const Side& side, const Surface& other, int s, int d) {
    const double period = side.analytic ? side.form.period(d) : 0.0;
    if (!(period > 0) || std::floor((side.form.domain(d).second - 1e-9) / period) < std::ceil((side.form.domain(d).first + 1e-9) / period))
        return false;
    const Surface::Kind own = side.form.kind(), kind = other.kind();
    const auto quadric = [](Surface::Kind k) { return k == Surface::Kind::Sphere || k == Surface::Kind::Cylinder || k == Surface::Kind::Cone; };
    if (!quadric(own) || !quadric(kind))
        return side.closed[d];
    if (own == Surface::Kind::Cylinder && kind == Surface::Kind::Cylinder)
        return d == 0;
    return d == 0 && (own == Surface::Kind::Cylinder || (own == Surface::Kind::Cone && (kind == Surface::Kind::Sphere || (kind == Surface::Kind::Cone && s == 0)))) && all_around(side.form, analytic_implicit(other));
}

std::vector<P3> conic_hits(const laika_cpp::Curve& a, const laika_cpp::Curve& b, double tol) {
    const auto ka = a.kind(), kb = b.kind();
    const auto is_conic = [](laika_cpp::Curve::Kind k) { return k == laika_cpp::Curve::Kind::Circle || k == laika_cpp::Curve::Kind::Ellipse; };
    std::vector<P3> out;
    if (ka == laika_cpp::Curve::Kind::Line && kb == laika_cpp::Curve::Kind::Line) {
        const Vector da = a.x(), db = b.x(), w = a.origin() - b.origin();
        const double ab = da.dot(db), denom = 1.0 - ab * ab;
        if (denom > 1e-12) {
            const P3 pa = a.origin() + da * ((ab * w.dot(db) - w.dot(da)) / denom);
            const P3 pb = b.origin() + db * ((w.dot(db) - ab * w.dot(da)) / denom);
            if (pa.distance(pb) <= tol)
                out.push_back(pa + (pb - pa) * 0.5);
        }
        return out;
    }
    if ((ka == laika_cpp::Curve::Kind::Line && is_conic(kb)) || (is_conic(ka) && kb == laika_cpp::Curve::Kind::Line)) {
        const laika_cpp::Curve &ln = ka == laika_cpp::Curve::Kind::Line ? a : b, &ci = is_conic(ka) ? a : b;
        const double R = ci.radius(), rm = ci.kind() == laika_cpp::Curve::Kind::Ellipse ? ci.minor() : R;
        const Vector d = ln.x(), v = ln.origin() - ci.origin(), ux = ci.x(), uy = ci.y(), nz = ci.z();
        const double dx = d.dot(ux) / R, dy = d.dot(uy) / rm, vx = v.dot(ux) / R, vy = v.dot(uy) / rm;
        const double aq = dx * dx + dy * dy, bq = vx * dx + vy * dy, cq = vx * vx + vy * vy - 1.0, disc = bq * bq - aq * cq;
        if (aq > 1e-12 && disc >= -aq * (2.0 * tol / std::max(std::min(R, rm), 1e-30))) {
            const double root = std::sqrt(std::max(0.0, disc));
            for (double s : {(-bq - root) / aq, (-bq + root) / aq}) {
                const P3 p = ln.origin() + d * s;
                if (std::abs((p - ci.origin()).dot(nz)) <= tol && (out.empty() || out.back().distance(p) > tol))
                    out.push_back(p);
            }
        }
        return out;
    }
    if (is_conic(ka) && is_conic(kb)) {
        const Vector na = a.z(), nb = b.z(), between = b.origin() - a.origin();
        const double height = between.dot(na), cross_mag = na.cross(nb).magnitude();
        if (cross_mag > 1e-6) {
            const double rb = kb == laika_cpp::Curve::Kind::Ellipse ? b.minor() : b.radius();
            const double A = b.radius() * b.x().dot(na), B = rb * b.y().dot(na), R = std::hypot(A, B);
            if (std::abs(height) <= R + tol && R > 1e-15) {
                const double ratio = std::clamp(-height / R, -1.0, 1.0);
                for (double sign : {-1.0, 1.0}) {
                    const P3 p = b.point_at(std::atan2(B, A) + sign * std::acos(ratio));
                    const double ta = bop::parameter(a, p, 0.0, 6.28318530717958647692);
                    if (a.point_at(ta).distance(p) <= tol && (out.empty() || out.back().distance(p) > tol))
                        out.push_back(p);
                }
            }
            return out;
        }
        if (cross_mag <= 1e-9) {
            if (std::abs(height) > tol)
                return out;
            if (ka == laika_cpp::Curve::Kind::Circle && kb == laika_cpp::Curve::Kind::Circle) {
                Vector along = between - na * height;
                const double d = along.magnitude(), ra = a.radius(), rb = b.radius();
                if (d > tol && d <= ra + rb + tol && d >= std::abs(ra - rb) - tol) {
                    along.normalize_self();
                    const Vector across = na.cross(along);
                    const double k = std::clamp((ra * ra - rb * rb + d * d) / (2.0 * d), -ra, ra), h = std::sqrt(std::max(ra * ra - k * k, 0.0));
                    for (double sign : {-1.0, 1.0}) {
                        const P3 p = a.origin() + along * k + across * (sign * h);
                        if (out.empty() || out.back().distance(p) > tol)
                            out.push_back(p);
                    }
                }
                return out;
            }
        }
    }
    const NurbsCurve &na = a.nurbs(), &nb = b.nurbs();
    const auto spans_overlap = [&]() {
        const int oa = na.order(), ca = na.cv_count(), ob = nb.order(), cb = nb.cv_count();
        if (oa < 2 || ca < oa || ob < 2 || cb < ob)
            return true;
        for (int i = 0; i < ca; ++i)
            if (!(na.weight(i) > 0.0))
                return true;
        for (int i = 0; i < cb; ++i)
            if (!(nb.weight(i) > 0.0))
                return true;
        struct Box3 {
            std::array<double, 3> lo{infinity, infinity, infinity}, hi{-infinity, -infinity, -infinity};
        };
        const auto make_boxes = [](const NurbsCurve& nc, double pad, Box3& total, std::vector<Box3>& spans) {
            const int ord = nc.order(), n = nc.cv_count(), ns = n - ord + 1;
            spans.resize(ns);
            for (int i = 0; i < n; ++i) {
                const P3 p = nc.get_cv(i);
                for (int d = 0; d < 3; ++d) {
                    total.lo[d] = std::min(total.lo[d], p[d] - pad);
                    total.hi[d] = std::max(total.hi[d], p[d] + pad);
                }
                const int s0 = std::max(0, i - ord + 1), s1 = std::min(ns - 1, i);
                for (int s = s0; s <= s1; ++s)
                    for (int d = 0; d < 3; ++d) {
                        spans[s].lo[d] = std::min(spans[s].lo[d], p[d] - pad);
                        spans[s].hi[d] = std::max(spans[s].hi[d], p[d] + pad);
                    }
            }
        };
        const auto hit = [](const Box3& x, const Box3& y) {
            return x.lo[0] <= y.hi[0] && y.lo[0] <= x.hi[0]
                && x.lo[1] <= y.hi[1] && y.lo[1] <= x.hi[1]
                && x.lo[2] <= y.hi[2] && y.lo[2] <= x.hi[2];
        };
        Box3 ta, tb;
        std::vector<Box3> sa, sb;
        make_boxes(na, tol, ta, sa);
        make_boxes(nb, 0.0, tb, sb);
        if (!hit(ta, tb))
            return false;
        for (const Box3& xa : sa)
            for (const Box3& xb : sb)
                if (hit(xa, xb))
                    return true;
        return false;
    };
    if (!spans_overlap())
        return out;
    for (const curve_intersection::Hit& hit : curve_intersection::intersect(na, nb, tol).points)
        out.push_back(hit.point);
    return out;
}

// Vectors whose hull, and that of their opposites, holds every derivative of a curve; far ones along all three axes where none is known.
std::vector<xyz> hodograph(const laika_cpp::Curve& c) {
    if (c.kind() == laika_cpp::Curve::Kind::Line)
        return {xyz(c.x())};
    if (c.kind() == laika_cpp::Curve::Kind::Circle || c.kind() == laika_cpp::Curve::Kind::Ellipse) {
        const xyz a = xyz(c.x()) * c.radius(), b = xyz(c.y()) * (c.kind() == laika_cpp::Curve::Kind::Circle ? c.radius() : c.minor());
        return {a + b, a - b};
    }
    if (c.kind() != laika_cpp::Curve::Kind::Nurbs || c.nurbs().is_rational())
        return {{1e150, 0, 0}, {0, 1e150, 0}, {0, 0, 1e150}};
    const NurbsCurve& n = c.nurbs();
    std::vector<xyz> out;
    for (int i = 0; i + 1 < n.cv_count(); ++i)
        if (const double span = n.m_nurbsknot[i + n.degree()] - n.m_nurbsknot[i]; span > 0.0)
            out.push_back((xyz(n.get_cv(i + 1)) - xyz(n.get_cv(i))) * (n.degree() / span));
    return out;
}

// The most each parameter's foot on a surface moves per unit of the parameter of a curve on it.
std::array<double, 2> paces(const Surface& f, const laika_cpp::Curve& c) {
    const xyz x(f.x()), y(f.y()), z(f.z());
    xyz most{};
    double across = 0.0;
    for (const xyz& h : hodograph(c)) {
        const xyz v{std::abs(h.dot(x)), std::abs(h.dot(y)), std::abs(h.dot(z))};
        most = {std::max(most[0], v[0]), std::max(most[1], v[1]), std::max(most[2], v[2])};
        across = std::max(across, std::hypot(v[0], v[1]));
    }
    if (f.kind() == Surface::Kind::Plane)
        return {most[0], most[1]};
    // A circle about the axis keeps its distance from it.
    double out = across;
    if (c.kind() == laika_cpp::Curve::Kind::Circle) {
        const xyz d = xyz(c.origin()) - xyz(f.origin());
        const double off = (d - z * d.dot(z)).length(), tilt = xyz(c.z()).cross(z).length();
        if (off < 0.25 * c.radius() && tilt < 0.5)
            out = std::min(out, 2.0 * (off + c.radius() * tilt * tilt));
    }
    switch (f.kind()) {
    case Surface::Kind::Cylinder: return {across, most[2]};
    case Surface::Kind::Cone: return {across, out * std::abs(std::sin(f.minor())) + most[2] * std::abs(std::cos(f.minor()))};
    default: return {across, std::hypot(out, most[2])};
    }
}

// IntPatch_ImpImpIntersection with GeomInt_LineConstructor: the closed-form sections of two recognised surfaces, each kept where it
// passes the uv boxes of both faces and cut where it crosses a seam of a face that closes around it or another section of the pair.
// False where no closed form applies.
bool closed_form(const Context& c, Result& result) {
    const std::array<const Side*, 2> sides = {&c.a, &c.b};
    std::array<Surface, 2> form;
    struct Seam {
        int side, d;
        double angle;
        bool walked; // of a face that passes the angle origin without ending there: only a section IntPatch walks is cut, and keeps a vertex
    };
    std::vector<Seam> seams;
    for (int s = 0; s < 2; ++s) {
        // Only a form the surface has to rounding: a loose one moves the section off the face it is to cut.
        form[s] = sides[s]->analytic ? sides[s]->form : Surface::recognized(sides[s]->nurbs(), 1e-10 * sides[s]->size);
        if (form[s].kind() == Surface::Kind::Nurbs)
            return false;
    }
    // Where a face runs all or nearly all the way around, its section is cut at the angle its box starts from; where an analytic face passes its angle origin, a walked section is cut there and keeps a vertex (origin_cut).
    for (int s = 0; s < 2; ++s)
        for (int d = 0; d < 2; ++d) {
            const auto [lo, hi] = form[s].domain(d);
            const double period = form[s].period(d);
            if (period > 0 && hi - lo > 0.9 * period && !(sides[s]->analytic && !sides[s]->closed[d]))
                seams.push_back({s, d, lo, false});
            if (origin_cut(*sides[s], form[1 - s], s, d))
                seams.push_back({s, d, 0.0, true});
        }
    // How far inside the uv box of a face a parameter of a point of a section lies, negative outside.
    struct Bounds {
        double lo, hi, period, slack;
    };
    std::array<std::array<Bounds, 2>, 2> box;
    for (int s = 0; s < 2; ++s)
        for (int d = 0; d < 2; ++d) {
            const auto [lo, hi] = form[s].domain(d);
            box[s][d] = {lo, hi, form[s].period(d), 1e-9 * (hi - lo)};
        }
    using UV = std::pair<double, double>;
    const auto inside = [&](int s, int d, const UV& uv) {
        const auto& [lo, hi, period, slack] = box[s][d];
        const double w = d ? uv.second : uv.first;
        return slack + (period > 0 && w > hi ? -std::min(w - hi, lo + period - w) : std::min(w - lo, hi - w));
    };
    using UVs = std::array<UV, 2>;
    const auto parameters = [&](const xyz& p) { return UVs{form[0].closest_parameters(p), form[1].closest_parameters(p)}; };
    const auto least = [&](const UVs& uv) { return std::min(std::min(inside(0, 0, uv[0]), inside(0, 1, uv[0])), std::min(inside(1, 0, uv[1]), inside(1, 1, uv[1]))); };
    const auto strictly = [&](const UVs& uv) {
        bool in = true;
        for (int s = 0; s < 2; ++s)
            for (int d = 0; d < 2; ++d)
                in = in && inside(s, d, uv[s]) > box[s][d].slack;
        return in;
    };
    const auto both = [&](const intersection_analytic::Section& s, double t) { return least(parameters(s.curve.point(t))); };
    // The bound of the box a point lies on along each parameter, -1 for none.
    const auto beside = [&](int s, const xyz& p) {
        const UV uv = form[s].closest_parameters(p);
        std::array<int, 2> bound{};
        for (int d = 0; d < 2; ++d) {
            const auto& [lo, hi, period, slack] = box[s][d];
            const double w = d ? uv.second : uv.first, turn = period > 0 ? period : 1e300;
            bound[d] = std::abs(std::remainder(w - lo, turn)) <= slack ? 0 : std::abs(std::remainder(w - hi, turn)) <= slack ? 1 : -1;
        }
        return bound;
    };
    // How far the foot of a point of a section moves at least before a parameter of it changes by `by`: nothing to go by next to an axis.
    const auto travel = [&](int s, int d, const UV& uv, double by) {
        const Surface& f = form[s];
        const Surface::Kind kind = f.kind();
        if (kind == Surface::Kind::Plane || (d && (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone)))
            return std::abs(by);
        const double arm = kind == Surface::Kind::Cylinder ? f.radius() : kind == Surface::Kind::Cone ? std::abs(f.radius() + uv.second * std::sin(f.minor()))
            : d ? (kind == Surface::Kind::Torus ? f.minor() : f.radius()) : kind == Surface::Kind::Sphere ? f.radius() * std::cos(uv.second) : std::abs(f.radius() + f.minor() * std::cos(uv.second));
        return arm > 1e3 * c.tol ? 0.99 * arm * std::sin(std::min(std::abs(by), Tolerance::PI / 2)) : 0.0;
    };
    // A sample farther from where its parameters change sides than a section runs to the ends of a range settles the range: it is left out of the search.
    using Paces = std::array<std::array<double, 2>, 2>;
    const auto far = [&](const Paces& pace, int side, int d, const UVs& uv, double by, double reach) { return travel(side, d, uv[side], by) > 1.001 * pace[side][d] * reach + 1e-3 * c.tol; };
    // 1 and -1 for parameters that stay inside or leave the boxes wherever the section goes within `reach`, 0 for neither.
    const auto stays = [&](const Paces& pace, const UVs& uv, double reach) {
        bool in = true;
        for (int side = 0; side < 2; ++side)
            for (int d = 0; d < 2; ++d) {
                const double by = inside(side, d, uv[side]);
                const bool settled = (box[side][d].period > 0 && box[side][d].hi - box[side][d].lo >= box[side][d].period) || far(pace, side, d, uv, by, reach);
                if (settled && by < 0)
                    return -1;
                in = in && settled;
            }
        return in ? 1 : 0;
    };
    const int n = 256;
    const double rec_fit = (c.a.analytic ? 0.0 : 1e-10 * c.a.size) + (c.b.analytic ? 0.0 : 1e-10 * c.b.size);
    const intersection_analytic::Result exact = intersection_analytic::surface_surface(form[0], form[1], c.tol, std::clamp(rec_fit, 1e-13, c.tol), [&](const laika_cpp::Curve& section) {
        const Paces pace = {paces(form[0], section), paces(form[1], section)};
        const double step = (section.domain().second - section.domain().first) / n;
        std::vector<std::pair<double, double>> open = {section.domain()};
        while (!open.empty()) {
            const auto [lo, hi] = open.back();
            open.pop_back();
            const double t = 0.5 * (lo + hi);
            const UVs uv = parameters(section.point(t));
            if (least(uv) >= 0 || hi - lo < step)
                return true;
            if (stays(pace, uv, 0.5 * (hi - lo)) == 0)
                open.insert(open.end(), {{lo, t}, {t, hi}});
        }
        return false;
    });
    if (!exact.done || exact.coincident)
        return false;
    const auto bisect = [](double lo, double hi, const auto& low) {
        for (int it = 0; it < 60; ++it) {
            const double middle = 0.5 * (lo + hi);
            double& end = low(middle) ? lo : hi;
            if (end == middle)
                break;
            end = middle;
        }
        return 0.5 * (lo + hi);
    };
    std::vector<std::vector<double>> cuts(exact.curves.size()), kept(exact.curves.size());
    std::vector<bool> seamed(exact.curves.size(), false); // a closed section that starts on a seam
    std::vector<bool> has_inside(exact.curves.size(), false);
    for (size_t i = 0; i < exact.curves.size(); ++i) {
        const intersection_analytic::Section& s = exact.curves[i];
        const auto [t0, t1] = s.curve.domain();
        const auto at = [&](int k) { return t0 + (t1 - t0) * k / n; };
        // A section ends on the bound it crosses, to rounding: the bound it is furthest outside of where it has left the boxes. Where it grazes one bound, the rounding of a file putting it outside by less than a tenth of the tolerance, and crosses another beside it, that other ends it.
        const auto length = [&](int side, int d, const UV& uv, const xyz& foot) {
            const double step = 1e-3 * (box[side][d].hi - box[side][d].lo);
            return (inside(side, d, uv) - box[side][d].slack) * form[side].point(uv.first + (d ? 0.0 : step), uv.second + (d ? step : 0.0)).distance(foot) / step;
        };
        const auto lengths = [&](double t) {
            const UVs uv = parameters(s.curve.point(t));
            std::array<double, 4> g{};
            for (int side = 0; side < 2; ++side) {
                const xyz foot = form[side].point(uv[side].first, uv[side].second);
                for (int d = 0; d < 2; ++d)
                    g[2 * side + d] = length(side, d, uv[side], foot);
            }
            return g;
        };
        const auto leave = [&](double in, double out) {
            const auto shortest = [&](double t) { const std::array<double, 4> g = lengths(t); return *std::min_element(g.begin(), g.end()); };
            const double far = shortest(out) < -0.1 * c.tol ? bisect(in, out, [&](double t) { return shortest(t) >= -0.1 * c.tol; }) : bisect(in, out, [&](double t) { return both(s, t) >= 0; });
            const std::array<double, 4> g = lengths(far);
            const int k = static_cast<int>(std::min_element(g.begin(), g.end()) - g.begin());
            const auto own = [&](double t) {
                const UV uv = form[k / 2].closest_parameters(s.curve.point(t));
                return length(k / 2, k % 2, uv, form[k / 2].point(uv.first, uv.second));
            };
            cuts[i].push_back(own(in) >= -1e-12 * c.size ? bisect(in, far, [&](double t) { return own(t) >= 0; }) : far);
        };
        cuts[i] = {t0, t1};
        const Paces pace = {paces(form[0], s.curve), paces(form[1], s.curve)};
        std::vector<std::optional<UVs>> samples(n + 1);
        const auto sample = [&](int k) -> const UVs& {
            if (!samples[k])
                samples[k] = parameters(s.curve.point(at(k)));
            return *samples[k];
        };
        const auto settled = [&](const auto& settles) {
            std::vector<int> sign(n + 1, 0);
            std::vector<std::array<int, 2>> open = {{0, n}};
            while (!open.empty()) {
                const auto [lo, hi] = open.back();
                open.pop_back();
                const int k = (lo + hi) / 2;
                if (lo > hi)
                    continue;
                if (const int found = settles(sample(k), (std::max(k - lo, hi - k) + 1) * (t1 - t0) / n))
                    std::fill(sign.begin() + lo, sign.begin() + hi + 1, found);
                else
                    open.insert(open.end(), {{lo, k - 1}, {k + 1, hi}});
            }
            return sign;
        };
        const std::vector<int> sign = settled([&](const UVs& uv, double reach) { return stays(pace, uv, reach); });
        const auto within = [&](int k) { return sign[k] ? sign[k] > 0 : least(sample(k)) >= 0; };
        for (int k = 0; k <= n; ++k)
            has_inside[i] = has_inside[i] || within(k);
        for (int k = 0; k <= n; ++k) {
            if (k < n && within(k) != within(k + 1))
                leave(within(k) ? at(k) : at(k + 1), within(k) ? at(k + 1) : at(k));
            // A piece shorter than the sampling: the margin peaks between two samples outside, or between an end and the one next to it.
            if (sign[k] || within(k))
                continue;
            const double here = least(sample(k)), before = k ? least(sample(k - 1)) : -1e300, after = k < n ? least(sample(k + 1)) : -1e300;
            if (here >= before && here >= after && (here > before || here > after)) {
                const double first = at(std::max(k - 1, 0)), last = at(std::min(k + 1, n));
                double lo = first, hi = last;
                const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
                bool out = false;
                for (int it = 0; it < 60 && !out; ++it) {
                    const double m1 = hi - golden * (hi - lo), m2 = lo + golden * (hi - lo);
                    const UVs uv = parameters(s.curve.point(m1));
                    out = stays(pace, uv, hi - m1) < 0;
                    const bool left = least(uv) > both(s, m2);
                    (left ? hi : lo) = left ? m2 : m1;
                }
                if (!out && both(s, 0.5 * (lo + hi)) >= 0) {
                    has_inside[i] = true;
                    leave(0.5 * (lo + hi), first), leave(0.5 * (lo + hi), last);
                }
            }
        }
        for (const Seam& seam : seams) {
            if (seam.walked && s.curve.kind() != laika_cpp::Curve::Kind::Nurbs)
                continue;
            const auto off = [&](const UVs& uv) { return std::remainder((seam.d ? uv[seam.side].second : uv[seam.side].first) - seam.angle, box[seam.side][seam.d].period); };
            const double first = off(sample(0)), last = off(sample(n));
            seamed[i] = seamed[i] || std::abs(first) <= 1e-9 || (s.curve.is_closed() && std::abs(first) < 1.0 && (first < 0) != (last < 0));
            // A sweep that starts or stops on the origin has its end where the walked line is cut.
            if (seam.walked && std::abs(first) <= 1e-9)
                kept[i].push_back(t0);
            if (seam.walked && std::abs(last) <= 1e-9)
                kept[i].push_back(t1);
            // Beside a pole or an apex the angle turns between two samples: they are halved until it is told which way.
            const std::function<void(double, double, double, double, int)> cross = [&](double lo, double g0, double hi, double g1, int depth) {
                if (std::max(std::abs(g0), std::abs(g1)) >= 1.0 && std::abs(std::remainder(g1 - g0, box[seam.side][seam.d].period)) > 0.5 && depth < 40) {
                    const double mid = 0.5 * (lo + hi), gm = off(parameters(s.curve.point(mid)));
                    cross(lo, g0, mid, gm, depth + 1);
                    cross(mid, gm, hi, g1, depth + 1);
                } else if ((g0 < 0) != (g1 < 0) && std::abs(g0) < 1.0 && std::abs(g1) < 1.0) {
                    cuts[i].push_back(bisect(lo, hi, [&](double t) { return (off(parameters(s.curve.point(t))) < 0) == (g0 < 0); }));
                    if (seam.walked)
                        kept[i].push_back(cuts[i].back());
                }
            };
            const std::vector<int> clear = settled([&](const UVs& uv, double reach) { return far(pace, seam.side, seam.d, uv, off(uv), reach) ? 1 : 0; });
            for (int k = 0; k < n; ++k) {
                if (clear[k] || clear[k + 1])
                    continue;
                cross(at(k), off(sample(k)), at(k + 1), off(sample(k + 1)), 0);
            }
        }
        for (size_t j = 0; j < i && has_inside[i]; ++j)
            if (has_inside[j])
                try {
                    const intersection_analytic::Section& o = exact.curves[j];
                    for (const P3& hit_pt : conic_hits(s.curve, o.curve, c.tol)) {
                        cuts[i].push_back(laika_cpp::Curve::wrapped(s.curve.closest_parameter(hit_pt), t0, s.curve.period()));
                        cuts[j].push_back(laika_cpp::Curve::wrapped(o.curve.closest_parameter(hit_pt), o.curve.domain().first, o.curve.period()));
                    }
                } catch (const std::exception&) {
                }
    }
    for (size_t i = 0; i < exact.curves.size(); ++i) {
        const intersection_analytic::Section& s = exact.curves[i];
        std::sort(cuts[i].begin(), cuts[i].end());
        // The ellipses of two cylinders keep a vertex where IntAna_QuadQuadGeo starts them: on the axis d1 - d2 of the one normal to d1 + d2 and the reverse, d the axes along their surfaces' lengths.
        const bool ellipses = s.curve.kind() == laika_cpp::Curve::Kind::Ellipse && form[0].kind() == Surface::Kind::Cylinder && form[1].kind() == Surface::Kind::Cylinder;
        bool origin = ellipses;
        double start = 0.0;
        const auto [first, last] = s.curve.domain();
        const bool whole = !seamed[i] && std::all_of(cuts[i].begin(), cuts[i].end(), [&](double t) { return std::min(t - first, last - t) <= 1e-8 * (last - first); });
        // The whole circle or ellipse a plane cuts from a sphere, cylinder or cone starts where IntAna_QuadQuadGeo starts it, the surfaces as they say themselves.
        for (int flat = 0; flat < 2 && !origin && whole && s.curve.period() > 0 && s.curve.is_closed() && c.a.analytic && c.b.analytic; ++flat) {
            const Surface &plane = form[flat], &round = form[1 - flat];
            const int kind = round.kind() == Surface::Kind::Sphere ? 2 : round.kind() == Surface::Kind::Cylinder ? 3 : round.kind() == Surface::Kind::Cone ? 4 : 0;
            P3 at;
            if (plane.kind() != Surface::Kind::Plane || !bop::conic_origin(plane.origin(), plane.z(), kind, round.origin(), round.z(), round.radius(), s.curve.point_at(first), at))
                continue;
            start = laika_cpp::Curve::wrapped(s.curve.closest_parameter(at), first, s.curve.period());
            if (s.curve.point_at(start).distance(at) > c.tol)
                continue;
            origin = true;
            cuts[i].push_back(start);
            std::sort(cuts[i].begin(), cuts[i].end());
        }
        // Any other closed section cut elsewhere runs on through its own origin, unless that is a pole or an apex, where its pcurve ends.
        const auto singular = [&](const P3& p) {
            for (const Surface& f : form) {
                const std::pair<double, double> uv = f.closest_parameters(p);
                const std::vector<Vector> d = f.evaluate(uv.first, uv.second, 1);
                if (std::min(d[1].magnitude(), d[2].magnitude()) <= 1e-9 * std::max(d[1].magnitude(), d[2].magnitude()))
                    return true;
            }
            return false;
        };
        // The closed quartic of two quadrics, which IntAna_IntQuadQuad sweeps, keeps the vertex it starts and ends at unless cut elsewhere away from a pole or apex; a torus is walked, and so are two cylinders (IntPatch_ImpImpIntersection_6), which start at their seams.
        const auto quadric = [](const Surface& f) { return f.kind() == Surface::Kind::Sphere || f.kind() == Surface::Kind::Cylinder || f.kind() == Surface::Kind::Cone; };
        const bool uncut = std::all_of(cuts[i].begin(), cuts[i].end(), [&](double t) { return std::min(t - first, last - t) <= 1e-8 * (last - first); });
        const bool swept = s.curve.kind() == laika_cpp::Curve::Kind::Nurbs && (c.a.analytic || c.b.analytic) && quadric(form[0]) && quadric(form[1]) && !ellipses && (form[0].kind() != Surface::Kind::Cylinder || form[1].kind() != Surface::Kind::Cylinder)
            && s.curve.point_at(first).distance(s.curve.point_at(last)) <= c.tol && (uncut || singular(s.curve.point_at(first)));
        if (ellipses) {
            std::array<Vector, 2> axis;
            for (int k = 0; k < 2; ++k) {
                if (sides[k]->analytic) {
                    axis[k] = form[k].z();
                    continue;
                }
                const NurbsSurface& full = sides[k]->full_nurbs();
                const int d = full.degree(0) == 1 ? 0 : 1;
                const double m = 0.5 * (full.domain(1 - d).first + full.domain(1 - d).second);
                const P3 p0 = d ? full.point_at(m, full.domain(1).first) : full.point_at(full.domain(0).first, m), p1 = d ? full.point_at(m, full.domain(1).second) : full.point_at(full.domain(0).second, m);
                axis[k] = form[k].z() * (form[k].z().dot(p1 - p0) < 0 ? -1.0 : 1.0);
            }
            Vector sum = axis[0] + axis[1], difference = axis[0] - axis[1];
            sum.normalize_self();
            difference.normalize_self();
            const Vector x = std::abs(s.curve.z().dot(sum)) > std::abs(s.curve.z().dot(difference)) ? difference : sum;
            const P3 centre = s.curve.origin();
            start = laika_cpp::Curve::wrapped(s.curve.closest_parameter(P3(centre[0] + x[0] * s.curve.radius(), centre[1] + x[1] * s.curve.radius(), centre[2] + x[2] * s.curve.radius())), s.curve.domain().first, s.curve.period());
            cuts[i].push_back(start);
            std::sort(cuts[i].begin(), cuts[i].end());
        }
        const auto at_start = [&](double t) { return (origin && std::abs(std::remainder(t - start, s.curve.period())) <= 1e-12) || (swept && (t == first || t == last)) || std::find(kept[i].begin(), kept[i].end(), t) != kept[i].end(); };
        if (cuts[i].size() > 2 && !seamed[i] && s.curve.period() > 0 && s.curve.is_closed() && std::min(cuts[i][1] - first, last - cuts[i][cuts[i].size() - 2]) > 1e-8 * (last - first) && !singular(s.curve.point_at(first))) {
            cuts[i].erase(cuts[i].begin());
            cuts[i].back() = cuts[i].front() + s.curve.period();
        }
        for (size_t k = 0; k + 1 < cuts[i].size(); ++k) {
            const double a = cuts[i][k], b = cuts[i][k + 1];
            // A piece no wider than the slack of the boxes is the corner two cuts leave, no section, unless it runs inside them without it.
            if ((b - a <= 1e-8 * (s.curve.domain().second - s.curve.domain().first) && !strictly(parameters(s.curve.point(0.5 * (a + b))))) || both(s, 0.5 * (a + b)) < 0 || s.curve.point_at(a).distance(s.curve.point_at(0.5 * (a + b))) + s.curve.point_at(b).distance(s.curve.point_at(0.5 * (a + b))) <= c.tol)
                continue;
            // IntPatch_Restriction: a tangent section along a bound of a face's box, no seam, is an edge of that face lying on the other.
            bool edge = false;
            for (int side = 0; side < 2 && s.tangent; ++side)
                for (int d = 0; d < 2; ++d) {
                    const std::array<int, 2> first = beside(side, s.curve.point(a));
                    bool along = first[d] >= 0 && !(form[side].period(d) > 0 && form[side].domain(d).second - form[side].domain(d).first >= (1.0 - 1e-9) * form[side].period(d));
                    for (int m = 1; m <= 8 && along; ++m)
                        along = beside(side, s.curve.point(a + (b - a) * m / 8))[d] == first[d];
                    edge = edge || along;
                }
            if (edge)
                continue;
            laika_cpp::Curve piece = s.curve;
            Curve curve;
            if (!piece.set_domain(a, b))
                return false;
            // Between freeform faces the section is the NURBS it always was; an analytic face has its pcurve as the closed form gives it.
            if (!c.a.analytic && !c.b.analytic)
                piece = laika_cpp::Curve(piece.nurbs());
            std::array<Curve2d, 2> on;
            std::array<const Curve2d*, 2> given{};
            // BuildPCurves runs over the piece: the pcurve of the whole section, near enough in space, may miss the parameters of an end beside a pole, and the piece is then fitted by itself.
            const auto ends_there = [&](const Side& side, const Curve2d& p) {
                for (double t : {a, b}) {
                    const P3 uv = p.point_at(t);
                    std::array<double, 2> near{uv[0], uv[1]};
                    if (uv_at(side, s.curve.point_at(t), &near, c.tol).distance(uv) > 1e-6 * std::hypot(side.box[1] - side.box[0], side.box[3] - side.box[2]))
                        return false;
                }
                return true;
            };
            for (int k = 0; k < 2; ++k)
                if (sides[k]->analytic && pcurve_piece(k ? s.on_b : s.on_a, *sides[k], a, b, on[k]) && ends_there(*sides[k], on[k]))
                    given[k] = &on[k];
            if (exact_curve(c, piece, given, s.fit + rec_fit, curve)) {
                // A piece its pcurves cannot follow is not of these patches: the form's extent is not the face's.
                if (curve.tolerance > std::max(c.tol, 1e-6 * c.size))
                    return false;
                curve.bound = {at_start(a), at_start(b)};
                result.curves.push_back(std::move(curve));
            } else
                return false;
        }
    }
    for (const intersection_analytic::Hit& hit : exact.points)
        if (least(parameters(hit.point)) >= 0)
            result.points.push_back({hit.point, uv_at(c.a, hit.point, nullptr, c.tol), uv_at(c.b, hit.point, nullptr, c.tol), c.tol});
    result.certified = true;
    return true;
}

// PostTreatFF in short: marched sections of one pair that cross each other away from their ends are cut there, so that a vertex stands at the crossing.
void cut_crossings(std::vector<Curve>& curves) {
    const int n = 64;
    std::vector<std::vector<double>> cuts(curves.size());
    std::vector<std::vector<xyz>> samples(curves.size());
    std::vector<xyz> box_lo(curves.size(), {infinity, infinity, infinity}), box_hi(curves.size(), {-infinity, -infinity, -infinity});
    std::vector<double> max_len(curves.size(), 0.0);
    for (size_t i = 0; i < curves.size(); ++i) {
        samples[i].reserve(n + 1);
        const auto [t0, t1] = curves[i].curve.domain();
        for (int k = 0; k <= n; ++k) {
            const xyz p(curves[i].curve.point_at(t0 + (t1 - t0) * k / n));
            samples[i].push_back(p);
            for (int a = 0; a < 3; ++a)
                box_lo[i][a] = std::min(box_lo[i][a], p[a]), box_hi[i][a] = std::max(box_hi[i][a], p[a]);
        }
        for (int k = 1; k < n; ++k)
            max_len[i] = std::max(max_len[i], 0.5 * (samples[i][k + 1] - samples[i][k - 1]).length());
    }
    for (size_t i = 0; i < curves.size(); ++i)
        for (size_t j = 0; j < curves.size(); ++j) {
            if (i == j)
                continue;
            if (box_lo[i][0] - box_hi[j][0] > max_len[i] || box_lo[j][0] - box_hi[i][0] > max_len[i]
                || box_lo[i][1] - box_hi[j][1] > max_len[i] || box_lo[j][1] - box_hi[i][1] > max_len[i]
                || box_lo[i][2] - box_hi[j][2] > max_len[i] || box_lo[j][2] - box_hi[i][2] > max_len[i])
                continue;
            // Where the samples of one come nearest to the polyline of the other, the two curves are brought together.
            std::vector<double> d(n + 1, infinity);
            for (int k = 0; k <= n; ++k)
                for (int m = 0; m < n; ++m)
                    d[k] = std::min(d[k], segment_gap(samples[i][k], samples[j][m], samples[j][m + 1]));
            const NurbsCurve &a = curves[i].curve.nurbs(), &b = curves[j].curve.nurbs();
            const double step = (a.domain_end() - a.domain_start()) / n, tol = curves[i].tolerance + curves[j].tolerance + 1e-7;
            for (int k = 1; k < n; ++k) {
                // A crossing shows as a sharp dip of the distance; curves running side by side are no crossing.
                const double length = 0.5 * (samples[i][k + 1] - samples[i][k - 1]).length();
                if (d[k] > d[k - 1] || d[k] > d[k + 1] || d[k] > length || std::max(d[k - 1], d[k + 1]) < 0.2 * length)
                    continue;
                double t = a.domain_start() + k * step, s = 0.0, gap = infinity;
                for (int it = 0; it < 30 && gap > 0.1 * tol; ++it) {
                    const double prev = gap;
                    s = b.closest_parameter(a.point_at(t));
                    t = std::clamp(a.closest_parameter(b.point_at(s)), t - step, t + step);
                    gap = a.point_at(t).distance(b.point_at(s));
                    if (std::abs(prev - gap) <= 1e-11 * (1.0 + gap))
                        break;
                }
                Vector ta = a.tangent_at(t), tb = b.tangent_at(s);
                ta.normalize_self();
                tb.normalize_self();
                if (gap <= tol && ta.cross(tb).magnitude() > 0.1 && std::min(s - b.domain_start(), b.domain_end() - s) > 1e-3 * (b.domain_end() - b.domain_start()))
                    cuts[i].push_back(t);
            }
        }
    std::vector<Curve> result;
    for (size_t i = 0; i < curves.size(); ++i) {
        const double t0 = curves[i].curve.domain().first, t1 = curves[i].curve.domain().second, e = 1e-3 * (t1 - t0);
        std::vector<double> at = {t0};
        std::sort(cuts[i].begin(), cuts[i].end());
        for (double t : cuts[i])
            if (t > at.back() + e && t < t1 - e)
                at.push_back(t);
        at.push_back(t1);
        for (size_t k = 0; k + 1 < at.size() && at.size() > 2; ++k) {
            Curve piece = curves[i];
            if (!piece.curve.set_domain(at[k], at[k + 1]) || !piece.pcurve_a.set_domain(at[k], at[k + 1]) || !piece.pcurve_b.set_domain(at[k], at[k + 1])) {
                at.clear();
                break;
            }
            piece.closed = false;
            result.push_back(std::move(piece));
        }
        if (at.size() <= 2)
            result.push_back(curves[i]);
    }
    curves = std::move(result);
}

// A marched section that passes the angle origin of an analytic face is cut there and keeps a vertex where a walked one is (origin_cut), as closed_form does for its own.
void cut_origins(const Context& c, std::vector<Curve>& curves) {
    std::vector<Curve> result;
    for (const Curve& curve : curves) {
        const auto [t0, t1] = curve.curve.domain();
        std::vector<double> at = {t0};
        for (int s = 0; s < 2; ++s)
            for (int d = 0; d < 2; ++d) {
                const Side &side = s ? c.b : c.a, &other = s ? c.a : c.b;
                if (!origin_cut(side, other.form, s, d))
                    continue;
                const double period = side.form.period(d);
                const auto off = [&](double t) { return std::remainder((s ? curve.pcurve_b : curve.pcurve_a).point_at(t)[d], period); };
                const int n = 64;
                for (int k = 0; k < n; ++k) {
                    double a = t0 + (t1 - t0) * k / n, b = t0 + (t1 - t0) * (k + 1) / n;
                    const double g0 = off(a), g1 = off(b);
                    // A section that runs along the origin crosses it only in its rounding.
                    if ((g0 < 0) == (g1 < 0) || std::abs(g0) > 1.0 || std::abs(g1) > 1.0 || std::abs(g1 - g0) <= 1e-9 * period)
                        continue;
                    for (int it = 0; it < 60; ++it)
                        ((off(0.5 * (a + b)) < 0) == (g0 < 0) ? a : b) = 0.5 * (a + b);
                    at.push_back(0.5 * (a + b));
                }
            }
        std::sort(at.begin(), at.end());
        at.erase(std::remove_if(at.begin() + 1, at.end(), [&](double t) { return std::min(t - t0, t1 - t) <= 1e-6 * (t1 - t0); }), at.end());
        at.push_back(t1);
        for (size_t k = 0; k + 1 < at.size() && at.size() > 2; ++k) {
            Curve piece = curve;
            if (!piece.curve.set_domain(at[k], at[k + 1]) || !piece.pcurve_a.set_domain(at[k], at[k + 1]) || !piece.pcurve_b.set_domain(at[k], at[k + 1])) {
                at.clear();
                break;
            }
            piece.closed = false;
            piece.bound = {k > 0 || curve.bound[0], k + 2 < at.size() || curve.bound[1]};
            for (const auto& [on, side] : {std::pair{&piece.pcurve_a, &c.a}, std::pair{&piece.pcurve_b, &c.b}})
                piece.tolerance = std::max(piece.tolerance, (1.0 + 1e-5) * deviation(piece.curve, *on, *side));
            result.push_back(std::move(piece));
        }
        if (at.size() <= 2)
            result.push_back(curve);
    }
    curves = std::move(result);
}

bool exact_algebraic(const Side& sa, const Side& sb, double tol) {
    if (!sa.analytic || !sb.analytic)
        return false;
    const Surface &a = sa.form, &b = sb.form;
    const auto ka = a.kind(), kb = b.kind();
    if (ka > Surface::Kind::Torus || kb > Surface::Kind::Torus)
        return false;
    if (ka == Surface::Kind::Torus || kb == Surface::Kind::Torus) {
        // A torus and a plane, quadric or torus about its axis meet in circles, where their meridians do.
        const Surface &t = ka == Surface::Kind::Torus ? a : b, &o = ka == Surface::Kind::Torus ? b : a;
        const Vector z = t.z().normalized(), d = o.origin() - t.origin();
        if (o.kind() == Surface::Kind::Plane)
            return z.cross(o.z().normalized()).magnitude() <= 1e-12;
        // Equal tori that part across their parallel axes cross where the plane half way between takes the one to the other.
        if (intersection_analytic::mirrored_tori(t, o, tol))
            return true;
        return (o.kind() == Surface::Kind::Sphere || z.cross(o.z().normalized()).magnitude() <= 1e-12) && (d - z * d.dot(z)).magnitude() <= 0.5 * tol;
    }
    if (ka == Surface::Kind::Plane || kb == Surface::Kind::Plane)
        return true;
    if (ka == Surface::Kind::Sphere && kb == Surface::Kind::Sphere)
        return true;
    const Vector d = b.origin() - a.origin();
    if (ka == Surface::Kind::Sphere || kb == Surface::Kind::Sphere) {
        const Vector axis = (ka == Surface::Kind::Sphere ? b : a).z().normalized();
        return (d - axis * d.dot(axis)).magnitude() <= 1e-9 * (1.0 + d.magnitude());
    }
    const Vector za = a.z().normalized(), zb = b.z().normalized(), cr = za.cross(zb);
    if (cr.magnitude() <= 1e-9) {
        if (ka == Surface::Kind::Cylinder && kb == Surface::Kind::Cylinder)
            return true;
        return (d - za * d.dot(za)).magnitude() <= 1e-9 * (1.0 + d.magnitude());
    }
    return ka == Surface::Kind::Cylinder && kb == Surface::Kind::Cylinder
        && std::abs(a.radius() - b.radius()) <= 1e-13 * std::max(a.radius(), b.radius()) && std::abs(d.dot(cr.normalized())) <= std::min(0.5 * tol, 1e-7);
}

bool iso_curve(const Surface& f, int dir, double fixed, double a, double b, laika_cpp::Curve& out, P3& single) {
    if (!(b > a))
        return false;
    const P3 o = f.origin();
    const Vector sx = f.x(), sy = f.y(), sz = f.z();
    switch (f.kind()) {
    case Surface::Kind::Plane:
        out = dir == 0 ? laika_cpp::Curve::line(o + sx * fixed, sy, a, b) : laika_cpp::Curve::line(o + sy * fixed, sx, a, b);
        return true;
    case Surface::Kind::Cylinder:
        if (dir == 0) {
            const Vector e = sx * std::cos(fixed) + sy * std::sin(fixed);
            out = laika_cpp::Curve::line(o + e * f.radius(), sz, a, b);
        } else
            out = laika_cpp::Curve::circle(o + sz * fixed, sx, sy, f.radius(), a, b);
        return true;
    case Surface::Kind::Cone:
        if (dir == 0) {
            const Vector e = sx * std::cos(fixed) + sy * std::sin(fixed);
            out = laika_cpp::Curve::line(o + e * f.radius(), e * std::sin(f.minor()) + sz * std::cos(f.minor()), a, b);
            return true;
        } else {
            const double rho = f.radius() + fixed * std::sin(f.minor());
            if (std::abs(rho) <= 1e-12) {
                single = o + sz * (fixed * std::cos(f.minor()));
                return false;
            }
            out = laika_cpp::Curve::circle(o + sz * (fixed * std::cos(f.minor())), rho >= 0.0 ? sx : sx * -1.0, rho >= 0.0 ? sy : sy * -1.0, std::abs(rho), a, b);
            return true;
        }
    case Surface::Kind::Sphere:
        if (dir == 0) {
            const Vector e = sx * std::cos(fixed) + sy * std::sin(fixed);
            out = laika_cpp::Curve::circle(o, e, sz, f.radius(), a, b);
            return true;
        } else {
            const double rho = f.radius() * std::cos(fixed);
            if (std::abs(rho) <= 1e-12) {
                single = o + sz * (f.radius() * std::sin(fixed));
                return false;
            }
            out = laika_cpp::Curve::circle(o + sz * (f.radius() * std::sin(fixed)), rho >= 0.0 ? sx : sx * -1.0, rho >= 0.0 ? sy : sy * -1.0, std::abs(rho), a, b);
            return true;
        }
    case Surface::Kind::Torus:
        if (dir == 0) {
            const Vector e = sx * std::cos(fixed) + sy * std::sin(fixed);
            out = laika_cpp::Curve::circle(o + e * f.radius(), e, sz, f.minor(), a, b);
            return true;
        } else {
            const double rho = f.radius() + f.minor() * std::cos(fixed);
            if (std::abs(rho) <= 1e-12) {
                single = o + sz * (f.minor() * std::sin(fixed));
                return false;
            }
            out = laika_cpp::Curve::circle(o + sz * (f.minor() * std::sin(fixed)), rho >= 0.0 ? sx : sx * -1.0, rho >= 0.0 ? sy : sy * -1.0, std::abs(rho), a, b);
            return true;
        }
    default:
        return false;
    }
}

template <class Reaches>
bool analytic_verified(const Context& c, const Result& result, const Reaches& curve_reaches) {
    const double base_reach = std::max(100 * c.tol, 1e-6 * c.size);
    const auto covered_any = [&](const P3& p, double reach) {
        for (const Curve& cv : result.curves)
            if (curve_reaches(cv.curve, p, reach))
                return true;
        for (const Point& pt : result.points)
            if (pt.point.distance(p) <= reach)
                return true;
        return false;
    };
    for (const xyz& tp : c.through)
        if (!covered_any(P3(tp), base_reach))
            return false;
    const auto check_hit = [&](const P3& p, std::pair<double, double> uva, std::pair<double, double> uvb, bool interior_only) {
        const std::vector<Vector> da = c.a.form.evaluate(uva.first, uva.second, 1), db = c.b.form.evaluate(uvb.first, uvb.second, 1);
        const Vector ca = da[2].cross(da[1]), cb = db[2].cross(db[1]);
        const double ma = ca.magnitude(), mb = cb.magnitude();
        if (!(ma > 1e-15) || !(mb > 1e-15))
            return covered_any(p, base_reach);
        const double sine = (ca * (1.0 / ma)).cross(cb * (1.0 / mb)).magnitude();
        if (sine < c.flat)
            return !(interior_only && result.curves.empty() && result.points.empty()) || covered_any(p, base_reach);
        const double reach = std::max({base_reach, 2.0 * c.tol / sine});
        for (const Curve& cv : result.curves)
            if (curve_reaches(cv.curve, p, reach))
                return true;
        return false;
    };
    const std::array<const Side*, 2> sides = {&c.a, &c.b};
    const auto project_clamped = [](const Side& side, const P3& p, std::pair<double, double>& uv) {
        uv = side.form.closest_parameters(p);
        uv = side.form.adjusted(uv.first, uv.second, side.box);
        uv.first = std::clamp(uv.first, side.box[0], side.box[1]);
        uv.second = std::clamp(uv.second, side.box[2], side.box[3]);
        return side.form.point_at(uv.first, uv.second);
    };
    for (int s = 0; s < 2; ++s) {
        const Side &own = *sides[s], &other = *sides[1 - s];
        if (!other.implicit.kind)
            return false;
        for (double cu : {own.box[0], own.box[1]})
            for (double cv : {own.box[2], own.box[3]}) {
                const P3 corner = own.form.point_at(cu, cv);
                std::pair<double, double> uvo;
                if (project_clamped(other, corner, uvo).distance(corner) <= c.tol) {
                    const std::pair<double, double> uvw{cu, cv};
                    if (!check_hit(corner, s ? uvo : uvw, s ? uvw : uvo, false))
                        return false;
                }
            }
        for (int dir = 0; dir < 2; ++dir) {
            const double a = own.box[2 * (1 - dir)], b = own.box[2 * (1 - dir) + 1];
            for (int end = 0; end < (own.closed[dir] ? 1 : 2); ++end) {
                const double fixed = own.box[2 * dir + end];
                laika_cpp::Curve border;
                P3 single(infinity, infinity, infinity);
                if (!iso_curve(own.form, dir, fixed, a, b, border, single)) {
                    if (std::isfinite(single[0])) {
                        std::pair<double, double> uvo;
                        if (project_clamped(other, single, uvo).distance(single) <= c.tol && !covered_any(single, base_reach))
                            return false;
                    }
                    continue;
                }
                const intersection_analytic::Result bc = intersection_analytic::curve_surface(border, other.form, c.tol);
                if (!bc.done)
                    return false;
                if (bc.coincident) {
                    for (double f : {0.25, 0.5, 0.75}) {
                        const double t = a + f * (b - a);
                        const P3 p = border.point_at(t);
                        std::pair<double, double> uvo;
                        if (project_clamped(other, p, uvo).distance(p) <= c.tol) {
                            const std::pair<double, double> uvw = dir == 0 ? std::pair{fixed, t} : std::pair{t, fixed};
                            if (!check_hit(p, s ? uvo : uvw, s ? uvw : uvo, false))
                                return false;
                        }
                    }
                    continue;
                }
                for (const intersection_analytic::Hit& hit : bc.points) {
                    const double tc = bop::parameter(border, hit.point, a, b);
                    const P3 on_border = border.point_at(tc);
                    if (on_border.distance(hit.point) > c.tol)
                        continue;
                    std::pair<double, double> uvo;
                    if (project_clamped(other, on_border, uvo).distance(on_border) > c.tol)
                        continue;
                    const std::pair<double, double> uvw = dir == 0 ? std::pair{fixed, tc} : std::pair{tc, fixed};
                    if (!check_hit(on_border, s ? uvo : uvw, s ? uvw : uvo, false))
                        return false;
                }
            }
        }
        const Surface& f = own.form;
        const double r = std::abs(f.radius()), m = std::abs(f.minor());
        std::array<double, 2> speed{1.0, 1.0};
        switch (f.kind()) {
        case Surface::Kind::Plane: speed = {1.0, 1.0}; break;
        case Surface::Kind::Cylinder: speed = {r, 1.0}; break;
        case Surface::Kind::Cone: speed = {r + std::max(std::abs(own.box[2]), std::abs(own.box[3])), 1.0}; break;
        case Surface::Kind::Sphere: speed = {r, r}; break;
        default: speed = {r + m, m}; break;
        }
        constexpr int n = 12;
        const double du = (own.box[1] - own.box[0]) / n, dv = (own.box[3] - own.box[2]) / n;
        const double cell_r = 0.5 * (speed[0] * du + speed[1] * dv) + 10.0 * c.tol;
        std::array<std::array<double, n + 1>, n + 1> g{};
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n; ++j)
                g[i][j] = implicit_gap(other.implicit, xyz(f.point_at(own.box[0] + i * du, own.box[2] + j * dv)));
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n; ++j) {
                const double here = g[i][j];
                if (here > cell_r)
                    continue;
                bool low = true;
                for (int di = std::max(0, i - 1); di <= std::min(n, i + 1) && low; ++di)
                    for (int dj = std::max(0, j - 1); dj <= std::min(n, j + 1) && low; ++dj)
                        low = g[di][dj] >= here;
                if (!low)
                    continue;
                double u = own.box[0] + i * du, v = own.box[2] + j * dv;
                for (int it = 0; it < 8; ++it) {
                    const std::vector<Vector> d = f.evaluate(u, v, 1);
                    const P3 p(d[0][0], d[0][1], d[0][2]);
                    std::pair<double, double> q_uv;
                    const P3 q = project_clamped(other, p, q_uv);
                    const Vector diff = p - q;
                    if (diff.magnitude() <= 0.5 * c.tol)
                        break;
                    const Vector norm = other.form.normal_at(q_uv.first, q_uv.second).normalized();
                    const double err = diff.dot(norm), gu = d[2].dot(norm), gv = d[1].dot(norm), denom = gu * gu + gv * gv;
                    if (!(denom > 1e-30))
                        break;
                    u = std::clamp(u - err * gu / denom, own.box[0], own.box[1]);
                    v = std::clamp(v - err * gv / denom, own.box[2], own.box[3]);
                }
                const P3 p = f.point_at(u, v);
                std::pair<double, double> uvo;
                const P3 q = project_clamped(other, p, uvo);
                if (p.distance(q) > c.tol)
                    continue;
                const auto strictly_in = [](const Side& sd, double su, double sv) {
                    const double eu = 1e-4 * (sd.box[1] - sd.box[0]), ev = 1e-4 * (sd.box[3] - sd.box[2]);
                    return (sd.closed[0] || (su > sd.box[0] + eu && su < sd.box[1] - eu))
                        && (sd.closed[1] || (sv > sd.box[2] + ev && sv < sd.box[3] - ev));
                };
                const bool interior = strictly_in(own, u, v) && strictly_in(other, uvo.first, uvo.second);
                const P3 mid((xyz(p) + xyz(q)) * 0.5);
                const std::pair<double, double> uvw{u, v};
                if (!check_hit(mid, s ? uvo : uvw, s ? uvw : uvo, interior))
                    return false;
            }
    }
    return true;
}

}

struct FaceCache {
    struct Entry {
        bool box_ready = false;
        std::array<double, 4> raw_box{};
        std::unique_ptr<Side> side{};
        double rec_tol = -1.0;
    };
    std::array<const BRep*, 2> operands{};
    std::array<std::vector<Entry>, 2> entries{};

    const std::array<double, 4>& get_box(int o, const BRep& brep, int face) {
        Entry& e = entries[o][face];
        if (!e.box_ready) {
            e.raw_box = uv_box(brep, face);
            e.box_ready = true;
        }
        return e.raw_box;
    }

    const Side& get_side(int o, const BRep& brep, int face, double tol) {
        Entry& e = entries[o][face];
        if (!e.side) {
            const std::array<double, 4>& box = get_box(o, brep, face);
            e.side = std::make_unique<Side>(make_side_from_box(brep, face, box, tol, true));
            e.rec_tol = tol;
            return *e.side;
        }
        if (!e.side->analytic && e.rec_tol != tol) {
            e.side->implicit = nurbs_implicit::recognize(e.side->nurbs(), tol);
            e.rec_tol = tol;
        }
        return *e.side;
    }
};

std::shared_ptr<FaceCache> make_cache(const BRep& a, const BRep& b) {
    auto cache = std::make_shared<FaceCache>();
    cache->operands = {&a, &b};
    cache->entries[0].resize(a.face_count());
    cache->entries[1].resize(b.face_count());
    return cache;
}

// IntTools_FaceFace::Perform: face tolerances grown by half the fuzzy value (at least Precision::Confusion), planes by
// PerformPlanes, other pairs over the faces' uv boxes: TangentFaces, else the section lines and tangent points.
Result intersect(const BRep& a, int face_a, const BRep& b, int face_b, double fuzzy, const std::vector<laika_cpp::Point>& through, FaceCache* cache) {
    Result result;
    try {
        const double fuzz = 0.5 * std::max(fuzzy, 1e-7);
        const double tol_f1 = std::max(a.m_faces[face_a].tolerance, 1e-7) + fuzz, tol_f2 = std::max(b.m_faces[face_b].tolerance, 1e-7) + fuzz;
        const double tol = tol_f1 + tol_f2;
        const bool use_a = cache && cache->operands[0] == &a && face_a >= 0 && face_a < static_cast<int>(cache->entries[0].size());
        const bool use_b = cache && cache->operands[1] == &b && face_b >= 0 && face_b < static_cast<int>(cache->entries[1].size());
        const Surface& form_a = a.m_surfaces[a.m_faces[face_a].surface_index];
        const Surface& form_b = b.m_surfaces[b.m_faces[face_b].surface_index];
        Plane3 pa, pb;
        if (analytic_plane(form_a, pa) && analytic_plane(form_b, pb)) {
            const std::array<double, 4> box_a = use_a ? cache->get_box(0, a, face_a) : uv_box(a, face_a);
            const std::array<double, 4> box_b = use_b ? cache->get_box(1, b, face_b) : uv_box(b, face_b);
            perform_planes(box_a, true, pa, box_b, true, pb, tol_f1, tol_f2, result);
            return result;
        }
        Side own_a, own_b;
        const Side& sa = use_a ? cache->get_side(0, a, face_a, tol) : (own_a = make_side_from_box(a, face_a, uv_box(a, face_a), tol));
        const Side& sb = use_b ? cache->get_side(1, b, face_b, tol) : (own_b = make_side_from_box(b, face_b, uv_box(b, face_b), tol));
        if (affine_plane(sa, pa) && affine_plane(sb, pb)) {
            perform_planes(sa.box, sa.analytic, pa, sb.box, sb.analytic, pb, tol_f1, tol_f2, result);
            return result;
        }
        if (same_domain(sa, sb, tol)) {
            result.same_domain = true;
            return result;
        }
        const double small = std::max(1e-300, std::min(sa.size, sb.size)), size = std::max(sa.size, sb.size);
        const Context c{sa, sb, tol, size, 1e-14 * std::max(1.0, size), 0.02 * small, 1e-9 * small, 0.1 * small, 1e-6, std::vector<xyz>(through.begin(), through.end())};
        const auto curve_reaches = [](const laika_cpp::Curve& curve, const P3& p, double reach) {
            if (curve.kind() == laika_cpp::Curve::Kind::Nurbs) {
                const NurbsCurve& nc = curve.nurbs();
                std::array<double, 3> lo{infinity, infinity, infinity}, hi{-infinity, -infinity, -infinity};
                bool pos = true;
                for (int i = 0; i < nc.cv_count() && pos; ++i) {
                    pos = nc.weight(i) > 0.0;
                    const P3 cv = nc.get_cv(i);
                    for (int d = 0; d < 3; ++d)
                        lo[d] = std::min(lo[d], cv[d]), hi[d] = std::max(hi[d], cv[d]);
                }
                if (pos && (p[0] < lo[0] - reach || p[0] > hi[0] + reach || p[1] < lo[1] - reach || p[1] > hi[1] + reach || p[2] < lo[2] - reach || p[2] > hi[2] + reach))
                    return false;
            }
            if (curve.point_at(bop::parameter(curve, p, curve.domain().first, curve.domain().second)).distance(p) <= reach)
                return true;
            if (curve.kind() == laika_cpp::Curve::Kind::Nurbs) {
                const std::vector<double> sp = curve.nurbs().get_span_vector();
                for (size_t s = 0; s + 1 < sp.size(); ++s)
                    if (curve.point_at(0.5 * (sp[s] + sp[s + 1])).distance(p) <= reach)
                        return true;
            }
            return false;
        };
        // Whether a seed lies on none of the sections, as far as the surfaces' angle there blurs it: they touch there, or cross along a section the closed
        // form or the walk did not draw, as surfaces cross that run along each other but for a turn too flat to walk
        const auto unwalked = [&](const std::vector<std::pair<Node, double>>& found) {
            return std::any_of(found.begin(), found.end(), [&](const std::pair<Node, double>& seed) {
                const double reach = std::max({100 * c.tol, 1e-6 * c.size, 2.0 * c.tol / std::max(seed.second, c.flat)});
                return std::none_of(result.curves.begin(), result.curves.end(), [&](const Curve& cv) { return curve_reaches(cv.curve, P3(seed.first.p), reach + cv.tolerance); });
            });
        };
        if (exact_algebraic(sa, sb, tol)) {
            try {
                bool whole = closed_form(c, result);
                const double reach = std::max(100 * c.tol, 1e-6 * c.size);
                for (const laika_cpp::Point& p : through) {
                    if (!whole)
                        break;
                    bool on = false;
                    for (const Curve& cv : result.curves)
                        on = on || curve_reaches(cv.curve, p, reach);
                    for (const Point& pt : result.points)
                        on = on || pt.point.distance(p) <= reach;
                    whole = on;
                }
                if (whole)
                    return result;
            } catch (const std::exception&) {
            }
            result = {};
        }
        const bool is_apart = apart(c, sa.box, sb.box, c.tol + 1e-9 * c.size, 6400);
        if (is_apart && through.empty())
            return result;
        const bool quadric_pair = sa.analytic && sb.analytic && sa.form.kind() >= Surface::Kind::Plane && sa.form.kind() <= Surface::Kind::Sphere
            && sb.form.kind() >= Surface::Kind::Plane && sb.form.kind() <= Surface::Kind::Sphere;
        bool tried_closed = false;
        if (quadric_pair) {
            tried_closed = true;
            try {
                if (closed_form(c, result) && analytic_verified(c, result, curve_reaches))
                    return result;
            } catch (const std::exception&) {
            }
            result = {};
        }
        // Surfaces of one kind that no closed form cuts and that part nowhere by more than a fifth above the tolerance are one: what they cross in is rounding to a walk.
        if (!is_apart && sa.analytic && sb.analytic && sa.implicit.kind && sa.implicit.kind == sb.implicit.kind && covered(sa, sa.box, sb, 1.2 * tol) > 0) {
            result.same_domain = true;
            return result;
        }
        std::vector<std::pair<Node, double>> found = is_apart ? std::vector<std::pair<Node, double>>{} : seeds(c);
        for (const laika_cpp::Point& p : through) {
            const std::pair<double, double> on_a = sa.nurbs().closest_parameters(p), on_b = sb.nurbs().closest_parameters(p);
            X x{on_a.first, on_a.second, on_b.first, on_b.second};
            double gap = 0.0, sine = 0.0;
            if (!correct(c, x, {}, gap, true))
                continue;
            tangent(c, x, sine);
            found.push_back({{x, point(c, x)}, sine});
        }
        // The closed form stands where every crossing the grids found lies on one of its sections.
        if (!tried_closed) {
            try {
                bool whole = closed_form(c, result);
                for (size_t i = 0; i < found.size() && whole; i += found.size() / 24 + 1) {
                    const double reach = std::max({100 * c.tol, 1e-6 * c.size, 2.0 * c.tol / std::max(found[i].second, c.flat)});
                    bool on = found[i].second < c.flat;
                    for (size_t k = 0; k < result.curves.size() && !on; ++k)
                        on = curve_reaches(result.curves[k].curve, P3(found[i].first.p), reach);
                    whole = on;
                }
                if (whole) {
                    result.unwalked = unwalked(found);
                    return result;
                }
            } catch (const std::exception&) {
            }
            result = {};
        }
        bool rippled = false;
        if (overlap(c, found, rippled))
            result.same_domain = true;
        else if (result.alike = rippled || parallel(c); !result.alike) {
            march(c, found, result);
            cut_crossings(result.curves);
            // A plane's sections IntPatch has in closed form: they are not walked.
            if (!(c.a.analytic && c.a.form.kind() == Surface::Kind::Plane) && !(c.b.analytic && c.b.form.kind() == Surface::Kind::Plane))
                cut_origins(c, result.curves);
            result.unwalked = unwalked(found);
        }
    } catch (const std::exception&) {
    }
    return result;
}

}
