#include "bop_ds.h"
#include "bop_ff.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "flat_bvh.h"
#include "intersection_analytic.h"
#include "nurbs_implicit.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <numeric>
#include <set>
#include <tuple>

namespace laika_cpp::bop {
namespace {

constexpr double confusion = 1e-7;

Box curve_box(const NurbsCurve& c, double grow) {
    Box box;
    for (int i = 0; i < c.cv_count(); ++i)
        box.add(c.get_cv(i), grow);
    return box;
}

Box curve_box(const Curve& c, double t0, double t1, double grow) {
    const double lo = std::min(t0, t1), hi = std::max(t0, t1);
    const auto kind = c.kind();
    if (kind == Curve::Kind::Line) {
        Box box;
        box.add(c.point_at(lo), grow);
        box.add(c.point_at(hi), grow);
        return box;
    }
    if (kind == Curve::Kind::Circle || kind == Curve::Kind::Ellipse) {
        constexpr double two_pi = 6.28318530717958647692, pi = 3.14159265358979323846;
        Box box;
        box.add(c.point_at(lo), grow);
        box.add(c.point_at(hi), grow);
        const double a = c.radius(), b = kind == Curve::Kind::Ellipse ? c.minor() : a;
        const Vector cx = c.x(), cy = c.y();
        for (int k = 0; k < 3; ++k) {
            const double ax = a * cx[k], by = b * cy[k];
            if (std::hypot(ax, by) <= 1e-15)
                continue;
            const double th = std::atan2(by, ax);
            for (double cand : {th, th + pi}) {
                const double s = lo + std::fmod(std::fmod(cand - lo, two_pi) + two_pi, two_pi);
                if (s <= hi)
                    box.add(c.point_at(s), grow);
            }
        }
        return box;
    }
    if (kind == Curve::Kind::Nurbs) {
        const NurbsCurve& nc = c.nurbs();
        const auto [d0, d1] = nc.domain();
        const int ord = nc.order(), n = nc.cv_count();
        if (n >= ord && ord >= 2) {
            const double a = std::max(d0, lo), b = std::min(d1, hi);
            int s0 = 0, s1 = n - ord;
            if (b > a) {
                s0 = n - ord;
                for (int m = 0; m < n - ord; ++m)
                    if (nc.m_nurbsknot[m + ord - 1] > a) {
                        s0 = m;
                        break;
                    }
                s1 = s0;
                for (int m = n - ord; m >= s0; --m)
                    if (nc.m_nurbsknot[m + ord - 2] < b) {
                        s1 = m;
                        break;
                    }
            }
            Box box;
            bool ok = true;
            for (int i = s0; i <= s1 + ord - 1 && ok; ++i) {
                ok = nc.weight(i) > 0.0;
                if (ok)
                    box.add(nc.get_cv(i), grow);
            }
            if (ok)
                return box;
        }
        return curve_box(nc, grow);
    }
    Curve piece = c;
    if (hi > lo && piece.set_domain(lo, hi))
        return curve_box(piece.nurbs(), grow);
    return curve_box(c.nurbs(), grow);
}

Box surface_box(const NurbsSurface& s, double grow) {
    Box box;
    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            box.add(s.get_cv(i, j), grow);
    return box;
}

bool nurbs_face_box(const Surface& form, const Region& region, double grow, Box& out) {
    if (form.kind() != Surface::Kind::Nurbs)
        return false;
    const NurbsSurface& s = form.nurbs();
    if (!s.is_valid())
        return false;
    std::array<int, 2> i0{0, 0}, i1{s.cv_count(0) - 1, s.cv_count(1) - 1};
    for (int d = 0; d < 2; ++d) {
        const auto [lo, hi] = s.domain(d);
        const double pad = 0.02 * (region.hi[d] - region.lo[d]) + 1e-9 * (hi - lo);
        const double a = std::max(lo, region.lo[d] - pad), b = std::min(hi, region.hi[d] + pad);
        if (region.loops.empty() || region.lo[d] < lo - pad || region.hi[d] > hi + pad || b - a >= (1 - 1e-9) * (hi - lo) || b <= a)
            continue;
        const int ord = s.order(d), n = s.cv_count(d);
        int s0 = n - ord;
        for (int m = 0; m < n - ord; ++m)
            if (s.m_nurbsknot[d][m + ord - 1] > a) {
                s0 = m;
                break;
            }
        int s1 = s0;
        for (int m = n - ord; m >= s0; --m)
            if (s.m_nurbsknot[d][m + ord - 2] < b) {
                s1 = m;
                break;
            }
        i0[d] = s0;
        i1[d] = s1 + ord - 1;
    }
    Box box;
    for (int i = i0[0]; i <= i1[0]; ++i)
        for (int j = i0[1]; j <= i1[1]; ++j) {
            if (!(s.weight(i, j) > 0.0))
                return false;
            box.add(s.get_cv(i, j), grow);
        }
    out = box;
    return true;
}

bool analytic_face_box(const Surface& s, const Region& r, double grow, Box& out) {
    if (r.loops.empty())
        return false;
    constexpr double half_pi = 1.57079632679489661923;
    std::array<double, 4> uv_box{};
    for (int d = 0; d < 2; ++d) {
        const double pad = 0.02 * (r.hi[d] - r.lo[d]), period = s.period(d);
        double a = r.lo[d] - pad, b = r.hi[d] + pad;
        if (period > 0.0 && b - a >= period)
            a = r.lo[d], b = a + period;
        if (s.kind() == Surface::Kind::Sphere && d == 1)
            a = std::max(a, -half_pi), b = std::min(b, half_pi);
        uv_box[2 * d] = a, uv_box[2 * d + 1] = b;
    }
    return analytic_surface_box(s, uv_box, grow, out);
}

/// The surface cut down to the uv box of a face, a little wider; whole where the face wraps a period
NurbsSurface patch(const Surface& form, const Region& region) {
    if (form.kind() != Surface::Kind::Nurbs) {
        // An analytic surface has no bounds of its own: over the box of the face, an angle over no more than its turn.
        Surface cut = form;
        for (int d = 0; d < 2 && !region.loops.empty(); ++d) {
            const double pad = 0.02 * (region.hi[d] - region.lo[d]), period = form.period(d);
            double a = region.lo[d] - pad, b = region.hi[d] + pad;
            if (period > 0.0 && b - a >= period)
                a = region.lo[d], b = a + period;
            if (form.kind() == Surface::Kind::Sphere && d == 1)
                a = std::max(a, -0.5 * Tolerance::PI), b = std::min(b, 0.5 * Tolerance::PI);
            cut.set_domain(d, a, b);
        }
        return cut.nurbs();
    }
    const NurbsSurface& s = form.nurbs();
    NurbsSurface result = s;
    for (int d = 0; d < 2; ++d) {
        const auto [lo, hi] = s.domain(d);
        const double pad = 0.02 * (region.hi[d] - region.lo[d]) + 1e-9 * (hi - lo);
        const double a = std::max(lo, region.lo[d] - pad), b = std::min(hi, region.hi[d] + pad);
        if (region.loops.empty() || region.lo[d] < lo - pad || region.hi[d] > hi + pad || b - a >= (1 - 1e-9) * (hi - lo) || b <= a)
            continue;
        NurbsSurface cut = result;
        if (cut.trim(d, {a, b}))
            result = cut;
    }
    return result;
}

std::vector<int> active_faces(const BRep& brep) {
    std::vector<int> result;
    for (const BRepSolid& solid : brep.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces)
                result.push_back(face.index);
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

struct Filler {
    DS& ds;
    std::array<std::vector<int>, 2> act_v{}, act_e{}, act_f{};
    std::array<FlatBvh, 2> e_bvh{}, f_bvh{};
    std::map<int, Curve> edge_forms{};
    std::map<int, Surface> face_forms{};
    std::map<std::pair<int, int>, std::vector<std::array<double, 2>>> lying{}; // (edge, edge of the other operand) -> the pave blocks of the first, as ranges, that EE made common with blocks of the second
    struct Extent {
        int s1, s2, vertex;
        double reach;
        int kind; // 1 a vertex of two edges, 2 one of an edge and a face, 3 one that was there where an edge crosses a face
        std::vector<Point> ends{}; // where a measured common part ends on either side of the vertex
    };
    std::vector<Extent> extents{};
    std::vector<std::pair<int, bool>> avoid_extension{}; // a vertex, and whether it grew to hold the crossing
    std::vector<double> ef_held{};
    std::vector<double> ff_held{};
    std::vector<std::pair<int, int>> micro{};
    int ef_start = 0;
    std::vector<std::pair<int, double>> ef_spans{};

    std::vector<double> snapshot_tolerances() const {
        std::vector<double> out(ds.vertices.size());
        for (size_t i = 0; i < ds.vertices.size(); ++i)
            out[i] = ds.vertices[i].tolerance;
        return out;
    }

    double held_tol(const std::vector<double>& held, int v, double fallback) const {
        const int rv = ds.real(v);
        return static_cast<size_t>(rv) < held.size() ? held[rv] : fallback;
    }

    double held_tol(const std::vector<double>& held, int v) const { return held_tol(held, v, tol(v)); }

    double held_tol(const std::map<int, double>& before, int v) const {
        const auto it = before.find(ds.real(v));
        return it != before.end() ? it->second : tol(v);
    }

    bool extent_matches(const Extent& r, int rv, int ia, int ib, int mode) const {
        if (ds.real(r.vertex) != rv || (mode != 0 && r.kind != mode))
            return false;
        const auto has_edge = [&](int f, int e) {
            const std::vector<int>& edges = ds.faces[f].edges;
            return std::find(edges.begin(), edges.end(), e) != edges.end();
        };
        return r.kind > 1
            ? ((r.s2 == ia && has_edge(ib, r.s1)) || (r.s2 == ib && has_edge(ia, r.s1)))
            : ((has_edge(ia, r.s1) && has_edge(ib, r.s2)) || (has_edge(ib, r.s1) && has_edge(ia, r.s2)));
    }

    bool extent_covers(int v, int ia, int ib, int mode, const Point& q, double ctol, double current_tol) const {
        const int rv = ds.real(v);
        const double base_tol = held_tol(ff_held, rv, current_tol);
        const double d = at(rv).distance(q);
        if (d <= 2.0 * (current_tol + ctol + ds.fuzzy))
            return true;
        if (mode != 0 && std::any_of(avoid_extension.begin(), avoid_extension.end(), [&](const auto& x) { return ds.real(x.first) == rv; }))
            return false;
        for (const Extent& r : extents)
            if (extent_matches(r, rv, ia, ib, mode)) {
                const Vector to = q - at(rv);
                const double reach = r.ends.empty() ? r.reach : at(rv).distance(r.ends[to.dot(r.ends[1] - at(rv)) > to.dot(r.ends[0] - at(rv))]);
                if (d <= 2.0 * (std::max(base_tol, reach) + ctol + ds.fuzzy))
                    return true;
            }
        return false;
    }

    double extended_reach(int v, int ia, int ib, int mode) const {
        const int rv = ds.real(v);
        if (mode != 0 && std::any_of(avoid_extension.begin(), avoid_extension.end(), [&](const auto& x) { return ds.real(x.first) == rv && (mode != 3 || x.second); }))
            return 0.0;
        double out = 0.0;
        for (const Extent& r : extents)
            if (extent_matches(r, rv, ia, ib, mode))
                out = std::max(out, r.reach);
        return out;
    }

    /// The line, circle or ellipse an edge is to rounding, recognized while the pools hold freeform curves
    const Curve& form(int e) {
        const Curve& c = ds.curve_of(ds.edges[e]);
        if (c.kind() != Curve::Kind::Nurbs)
            return c;
        const auto found = edge_forms.find(e);
        return found != edge_forms.end() ? found->second : edge_forms[e] = Curve::recognized(c.nurbs());
    }

    /// The plane, cylinder, cone, sphere or torus a face's surface is to rounding
    const Surface& form(const Face& f, int id) {
        if (ds.surface_of(f).kind() != Surface::Kind::Nurbs)
            return ds.surface_of(f);
        const auto found = face_forms.find(id);
        if (found != face_forms.end())
            return found->second;
        const NurbsSurface& s = ds.surface_of(f).nurbs();
        const Box box = surface_box(s, 0.0);
        return face_forms[id] = Surface::recognized(s, 1e-10 * Point(box.lo[0], box.lo[1], box.lo[2]).distance(Point(box.hi[0], box.hi[1], box.hi[2])));
    }

    /// IntAna_IntConicQuad for an edge and a face that have forms: the clean crossings of the edge's range with the whole surface. False where there is no closed form, where the edge touches the surface or meets it at a shallow angle, or comes within the tolerance of it without crossing: those are the tolerant intersection's.
    bool closed_form_ef(int e, int fid, double tolerance, curve_surface_intersection::Result& r, bool& need_tolerant) {
        need_tolerant = false;
        const Edge& edge = ds.edges[e];
        const Curve& curve = form(e);
        const Surface& surface = form(ds.faces[fid], fid);
        if (curve.kind() == Curve::Kind::Nurbs || surface.kind() == Surface::Kind::Nurbs)
            return false;
        const intersection_analytic::Result exact = intersection_analytic::curve_surface(curve, surface, tolerance);
        if (!exact.done || exact.coincident)
            return false;
        const Curve& c = ds.curve_of(edge);
        const Surface& s = ds.surface_of(ds.faces[fid]);
        const auto [d0, d1] = curve.domain();
        std::vector<curve_surface_intersection::Hit> hits;
        for (const intersection_analytic::Hit& hit : exact.points) {
            if (hit.t < d0 - 1e-9 * (d1 - d0) || hit.t > d1 + 1e-9 * (d1 - d0))
                continue;
            double t = parameter(c, hit.point, edge.t0, edge.t1);
            auto [u, v] = s.closest_parameters(hit.point);
            if (!hit.tangent && (c.kind() == Curve::Kind::Nurbs || s.kind() == Surface::Kind::Nurbs)) {
                double best = c.point_at(t).distance(s.point_at(u, v));
                const auto [u0, u1] = s.domain(0);
                const auto [v0, v1] = s.domain(1);
                for (int it = 0; it < 8 && best > 1e-12 && best <= tolerance; ++it) {
                    const std::vector<Vector> cd = c.evaluate(t, 1), sd = s.evaluate(u, v, 1);
                    const Vector r3 = cd[0] - sd[0], c0 = cd[1], c1 = sd[2] * -1.0, c2 = sd[1] * -1.0, cr = c1.cross(c2);
                    const double det = c0.dot(cr), scale = c0.magnitude() * c1.magnitude() * c2.magnitude();
                    if (!(scale > 0.0) || std::abs(det) <= 1e-14 * scale)
                        break;
                    const double nt = std::clamp(t - r3.dot(cr) / det, edge.t0, edge.t1);
                    double nu = u - c0.dot(r3.cross(c2)) / det, nv = v - c0.dot(c1.cross(r3)) / det;
                    if (s.kind() == Surface::Kind::Nurbs)
                        nu = std::clamp(nu, u0, u1), nv = std::clamp(nv, v0, v1);
                    const Point nc = c.point_at(nt), ns = s.point_at(nu, nv);
                    const double nd = nc.distance(ns);
                    if (!std::isfinite(nd) || nd >= best || nc.distance(hit.point) > tolerance)
                        break;
                    t = nt, u = nu, v = nv, best = nd;
                }
            }
            const Point hit_pt = c.point_at(t);
            Vector along = c.tangent_at(t), normal = s.normal_at(u, v);
            along.normalize_self();
            normal.normalize_self();
            if (hit.tangent || hit_pt.distance(hit.point) > tolerance || s.point_at(u, v).distance(hit_pt) > tolerance) {
                need_tolerant = true;
                continue;
            }
            need_tolerant = need_tolerant || std::abs(along.dot(normal)) < 0.02;
            hits.push_back({hit_pt, t, u, v, false});
        }
        // Where the edge comes nearest to the surface without a crossing there, it must stay clear of the tolerance.
        if (curve.kind() == Curve::Kind::Line && surface.kind() == Surface::Kind::Plane) {
            for (double t : {edge.t0, edge.t1}) {
                const Point p = c.point_at(t);
                bool ok = surface.distance(p) > tolerance;
                for (const curve_surface_intersection::Hit& hit : hits)
                    ok = ok || hit.point.distance(p) <= 100.0 * tolerance;
                if (!ok)
                    need_tolerant = true;
            }
            r.points = std::move(hits);
            return true;
        }
        // The distance to the surface changes no faster than the edge runs: one sample tells a range around it clear, or within reach of a crossing.
        const double speed = c.kind() == Curve::Kind::Line ? 1.0 : c.kind() == Curve::Kind::Circle ? c.radius() : c.kind() == Curve::Kind::Ellipse ? std::max(c.radius(), c.minor()) : 1e300;
        const auto clear = [&](double gap, double reach) { return gap - speed * std::abs(reach) > 1.001 * tolerance; };
        const auto crossed = [&](const xyz& p, double reach) {
            return std::any_of(hits.begin(), hits.end(), [&](const curve_surface_intersection::Hit& hit) { return (xyz(hit.point) - p).length() + speed * std::abs(reach) <= 100.0 * tolerance; });
        };
        const int n = 32;
        const double range = edge.t1 - edge.t0;
        std::array<double, n + 1> d{};
        const bool away = need_tolerant || clear(surface.distance(c.point(edge.t0 + 0.5 * range)), 0.5 * range);
        for (int i = 0; i <= n && !away; ++i)
            d[i] = surface.distance(c.point(edge.t0 + range * i / n));
        for (int i = 0; i <= n && !away && !need_tolerant; ++i) {
            if ((i > 0 && d[i] > d[i - 1]) || (i < n && d[i] > d[i + 1]) || clear(d[i], range / n))
                continue;
            double lo = edge.t0 + range * std::max(i - 1, 0) / n, hi = edge.t0 + range * std::min(i + 1, n) / n;
            bool crossing = false;
            for (int k = 0; k < 50 && !crossing; ++k) {
                const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                const xyz p1 = c.point(m1);
                const double g1 = surface.distance(p1), g2 = surface.distance(c.point(m2));
                crossing = clear(std::min(g1, g2), (hi - lo) / 3) || crossed(p1, hi - lo);
                (g1 < g2 ? hi : lo) = g1 < g2 ? m2 : m1;
            }
            const xyz p = c.point(0.5 * (lo + hi));
            need_tolerant = !crossing && !(surface.distance(p) > tolerance) && !crossed(p, 0.0);
        }
        r.points = std::move(hits);
        return true;
    }

    /// The point of an edge nearest to p
    Point nearest(const Edge& e, const Point& p) const { return ds.curve_of(e).point_at(parameter(ds.curve_of(e), p, e.t0, e.t1)); }

    double tol(int v) const { return ds.vertices[ds.real(v)].tolerance; }
    const Point& at(int v) const { return ds.vertices[ds.real(v)].point; }

    /// How far an edge's curve runs from a face it bounds: the edge tolerance of BRepLib::SameParameter, which loose files do not carry
    static double deviation(const BRep& brep, const BRepRef& use, int face) {
        const BRepEdge& e = brep.m_edges[use.index];
        if (e.degenerated || e.curve_3d_index < 0)
            return 0.0;
        const int s_idx = brep.m_faces[face].surface_index;
        const BRepCurveOnSurface* pc = brep.find_pcurve(use.index, s_idx);
        if (!pc || pc->curve_2d_index < 0)
            return 0.0;
        const bool second = pc->use_second(use.orientation);
        const Curve& c = brep.m_curves_3d[e.curve_3d_index];
        const Curve2d& p = brep.m_curves_2d[pc->index_for(use.orientation)];
        const Surface& s = brep.m_surfaces[s_idx];
        const auto [c0, c1] = brep.edge_range(use.index);
        const auto [p0, p1] = brep.pcurve_range(*pc, second);
        if (c.kind() == Curve::Kind::Line && p.kind() == Curve::Kind::Line && s.kind() == Surface::Kind::Plane) {
            const Point q = c.point_at(0.5 * (c0 + c1)), uv = p.point_at(0.5 * (p0 + p1));
            const double d = s.point_at(uv[0], uv[1]).distance(q);
            return d > confusion ? std::min(d, s.distance(q)) : d;
        }
        double worst = 0.0;
        for (int i = 1; i < 8; ++i) {
            const double f = i / 8.0;
            const Point q = c.point_at(c0 + f * (c1 - c0));
            const Point uv = p.point_at(p0 + f * (p1 - p0));
            double d = s.point_at(uv[0], uv[1]).distance(q);
            if (d > std::max(worst, confusion))
                d = std::min(d, s.closest_point(q).distance(q));
            worst = std::max(worst, d);
        }
        return worst;
    }

    void init(const BRep& a, const BRep& b) {
        ds.operands = {&a, &b};
        for (int o = 0; o < 2; ++o) {
            const BRep& brep = ds.brep(o);
            ds.vertex_offset[o] = static_cast<int>(ds.vertices.size());
            ds.edge_offset[o] = static_cast<int>(ds.edges.size());
            ds.face_offset[o] = static_cast<int>(ds.faces.size());
            for (int i = 0; i < brep.vertex_count(); ++i)
                ds.vertices.push_back({brep.m_vertices[i].point, std::max(brep.m_vertices[i].tolerance, confusion), o, i, -1, 0.0, false});
            for (int i = 0; i < brep.edge_count(); ++i) {
                const BRepEdge& e = brep.m_edges[i];
                Edge edge;
                edge.operand = o;
                edge.local = i;
                edge.tolerance = std::max(e.tolerance, confusion);
                edge.degenerated = e.degenerated;
                if (e.degenerated)
                    std::tie(edge.t0, edge.t1) = brep.pcurve_range(e.pcurves.at(0));
                else {
                    std::tie(edge.t0, edge.t1) = brep.edge_range(i);
                    if (e.range[0] < e.range[1])
                        edge.piece = std::make_shared<const Curve>(brep.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Nurbs ? Curve(brep.edge_nurbs(i)) : brep.edge_curve(i));
                }
                edge.paves = {{ds.vertex_offset[o] + e.start_vertex, edge.t0}, {ds.vertex_offset[o] + e.end_vertex, edge.t1}};
                ds.edges.push_back(std::move(edge));
            }
            for (int i = 0; i < brep.face_count(); ++i) {
                ds.faces.emplace_back();
                ds.faces.back().operand = o;
                ds.faces.back().local = i;
                ds.faces.back().tolerance = std::max(brep.m_faces[i].tolerance, confusion);
            }
            std::vector<bool> used_e(brep.edge_count(), false), used_v(brep.vertex_count(), false);
            act_f[o] = active_faces(brep);
            for (int f : act_f[o]) {
                Face& face = ds.faces[ds.face_offset[o] + f];
                for (const BRepRef& wire : brep.m_faces[f].wires)
                    for (const BRepRef& use : brep.wire_edges(wire)) {
                        const int e = ds.edge_offset[o] + use.index;
                        if (std::find(face.edges.begin(), face.edges.end(), e) == face.edges.end())
                            face.edges.push_back(e);
                        else if (std::find(face.seams.begin(), face.seams.end(), e) == face.seams.end())
                            face.seams.push_back(e);
                        ds.edges[e].tolerance = std::max({ds.edges[e].tolerance, face.tolerance, deviation(brep, use, f)});
                        used_e[use.index] = true;
                    }
                face.region = face_region(brep, f, face.tolerance);
                double grow = face.tolerance;
                for (int e : face.edges)
                    grow = std::max(grow, ds.edges[e].tolerance);
                if (!analytic_face_box(ds.surface_of(face), face.region, grow, face.box) && !nurbs_face_box(ds.surface_of(face), face.region, grow, face.box)) {
                    face.patch = patch(ds.surface_of(face), face.region);
                    face.box = surface_box(face.patch, grow);
                }
            }
            for (int i = 0; i < brep.edge_count(); ++i) {
                if (!used_e[i])
                    continue;
                act_e[o].push_back(ds.edge_offset[o] + i);
                Edge& edge = ds.edges[ds.edge_offset[o] + i];
                for (const Pave& p : edge.paves) {
                    used_v[ds.vertices[p.vertex].local] = true;
                    ds.vertices[p.vertex].tolerance = std::max(ds.vertices[p.vertex].tolerance, edge.tolerance);
                }
                if (!edge.degenerated)
                    edge.box = curve_box(ds.curve_of(edge), edge.t0, edge.t1, edge.tolerance);
            }
            for (int i = 0; i < brep.vertex_count(); ++i)
                if (used_v[i])
                    act_v[o].push_back(ds.vertex_offset[o] + i);
            std::vector<FlatBvh::Item> e_items, f_items;
            e_items.reserve(act_e[o].size());
            for (int e : act_e[o])
                if (!ds.edges[e].degenerated)
                    e_items.push_back({ds.edges[e].box.lo, ds.edges[e].box.hi, e});
            e_bvh[o].build(std::move(e_items));
            f_items.reserve(act_f[o].size());
            for (int f : act_f[o]) {
                const Face& face = ds.faces[ds.face_offset[o] + f];
                f_items.push_back({face.box.lo, face.box.hi, f});
            }
            f_bvh[o].build(std::move(f_items));
        }
    }

    /// The real vertices of an operand, each once
    std::vector<int> real_vertices(int o) const {
        std::vector<int> result;
        for (int v : act_v[o])
            result.push_back(ds.real(v));
        std::sort(result.begin(), result.end());
        result.erase(std::unique(result.begin(), result.end()), result.end());
        return result;
    }

    bool has_pave(int e, int v) const {
        for (const Pave& p : ds.edges[e].paves)
            if (ds.real(p.vertex) == ds.real(v))
                return true;
        return false;
    }

    void add_pave(int e, int v, double t) {
        if (!has_pave(e, v))
            ds.edges[e].paves.push_back({v, std::clamp(t, ds.edges[e].t0, ds.edges[e].t1)});
    }

    void grow(int v, double tolerance) {
        Vertex& vertex = ds.vertices[ds.real(v)];
        vertex.tolerance = std::max(vertex.tolerance, tolerance);
    }

    /// The vertex among the candidates whose ball, grown by the tolerance, holds the point
    int find_vertex(const std::vector<int>& candidates, const Point& p, double tolerance) const {
        int best = -1;
        double nearest = 1e300;
        for (int v : candidates) {
            const double d = at(v).distance(p);
            if (d <= tol(v) + tolerance + ds.fuzzy && d < nearest) {
                nearest = d;
                best = ds.real(v);
            }
        }
        return best;
    }

    std::vector<int> face_vertices(const Face& f) const { return ds.face_vertices(static_cast<int>(&f - ds.faces.data())); }

    std::vector<int> edge_vertices(int e) const {
        std::vector<int> result;
        for (const Pave& p : ds.edges[e].paves)
            result.push_back(ds.real(p.vertex));
        return result;
    }

    /// The parameter step over which a crossing leaves the tolerance and a common part does not
    static double probe(const Curve& c, const Edge& edge, double tolerance) {
        const double length = c.point_at(edge.t0).distance(c.point_at(edge.t1)) + c.point_at(edge.t0).distance(c.point_at(0.5 * (edge.t0 + edge.t1)));
        return (edge.t1 - edge.t0) * std::max(1e-2, 4.0 * tolerance / std::max(length, 1e-300));
    }

    /// How far an edge runs, closed or not: its ends by way of its middle
    static double extent(const Curve& c, const Edge& edge) {
        const Point mid = c.point_at(0.5 * (edge.t0 + edge.t1));
        return c.point_at(edge.t0).distance(mid) + mid.distance(c.point_at(edge.t1));
    }

    /// So near another shape from end to end that the exact search cannot end: its boxes part only where they are no longer than the gap, and it takes 200000 at most
    static double beside(const Edge& edge) { return Point(edge.box.lo[0], edge.box.lo[1], edge.box.lo[2]).distance(Point(edge.box.hi[0], edge.box.hi[1], edge.box.hi[2])) / 200000.0; }

    /// The range around t where an edge stays within the tolerance of another shape, measured along the edge: the common part there (IntTools_CommonPrt::Range1)
    template <class Gap> static std::array<double, 2> common_part(const Curve& c, const Edge& edge, double t, double tolerance, const Gap& gap) {
        std::array<double, 2> part{t, t};
        for (int side = 0; side < 2; ++side) {
            const double end = side ? edge.t1 : edge.t0;
            double in = 0.0, out = (side ? 1.0 : -1.0) * (edge.t1 - edge.t0) * std::min(20.0 * tolerance / std::max(extent(c, edge), 1e-300), 1.0);
            while (std::abs(out) < std::abs(end - t) && gap(c.point_at(t + out)) <= tolerance)
                in = out, out *= 2.0;
            if (std::abs(out) >= std::abs(end - t)) {
                out = end - t;
                if (gap(c.point_at(end)) <= tolerance)
                    in = out;
            }
            for (int k = 0; k < 20 && in != out; ++k)
                (gap(c.point_at(t + 0.5 * (in + out))) <= tolerance ? in : out) = 0.5 * (in + out);
            part[side] = t + in;
        }
        return part;
    }

    /// An edge's ends and the knots of its curve between them
    static std::vector<double> spans(const Curve& c, const Edge& edge) {
        std::vector<double> stops{edge.t0};
        if (c.kind() == Curve::Kind::Nurbs)
            for (double t : c.nurbs().get_span_vector())
                if (t > edge.t0 && t < edge.t1)
                    stops.push_back(t);
        stops.push_back(edge.t1);
        return stops;
    }

    /// Whether a knot parts two parameters; one they run along does not
    static bool parted(const std::vector<double>& knots, double a, double b) {
        return std::any_of(knots.begin(), knots.end(), [&](double k) { return std::min(a, b) < k && k < std::max(a, b) && std::min(std::abs(k - a), std::abs(k - b)) > 1e-6 * (knots.back() - knots.front()); });
    }

    /// How far a point of an edge is off a surface. Between one tolerance and a hundred, what the edge is off its own faces there does not count: one that was fitted to them weaves about a surface they lie on.
    double off_face(int e, const Surface& s, const Point& q, double tolerance) const {
        const double d = s.closest_point(q).distance(q);
        double own = 0.0;
        if (d > tolerance && d <= 100.0 * tolerance)
            for (const Face& g : ds.faces)
                if (std::find(g.edges.begin(), g.edges.end(), e) != g.edges.end())
                    own = std::max(own, ds.surface_of(g).closest_point(q).distance(q));
        return d - own;
    }

    /// The pieces of a part of an edge between the rises off the other shape narrower than the steps it was measured by: its knots, where a control point of a cubic pulls hardest, and the middle of each span between them are looked at
    template <class Gap> static std::vector<std::array<double, 2>> unbroken(const Curve& c, const std::array<double, 2>& part, double tolerance, const Gap& gap) {
        std::vector<std::array<double, 2>> pieces{part};
        std::vector<double> places;
        if (c.kind() == Curve::Kind::Nurbs) {
            const std::vector<double> knots = c.nurbs().get_span_vector();
            for (size_t k = 0; k + 1 < knots.size(); ++k)
                for (const double t : {knots[k], 0.5 * (knots[k] + knots[k + 1])})
                    if (t > part[0] && t < part[1])
                        places.push_back(t);
        }
        places.push_back(part[1]);
        double last = part[0];
        bool off = false;
        for (double t : places) {
            if ((t < part[1] && gap(c.point_at(t)) > tolerance) != off) {
                double a = last, b = t;
                for (int k = 0; k < 40; ++k) {
                    const double m = 0.5 * (a + b);
                    ((gap(c.point_at(m)) > tolerance) == off ? a : b) = m;
                }
                if (off)
                    pieces.push_back({b, part[1]});
                else
                    pieces.back()[1] = a;
                off = !off;
            }
            last = t;
        }
        return pieces;
    }

    /// How far a vertex at t stands for its edge (ExtendedTolerance): to the farther end of its common part
    static double reach_of(const Curve& c, double t, const std::array<double, 2>& part) {
        return std::max(c.point_at(t).distance(c.point_at(part[0])), c.point_at(t).distance(c.point_at(part[1])));
    }

    /// One vertex for every chain of vertices of two lists that lie within their tolerances of each other (PerformVV)
    template <class Apart> void fuse(const std::vector<int>& first, const std::vector<int>& second, double fuzzy, const Apart& apart) {
        std::vector<int> parent(ds.vertices.size());
        std::iota(parent.begin(), parent.end(), 0);
        const auto root = [&](int v) {
            while (parent[v] != v)
                v = parent[v] = parent[parent[v]];
            return v;
        };
        std::vector<FlatBvh::Item> v_items;
        v_items.reserve(second.size());
        for (int w : second) {
            Box wb;
            wb.add(at(w), tol(w));
            v_items.push_back({wb.lo, wb.hi, w});
        }
        FlatBvh v1_bvh;
        v1_bvh.build(std::move(v_items));
        std::vector<int> hits;
        for (int v : first) {
            Box vb;
            vb.add(at(v), tol(v));
            hits.clear();
            v1_bvh.query_box(vb.lo, vb.hi, fuzzy, [&](int w) { hits.push_back(w); });
            std::sort(hits.begin(), hits.end());
            for (int w : hits)
                if (apart(v, w) && at(v).distance(at(w)) <= tol(v) + tol(w) + fuzzy)
                    parent[root(v)] = root(w);
        }
        std::map<int, std::vector<int>> groups;
        for (const std::vector<int>* list : {&first, &second})
            for (int v : *list)
                groups[root(v)].push_back(v);
        for (const auto& [unused, group] : groups)
            if (group.size() > 1)
                ds.merge(group);
    }

    void perform_vv() {
        fuse(act_v[0], act_v[1], ds.fuzzy, [](int, int) { return true; });
    }

    void perform_ve() {
        std::vector<int> hits;
        for (int o = 0; o < 2; ++o)
            for (int v : real_vertices(o)) {
                Box box;
                box.add(at(v), tol(v));
                hits.clear();
                e_bvh[1 - o].query_box(box.lo, box.hi, ds.fuzzy, [&](int e) { hits.push_back(e); });
                std::sort(hits.begin(), hits.end());
                for (int e : hits) {
                    Edge& edge = ds.edges[e];
                    Box cur;
                    cur.add(at(v), tol(v));
                    if (edge.degenerated || !cur.overlaps(edge.box, ds.fuzzy) || has_pave(e, v))
                        continue;
                    const Curve& c = ds.curve_of(edge);
                    const double t = parameter(c, at(v), edge.t0, edge.t1);
                    const double d = c.point_at(t).distance(at(v));
                    if (d > tol(v) + edge.tolerance + ds.fuzzy)
                        continue;
                    grow(v, d + edge.tolerance);
                    add_pave(e, v, t);
                }
            }
    }

    /// The paves of an edge in order: its pave blocks as they stand
    static std::vector<Pave> ordered(const Edge& e) {
        std::vector<Pave> paves(e.paves.begin() + 2, e.paves.end());
        std::sort(paves.begin(), paves.end(), [](const Pave& x, const Pave& y) { return x.t < y.t; });
        paves.insert(paves.begin(), e.paves[0]);
        paves.push_back(e.paves[1]);
        return paves;
    }

    /// IntTools_EdgeEdge::IsCoincident: more than half of 24 points of a block are on another, none a hundred times as far
    bool mostly_on(const PaveBlock& a, const PaveBlock& b, double tolerance) const {
        int count = 0;
        double worst = 0.0;
        for (int i = 0; i < 24 && worst <= 100.0 * tolerance; ++i) {
            const double off = ds.off_block(b, ds.block_point(a, i / 23.0));
            count += off < tolerance;
            worst = std::max(worst, off);
        }
        return count > 12 && worst <= 100.0 * tolerance;
    }

    /// Whether an edge at t is inside a pave block of it that is common with one of another edge
    bool held(int e, int g, double t) const {
        const auto found = lying.find({e, g});
        return found != lying.end() && std::any_of(found->second.begin(), found->second.end(), [&](const std::array<double, 2>& part) { return t > part[0] && t < part[1]; });
    }

    /// Parts of an edge in order, those that touch as one
    static std::vector<std::array<double, 2>> merged(std::vector<std::array<double, 2>> parts) {
        std::sort(parts.begin(), parts.end());
        for (size_t k = 1; k < parts.size();)
            if (parts[k][0] <= parts[k - 1][1]) {
                parts[k - 1][1] = std::max(parts[k - 1][1], parts[k][1]);
                parts.erase(parts.begin() + k);
            } else
                ++k;
        return parts;
    }

    /// IntTools_EdgeEdge::ComputeLineLine: a straight edge coincides with another's line only when both of its ends lie within tolerance of that line
    bool line_on_line(int ea, int eb, double tolerance) {
        const Edge &a = ds.edges[ea], &b = ds.edges[eb];
        const Curve &ca = ds.curve_of(a), &cb = ds.curve_of(b);
        const Point o2 = cb.point_at(0.5 * (b.t0 + b.t1)), p1 = ca.point_at(a.t0), p2 = ca.point_at(a.t1);
        const Vector d2 = form(eb).x().normalized();
        return (p1 - o2).cross(d2).magnitude() <= tolerance && (p2 - o2).cross(d2).magnitude() <= tolerance;
    }

    /// The part of edge ea that runs within the tolerance of edge eb, where that is a quarter of it or more (the coincidence IntTools_EdgeEdge looks for before any crossing)
    bool coincident_part(int ea, int eb, double tolerance, std::array<double, 2>& part) {
        const Edge& a = ds.edges[ea];
        const Edge& b = ds.edges[eb];
        const Curve& ca = ds.curve_of(a);
        if (form(ea).kind() == Curve::Kind::Line && form(eb).kind() == Curve::Kind::Line) {
            if (!line_on_line(ea, eb, tolerance))
                return false;
            const Curve& cb = ds.curve_of(b);
            const Point p1 = ca.point_at(a.t0), p2 = ca.point_at(a.t1), ob = cb.point_at(b.t0);
            const Vector va = p2 - p1, db = (cb.point_at(b.t1) - ob);
            const double la = va.magnitude(), lb = db.magnitude();
            if (!(la > 0.0 && lb > 0.0))
                return false;
            const Vector ub = db * (1.0 / lb);
            double s1 = (p1 - ob).dot(ub), s2 = (p2 - ob).dot(ub);
            const bool rev = s1 > s2;
            if (rev)
                std::swap(s1, s2);
            if (s2 < 0.0 || s1 > lb)
                return false;
            const double c1 = std::max(0.0, s1), c2 = std::min(lb, s2);
            const double f1 = rev ? (s2 - c2) / la : (c1 - s1) / la;
            const double f2 = rev ? (s2 - c1) / la : (c2 - s1) / la;
            part = {a.t0 + std::clamp(f1, 0.0, 1.0) * (a.t1 - a.t0), a.t0 + std::clamp(f2, 0.0, 1.0) * (a.t1 - a.t0)};
            return part[1] - part[0] > 2.0 * probe(ca, a, tolerance);
        }
        const auto gap = [&](const Point& q) { return nearest(b, q).distance(q); };
        const auto t = [&](int i) { return a.t0 + (a.t1 - a.t0) * i / 8; };
        std::array<int, 9> known;
        known.fill(-1);
        // Along the other edge, not across it: edges that cross are within a wide tolerance for a part of them as well.
        const auto along = [&](int i) {
            const Point q = ca.point_at(t(i));
            const Curve& cb = ds.curve_of(b);
            const double tb = parameter(cb, q, b.t0, b.t1);
            Vector da = ca.tangent_at(t(i)), db = cb.tangent_at(tb);
            da.normalize_self();
            db.normalize_self();
            return cb.point_at(tb).distance(q) <= tolerance && da.cross(db).magnitude() <= 0.05;
        };
        const auto within = [&](int i) { return known[i] >= 0 ? known[i] : known[i] = along(i); };
        for (int i : {4, 2, 6})
            for (int j = std::max(i - 1, 1); within(i) && j <= std::min(i + 1, 7); ++j)
                if (within(j - 1) && within(j) && within(j + 1)) {
                    part = common_part(ca, a, t(j), tolerance, gap);
                    return part[1] - part[0] > 2.0 * probe(ca, a, tolerance);
                }
        return false;
    }

    /// Two faces are one by samples that stop an eighteenth short of their bounds: there they may part by a fifth more than the tolerance, and their edges are still one. A common part runs on to the next end of either edge, whose vertex lies on both, and past it where the other edge is closed.
    void carry_on(int ex, int ey, double tolerance, std::array<double, 2>& part) {
        const Edge &x = ds.edges[ex], &y = ds.edges[ey];
        const Curve& c = ds.curve_of(x);
        for (int side = 0; side < 2; ++side) {
            const double end = side ? x.t1 : x.t0;
            for (bool on = true; on && part[side] != end;) {
                double to = end;
                int v = x.paves[side].vertex, onto = ey;
                for (int w : {y.paves[0].vertex, y.paves[1].vertex})
                    if (const double t = parameter(c, at(w), x.t0, x.t1); side ? t > part[1] && t < to : t < part[0] && t > to)
                        to = t, v = w, onto = ex;
                const Edge& other = ds.edges[onto];
                on = has_pave(onto, v) || std::min(at(v).distance(at(other.paves[0].vertex)), at(v).distance(at(other.paves[1].vertex))) > 2.0 * tolerance;
                for (int k = 1; on && k <= 24; ++k) {
                    const Point p = c.point_at(part[side] + (to - part[side]) * k / 24);
                    on = nearest(y, p).distance(p) <= 1.2 * tolerance;
                }
                if (!on)
                    break;
                part[side] = to;
                const double t = parameter(ds.curve_of(other), at(v), other.t0, other.t1);
                if (!has_pave(onto, v))
                    grow(v, ds.curve_of(other).point_at(t).distance(at(v)) + other.tolerance);
                add_pave(onto, v, t);
                on = ds.real(y.paves[0].vertex) == ds.real(y.paves[1].vertex);
            }
        }
    }

    void perform_ee() {
        std::vector<int> hits;
        for (int ea : act_e[0]) {
            if (ds.edges[ea].degenerated)
                continue;
            hits.clear();
            e_bvh[1].query_box(ds.edges[ea].box.lo, ds.edges[ea].box.hi, ds.fuzzy, [&](int eb) { hits.push_back(eb); });
            std::sort(hits.begin(), hits.end());
            for (int eb : hits) {
                const Edge& a = ds.edges[ea];
                const Edge& b = ds.edges[eb];
                if (a.degenerated || b.degenerated || !a.box.overlaps(b.box, ds.fuzzy))
                    continue;
                const double tolerance = a.tolerance + b.tolerance + ds.fuzzy;
                // PerformEE: pave blocks between the same two vertices are a common block where most of the first lies on the second (IntTools_EdgeEdge::IsCoincident). No crossing is looked for in them, and EF leaves them to the faces of the other edge.
                const std::vector<Pave> pa = ordered(a), pb = ordered(b);
                std::vector<std::array<double, 2>> on;
                for (size_t i = 1; i < pa.size(); ++i)
                    for (size_t j = 1; j < pb.size(); ++j)
                        if (std::minmax({ds.real(pa[i - 1].vertex), ds.real(pa[i].vertex)}) == std::minmax({ds.real(pb[j - 1].vertex), ds.real(pb[j].vertex)}) && mostly_on({ea, -1, pa[i - 1], pa[i]}, {eb, -1, pb[j - 1], pb[j]}, tolerance)) {
                            on.push_back({pa[i - 1].t, pa[i].t});
                            lying[{ea, eb}].push_back(on.back());
                            lying[{eb, ea}].push_back({pb[j - 1].t, pb[j].t});
                        }
                if (!on.empty() && (on.size() + 1 >= pa.size() || on.size() + 1 >= pb.size()))
                    continue;
                curve_intersection::Result r;
                std::vector<std::array<double, 2>> shared;
                bool ee_need_tolerant = false;
                try {
                    if (!analytic_ee(ea, eb, tolerance, r, ee_need_tolerant)) {
                        // Inside a part where one edge lies on the other no hit is a vertex (ee_point): the crossings are looked for outside it.
                        std::array<double, 2> part;
                        const int cut = !on.empty() ? -1 : coincident_part(ea, eb, tolerance, part) ? 0 : coincident_part(eb, ea, tolerance, part) ? 1 : -1;
                        if (cut >= 0)
                            carry_on(cut ? eb : ea, cut ? ea : eb, tolerance, part);
                        const auto cross = [&](const Curve& pa, const Curve& pb) {
                            const curve_intersection::Result found = curve_intersection::intersect(pa.nurbs(), pb.nurbs(), tolerance);
                            for (const curve_intersection::Hit& hit : found.points)
                                r.points.push_back({hit.point, true_parameter(pa, hit.a), true_parameter(pb, hit.b), hit.tangent});
                            for (const curve_intersection::Overlap& part : found.overlaps)
                                shared.push_back({true_parameter(pa, part.a0), true_parameter(pa, part.a1)});
                            if (!found.complete)
                                r.complete = false, r.failure = found.failure;
                        };
                        const Edge& x = cut == 1 ? b : a;
                        const double step = cut < 0 ? 0.0 : probe(ds.curve_of(x), x, tolerance);
                        bool hopeless = cut < 0 && on.empty();
                        for (int d = 0; d < 3 && hopeless; ++d)
                            hopeless = std::min(a.box.lo[d] - b.box.lo[d], b.box.hi[d] - a.box.hi[d]) > -50000.0 * beside(a);
                        for (double k : {0.5, 0.3, 0.7, 0.1, 0.9})
                            if (hopeless) {
                                const Point p = ds.curve_of(a).point_at(a.t0 + k * (a.t1 - a.t0));
                                hopeless = nearest(b, p).distance(p) <= beside(a);
                            }
                        if (hopeless)
                            r.complete = false, r.failure = "edges run beside each other";
                        else if (cut < 0 && on.empty())
                            cross(ds.curve_of(a), ds.curve_of(b));
                        for (size_t k = 0; k <= on.size() && !on.empty(); ++k) {
                            Curve piece = ds.curve_of(a);
                            const double lo = k ? on[k - 1][1] : a.t0, hi = k < on.size() ? on[k][0] : a.t1;
                            if (hi > lo && piece.set_domain(lo, hi))
                                cross(piece, ds.curve_of(b));
                        }
                        // Edges that weave about the tolerance of each other stay together beside the part as well. A hit with the edge within the tolerance a probe to either side of it is no vertex (ee_point): the piece is crossed only where a sample within a probe is not.
                        const auto outside = [&](double lo, double hi) {
                            const int n = static_cast<int>(std::ceil((hi - lo) / (0.125 * step))), reach = 10;
                            std::vector<std::array<double, 2>> runs;
                            if (cut || n > 4096 || n < 4 * reach || step * extent(ds.curve_of(a), a) < 30.0 * tolerance * (a.t1 - a.t0))
                                runs.push_back({lo, hi});
                            else {
                                std::vector<char> off(n + 2 * reach + 1);
                                for (int k = 0; k < static_cast<int>(off.size()); ++k) {
                                    const double t = lo + (hi - lo) * (k - reach) / n;
                                    off[k] = !(t > a.t0 && t < a.t1) || nearest(b, ds.curve_of(a).point_at(t)).distance(ds.curve_of(a).point_at(t)) > tolerance;
                                }
                                for (int k = 0; k <= n; ++k)
                                    if (std::find(off.begin() + k, off.begin() + k + 2 * reach + 1, 1) != off.begin() + k + 2 * reach + 1) {
                                        const double t0 = lo + (hi - lo) * std::max(k - 1, 0) / n, t1 = lo + (hi - lo) * std::min(k + 1, n) / n;
                                        if (!runs.empty() && t0 <= runs.back()[1])
                                            runs.back()[1] = t1;
                                        else
                                            runs.push_back({t0, t1});
                                    }
                            }
                            for (const std::array<double, 2>& run : runs) {
                                Curve piece = ds.curve_of(x);
                                if (piece.set_domain(run[0], run[1]))
                                    cross(cut ? ds.curve_of(a) : piece, cut ? piece : ds.curve_of(b));
                            }
                        };
                        for (int side = 0; side < 2 && cut >= 0; ++side)
                            if (side ? part[1] < x.t1 : part[0] > x.t0)
                                outside(side ? part[1] - step : x.t0, side ? x.t1 : part[0] + step);
                        if (cut >= 0) {
                            const int ex = cut == 1 ? eb : ea, ey = cut == 1 ? ea : eb;
                            const Edge& ey_e = ds.edges[ey];
                            const Curve &cx = ds.curve_of(x), &cy = ds.curve_of(ey_e);
                            std::array<double, 2> y_part{};
                            for (int side = 0; side < 2; ++side) {
                                const double tx = part[side];
                                const Point px = cx.point_at(tx);
                                const double ty = parameter(cy, px, ey_e.t0, ey_e.t1);
                                y_part[side] = ty;
                                if (!(side ? tx < x.t1 : tx > x.t0))
                                    continue;
                                const Point py = cy.point_at(ty);
                                const double d = px.distance(py);
                                if (d > tolerance)
                                    continue;
                                const Point p((px[0] + py[0]) * 0.5, (px[1] + py[1]) * 0.5, (px[2] + py[2]) * 0.5);
                                bool already = false;
                                for (const Pave& pv : x.paves)
                                    if (has_pave(ey, pv.vertex) && at(pv.vertex).distance(p) <= tol(pv.vertex) + 2.0 * tolerance)
                                        already = true;
                                if (already)
                                    continue;
                                std::vector<int> cands = edge_vertices(ex), more = edge_vertices(ey);
                                cands.insert(cands.end(), more.begin(), more.end());
                                int v = find_vertex(cands, p, std::max(a.tolerance, b.tolerance) + tolerance);
                                if (v < 0)
                                    v = ds.add_vertex(p, std::max(a.tolerance, b.tolerance) + 0.5 * d);
                                add_pave(ex, v, tx);
                                add_pave(ey, v, ty);
                            }
                            if (y_part[0] > y_part[1])
                                std::swap(y_part[0], y_part[1]);
                            lying[{ex, ey}].push_back(part);
                            // Over the seam of a closed edge the part is two ranges, or the whole of it.
                            if (const double mid = parameter(cy, cx.point_at(0.5 * (part[0] + part[1])), ey_e.t0, ey_e.t1); ds.real(ey_e.paves[0].vertex) == ds.real(ey_e.paves[1].vertex) && (mid <= y_part[0] || mid >= y_part[1])) {
                                lying[{ey, ex}].push_back({ey_e.t0, y_part[0]});
                                lying[{ey, ex}].push_back({y_part[1], ey_e.t1});
                            } else if (y_part[1] > y_part[0])
                                lying[{ey, ex}].push_back(y_part);
                        }
                    }
                } catch (const std::exception& error) {
                    ds.log.push_back(std::string("EE ") + error.what());
                    continue;
                }
                const bool searched = r.complete;
                std::vector<Stretch> stretches;
                if (!searched && follow(a, b, tolerance, stretches))
                    r.complete = true, r.points.clear();
                if (!r.complete)
                    ds.log.push_back("EE incomplete: " + r.failure);
                for (const curve_intersection::Hit& hit : r.points)
                    ee_point(ea, eb, hit.a, hit.b);
                // MergeSolutions: a part they share that is not all of the edge is one vertex, however long.
                for (const Stretch& x : stretches) {
                    const Curve& c = ds.curve_of(a);
                    const auto inside = [&](const Pave& v) { return (v.t >= x.part[0] && v.t <= x.part[1]) || std::min(at(v.vertex).distance(c.point_at(x.part[0])), at(v.vertex).distance(c.point_at(x.part[1]))) <= tol(v.vertex) + tolerance; };
                    if (r.complete && (x.part[0] > a.t0 || x.part[1] < a.t1) && !held(ea, eb, x.a) && !held(eb, ea, x.b))
                        ee_vertex(ea, eb, x.a, x.b, reach_of(c, x.a, x.part), inside);
                }
                for (const std::array<double, 2>& part : merged(shared))
                    if (part[0] > a.t0 || part[1] < a.t1)
                        tolerant_ee(ea, eb, tolerance, &part);
                if (!searched || ee_need_tolerant || tolerance > 1e-6)
                    tolerant_ee(ea, eb, tolerance);
            }
        }
    }

    /// A part of an edge that lies on another edge, and where in it they come nearest
    struct Stretch {
        double a, b;
        std::array<double, 2> part;
    };

    /// IntTools_EdgeEdge::FindSolutions, for two edges that run a hair beside each other, where the exact search finds no end: every stretch of a within the tolerance of b. Between two places there is none where the way from edge to edge, drawn straight from place to place, passes farther off than it bends. False where b cannot be followed.
    bool follow(const Edge& a, const Edge& b, double tolerance, std::vector<Stretch>& stretches) const {
        struct Place {
            Point p;
            double t, s;
            Vector off;
        };
        const Curve &ca = ds.curve_of(a), &cb = ds.curve_of(b);
        const auto place = [&](double t) {
            const Point p = ca.point_at(t);
            const double s = parameter(cb, p, b.t0, b.t1);
            return Place{p, t, s, p - cb.point_at(s)};
        };
        const std::vector<double> stops = spans(ca, a), knots = spans(cb, b);
        int left = 2000 * static_cast<int>(stops.size());
        const auto passes = [](const Vector& u, const Vector& v) {
            const Vector d = v - u;
            return (u + d * std::clamp(-u.dot(d) / std::max(d.dot(d), 1e-300), 0.0, 1.0)).magnitude();
        };
        Place last = place(a.t0);
        std::vector<Place> seen{last};
        const auto search = [&](const auto& self, const Place& x, const Place& y) -> void {
            const Place m = place(0.5 * (x.t + y.t));
            const double bend = 2.0 * (m.off - (x.off + y.off) * 0.5).magnitude();
            const double run = x.p.distance(y.p);
            const auto [lo, hi] = std::minmax({x.off.magnitude(), m.off.magnitude(), y.off.magnitude()});
            const bool apart = std::min(passes(x.off, m.off), passes(m.off, y.off)) > tolerance + bend, together = hi + bend <= tolerance;
            if (--left > 0 && lo <= tolerance + 2.0 * run && ((!apart && !together) || parted(knots, x.s, y.s)) && run > 0.5 * tolerance) {
                self(self, x, m);
                self(self, m, y);
                return;
            }
            seen.push_back(m);
            seen.push_back(y);
        };
        for (size_t k = 0; k + 1 < stops.size(); ++k)
            for (int i = 1; i <= 16; ++i) {
                const Place next = place(stops[k] + (stops[k + 1] - stops[k]) * i / 16);
                search(search, last, next);
                last = next;
            }
        const auto off = [&](size_t k) { return seen[k].off.magnitude(); };
        for (size_t i = 0, j = 0; i < seen.size(); i = ++j) {
            size_t best = i;
            for (j = i; j < seen.size() && off(j) <= tolerance; ++j)
                best = off(j) < off(best) ? j : best;
            if (j == i)
                continue;
            double lo = seen[best > 0 ? best - 1 : 0].t, hi = seen[std::min(best + 1, seen.size() - 1)].t;
            for (int k = 0; k < 60; ++k) {
                const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                const bool left = place(m1).off.magnitude() < place(m2).off.magnitude();
                (left ? hi : lo) = left ? m2 : m1;
            }
            const Place nearest = place(0.5 * (lo + hi));
            stretches.push_back({nearest.t, nearest.s, {seen[i].t, seen[j - 1].t}});
        }
        return left > 0;
    }

    bool analytic_ee(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant) {
        need_tolerant = false;
        const Curve &a = form(ea), &b = form(eb);
        const double wide = 100.0 * tolerance;
        const Edge &x = ds.edges[ea], &y = ds.edges[eb];
        const auto emit = [&](const Point& p) {
            const double ta = parameter(ds.curve_of(x), p, x.t0, x.t1), tb = parameter(ds.curve_of(y), p, y.t0, y.t1);
            if (ds.curve_of(x).point_at(ta).distance(p) <= tolerance && ds.curve_of(y).point_at(tb).distance(p) <= tolerance)
                r.points.push_back({p, ta, tb, false});
        };
        if (a.kind() == Curve::Kind::Line && b.kind() == Curve::Kind::Line) {
            if (line_on_line(ea, eb, tolerance) || line_on_line(eb, ea, tolerance))
                return false;
            const Vector da = a.x(), db = b.x(), w = a.origin() - b.origin();
            const double ab = da.dot(db), denom = 1.0 - ab * ab;
            if (denom <= 1e-12)
                return true;
            const double sa = (ab * w.dot(db) - w.dot(da)) / denom, sb = (w.dot(db) - ab * w.dot(da)) / denom;
            const Point pa = a.origin() + da * sa, pb = b.origin() + db * sb;
            const double gap = pa.distance(pb);
            if (gap > wide)
                return true;
            if (gap > tolerance) {
                need_tolerant = true;
                return true;
            }
            emit(pa + (pb - pa) * 0.5);
            return true;
        }
        const auto is_conic = [](Curve::Kind k) { return k == Curve::Kind::Circle || k == Curve::Kind::Ellipse; };
        if ((a.kind() == Curve::Kind::Line && is_conic(b.kind())) || (is_conic(a.kind()) && b.kind() == Curve::Kind::Line)) {
            const Curve &ln = a.kind() == Curve::Kind::Line ? a : b, &ci = is_conic(a.kind()) ? a : b;
            const double R = ci.radius(), rm = ci.kind() == Curve::Kind::Ellipse ? ci.minor() : R;
            const Vector d = ln.x(), v = ln.origin() - ci.origin(), ux = ci.x(), uy = ci.y(), nz = ci.z();
            const double dx = d.dot(ux) / R, dy = d.dot(uy) / rm, vx = v.dot(ux) / R, vy = v.dot(uy) / rm;
            const double aq = dx * dx + dy * dy, bq = vx * dx + vy * dy, cq = vx * vx + vy * vy - 1.0;
            const double sw = wide / std::max(std::min(R, rm), 1e-30);
            if (aq <= 1e-12) {
                if (cq > 2.0 * sw + sw * sw || cq < -2.0 * sw + sw * sw)
                    return true;
                need_tolerant = true;
                return true;
            }
            const double disc = bq * bq - aq * cq;
            if (disc < -aq * (2.0 * sw + sw * sw))
                return true;
            if (disc <= aq * sw * sw) {
                need_tolerant = true;
                return true;
            }
            const double root = std::sqrt(disc);
            for (double s : {(-bq - root) / aq, (-bq + root) / aq}) {
                const Point p = ln.origin() + d * s;
                const double h = std::abs((p - ci.origin()).dot(nz));
                if (h <= tolerance)
                    emit(p);
                else if (h <= wide)
                    need_tolerant = true;
            }
            return true;
        }
        if (is_conic(a.kind()) && is_conic(b.kind()) && a.z().cross(b.z()).magnitude() > 1e-3) {
            const Vector na = a.z(), between = b.origin() - a.origin();
            const double height = between.dot(na), rb = b.kind() == Curve::Kind::Ellipse ? b.minor() : b.radius();
            const double A = b.radius() * b.x().dot(na), B = rb * b.y().dot(na), R = std::hypot(A, B);
            if (std::abs(height) > R + wide)
                return true;
            if (std::abs(height) > R - wide) {
                need_tolerant = true;
                return true;
            }
            for (double sign : {-1.0, 1.0}) {
                const Point p = b.point_at(std::atan2(B, A) + sign * std::acos(-height / R));
                const double ta = parameter(a, p, 0.0, 6.28318530717958647692);
                const double gap = a.point_at(ta).distance(p);
                if (gap <= tolerance)
                    emit(p);
                else if (gap <= wide)
                    need_tolerant = true;
            }
            return true;
        }
        return circles(ea, eb, tolerance, r, need_tolerant);
    }

    /// IntAna2d and IntAna_IntConicQuad for two coplanar circular edges: where the circles cross cleanly, kept where both arcs hold the point; nothing for two arcs of one circle, which meet in their vertices.
    bool circles(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant) {
        const Curve &a = form(ea), &b = form(eb);
        if (a.kind() != Curve::Kind::Circle || b.kind() != Curve::Kind::Circle)
            return false;
        const Vector na = a.z(), nb = b.z(), between(b.origin()[0] - a.origin()[0], b.origin()[1] - a.origin()[1], b.origin()[2] - a.origin()[2]);
        const double wide = 100.0 * tolerance, height = between.dot(na);
        std::vector<Point> found;
        if (na.cross(nb).magnitude() > 1e-9)
            return false;
        if (std::abs(height) > tolerance)
            return true;
        Vector along = between - na * height;
        const double d = along.magnitude(), sum = a.radius() + b.radius(), difference = std::abs(a.radius() - b.radius());
        // One circle, unless the two offsets add up past the tolerance somewhere: there the part the arcs have in common is looked for.
        if (std::array<double, 2> part; d <= tolerance && difference <= tolerance)
            return d + difference <= tolerance || !(coincident_part(ea, eb, tolerance, part) || coincident_part(eb, ea, tolerance, part));
        if (d < sum && d > difference) {
            along.normalize_self();
            const Vector across = na.cross(along);
            const double k = ((a.radius() - b.radius()) * (a.radius() + b.radius()) + d * d) / (2.0 * d), h = std::sqrt(std::max((a.radius() - k) * (a.radius() + k), 0.0));
            for (double sign : {-1.0, 1.0})
                found.push_back(Point(a.origin()[0] + along[0] * k + across[0] * sign * h, a.origin()[1] + along[1] * k + across[1] * sign * h, a.origin()[2] + along[2] * k + across[2] * sign * h));
            if (d <= wide && difference <= wide)
                need_tolerant = true;
        } else if (std::abs(d - sum) <= wide || std::abs(d - difference) <= wide) {
            need_tolerant = true;
            return true;
        }
        const Edge &x = ds.edges[ea], &y = ds.edges[eb];
        for (const Point& p : found) {
            const double ta = parameter(ds.curve_of(x), p, x.t0, x.t1), tb = parameter(ds.curve_of(y), p, y.t0, y.t1);
            if (ds.curve_of(x).point_at(ta).distance(p) <= tolerance && ds.curve_of(y).point_at(tb).distance(p) <= tolerance)
                r.points.push_back({p, ta, tb, false});
        }
        return true;
    }

    static int curve_type_rank(Curve::Kind k) {
        return k == Curve::Kind::Line ? 0 : (k == Curve::Kind::Parabola || k == Curve::Kind::Hyperbola) ? 1 : (k == Curve::Kind::Circle || k == Curve::Kind::Ellipse) ? 2 : 3;
    }

    static double curve_deflection(const Curve& c, double t0, double t1) {
        double sum = 0.0;
        Vector prev = c.tangent_at(t0);
        for (int i = 1; i <= 10; ++i) {
            const Vector cur = c.tangent_at(t0 + (t1 - t0) * i / 10);
            const double m1 = prev.magnitude(), m2 = cur.magnitude();
            if (m1 > 1e-15 && m2 > 1e-15)
                sum += std::acos(std::clamp(prev.dot(cur) / (m1 * m2), -1.0, 1.0));
            prev = cur;
        }
        return sum;
    }

    /// IntTools_EdgeEdge::FindSolutions box-in-box common range around (ta, tb), measured from p0 along edge a (ExtendedTolerance)
    double ee_box_reach(const Edge& a, const Curve& ca, double ta, const Edge& b, const Curve& cb, double tb, const Point& p0, double reach0) const {
        if (ca.kind() == Curve::Kind::Line && cb.kind() == Curve::Kind::Line)
            return reach0;
        int r1 = curve_type_rank(ca.kind()), r2 = curve_type_rank(cb.kind());
        if (r1 == r2 && r1 != 0) {
            const double d2 = curve_deflection(cb, b.t0, b.t1);
            if ((d2 > confusion ? curve_deflection(ca, a.t0, a.t1) : 1.0) < d2)
                --r1;
        }
        const bool swap = r1 < r2;
        const Edge &e1 = swap ? b : a, &e2 = swap ? a : b;
        const Curve &c1 = swap ? cb : ca, &c2 = swap ? ca : cb;
        const double tc1 = swap ? tb : ta, tc2 = swap ? ta : tb;
        const double tol1 = e1.tolerance + 0.5 * ds.fuzzy, tol2 = e2.tolerance + 0.5 * ds.fuzzy, tot = tol1 + tol2;
        const auto bracket = [&](const Curve& c, const Edge& e, double tc) {
            const double far = 4.0 * reach0 + 2.0 * tot, dt0 = (e.t1 - e.t0) * std::min(8.0 * tot / std::max(extent(c, e), 1e-300), 0.25);
            std::array<double, 2> r{tc, tc};
            for (int side = 0; side < 2; ++side) {
                const double end = side ? e.t1 : e.t0;
                double step = side ? dt0 : -dt0;
                while (std::abs(step) < std::abs(end - tc) && c.point_at(tc + step).distance(p0) <= far)
                    step *= 2.0;
                r[side] = std::abs(step) >= std::abs(end - tc) ? end : tc + step;
            }
            return r;
        };
        const auto build_box = [](const Curve& c, double lo, double hi, double ctol) {
            Box bx;
            if (c.kind() == Curve::Kind::Line) {
                bx.add(c.point_at(lo), ctol);
                bx.add(c.point_at(hi), ctol);
                return bx;
            }
            std::array<Point, 17> pts;
            for (int i = 0; i <= 16; ++i)
                pts[i] = c.point_at(lo + (hi - lo) * i / 16);
            double sag = 0.0;
            for (int k = 0; k < 8; ++k)
                sag = std::max(sag, pts[2 * k + 1].distance(Point(0.5 * (pts[2 * k][0] + pts[2 * k + 2][0]), 0.5 * (pts[2 * k][1] + pts[2 * k + 2][1]), 0.5 * (pts[2 * k][2] + pts[2 * k + 2][2]))));
            for (const Point& q : pts)
                bx.add(q, ctol + 1.5 * sag);
            return bx;
        };
        const auto shrink = [](const Curve& c, double lo, double hi, double tc, double ctol, const Box& bx) {
            const auto in_box = [&](double t) {
                const Point q = c.point_at(t);
                return q[0] >= bx.lo[0] - ctol && q[0] <= bx.hi[0] + ctol
                    && q[1] >= bx.lo[1] - ctol && q[1] <= bx.hi[1] + ctol
                    && q[2] >= bx.lo[2] - ctol && q[2] <= bx.hi[2] + ctol;
            };
            const auto edge_in = [&](double out, double in) {
                if (in_box(out))
                    return out;
                for (int i = 1; i <= 8; ++i) {
                    const double t = out + (in - out) * i / 8;
                    if (in_box(t)) {
                        in = t;
                        break;
                    }
                    out = t;
                }
                for (int k = 0; k < 28; ++k) {
                    const double mid = 0.5 * (out + in);
                    (in_box(mid) ? in : out) = mid;
                }
                return in;
            };
            return std::array<double, 2>{edge_in(lo, tc), edge_in(hi, tc)};
        };
        const auto thin = [&](const Box& bx) {
            return bx.hi[0] - bx.lo[0] <= tot && bx.hi[1] - bx.lo[1] <= tot && bx.hi[2] - bx.lo[2] <= tot;
        };
        std::array<double, 2> t1 = bracket(c1, e1, tc1), t2 = bracket(c2, e2, tc2);
        Box b1 = build_box(c1, t1[0], t1[1], tol1), b2 = build_box(c2, t2[0], t2[1], tol2);
        for (int it = 0; it < 16; ++it) {
            if (!b1.overlaps(b2))
                break;
            const std::array<double, 2> p1 = t1, p2 = t2;
            const bool th1 = thin(b1);
            t2 = shrink(c2, p2[0], p2[1], tc2, tol2, b1);
            if (th1)
                break;
            b2 = build_box(c2, t2[0], t2[1], tol2);
            if (!b1.overlaps(b2))
                break;
            const bool th2 = thin(b2);
            t1 = shrink(c1, p1[0], p1[1], tc1, tol1, b2);
            if (th2)
                break;
            const double s1 = (p1[1] - p1[0]) / 250.0, s2 = (p2[1] - p2[0]) / 250.0;
            if (t1[0] - p1[0] < s1 && p1[1] - t1[1] < s1 && t2[0] - p2[0] < s2 && p2[1] - t2[1] < s2)
                break;
            b1 = build_box(c1, t1[0], t1[1], tol1);
        }
        const std::array<double, 2>& ra = swap ? t2 : t1;
        return std::min(std::max(p0.distance(ca.point_at(ra[0])), p0.distance(ca.point_at(ra[1]))), extent(ca, a));
    }

    void ee_point(int ea, int eb, double ta, double tb) {
        const Edge& a = ds.edges[ea];
        const Edge& b = ds.edges[eb];
        const Curve &ca = ds.curve_of(a), &cb = ds.curve_of(b);
        const double tolerance = a.tolerance + b.tolerance + ds.fuzzy;
        const auto gap = [&](const Point& q) { return nearest(b, q).distance(q); };
        if (ca.point_at(ta).distance(cb.point_at(tb)) > tolerance || held(ea, eb, ta) || held(eb, ea, tb))
            return;
        // The common part of a crossing runs where the edges stay within the tolerance of each other: by their angle where it is steep, else measured, and the vertex is where they come nearest in it (IntTools_EdgeEdge::FindBestSolution), not where they were first found within the tolerance.
        const auto crossing_sine = [&](double sa, double sb) {
            Vector da = ca.tangent_at(sa), db = cb.tangent_at(sb);
            da.normalize_self();
            db.normalize_self();
            return da.cross(db).magnitude();
        };
        double sine = crossing_sine(ta, tb);
        double reach = std::min(tolerance / std::max(sine, 0.05), extent(ca, a));
        // A hit inside a common part is no vertex: the edges stay together on both sides of it. Edges that cross at an angle are within a wide tolerance for longer than the probe: they are looked at past that reach.
        const bool skew_lines = form(ea).kind() == Curve::Kind::Line && form(eb).kind() == Curve::Kind::Line
            && !line_on_line(ea, eb, tolerance) && !line_on_line(eb, ea, tolerance);
        const double step = std::max(probe(ca, a, tolerance), sine > 0.05 ? 1.5 * reach * (a.t1 - a.t0) / extent(ca, a) : 0.0);
        if (!skew_lines && ta - step > a.t0 && ta + step < a.t1 && gap(ca.point_at(ta - step)) <= tolerance && gap(ca.point_at(ta + step)) <= tolerance)
            return;
        if (!skew_lines && (sine <= 0.05 || gap(ca.point_at(ta)) > 1e-2 * tolerance)) {
            const std::array<double, 2> part = common_part(ca, a, ta, tolerance, gap);
            if (gap(ca.point_at(ta)) > 1e-2 * tolerance) {
                int best_i = 0;
                double best_g = 1e300;
                for (int i = 0; i <= 8; ++i)
                    if (const double g = gap(ca.point_at(part[0] + (part[1] - part[0]) * i / 8)); g < best_g)
                        best_g = g, best_i = i;
                double lo = part[0] + (part[1] - part[0]) * std::max(0, best_i - 1) / 8;
                double hi = part[0] + (part[1] - part[0]) * std::min(8, best_i + 1) / 8;
                for (int k = 0; k < 60; ++k) {
                    const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                    const bool left = gap(ca.point_at(m1)) < gap(ca.point_at(m2));
                    (left ? hi : lo) = left ? m2 : m1;
                }
                ta = 0.5 * (lo + hi);
                tb = parameter(cb, ca.point_at(ta), b.t0, b.t1);
                sine = crossing_sine(ta, tb);
                reach = std::min(tolerance / std::max(sine, 0.05), extent(ca, a));
            }
            if (sine <= 0.05)
                reach = reach_of(ca, ta, part);
        }
        const Point pa = ca.point_at(ta), pb = cb.point_at(tb);
        const Point p((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2, (pa[2] + pb[2]) / 2);
        if (!skew_lines && sine > 0.05)
            reach = ee_box_reach(a, ca, ta, b, cb, tb, p, reach);
        // PerformEE: a common part that holds a vertex both edges already have is that vertex, unless they made it where they crossed before.
        const auto before = [&](int v) {
            return sine > 0.05 && at(v).distance(p) > 2.0 * tolerance && std::any_of(extents.begin(), extents.end(), [&](const Extent& r) { return r.kind == 1 && r.s1 == ea && r.s2 == eb && ds.real(r.vertex) == ds.real(v); });
        };
        ee_vertex(ea, eb, ta, tb, reach, [&](const Pave& pave) { return at(pave.vertex).distance(p) <= tol(pave.vertex) + reach && !before(pave.vertex); });
    }

    /// PerformEE: the vertex of a common part of two edges where they come nearest, unless it holds one that both have already
    template <class Holds> void ee_vertex(int ea, int eb, double ta, double tb, double reach, const Holds& holds) {
        const Edge& a = ds.edges[ea];
        const Edge& b = ds.edges[eb];
        for (const Pave& pave : a.paves)
            if (has_pave(eb, pave.vertex) && holds(pave))
                return;
        const Point pa = ds.curve_of(a).point_at(ta), pb = ds.curve_of(b).point_at(tb);
        const double d = pa.distance(pb);
        const Point p((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2, (pa[2] + pb[2]) / 2);
        std::vector<int> candidates = edge_vertices(ea), more = edge_vertices(eb);
        candidates.insert(candidates.end(), more.begin(), more.end());
        int v = find_vertex(candidates, p, std::max(a.tolerance, b.tolerance));
        if (v < 0)
            v = ds.add_vertex(p, std::max(a.tolerance, b.tolerance) + 0.5 * d);
        add_pave(ea, v, ta);
        add_pave(eb, v, tb);
        Vertex& made = ds.vertices[ds.real(v)];
        if (made.operand < 0) {
            made.reach = std::max(made.reach, reach);
            extents.push_back({ea, eb, v, reach, 1});
        }
    }

    /// IntTools_EdgeEdge within the tolerance: local minima of the distance between two edges that come within it away from a common part, or in a part they share that is not all of the edge, the nearest first (MergeSolutions, FindBestSolution)
    void tolerant_ee(int ea, int eb, double tolerance, const std::array<double, 2>* shared = nullptr) {
        const Edge& a = ds.edges[ea];
        const Edge& b = ds.edges[eb];
        const Curve& ca = ds.curve_of(a);
        const Curve& cb = ds.curve_of(b);
        const int cv = ca.kind() == Curve::Kind::Line ? 2 : ca.kind() != Curve::Kind::Nurbs ? 9 : ca.nurbs().cv_count();
        const int n = shared ? 32 : std::clamp(4 * cv + 8, 16, 96);
        const double t0 = shared ? (*shared)[0] : a.t0, t1 = shared ? (*shared)[1] : a.t1;
        std::vector<double> d(n + 1);
        const auto distance = [&](double t) { return nearest(b, ca.point_at(t)).distance(ca.point_at(t)); };
        for (int i = 0; i <= n; ++i)
            d[i] = distance(t0 + (t1 - t0) * i / n);
        std::vector<std::array<double, 2>> found;
        for (int i = 0; i <= n; ++i) {
            const bool minimum = (i == 0 || d[i] <= d[i - 1]) && (i == n || d[i] <= d[i + 1]);
            const bool run = (i > 0 && d[i - 1] <= tolerance) || (i < n && d[i + 1] <= tolerance);
            if (!minimum || (shared ? i == 0 || i == n : run))
                continue;
            double lo = t0 + (t1 - t0) * std::max(i - 1, 0) / n, hi = t0 + (t1 - t0) * std::min(i + 1, n) / n;
            for (int k = 0; k < 60; ++k) {
                const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                const bool left = distance(m1) < distance(m2);
                (left ? hi : lo) = left ? m2 : m1;
            }
            found.push_back({shared ? distance(0.5 * (lo + hi)) : 0.0, 0.5 * (lo + hi)});
        }
        std::stable_sort(found.begin(), found.end(), [](const auto& x, const auto& y) { return x[0] < y[0]; });
        for (const auto& [unused, ta] : found)
            if (distance(ta) <= tolerance)
                ee_point(ea, eb, ta, parameter(cb, ca.point_at(ta), b.t0, b.t1));
    }

    void perform_vf() {
        std::vector<int> hits;
        for (int o = 0; o < 2; ++o)
            for (int v : real_vertices(o)) {
                Box qbox;
                qbox.add(at(v), tol(v));
                hits.clear();
                f_bvh[1 - o].query_box(qbox.lo, qbox.hi, ds.fuzzy, [&](int fi) { hits.push_back(fi); });
                std::sort(hits.begin(), hits.end());
                for (int fi : hits) {
                    Face& f = ds.faces[ds.face_offset[1 - o] + fi];
                    Box box;
                    box.add(at(v), tol(v));
                    if (!box.overlaps(f.box, ds.fuzzy))
                        continue;
                    const std::vector<int> known = face_vertices(f);
                    if (std::find(known.begin(), known.end(), v) != known.end())
                        continue;
                    const Surface& s = ds.surface_of(f);
                    const auto [u, w] = s.closest_parameters(at(v));
                    const double d = s.point_at(u, w).distance(at(v));
                    if (d > tol(v) + f.tolerance + ds.fuzzy || f.region.state(Point(u, w, 0)) != 1)
                        continue;
                    grow(v, d + f.tolerance);
                    f.in_vertices.push_back(v);
                }
            }
        // TreatVerticesEE: vertices created by EE are tested against all active faces for interior containment.
        for (int v = 0; v < static_cast<int>(ds.vertices.size()); ++v) {
            if (ds.vertices[v].operand >= 0 || ds.real(v) != v)
                continue;
            Box qbox;
            qbox.add(at(v), tol(v));
            for (int o = 0; o < 2; ++o) {
                hits.clear();
                f_bvh[o].query_box(qbox.lo, qbox.hi, ds.fuzzy, [&](int fi) { hits.push_back(fi); });
                std::sort(hits.begin(), hits.end());
                for (int fi : hits) {
                    Face& f = ds.faces[ds.face_offset[o] + fi];
                    if (!qbox.overlaps(f.box, ds.fuzzy))
                        continue;
                    const std::vector<int> known = face_vertices(f);
                    if (std::find(known.begin(), known.end(), v) != known.end())
                        continue;
                    const Surface& s = ds.surface_of(f);
                    const auto [u, w] = s.closest_parameters(at(v));
                    const double d = s.point_at(u, w).distance(at(v));
                    if (d > tol(v) + f.tolerance + ds.fuzzy || f.region.state(Point(u, w, 0)) != 1)
                        continue;
                    bool on_boundary = false;
                    for (int e : f.edges) {
                        const Edge& edge = ds.edges[e];
                        if (edge.degenerated) {
                            on_boundary = on_boundary || at(edge.paves[0].vertex).distance(at(v)) <= tol(v) + tol(edge.paves[0].vertex) + ds.fuzzy;
                            continue;
                        }
                        const Curve& ec = ds.curve_of(edge);
                        const double te = parameter(ec, at(v), edge.t0, edge.t1);
                        if (ec.point_at(te).distance(at(v)) <= tol(v) + edge.tolerance + f.tolerance + ds.fuzzy) {
                            on_boundary = true;
                            break;
                        }
                    }
                    if (on_boundary)
                        continue;
                    grow(v, d + f.tolerance);
                    f.in_vertices.push_back(v);
                }
            }
        }
    }

    int vertex_at(int e, const Face& f, const Point& p, double tolerance) {
        std::vector<int> candidates = edge_vertices(e), more = face_vertices(f);
        candidates.insert(candidates.end(), more.begin(), more.end());
        const int v = find_vertex(candidates, p, tolerance);
        if (v < 0)
            return ds.add_vertex(p, tolerance);
        // TreatNewVertices: the vertex this crossing would make is fused with the one another crossing made there, into the ball that holds both.
        if (ds.vertices[v].operand >= 0 || at(v).distance(p) + tolerance <= tol(v))
            return v;
        return ds.merge({v, ds.add_vertex(p, tolerance)});
    }

    /// The parts of an edge that run within the tolerance of a face's surface, each an eighth of the edge or more (the coincidence IntTools_EdgeFace looks for before any crossing)
    std::vector<std::array<double, 2>> on_parts(int e, int fid, double tolerance) const {
        const Edge& edge = ds.edges[e];
        const Curve& c = ds.curve_of(edge);
        const Surface& s = ds.surface_of(ds.faces[fid]);
        const auto gap = [&](const Point& q) { return s.closest_point(q).distance(q); };
        const auto t = [&](int i) { return edge.t0 + (edge.t1 - edge.t0) * i / 8; };
        // Along the surface, not through it: an edge that crosses is within a wide tolerance for a part of it as well.
        const auto along = [&](int i) {
            const Point q = c.point_at(t(i));
            const auto [u, v] = s.closest_parameters(q);
            Vector tangent = c.tangent_at(t(i)), normal = s.normal_at(u, v);
            tangent.normalize_self();
            normal.normalize_self();
            return s.point_at(u, v).distance(q) <= tolerance && std::abs(tangent.dot(normal)) <= 0.05;
        };
        std::array<bool, 9> within{};
        bool any = false;
        for (int i = 1; i < 9; i += 2)
            any = (within[i] = along(i)) || any;
        for (int i = 0; i < 9 && any; i += 2)
            within[i] = along(i);
        std::vector<std::array<double, 2>> parts;
        for (int i = 0; i < 8; ++i)
            if (within[i] && within[i + 1] && (parts.empty() || t(i) > parts.back()[1])) {
                const std::array<double, 2> part = common_part(c, edge, t(i), tolerance, gap);
                if (part[1] - part[0] > 2.0 * probe(c, edge, tolerance))
                    for (const std::array<double, 2>& piece : unbroken(c, part, tolerance, [&](const Point& q) { return off_face(e, ds.surface_of(ds.faces[fid]), q, tolerance); }))
                        parts.push_back(piece);
            }
        return parts;
    }

    /// IntTools_BeanFaceIntersector, for an edge whose exact search with a surface finds no end because it runs a hair beside it, lies on it for a stretch or ends just short of it: the crossings are where it changes sides, looked for along each of its spans. Between two places it keeps to its side where it is farther off than it bends, and off the surface where it is farther off than it runs; beyond the rim of the surface it has none. False where it cannot be followed.
    bool follow(const Edge& edge, const Surface& s, double tolerance, std::vector<curve_surface_intersection::Hit>& hits) const {
        struct Place {
            Point p;
            double t, u, v, off;
            int side;
        };
        const Curve& c = ds.curve_of(edge);
        const auto place = [&](double t) {
            const Point p = c.point_at(t);
            const auto [u, v] = s.closest_parameters(p);
            const Vector off = p - s.point_at(u, v);
            const double d = off.magnitude(), up = off.dot(s.normal_at(u, v).normalized()), side = std::abs(up) > 0.5 * d ? std::copysign(1.0, up) : 0.0;
            return Place{p, t, u, v, side < 0.0 ? -d : d, static_cast<int>(side)};
        };
        const std::vector<double> stops = spans(c, edge);
        std::vector<double> us, vs;
        if (s.kind() == Surface::Kind::Nurbs)
            us = s.nurbs().get_span_vector(0), vs = s.nurbs().get_span_vector(1);
        else if (const Curve profile = s.profile(); profile.kind() == Curve::Kind::Nurbs)
            (s.kind() == Surface::Kind::Extrusion ? us : vs) = profile.nurbs().get_span_vector();
        Place first = place(edge.t0), last = first;
        const double size = std::max({std::abs(first.p[0]), std::abs(first.p[1]), std::abs(first.p[2]), extent(c, edge)}), none = std::max(1e-2 * tolerance, 64.0 * std::numeric_limits<double>::epsilon() * size);
        int left = 2000 * static_cast<int>(stops.size());
        last.side *= std::abs(last.off) > none;
        hits.clear();
        const auto search = [&](const auto& self, const Place& a, const Place& b) -> void {
            const Place m = place(0.5 * (a.t + b.t));
            const double bend = 2.0 * std::abs(m.off - 0.5 * (a.off + b.off));
            const auto [lo, hi] = std::minmax({std::abs(a.off), std::abs(m.off), std::abs(b.off)});
            const bool clear = lo > 2.0 * a.p.distance(b.p) + none || (lo > none + bend && a.side == m.side && b.side == m.side && !parted(us, a.u, b.u) && !parted(vs, a.v, b.v));
            if (--left > 0 && !clear && hi + bend > 1.01 * none && a.p.distance(b.p) > none) {
                self(self, a, m);
                self(self, m, b);
                return;
            }
            if (std::abs(b.off) <= none)
                return;
            if (last.side * b.side < 0) {
                Place from = last, to = b;
                for (int k = 0; k < 60; ++k) {
                    const Place mid = place(0.5 * (from.t + to.t));
                    (mid.side == last.side ? from : to) = mid;
                }
                if (std::abs(to.off) <= none)
                    hits.push_back({to.p, to.t, to.u, to.v, false});
            }
            last = b;
        };
        for (size_t k = 0; k + 1 < stops.size(); ++k)
            for (int i = 1; i <= 16; ++i) {
                const Place next = place(stops[k] + (stops[k + 1] - stops[k]) * i / 16);
                search(search, first, next);
                first = next;
            }
        return left > 0;
    }

    void perform_ef() {
        ef_start = static_cast<int>(ds.vertices.size());
        ef_spans.clear();
        ef_held = snapshot_tolerances();
        std::vector<int> hits;
        for (int o = 0; o < 2; ++o)
            for (int e : act_e[o]) {
                if (ds.edges[e].degenerated)
                    continue;
                hits.clear();
                f_bvh[1 - o].query_box(ds.edges[e].box.lo, ds.edges[e].box.hi, ds.fuzzy, [&](int fi) { hits.push_back(fi); });
                std::sort(hits.begin(), hits.end());
                for (int fi : hits) {
                    const int fid = ds.face_offset[1 - o] + fi;
                    Face& f = ds.faces[fid];
                    const Edge& edge = ds.edges[e];
                    if (edge.degenerated || !edge.box.overlaps(f.box, ds.fuzzy))
                        continue;
                    const Curve& c = ds.curve_of(edge);
                    const Surface& s = ds.surface_of(f);
                    const double tolerance = edge.tolerance + f.tolerance + ds.fuzzy;
                    // PerformEF: a pave block in a common block with an edge of the face is on the face and is not intersected with it.
                    std::vector<std::array<double, 2>> common;
                    for (int g : f.edges)
                        if (const auto found = lying.find({e, g}); found != lying.end())
                            common.insert(common.end(), found->second.begin(), found->second.end());
                    common = merged(common);
                    const auto on_edge = [&](double t) { return std::any_of(common.begin(), common.end(), [&](const std::array<double, 2>& part) { return t > part[0] && t < part[1]; }); };
                    if (common.size() == 1 && common[0][0] <= edge.t0 && common[0][1] >= edge.t1)
                        continue;
                    // An edge that lies on the surface from end to end has no crossing: the exact intersection of a common part is slow and tells no more.
                    int on = 0;
                    bool hopeless = true;
                    for (double k : {0.5, 0.3, 0.7, 0.1, 0.9}) {
                        const Point p = c.point_at(edge.t0 + k * (edge.t1 - edge.t0));
                        const double d = s.closest_point(p).distance(p);
                        on += d <= tolerance;
                        hopeless = hopeless && d <= std::max(tolerance, beside(edge));
                        if (k == 0.5 && !hopeless)
                            break;
                    }
                    curve_surface_intersection::Result r;
                    bool exact = false, ef_need_tolerant = false;
                    try {
                        exact = on < 5 && closed_form_ef(e, fid, tolerance, r, ef_need_tolerant);
                    } catch (const std::exception&) {
                        r = {};
                    }
                    // Where the edge lies on the surface over a part of it no hit is a vertex (ef_point): the crossings are looked for outside that part.
                    const bool whole = on == 5;
                    std::vector<std::array<double, 2>> parts = whole ? unbroken(c, {edge.t0, edge.t1}, tolerance, [&](const Point& q) { return off_face(e, s, q, tolerance); }) : !exact ? on_parts(e, fid, tolerance) : std::vector<std::array<double, 2>>{};
                    if (on == 5 && parts.size() > 1)
                        on = 4;
                    else if (on == 5)
                        parts.clear();
                    if (on < 5 && !exact) {
                        parts.insert(parts.end(), common.begin(), common.end());
                        parts = merged(parts);
                    }
                    if (on < 5 && !exact && !f.patch.is_valid())
                        f.patch = patch(ds.surface_of(f), f.region);
                    const auto cross = [&](const Curve& piece) {
                        curve_surface_intersection::Result found = curve_surface_intersection::intersect(piece.nurbs(), f.patch, tolerance);
                        // The numeric route ran on the NURBS of the edge and of the patch: back to the true parameters.
                        for (curve_surface_intersection::Hit& hit : found.points) {
                            hit.t = true_parameter(piece, hit.t);
                            if (s.kind() != Surface::Kind::Nurbs)
                                std::tie(hit.u, hit.v) = s.closest_parameters(c.point_at(hit.t));
                            r.points.push_back(hit);
                        }
                        for (curve_surface_intersection::Overlap& run : found.overlaps) {
                            run.t0 = true_parameter(piece, run.t0), run.t1 = true_parameter(piece, run.t1);
                            r.overlaps.push_back(run);
                        }
                        if (!found.complete)
                            r.complete = false, r.failure = found.failure;
                    };
                    const bool cut = !parts.empty();
                    // Between two parts closer than the tolerant intersection looks the edge rises off the face: each end of the rise is a crossing, though it lies in a part.
                    std::vector<std::array<double, 2>> rises;
                    for (size_t k = 1; k < parts.size(); ++k)
                        if (const double width = parts[k][0] - parts[k - 1][1]; 16.0 * width < edge.t1 - edge.t0)
                            rises.push_back({parts[k - 1][1] - width, parts[k][0] + width});
                    if (on < 5 && !exact && hopeless)
                        r.complete = false, r.failure = "an edge runs beside a face";
                    else if (on < 5 && !exact)
                        try {
                            const double step = cut ? (edge.t1 - edge.t0) * std::min(1e-2, 4.0 * tolerance / std::max(extent(c, edge), 1e-300)) : 0.0;
                            if (!cut)
                                cross(c);
                            for (size_t k = 0; k <= parts.size() && cut; ++k) {
                                const double lo = k ? parts[k - 1][1] - step : edge.t0, hi = k < parts.size() ? parts[k][0] + step : edge.t1;
                                Curve piece = c;
                                if ((k ? parts[k - 1][1] < edge.t1 : parts[0][0] > edge.t0) && (k == parts.size() || parts[k][0] > edge.t0) && hi > lo && piece.set_domain(lo, hi))
                                    cross(piece);
                            }
                        } catch (const std::exception& error) {
                            r.complete = false;
                            r.failure = error.what();
                        }
                    const bool searched = r.complete;
                    if (!searched && follow(edge, s, tolerance, r.points))
                        r.complete = true;
                    if (!r.complete)
                        ds.log.push_back("EF incomplete: " + r.failure);
                    // A hit inside a part the edge lies on, where the search outside that part began, is no crossing. Beside a rise each is looked at again in the block the others have left of the edge.
                    const auto holds = [&](double t) { return [t](const std::array<double, 2>& part) { return t > part[0] && t < part[1]; }; };
                    for (size_t pass = 0; pass < (rises.empty() ? 1 : 2); ++pass)
                        for (const curve_surface_intersection::Hit& hit : r.points)
                            if (!on_edge(hit.t) && (std::none_of(parts.begin(), parts.end(), holds(hit.t)) || std::any_of(rises.begin(), rises.end(), holds(hit.t))))
                                ef_point(e, fid, hit.t, Point(hit.u, hit.v, 0));
                    const auto over = [&](const curve_surface_intersection::Overlap& run, bool last) {
                        if (s.kind() == Surface::Kind::Nurbs)
                            return last ? run.pcurve.point_at_end() : run.pcurve.point_at_start();
                        const auto [u, v] = s.closest_parameters(c.point_at(last ? run.t1 : run.t0));
                        return Point(u, v, 0);
                    };
                    // A run that ends inside the face leaves the surface there; one that ends on or beyond its boundary is cut by EE and VE, and one the edge runs on from within the tolerance has no end.
                    for (const curve_surface_intersection::Overlap& run : r.overlaps)
                        for (bool last : {false, true}) {
                            const double t = last ? run.t1 : run.t0;
                            bool joined = false;
                            for (const curve_surface_intersection::Overlap& other : r.overlaps)
                                joined = joined || (&other != &run && std::min(std::abs(other.t0 - t), std::abs(other.t1 - t)) <= 1e-9 * (edge.t1 - edge.t0));
                            // A run that stops just short of a pave lying on the surface ends at that pave (the common part of its pave block): no vertex of its own.
                            for (const Pave& pave : edge.paves)
                                joined = joined || (c.point_at(pave.t).distance(c.point_at(t)) <= 100.0 * tolerance && s.closest_point(c.point_at(pave.t)).distance(c.point_at(pave.t)) <= tolerance);
                            if (!joined && f.region.state(over(run, last)) == 1 && c.point_at(common_part(c, edge, t, tolerance, [&](const Point& q) { return s.closest_point(q).distance(q); })[last]).distance(c.point_at(t)) <= 100.0 * tolerance)
                                add_pave(e, vertex_at(e, f, c.point_at(t), edge.tolerance), t);
                        }
                    // What the closed form leaves alone, a touch or a near miss, is the tolerant intersection's whatever the numeric one made of it.
                    if (!searched || cut || ef_need_tolerant || tolerance > 1e-6 || (on < 5 && !exact && form(e).kind() != Curve::Kind::Nurbs && form(f, fid).kind() != Surface::Kind::Nurbs))
                        tolerant_ef(e, fid, tolerance, r, on_edge);
                    // Between two parts on the face the edge rises off it or dips under it. What lies between is lost unless the edge has a vertex at both ends of the gap and leaves the face elsewhere too, or the gap is long and so deep that the faces of the edge leave the face there as well: where it lies on the face at every place looked at, its faces and the face are one on both sides, whatever vertices it has where it crosses the face within the tolerance. A gap whose top stands over a loop of the face, not inside it, loses nothing of the face: so an edge runs on past the end of a surface that ends where the face does, its distance to the surface the distance to that end.
                    for (size_t k = 1; k < parts.size(); ++k) {
                        const double from = parts[k - 1][1], to = parts[k][0], middle = 0.5 * (from + to), range = edge.t1 - edge.t0;
                        const bool narrow = 16.0 * (to - from) < range;
                        const Point top = c.point_at(middle);
                        const double off = off_face(e, s, top, tolerance), reach = narrow ? to - from : 0.02 * range;
                        if (off <= tolerance || (!narrow && !whole && off > 1000.0 * tolerance))
                            continue;
                        const auto [u, v] = s.closest_parameters(top);
                        const auto ends = [&](double lo, double hi) { return std::any_of(edge.paves.begin(), edge.paves.end(), [&](const Pave& p) { return p.t >= lo && p.t <= hi; }); };
                        if (f.region.state(Point(u, v, 0)) > 0 && (whole || !(ends(from - reach, std::min(middle, from + reach)) && ends(std::max(middle, to - reach), to + reach))))
                            ds.log.push_back("EF incomplete: an edge rises off a face it lies on");
                    }
                }
            }
        treat_ef_vertices();
    }

    void treat_ef_vertices() {
        std::set<int> pre;
        for (int i = 0; i < ef_start; ++i)
            pre.insert(ds.real(i));
        std::map<int, double> spans;
        for (const auto& [v, span] : ef_spans) {
            const int rv = ds.real(v);
            if (rv >= ef_start && ds.vertices[rv].operand < 0 && !pre.count(rv))
                spans[rv] = std::max(spans[rv], std::max(tol(rv), span));
        }
        if (spans.size() < 2)
            return;
        std::vector<int> verts;
        std::vector<FlatBvh::Item> items;
        verts.reserve(spans.size());
        items.reserve(spans.size());
        for (const auto& [v, r] : spans) {
            verts.push_back(v);
            Box b;
            b.add(at(v), r);
            items.push_back({b.lo, b.hi, v});
        }
        FlatBvh bvh;
        bvh.build(std::move(items));
        std::vector<int> parent(ds.vertices.size());
        std::iota(parent.begin(), parent.end(), 0);
        const auto root = [&](int v) {
            while (parent[v] != v)
                v = parent[v] = parent[parent[v]];
            return v;
        };
        std::vector<int> hits;
        for (int v : verts) {
            Box b;
            b.add(at(v), spans[v]);
            hits.clear();
            bvh.query_box(b.lo, b.hi, ds.fuzzy, [&](int w) { hits.push_back(w); });
            std::sort(hits.begin(), hits.end());
            for (int w : hits)
                if (v < w && at(v).distance(at(w)) < spans[v] + spans[w] + ds.fuzzy)
                    parent[root(v)] = root(w);
        }
        std::map<int, std::vector<int>> groups;
        for (int v : verts)
            groups[root(v)].push_back(v);
        std::set<int> merged;
        for (const auto& entry : groups)
            if (entry.second.size() > 1)
                merged.insert(ds.merge(entry.second));
        if (merged.empty())
            return;
        for (int o = 0; o < 2; ++o)
            for (int e : act_e[o]) {
                Edge& edge = ds.edges[e];
                if (edge.degenerated || std::none_of(edge.paves.begin() + 2, edge.paves.end(), [&](const Pave& p) { return merged.count(ds.real(p.vertex)); }))
                    continue;
                const Curve& c = ds.curve_of(edge);
                std::vector<Pave> ord = ordered(edge);
                for (Pave& p : ord)
                    p.vertex = ds.real(p.vertex);
                for (Pave& p : edge.paves)
                    p.vertex = ds.real(p.vertex);
                for (size_t k = 2; k < edge.paves.size(); ++k) {
                    const int mv = edge.paves[k].vertex;
                    if (!merged.count(mv))
                        continue;
                    double lo = edge.t0, hi = edge.t1;
                    for (const Pave& q : ord)
                        if (q.vertex != mv) {
                            if (q.t < edge.paves[k].t)
                                lo = std::max(lo, q.t);
                            else if (q.t > edge.paves[k].t)
                                hi = std::min(hi, q.t);
                        }
                    const double nt = std::clamp(parameter(c, at(mv), lo, hi), edge.t0, edge.t1);
                    edge.paves[k].t = nt;
                    grow(mv, c.point_at(nt).distance(at(mv)) + edge.tolerance);
                }
            }
        for (Face& f : ds.faces) {
            std::vector<int> unique;
            for (int v : f.in_vertices)
                if (const int rv = ds.real(v); std::find(unique.begin(), unique.end(), rv) == unique.end())
                    unique.push_back(rv);
            f.in_vertices = std::move(unique);
        }
    }

    void ef_point(int e, int fid, double t, Point uv) {
        Face& f = ds.faces[fid];
        if (f.region.state(uv) < 0 || std::any_of(f.edges.begin(), f.edges.end(), [&](int g) { return held(e, g, t); }))
            return;
        const Edge& edge = ds.edges[e];
        const Curve& c = ds.curve_of(edge);
        const Surface& s = ds.surface_of(f);
        const double tolerance = edge.tolerance + f.tolerance + ds.fuzzy;
        const auto gap = [&](const Point& q) { return s.closest_point(q).distance(q); };
        const std::vector<Pave> paves = ordered(edge);
        size_t block = 0;
        while (block + 2 < paves.size() && paves[block + 1].t < t)
            ++block;
        Edge pb = edge;
        pb.t0 = paves[block].t;
        pb.t1 = paves[block + 1].t;
        // The common part of a crossing runs where the edge stays within the tolerance of the surface: by its angle where that is steep, else measured.
        Vector tangent = c.tangent_at(t), normal = s.normal_at(uv[0], uv[1]);
        tangent.normalize_self();
        normal.normalize_self();
        const double sine = std::abs(tangent.dot(normal));
        double reach = std::min(tolerance / std::max(sine, 0.05), extent(c, pb));
        std::array<double, 2> part{t, t};
        bool through = false;
        if (sine <= 0.05) {
            part = common_part(c, pb, t, tolerance, gap);
            // IntTools_EdgeFace::MakeType: a common part that stops short of the edge's ends is a vertex, however long: where the edge passes through the surface in it, there.
            const auto above = [&](double at) {
                const Point q = c.point_at(at);
                const auto [u, v] = s.closest_parameters(q);
                const Point on = s.point_at(u, v);
                return s.normal_at(u, v).dot(Vector(q[0] - on[0], q[1] - on[1], q[2] - on[2])) > 0.0;
            };
            through = part[0] > pb.t0 && part[1] < pb.t1 && above(part[0]) != above(part[1]);
            if (through) {
                double lo = part[0], hi = part[1];
                for (int k = 0; k < 60; ++k)
                    (above(0.5 * (lo + hi)) == above(part[0]) ? lo : hi) = 0.5 * (lo + hi);
                t = 0.5 * (lo + hi);
                const auto [u, v] = s.closest_parameters(c.point_at(t));
                uv = Point(u, v, 0);
            }
            // A stretch that lies on the surface and ends inside the block has no place where it touches, and no vertex: a touch is as near as that at its middle alone.
            int on = 0;
            for (int k = 1; k < 8 && !through && part[0] > pb.t0 && part[1] < pb.t1; ++k)
                on += gap(c.point_at(part[0] + 0.125 * k * (part[1] - part[0]))) <= 0.01 * tolerance;
            if (on > 3)
                return;
            reach = reach_of(c, t, part);
        }
        const int state = f.region.state(uv);
        if (state < 0)
            return;
        const Point p = c.point_at(t);
        // IntTools_EdgeFace::MakeType: a hit where the edge lies on the surface to the ends of its block is no vertex. An edge that crosses at an angle is within a wide tolerance for longer than the probe: it is looked at past that reach.
        const double step = std::max(probe(c, pb, tolerance), sine > 0.05 ? 1.5 * reach * (pb.t1 - pb.t0) / std::max(extent(c, pb), 1e-300) : 0.0);
        if (!through && t - step > pb.t0 && t + step < pb.t1 && gap(c.point_at(t - step)) <= tolerance && gap(c.point_at(t + step)) <= tolerance)
            if (const std::array<double, 2> part = common_part(c, pb, t, tolerance, gap); part[0] <= pb.t0 && part[1] >= pb.t1)
                return;
        // PerformEF, a common part that reaches a pave of its block (CheckFacePaves, ForceInterfVF): an edge between two vertices of the face is an In block; else no new vertex, and where the edge truly meets the surface the nearest pave on the face grows to cover it.
        const std::vector<int> known = face_vertices(f);
        const auto in_known = [&](int v) { return std::find(known.begin(), known.end(), v) != known.end(); };
        int v0 = ds.real(paves[block].vertex), v1 = ds.real(paves[block + 1].vertex);
        const auto reaches = [&](int v) {
            const double tv = held_tol(ef_held, v), d = at(v).distance(p), limit = tv < 0.01 ? std::min(1e4 * tv, 0.1) : 1e4 * tv;
            const double off = sine > 0.05 || v0 == v1 ? d - reach : c.point_at(part[v == ds.real(paves[block + 1].vertex)]).distance(at(v));
            // ReduceIntersectionRange: a pave stands for the common part of the edge/edge crossing that made it, not for that of another crossing of this edge with a face.
            return (off <= tv || (off <= ds.vertices[v].reach && std::none_of(ds.ef_vertices.begin(), ds.ef_vertices.end(), [&](const std::array<int, 3>& made) { return made[0] == e && ds.real(made[2]) == v; }))) && (!through || d < limit);
        };
        const bool flat = s.kind() == Surface::Kind::Plane || (s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 1 && s.nurbs().degree(1) == 1);
        if (v0 != v1 && ((reaches(v0) && reaches(v1)) || (straight(c) && flat && (reaches(v0) || reaches(v1)))) && in_known(v0) && in_known(v1))
            return;
        if (at(v1).distance(p) < at(v0).distance(p))
            std::swap(v0, v1);
        for (int v : v0 == v1 ? std::vector<int>{v0} : std::vector<int>{v0, v1}) {
            if (!reaches(v))
                continue;
            const double tv = held_tol(ef_held, v), d = at(v).distance(p), limit = tv < 0.01 ? std::min(1e4 * tv, 0.1) : 1e4 * tv;
            bool in_face = in_known(v);
            if (!in_face) {
                for (int ge : f.edges)
                    in_face = in_face || (!ds.edges[ge].degenerated && nearest(ds.edges[ge], at(v)).distance(at(v)) <= tv + ds.edges[ge].tolerance + ds.fuzzy);
                const auto [u, w] = s.closest_parameters(at(v));
                const int sv = f.region.state(Point(u, w, 0));
                const double dv = s.point_at(u, w).distance(at(v));
                if (!in_face && sv >= 0 && dv < limit) {
                    in_face = true;
                    grow(v, dv + f.tolerance);
                    if (sv == 1 && std::find(f.in_vertices.begin(), f.in_vertices.end(), v) == f.in_vertices.end())
                        f.in_vertices.push_back(v);
                }
            }
            if (!in_face)
                continue;
            // The sections of the edge's faces with this one leave them within the common part: one that ends there takes the vertex, unless an operand has it (ExtendedTolerance, IsNewShape).
            if (d <= tv && ds.vertices[ds.real(v)].operand < 0)
                extents.push_back({e, fid, v, reach, 3});
            if (d < limit && s.point_at(uv[0], uv[1]).distance(p) < std::max(1e-9, 1e-11 * extent(c, pb))) {
                // PerformEF meets the paves as it found them: a vertex of its own making is fused there instead (TreatNewVertices) and extends still.
                if (std::any_of(extents.begin(), extents.end(), [&](const Extent& r) { return r.kind == 1 && ds.real(r.vertex) == ds.real(v); }))
                    avoid_extension.push_back({ds.real(v), d > tv});
                grow(v, d);
            }
            // Where the edge runs on the face from its crossing to that pave over a quarter of the block or more and comes back to it at the other, the block would pass for one on the face, and what is off it in between be lost: it ends at the crossing.
            if (d >= limit && part[1] - part[0] > 0.25 * (pb.t1 - pb.t0) && gap(at(v == v0 ? v1 : v0)) <= tolerance && s.point_at(uv[0], uv[1]).distance(p) < std::max(1e-9, 1e-11 * extent(c, pb))) {
                reach = std::min(c.point_at(part[0]).distance(p), c.point_at(part[1]).distance(p));
                break;
            }
            return;
        }
        // PerformEF (IsPointInFace): a near miss past the tolerances of the edge and the face, the fuzzy value aside, is no vertex.
        const double own = edge.tolerance + f.tolerance + 1e-12, span = straight(c) && flat ? std::max(own, reach) : own;
        if (s.point_at(uv[0], uv[1]).distance(p) >= span)
            return;
        const int v = vertex_at(e, f, p, edge.tolerance);
        add_pave(e, v, t);
        ds.ef_vertices.push_back({e, fid, v});
        Vertex& made = ds.vertices[ds.real(v)];
        if (made.operand < 0) {
            made.reach = std::max(made.reach, reach);
            extents.push_back({e, fid, v, reach, 2, through ? std::vector<Point>{c.point_at(part[0]), c.point_at(part[1])} : std::vector<Point>{}});
            ef_spans.push_back({v, std::max(tol(v), span)});
        }
        if (state == 1 && std::find(f.in_vertices.begin(), f.in_vertices.end(), v) == f.in_vertices.end())
            f.in_vertices.push_back(v);
    }

    /// IntTools_EdgeFace within the tolerance: runs of an edge lying on the face and isolated touches the exact intersection does not see
    template <class Held> void tolerant_ef(int e, int fid, double tolerance, const curve_surface_intersection::Result& exact, const Held& held) {
        const Edge& edge = ds.edges[e];
        const Face& f = ds.faces[fid];
        const Curve& c = ds.curve_of(edge);
        const Surface& s = ds.surface_of(f);
        const int cv = c.kind() == Curve::Kind::Line ? 2 : c.kind() != Curve::Kind::Nurbs ? 9 : c.nurbs().cv_count();
        const int n = std::clamp(4 * cv + 8, 16, 96);
        std::vector<double> t(n + 1), d(n + 1);
        std::vector<int> state(n + 1);
        const auto measure = [&](double at, double& distance, Point& uv) {
            const Point p = c.point_at(at);
            const auto [u, v] = s.closest_parameters(p);
            uv = Point(u, v, 0);
            distance = s.point_at(u, v).distance(p);
        };
        for (int i = 0; i <= n; ++i) {
            t[i] = edge.t0 + (edge.t1 - edge.t0) * i / n;
            Point uv;
            measure(t[i], d[i], uv);
            state[i] = d[i] <= tolerance ? f.region.state(uv) : -1;
            if (held(t[i]))
                state[i] = -1, d[i] = 1e300;
        }
        // IntTools_EdgeFace::IsCoincident: a stretch between two paves lies on the face where more than half of 24 points of it are within the tolerance of the surface, none a hundred times as far, and the first, the last and one about the middle are not outside the face. No sample of such a stretch is off the face, whatever it measures.
        std::vector<double> cuts = {edge.t0, edge.t1};
        for (const Pave& pave : edge.paves)
            cuts.push_back(pave.t);
        std::sort(cuts.begin(), cuts.end());
        for (size_t k = 0; k + 1 < cuts.size(); ++k) {
            const double shift = 0.01 * (cuts[k + 1] - cuts[k]);
            int on = 0;
            bool lies = shift > 0.0, classified = false;
            for (int i = 0; i <= 23 && lies; ++i) {
                double distance;
                Point uv;
                measure(cuts[k] + shift + 98.0 * shift * i / 23, distance, uv);
                lies = distance <= 100.0 * tolerance;
                if (distance > tolerance)
                    continue;
                ++on;
                if (i == 0 || i == 23 || (i >= 6 && i <= 18 && !classified))
                    lies = f.region.state(uv) >= 0, classified = classified || i > 0;
            }
            for (int i = 0; i <= n && lies && on > 12; ++i)
                if (t[i] > cuts[k] && t[i] < cuts[k + 1] && state[i] < 0 && !held(t[i]))
                    state[i] = 0, d[i] = tolerance;
        }
        const auto covered = [&](double at) {
            for (const auto& overlap : exact.overlaps)
                if (at >= std::min(overlap.t0, overlap.t1) - 1e-9 && at <= std::max(overlap.t0, overlap.t1) + 1e-9)
                    return true;
            return false;
        };
        // The parameter where the state changes between a sample on the face and one off it.
        const auto edge_of_run = [&](double on, double off) {
            for (int k = 0; k < 40; ++k) {
                const double mid = 0.5 * (on + off);
                double distance;
                Point uv;
                measure(mid, distance, uv);
                (distance <= tolerance && f.region.state(uv) >= 0 ? on : off) = mid;
            }
            return on;
        };
        // The nearest approach between two parameters: a vertex where it comes within the tolerance. Of a flat contact any point of the common part is as near: its middle is the vertex (IntTools_EdgeFace::MakeType).
        const auto touch = [&](double lo, double hi, bool flat) {
            for (int k = 0; k < 60; ++k) {
                const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                double d1, d2;
                Point uv;
                measure(m1, d1, uv);
                measure(m2, d2, uv);
                (d1 < d2 ? hi : lo) = d1 < d2 ? m2 : m1;
            }
            double spot = 0.5 * (lo + hi), distance;
            Point uv;
            measure(spot, distance, uv);
            if (distance > tolerance)
                return;
            const std::array<double, 2> part = flat ? common_part(c, edge, spot, tolerance, [&](const Point& q) { return s.closest_point(q).distance(q); }) : std::array<double, 2>{edge.t0, edge.t1};
            if (part[0] > edge.t0 && part[1] < edge.t1)
                measure(spot = 0.5 * (part[0] + part[1]), distance, uv);
            ef_point(e, fid, spot, uv);
        };
        for (int i = 0; i <= n;) {
            if (state[i] < 0) {
                // A sample off the surface and nearer to it than its neighbours, by no more than the edge runs between them: the edge may touch the surface there, where the exact intersection found nothing.
                if (i > 0 && i < n && d[i] > tolerance && d[i] <= d[i - 1] && d[i] <= d[i + 1] && d[i] <= tolerance + 1.5 * c.point_at(t[i - 1]).distance(c.point_at(t[i + 1]))
                    && std::none_of(exact.points.begin(), exact.points.end(), [&](const curve_surface_intersection::Hit& hit) { return hit.t >= t[i - 1] && hit.t <= t[i + 1]; }))
                    touch(t[i - 1], t[i + 1], true);
                ++i;
                continue;
            }
            int j = i;
            while (j < n && state[j + 1] >= 0)
                ++j;
            if (j > i) {
                // A run over the whole edge is an In block; a short one is a crossing; a long one ends where the edge leaves the surface inside the face.
                const double a = i > 0 ? edge_of_run(t[i], t[i - 1]) : t[i], b = j < n ? edge_of_run(t[j], t[j + 1]) : t[j];
                bool crossed = covered(0.5 * (a + b));
                for (const curve_surface_intersection::Hit& hit : exact.points)
                    crossed = crossed || (hit.t >= a && hit.t <= b);
                if (crossed || (i == 0 && j == n)) {
                } else {
                    double lo = a, hi = b, distance;
                    Point uv;
                    for (int k = 0; k < 60; ++k) {
                        const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
                        double d1, d2;
                        measure(m1, d1, uv);
                        measure(m2, d2, uv);
                        (d1 < d2 ? hi : lo) = d1 < d2 ? m2 : m1;
                    }
                    measure(0.5 * (lo + hi), distance, uv);
                    ef_point(e, fid, 0.5 * (lo + hi), uv);
                }
            } else if (!covered(t[i]))
                touch(i > 0 ? t[i - 1] : t[i], i < n ? t[i + 1] : t[i], false);
            i = j + 1;
        }
    }

    /// Sort the paves of every edge, merge paves whose vertices touch, and cut the edge into pave blocks
    void make_blocks() {
        for (int o = 0; o < 2; ++o)
            for (int e : act_e[o]) {
                Edge& edge = ds.edges[e];
                for (Pave& p : edge.paves)
                    p.vertex = ds.real(p.vertex);
                Pave first = edge.paves[0], last = edge.paves[1];
                std::vector<Pave> inner(edge.paves.begin() + 2, edge.paves.end());
                std::sort(inner.begin(), inner.end(), [](const Pave& x, const Pave& y) { return x.t < y.t; });
                std::vector<Pave> paves{first};
                for (const Pave& p : inner) {
                    if (ds.real(p.vertex) == ds.real(paves.back().vertex))
                        continue;
                    if (!edge.degenerated && at(p.vertex).distance(at(paves.back().vertex)) <= tol(p.vertex) + tol(paves.back().vertex)) {
                        ds.merge({p.vertex, paves.back().vertex});
                        continue;
                    }
                    paves.push_back(p);
                }
                while (paves.size() > 1 && (ds.real(paves.back().vertex) == ds.real(last.vertex)
                    || at(paves.back().vertex).distance(at(last.vertex)) <= tol(paves.back().vertex) + tol(last.vertex))) {
                    if (ds.real(paves.back().vertex) != ds.real(last.vertex))
                        ds.merge({paves.back().vertex, last.vertex});
                    paves.pop_back();
                }
                paves.push_back(last);
                edge.paves = paves;
                edge.blocks.clear();
                for (size_t i = 0; i + 1 < paves.size(); ++i) {
                    edge.blocks.push_back(static_cast<int>(ds.blocks.size()));
                    ds.blocks.push_back({e, -1, paves[i], paves[i + 1]});
                }
            }
        for (PaveBlock& b : ds.blocks) {
            b.first.vertex = ds.real(b.first.vertex);
            b.last.vertex = ds.real(b.last.vertex);
        }
    }

    std::pair<int, int> key(const PaveBlock& b) const { return ds.block_key(b); }

    double off_block(const PaveBlock& b, const Point& p) const { return ds.off_block(b, p); }

    /// Whether a point lies on a block within the tolerance, strictly between its paves
    bool on_block(const PaveBlock& b, const Point& p, double tolerance) const { return off_block(b, p) <= tolerance; }

    bool coincide(const PaveBlock& a, const PaveBlock& b, double tolerance) const {
        if (key(a) != key(b))
            return false;
        for (double s : {0.25, 0.5, 0.75})
            if (!on_block(b, ds.block_point(a, s), tolerance) || !on_block(a, ds.block_point(b, s), tolerance))
                return false;
        return true;
    }

    void join(int a, int b) {
        int keep = ds.blocks[a].common >= 0 ? ds.blocks[a].common : ds.blocks[b].common;
        if (keep < 0) {
            keep = static_cast<int>(ds.commons.size());
            ds.commons.push_back({});
        }
        for (int k : {a, b}) {
            const int c = ds.blocks[k].common;
            if (c == keep)
                continue;
            for (int x : c >= 0 ? ds.commons[c].blocks : std::vector<int>{k}) {
                ds.blocks[x].common = keep;
                ds.commons[keep].blocks.push_back(x);
            }
            if (c >= 0)
                ds.commons[c].blocks.clear();
        }
    }

    /// Whether two blocks run alike where a place of the first, its middle, projects on the second: within 25 degrees, two lines always (ForceInterfEE)
    bool alike(const PaveBlock& a, const PaveBlock& b, double s = 0.5) const {
        const Curve &ca = ds.block_curve(a), &cb = ds.block_curve(b);
        if (straight(ca) && straight(cb))
            return true;
        const double t = a.first.t + s * (a.last.t - a.first.t);
        Vector ta = ca.tangent_at(t), tb = cb.tangent_at(parameter(cb, ca.point_at(t), std::min(b.first.t, b.last.t), std::max(b.first.t, b.last.t)));
        ta.normalize_self();
        tb.normalize_self();
        return std::abs(ta.dot(tb)) >= 0.9063;
    }

    /// What ForceInterfEE adds to the tolerances of two blocks between the same vertices, twice the larger vertex tolerance: not where they part at an angle at their ends and gape between, which no vertex covers
    double slack(const PaveBlock& a, const PaveBlock& b) const {
        return alike(a, b, 0.0) && alike(a, b) && alike(a, b, 1.0) ? 2.0 * std::max(tol(a.first.vertex), tol(a.last.vertex)) : 0.0;
    }

    /// Common blocks of edges lying on each other (the EE common parts of PerformEE, and ForceInterfEE: blocks between the same two vertices, within their slack more; two edges of one operand only between vertices the interferences made)
    void make_commons() {
        std::map<std::pair<int, int>, std::vector<int>> by_key;
        for (int o = 0; o < 2; ++o)
            for (int e : act_e[o])
                for (int b : ds.edges[e].blocks)
                    if (!ds.edges[e].degenerated)
                        by_key[key(ds.blocks[b])].push_back(b);
        for (const auto& [ends, list] : by_key)
            for (size_t i = 0; i < list.size(); ++i)
                for (size_t j = i + 1; j < list.size(); ++j) {
                    const PaveBlock &a = ds.blocks[list[i]], &b = ds.blocks[list[j]];
                    if (ds.edges[a.edge].operand == ds.edges[b.edge].operand && (a.edge == b.edge || ds.vertices[ends.first].operand >= 0 || ds.vertices[ends.second].operand >= 0))
                        continue;
                    const double tolerance = ds.edges[a.edge].tolerance + ds.edges[b.edge].tolerance + ds.fuzzy + slack(a, b);
                    if (mostly_on(a, b, tolerance) && mostly_on(b, a, tolerance))
                        join(list[i], list[j]);
                }
    }

    bool face_bounded(const Face& f, int b) const { return ds.face_bounded(static_cast<int>(&f - ds.faces.data()), b); }
    bool face_has(const Face& f, int b) const { return ds.face_has(static_cast<int>(&f - ds.faces.data()), b); }
    std::vector<int> face_blocks(const Face& f) const { return ds.face_blocks(static_cast<int>(&f - ds.faces.data())); }

    /// IntTools_EdgeFace::IsCoincident as PerformEF / ForceInterfEF / PutSEInOtherFaces evaluate a block between two face vertices
    bool coincident_on_face(const PaveBlock& block, const Curve& c, double btol, bool bspline_criterion, const Face& f, bool flat, bool strict_interior) const {
        const Surface& s = ds.surface_of(f);
        const auto gap = [&](double t, Point& uv) {
            const Point p = c.point_at(t);
            const auto [u, v] = s.closest_parameters(p);
            uv = Point(u, v, 0);
            return s.point_at(u, v).distance(p);
        };
        const double check = 2.0 * std::max(tol(block.first.vertex), tol(block.last.vertex)), span = block.last.t - block.first.t, mid = 0.5 * (block.first.t + block.last.t);
        Point uv;
        const double dm = gap(mid, uv);
        double add = 0.0;
        if (dm <= check + ds.fuzzy && f.region.state(uv) == 1) {
            const Vector across = c.point_at(mid) - s.point_at(uv[0], uv[1]), along = c.tangent_at(mid);
            if ((flat && straight(c)) || across.magnitude() <= 1e-15 || along.magnitude() <= 1e-15 || std::abs(across.normalized().dot(along.normalized())) <= 0.4226)
                for (double t : {block.first.t + 0.01 * span, block.last.t - 0.01 * span})
                    if (const double d = gap(t, uv); d < check)
                        add = std::max(add, d - (btol + f.tolerance));
        }
        const double fuzz = 0.5 * (ds.fuzzy + add), te = btol + fuzz, tf = f.tolerance + fuzz;
        const double criterion = bspline_criterion ? (te > 100.0 * tf || tf > 100.0 * te ? std::max(te, tf) : 1.5 * te + tf) : te + tf;
        const int n = flat && straight(c) ? 2 : 23, lo = (n + 1) / 4, hi = 3 * (n + 1) / 4;
        int on = 0;
        bool out = false, classified = false;
        for (int i = 0; i <= n && !out; ++i) {
            const double d = gap(block.first.t + (0.01 + 0.98 * i / n) * span, uv);
            out = d > 100.0 * criterion;
            if (d > criterion)
                continue;
            ++on;
            if (i == 0 || i == n)
                out = f.region.state(uv) < 0, classified = classified || (!strict_interior && i > 0);
            else if (i >= lo && i <= hi && !classified) {
                const int st = f.region.state(uv);
                out = strict_interior ? st != 1 : st < 0;
                classified = strict_interior ? st == 1 : true;
            }
        }
        return !out && classified && 2 * on > n + 1;
    }

    /// In blocks (IntTools_EdgeFace::IsCoincident as ForceInterfEF calls it): a block between two vertices of a face of the other operand that runs on it
    void make_in_blocks() {
        std::vector<int> hits;
        for (int o = 0; o < 2; ++o)
            for (int fi : act_f[1 - o]) {
                const int fid = ds.face_offset[1 - o] + fi;
                Face& f = ds.faces[fid];
                hits.clear();
                e_bvh[o].query_box(f.box.lo, f.box.hi, ds.fuzzy, [&](int e) { hits.push_back(e); });
                if (hits.empty())
                    continue;
                std::sort(hits.begin(), hits.end());
                const Surface& s = ds.surface_of(f);
                std::vector<int> known = face_vertices(f);
                std::sort(known.begin(), known.end());
                const bool flat = s.kind() == Surface::Kind::Plane || (s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 1 && s.nurbs().degree(1) == 1);
                for (int e : hits) {
                    const Edge& edge = ds.edges[e];
                    if (edge.degenerated || !edge.box.overlaps(f.box, ds.fuzzy))
                        continue;
                    const Curve& c = ds.curve_of(edge);
                    for (int b : edge.blocks) {
                        const PaveBlock& block = ds.blocks[b];
                        if (!std::binary_search(known.begin(), known.end(), block.first.vertex) || !std::binary_search(known.begin(), known.end(), block.last.vertex) || face_has(f, b))
                            continue;
                        if (!coincident_on_face(block, c, edge.tolerance, form(e).kind() == Curve::Kind::Nurbs, f, flat, false))
                            continue;
                        f.in_blocks.push_back(b);
                        ds.pcurves[{b, fid}] = owned(project(c, block.first.t, block.last.t, s));
                    }
                }
            }
    }

    /// ComputeToleranceOfCB as MakeSplitEdges gives it to the split edge and its end vertices (UpdateEdgeTolerance): the image of a common block reaches the other blocks at their tolerances and the faces it lies in at theirs, at eleven points along it
    void common_tolerances() {
        std::map<int, std::vector<int>> in;
        for (int fid = 0; fid < static_cast<int>(ds.faces.size()); ++fid)
            for (int b : ds.faces[fid].in_blocks)
                in[b].push_back(fid);
        for (int r = 0; r < static_cast<int>(ds.blocks.size()); ++r) {
            if (ds.image(r) != r)
                continue;
            const std::vector<int> family = ds.family(r);
            std::vector<int> faces;
            for (int k : family)
                if (const auto found = in.find(k); found != in.end())
                    faces.insert(faces.end(), found->second.begin(), found->second.end());
            const PaveBlock& real = ds.blocks[r];
            if ((family.size() < 2 && faces.empty()) || real.edge < 0 || ds.edges[real.edge].degenerated)
                continue;
            double tolerance = ds.block_tolerance(real);
            for (int i = 1; i <= 11; ++i) {
                const Point p = ds.block_point(real, i / 12.0);
                for (int k : family)
                    if (const double d = k == r ? 1e300 : off_block(ds.blocks[k], p); d < 1e300)
                        tolerance = std::max(tolerance, ds.edges[ds.blocks[k].edge].tolerance + d);
                for (int fid : faces) {
                    const Surface& s = ds.surface_of(ds.faces[fid]);
                    const auto [u, v] = s.closest_parameters(p);
                    tolerance = std::max(tolerance, ds.faces[fid].tolerance + s.point_at(u, v).distance(p));
                }
            }
            for (int k : family)
                ds.blocks[k].tolerance = tolerance;
            grow(real.first.vertex, tolerance);
            grow(real.last.vertex, tolerance);
        }
    }

    /// UpdateExistingPaveBlocks: a block and those sharing its image cut at a vertex lying along them, which grows to cover each as far as it lies off and the edge reaches (ComputeVE in PostTreatFF's filler); a face that held a block holds both pieces
    void split_block(int b, int v) {
        const int start = ds.blocks[b].first.vertex, common = ds.blocks[b].common;
        std::vector<int> head, tail;
        for (int k : ds.family(b)) {
            const PaveBlock old = ds.blocks[k];
            Edge& edge = ds.edges[old.edge];
            const Curve& c = ds.block_curve(old);
            const double t = parameter(c, at(v), std::min(old.first.t, old.last.t), std::max(old.first.t, old.last.t));
            grow(v, ds.block_tolerance(old) + c.point_at(t).distance(at(v)));
            const int piece = static_cast<int>(ds.blocks.size());
            ds.blocks[k].last = {v, t};
            ds.blocks.push_back({old.edge, -1, {v, t}, old.last, -1, old.tolerance});
            edge.blocks.insert(std::find(edge.blocks.begin(), edge.blocks.end(), k) + 1, piece);
            edge.paves.push_back({v, t});
            for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
                for (std::vector<int>* list : {&ds.faces[f].in_blocks, &ds.faces[f].sc_blocks})
                    if (std::find(list->begin(), list->end(), k) != list->end()) {
                        list->push_back(piece);
                        for (int x : {k, piece})
                            ds.pcurves[{x, f}] = owned(project(c, ds.blocks[x].first.t, ds.blocks[x].last.t, ds.surface_of(ds.faces[f])));
                    }
            head.push_back(old.first.vertex == start ? k : piece);
            tail.push_back(old.first.vertex == start ? piece : k);
        }
        if (common < 0)
            return;
        ds.commons[common].blocks = head;
        ds.commons.push_back({tail});
        for (int k : head)
            ds.blocks[k].common = common;
        for (int k : tail)
            ds.blocks[k].common = static_cast<int>(ds.commons.size()) - 1;
    }

    void perform_ff() {
        const std::shared_ptr<bop_ff::FaceCache> ff_cache = bop_ff::make_cache(ds.brep(0), ds.brep(1));
        std::vector<int> hits, ff_points;
        for (int fa : act_f[0]) {
            const int ia = ds.face_offset[0] + fa;
            hits.clear();
            f_bvh[1].query_box(ds.faces[ia].box.lo, ds.faces[ia].box.hi, ds.fuzzy, [&](int fb) { hits.push_back(fb); });
            std::sort(hits.begin(), hits.end());
            for (int fb : hits) {
                const int ib = ds.face_offset[1] + fb;
                if (!ds.faces[ia].box.overlaps(ds.faces[ib].box, ds.fuzzy))
                    continue;
                bop_ff::Result r;
                try {
                    r = bop_ff::intersect(ds.brep(0), fa, ds.brep(1), fb, ds.fuzzy, {}, ff_cache.get());
                } catch (const std::exception& error) {
                    ds.log.push_back(std::string("FF ") + error.what());
                    continue;
                }
                ds.record_face_pair(ia, ib, r.same_domain, r.alike, r.unwalked);
                if (r.same_domain) {
                    same_domain_in_blocks(ia, ib);
                    same_domain_in_blocks(ib, ia);
                }
                const std::vector<int> loop = loops(r.curves);
                std::map<int, Point> origins;
                // PutBoundPaveOnCurve: the start of a section walked over a freeform face is a vertex where it lies in both faces, whatever else meets the section.
                const auto in_both = [&](const bop_ff::Curve& c, const Point& p) {
                    const double t = parameter(c.curve, p, c.curve.domain().first, c.curve.domain().second);
                    return c.curve.point_at(t).distance(p) <= std::max(c.tolerance, 5e-6) + ds.fuzzy && ds.faces[ia].region.state(c.pcurve_a.point_at(t)) >= 0 && ds.faces[ib].region.state(c.pcurve_b.point_at(t)) >= 0;
                };
                const auto root = [&](size_t i) { return loop[i] >= 0 ? loop[i] : static_cast<int>(i); };
                for (size_t i = 0; i < loop.size(); ++i) {
                    if (root(i) != static_cast<int>(i))
                        continue;
                    std::vector<const bop_ff::Curve*> on;
                    for (size_t k = i; k < loop.size(); ++k)
                        if (root(k) == root(i))
                            on.push_back(&r.curves[k]);
                    Point origin;
                    if (walk_start(ia, ib, on, origin)) {
                        for (const bop_ff::Curve* c : on)
                            if (in_both(*c, origin))
                                origins[root(i)] = origin;
                    } else if (loop[i] >= 0 && !crosses_seam(ia, ib, r.curves, loop, loop[i]) && loop_origin(ia, ib, r.curves, loop, loop[i], origin))
                        origins[loop[i]] = origin;
                }
                // GetStickVertices: the vertices an edge of one face made where it crosses the other.
                std::vector<int> ef;
                for (const auto& [e, f, v] : ds.ef_vertices)
                    if (f == ia || f == ib) {
                        const std::vector<int>& edges = ds.faces[f == ia ? ib : ia].edges;
                        if (std::find(edges.begin(), edges.end(), e) != edges.end())
                            ef.push_back(ds.real(v));
                    }
                const size_t first = ds.curves.size();
                std::vector<const Point*> curve_origins(r.curves.size(), nullptr);
                for (size_t i = 0; i < r.curves.size(); ++i)
                    if (origins.count(root(i)))
                        curve_origins[i] = &origins[root(i)];
                make_sections(ia, ib, r.curves, curve_origins, &ef, r.curves.size() == 1);
                // Where an edge of one face crosses the other and no section passes, a section the grids did not find is walked from there.
                std::vector<int> missed = missed_sections(ia, ib, first);
                if (!missed.empty()) {
                    std::vector<Point> through;
                    for (int v : missed)
                        through.push_back(at(v));
                    bop_ff::Result again;
                    try {
                        again = bop_ff::intersect(ds.brep(0), fa, ds.brep(1), fb, ds.fuzzy, through, ff_cache.get());
                    } catch (const std::exception&) {
                    }
                    std::vector<bop_ff::Curve> pass_curves;
                    for (bop_ff::Curve& curve : again.curves) {
                        bool passes = false;
                        for (int v : missed)
                            passes = passes || curve.curve.point_at(parameter(curve.curve, at(v), curve.curve.domain().first, curve.curve.domain().second)).distance(at(v)) <= std::max(tol(v), ds.vertices[v].reach) + curve.tolerance + ds.fuzzy;
                        if (passes)
                            pass_curves.push_back(std::move(curve));
                    }
                    if (!pass_curves.empty())
                        make_sections(ia, ib, pass_curves, std::vector<const Point*>(pass_curves.size(), nullptr), &ef, false);
                    missed = missed_sections(ia, ib, first);
                }
                for (const bop_ff::Point& pt : r.points) {
                    if (!r.certified)
                        break;
                    const Surface &fa_s = form(ds.faces[ia], ia), &fb_s = form(ds.faces[ib], ib);
                    if ((fa_s.kind() == Surface::Kind::Plane && fb_s.kind() == Surface::Kind::Sphere) || (fa_s.kind() == Surface::Kind::Sphere && fb_s.kind() == Surface::Kind::Plane)) {
                        const Surface &pl = fa_s.kind() == Surface::Kind::Plane ? fa_s : fb_s, &sp = fa_s.kind() == Surface::Kind::Sphere ? fa_s : fb_s;
                        const Vector n = pl.z().normalized();
                        const double dist = (sp.origin() - pl.origin()).dot(n);
                        const double r_sp = sp.radius();
                        if (!(std::abs(std::abs(dist) - r_sp) < std::nextafter(r_sp, 1e308) - r_sp))
                            continue;
                    }
                    const int sa = ds.faces[ia].region.state(pt.uv_a), sb = ds.faces[ib].region.state(pt.uv_b);
                    if (sa < 0 || sb < 0)
                        continue;
                    const double tol_pt = std::max({pt.tolerance, ds.faces[ia].tolerance, ds.faces[ib].tolerance, confusion});
                    std::vector<int> candidates = ff_points;
                    for (int f : {ia, ib}) {
                        const std::vector<int> fv = face_vertices(ds.faces[f]);
                        candidates.insert(candidates.end(), fv.begin(), fv.end());
                        for (int b : face_blocks(ds.faces[f]))
                            candidates.insert(candidates.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
                    }
                    for (size_t k = first; k < ds.curves.size(); ++k)
                        for (const Pave& p : ds.curves[k].paves)
                            candidates.push_back(ds.real(p.vertex));
                    int v = find_vertex(candidates, pt.point, tol_pt);
                    if (v < 0) {
                        v = ds.add_vertex(pt.point, tol_pt);
                        ff_points.push_back(v);
                        for (int f : {ia, ib})
                            for (int b : face_blocks(ds.faces[f])) {
                                const PaveBlock& old = ds.blocks[b];
                                if (old.edge < 0 || old.first.vertex == v || old.last.vertex == v || !on_block(old, at(v), tol(v) + ds.block_tolerance(old) + ds.fuzzy))
                                    continue;
                                if (at(v).distance(at(old.first.vertex)) <= tol(v) + tol(old.first.vertex) || at(v).distance(at(old.last.vertex)) <= tol(v) + tol(old.last.vertex))
                                    continue;
                                split_block(b, v);
                            }
                    }
                    for (const auto& [f, state] : {std::pair{ia, sa}, std::pair{ib, sb}}) {
                        if (state != 1)
                            continue;
                        std::vector<int> fv = face_vertices(ds.faces[f]);
                        for (int b : face_blocks(ds.faces[f]))
                            fv.insert(fv.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
                        if (std::find(fv.begin(), fv.end(), v) == fv.end())
                            ds.faces[f].in_vertices.push_back(v);
                    }
                    // Where the faces only touch, an edge of one that meets the other there crosses it nowhere: no section is missing.
                    missed.erase(std::remove(missed.begin(), missed.end(), ds.real(v)), missed.end());
                }
                if (!missed.empty())
                    ds.log.push_back("FF incomplete: " + std::to_string(missed.size()) + " edge crossings on no section");
                join_pieces(ia, ib, first);
                // Another closed curve starts at a vertex it already has (a seam crossing); one without any keeps its start.
                for (size_t i = 0; i < loop.size(); ++i) {
                    if (loop[i] != static_cast<int>(i) || origins.count(loop[i]))
                        continue;
                    bool kept = false;
                    for (size_t k = i; k < loop.size(); ++k)
                        for (const Pave& p : ds.curves[first + k].paves)
                            kept = kept || (loop[k] == loop[i] && !ds.vertices[ds.real(p.vertex)].joint);
                    if (!kept && !ds.curves[first + i].paves.empty())
                        ds.vertices[ds.real(ds.curves[first + i].paves[0].vertex)].joint = false;
                }
            }
        }
        for (const auto& [u, v] : micro)
            ds.merge({u, v});
    }

    /// IsExistingPaveBlock across a joint: two pieces of one section that meet at a vertex made only to join them are one piece, and where a block of either face runs along both between their far ends they are that block. The curve IntPatch gives is not cut there, and neither is the edge.
    void join_pieces(int ia, int ib, size_t first) {
        std::vector<int> pieces;
        for (int b : ds.faces[ia].sc_blocks)
            if (ds.blocks[b].curve >= static_cast<int>(first) && std::find(ds.faces[ib].sc_blocks.begin(), ds.faces[ib].sc_blocks.end(), b) != ds.faces[ib].sc_blocks.end())
                pieces.push_back(b);
        for (int s : pieces)
            for (int k : pieces) {
                const PaveBlock one = ds.blocks[s], two = ds.blocks[k];
                const int joint = ds.real(one.last.vertex);
                if (s == k || !ds.vertices[joint].joint || ds.real(two.first.vertex) != joint || !face_has(ds.faces[ia], s) || !face_has(ds.faces[ia], k))
                    continue;
                const std::pair<int, int> ends = std::minmax(ds.real(one.first.vertex), ds.real(two.last.vertex));
                int found = -1;
                for (int f : {ia, ib})
                    for (int b : face_blocks(ds.faces[f])) {
                        const PaveBlock& old = ds.blocks[b];
                        if (found >= 0 || b == s || b == k || old.curve >= static_cast<int>(first) || (old.edge >= 0 && ds.edges[old.edge].degenerated) || key(old) != ends)
                            continue;
                        const double reach = ds.curves[one.curve].tolerance + ds.curves[two.curve].tolerance + ds.block_tolerance(old) + ds.fuzzy + 2.0 * tol(joint);
                        bool on = true;
                        for (double t : {0.25, 0.5, 0.75})
                            on = on && on_block(old, ds.block_point(one, t), reach) && on_block(old, ds.block_point(two, t), reach) && (on_block(one, ds.block_point(old, t), reach) || on_block(two, ds.block_point(old, t), reach));
                        if (on && on_block(old, at(joint), reach))
                            found = b;
                    }
                if (found < 0)
                    continue;
                const PaveBlock& kept = ds.blocks[found];
                for (int f : {ia, ib}) {
                    Face& face = ds.faces[f];
                    for (int piece : {s, k}) {
                        face.sc_blocks.erase(std::remove(face.sc_blocks.begin(), face.sc_blocks.end(), piece), face.sc_blocks.end());
                        ds.pcurves.erase({piece, f});
                    }
                    if (!face_has(face, found)) {
                        face.sc_blocks.push_back(found);
                        ds.pcurves[{found, f}] = owned(project(ds.block_curve(kept), kept.first.t, kept.last.t, ds.surface_of(face)));
                    }
                }
            }
    }

    /// The vertices both faces hold, where an edge of one crosses the other, that lie on no section of the pair and on no edge they share
    std::vector<int> missed_sections(int ia, int ib, size_t first) {
        std::vector<int> va = face_vertices(ds.faces[ia]), vb = face_vertices(ds.faces[ib]), both, used;
        for (std::vector<int>* list : {&va, &vb}) {
            std::sort(list->begin(), list->end());
            list->erase(std::unique(list->begin(), list->end()), list->end());
        }
        std::set_intersection(va.begin(), va.end(), vb.begin(), vb.end(), std::back_inserter(both));
        for (size_t k = first; k < ds.curves.size(); ++k)
            for (const Pave& p : ds.curves[k].paves)
                used.push_back(ds.real(p.vertex));
        for (int b : face_blocks(ds.faces[ia]))
            if (face_has(ds.faces[ib], b))
                used.insert(used.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
        // A vertex on a boundary edge of each face is where two edges cross: no section of the pair has to pass there. A seam bounds nothing.
        const auto on_boundary = [&](int f, int v) {
            const std::vector<int>& seams = ds.faces[f].seams;
            return std::any_of(ds.faces[f].edges.begin(), ds.faces[f].edges.end(), [&](int e) { return has_pave(e, v) && std::find(seams.begin(), seams.end(), e) == seams.end(); });
        };
        std::vector<int> missed;
        for (int v : both)
            if (ds.vertices[v].reach > 0.0 && std::find(used.begin(), used.end(), v) == used.end() && !(on_boundary(ia, v) && on_boundary(ib, v)))
                missed.push_back(v);
        return missed;
    }

    /// The edges of a face lying inside a face on the same surface are In edges of it, whatever EF found
    void same_domain_in_blocks(int target, int source) {
        Face& f = ds.faces[target];
        const Surface& s = ds.surface_of(f);
        for (int e : ds.faces[source].edges) {
            const Edge& edge = ds.edges[e];
            if (edge.degenerated)
                continue;
            for (int b : edge.blocks) {
                if (face_has(f, b))
                    continue;
                const PaveBlock& block = ds.blocks[b];
                const Point mid = ds.block_point(block, 0.5);
                const auto [u, v] = s.closest_parameters(mid);
                if (s.point_at(u, v).distance(mid) > edge.tolerance + f.tolerance + ds.fuzzy || f.region.state(Point(u, v, 0)) != 1)
                    continue;
                f.in_blocks.push_back(b);
                ds.pcurves[{b, target}] = owned(project(ds.curve_of(edge), block.first.t, block.last.t, s));
            }
        }
    }

    /// Closed chains of section pieces: per piece the first piece of its chain, -1 for a piece of an open one
    std::vector<int> loops(const std::vector<bop_ff::Curve>& curves) const {
        const size_t n = curves.size();
        std::vector<Point> ends;
        std::vector<double> reach;
        for (const bop_ff::Curve& c : curves)
            for (bool last : {false, true}) {
                ends.push_back(c.curve.point_at(last ? c.curve.domain().second : c.curve.domain().first));
                reach.push_back(std::max(c.tolerance, confusion));
            }
        std::vector<int> node(2 * n), piece(n);
        std::iota(node.begin(), node.end(), 0);
        std::iota(piece.begin(), piece.end(), 0);
        const auto root = [](std::vector<int>& parent, int k) {
            while (parent[k] != k)
                k = parent[k] = parent[parent[k]];
            return k;
        };
        for (size_t i = 0; i < 2 * n; ++i)
            for (size_t j = i + 1; j < 2 * n; ++j)
                if (ends[i].distance(ends[j]) <= reach[i] + reach[j] + ds.fuzzy) {
                    const int a = root(node, static_cast<int>(i)), b = root(node, static_cast<int>(j)), x = root(piece, static_cast<int>(i / 2)), y = root(piece, static_cast<int>(j / 2));
                    node[std::max(a, b)] = std::min(a, b);
                    piece[std::max(x, y)] = std::min(x, y);
                }
        std::vector<int> degree(2 * n, 0), result(n);
        for (size_t i = 0; i < 2 * n; ++i)
            ++degree[root(node, static_cast<int>(i))];
        std::vector<bool> open(n, false);
        for (size_t i = 0; i < 2 * n; ++i)
            if (degree[root(node, static_cast<int>(i))] != 2)
                open[root(piece, static_cast<int>(i / 2))] = true;
        for (size_t i = 0; i < n; ++i)
            result[i] = open[root(piece, static_cast<int>(i))] ? -1 : root(piece, static_cast<int>(i));
        return result;
    }

    /// Where IntAna_QuadQuadGeo starts the circle or ellipse a plane cuts from a sphere, cylinder or cone (DirToAx2); false for another closed curve, which OCCT starts at a seam
    bool loop_origin(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain, Point& origin) const {
        const Point fallback = curves[chain].curve.point_at(curves[chain].curve.domain().first);
        for (const auto& [flat, other] : {std::pair{ia, ib}, std::pair{ib, ia}}) {
            // The plane and the quadric as the surfaces say them; recognized from the patches while those are freeform.
            const Surface& plane = ds.face_surface(ds.faces[flat]);
            const Surface& round = ds.face_surface(ds.faces[other]);
            Point o = plane.origin();
            Vector a = plane.x(), b = plane.y();
            if (plane.kind() != Surface::Kind::Plane && !affine_patch(plane.nurbs(), o, a, b))
                continue;
            const NurbsSurface& s = round.nurbs();
            nurbs_implicit::Implicit form;
            const bool said = round.kind() == Surface::Kind::Sphere || round.kind() == Surface::Kind::Cylinder || round.kind() == Surface::Kind::Cone;
            const Region& reg = ds.faces[other].region;
            if (!ds.faces[other].seams.empty()
                || (reg.period[0] > 0.0 && reg.hi[0] - reg.lo[0] > (said ? 1.0 - 1e-9 : 0.9) * reg.period[0])
                || (reg.period[1] > 0.0 && reg.hi[1] - reg.lo[1] > (said ? 1.0 - 1e-9 : 0.9) * reg.period[1]))
                continue;
            if (said) {
                form.kind = round.kind() == Surface::Kind::Sphere ? 2 : round.kind() == Surface::Kind::Cylinder ? 3 : 4;
                form.point = {round.origin()[0], round.origin()[1], round.origin()[2]};
                form.axis = {round.z()[0], round.z()[1], round.z()[2]};
                form.radius = round.radius();
            } else
                try {
                    form = nurbs_implicit::recognize(s, std::max(ds.faces[other].tolerance, confusion));
                } catch (const std::exception&) {
                    continue;
                }
            Vector n = plane.kind() == Surface::Kind::Plane ? plane.z() : a.cross(b), axis(form.axis[0], form.axis[1], form.axis[2]);
            if (!said && (form.kind == 3 || form.kind == 4)) {
                const int d = s.degree(0) == 1 ? 0 : 1;
                const double u = 0.5 * (s.domain(1 - d).first + s.domain(1 - d).second);
                const Point p0 = d == 0 ? s.point_at(s.domain(0).first, u) : s.point_at(u, s.domain(1).first), p1 = d == 0 ? s.point_at(s.domain(0).second, u) : s.point_at(u, s.domain(1).second);
                if (axis.dot(Vector(p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2])) < 0)
                    axis *= -1.0;
            }
            if (!conic_origin(o, n, form.kind, Point(form.point[0], form.point[1], form.point[2]), axis, form.radius, fallback, origin))
                continue;
            for (size_t i = 0; i < curves.size(); ++i) {
                if (loop[i] != chain)
                    continue;
                const double t = parameter(curves[i].curve, origin, curves[i].curve.domain().first, curves[i].curve.domain().second);
                if (curves[i].curve.point_at(t).distance(origin) <= std::max(curves[i].tolerance, confusion) + ds.fuzzy
                    && ds.faces[ia].region.state(curves[i].pcurve_a.point_at(t)) >= 0
                    && ds.faces[ib].region.state(curves[i].pcurve_b.point_at(t)) >= 0)
                    return true;
            }
        }
        return false;
    }

    /// IntStart_SearchInside: where IntPatch starts to walk a closed section of a freeform face and a quadric, the first sample of a grid over the freeform one's uv box that Newton brings onto the loop; false for another pair. `on` are the pieces of the loop the faces hold; a single piece the quadric's uv box has cut from a loop is followed round to its start.
    bool walk_start(int ia, int ib, const std::vector<const bop_ff::Curve*>& on, Point& start) const {
        const auto quadric = [](Surface::Kind k) { return k >= Surface::Kind::Plane && k <= Surface::Kind::Sphere; };
        const bool swap = quadric(ds.face_surface(ds.faces[ia]).kind());
        const Face &f = ds.faces[swap ? ib : ia], &other = ds.faces[swap ? ia : ib];
        const Surface &s = ds.face_surface(f), &q = ds.face_surface(other);
        if (!quadric(q.kind()) || quadric(s.kind()) || s.kind() == Surface::Kind::Torus || !f.seams.empty())
            return false;
        const std::array<double, 2> lo = f.region.lo, hi = f.region.hi;
        const int n = s.kind() == Surface::Kind::Nurbs ? 10 : 15;
        const std::array<double, 2> cell{(hi[0] - lo[0]) / (n + 1), (hi[1] - lo[1]) / (n + 1)}, reach{2.0 * (hi[0] - lo[0]) / n, 2.0 * (hi[1] - lo[1]) / n};
        Vector slope;
        const auto gap = [&](const std::array<double, 2>& x) {
            const std::vector<Vector> d = s.evaluate(x[0], x[1], 1);
            const Point p(d[0][0], d[0][1], d[0][2]);
            const auto [u, v] = q.closest_parameters(p);
            const Vector normal = q.normal_at(u, v).normalized();
            slope = Vector(d[2].dot(normal), d[1].dot(normal), 0.0);
            return (p - q.point_at(u, v)).dot(normal);
        };
        const std::array<double, 2> size{hi[0] - lo[0], hi[1] - lo[1]};
        const auto unit = [&](const bop_ff::Curve& c, double t) {
            const Point uv = (swap ? c.pcurve_b : c.pcurve_a).point_at(t);
            return Vector((uv[0] - lo[0]) / size[0], (uv[1] - lo[1]) / size[1], 0.0);
        };
        // A section that ends on the freeform face's own uv box is walked from there.
        for (const bop_ff::Curve* c : on)
            for (double t : {c->curve.domain().first, c->curve.domain().second})
                if (const Vector x = unit(*c, t); std::min({x[0], x[1], 1.0 - x[0], 1.0 - x[1]}) < 1e-4)
                    return false;
        const Curve& w = on[0]->curve;
        const auto [t0, t1] = w.domain();
        std::vector<Point> rest;
        if (on.size() == 1 && w.point_at(t0).distance(w.point_at(t1)) > std::max(on[0]->tolerance, confusion)) {
            const Vector goal = unit(*on[0], t0);
            Vector x = unit(*on[0], t1), ahead = x - unit(*on[0], t1 - 1e-3 * (t1 - t0));
            for (bool back = false; !back;) {
                const double g = gap({lo[0] + x[0] * size[0], lo[1] + x[1] * size[1]});
                const Vector down(slope[0] * size[0], slope[1] * size[1], 0.0), along = Vector(-down[1], down[0], 0.0).normalized();
                ahead = along.dot(ahead) < 0.0 ? along * -1.0 : along;
                x = x + ahead * 0.01 - down * (g / std::max(down.dot(down), 1e-300));
                if (std::min(x[0], x[1]) < 0.0 || std::max(x[0], x[1]) > 1.0 || rest.size() > 1000 || !std::isfinite(x[0] + x[1]))
                    return false;
                rest.push_back(s.point_at(lo[0] + x[0] * size[0], lo[1] + x[1] * size[1]));
                back = (x - goal).magnitude() < 0.01;
            }
        }
        for (int i = 0; i < n * n; ++i) {
            std::array<double, 2> x{lo[0] + (1 + i % n) * cell[0], lo[1] + (1 + i / n) * cell[1]}, a, b;
            for (int d = 0; d < 2; ++d)
                a[d] = std::max(lo[d] + 0.01 * reach[d], x[d] - reach[d]), b[d] = std::min(hi[d] - 0.01 * reach[d], x[d] + reach[d]);
            double g = gap(x);
            if (g * g > 3.0 * std::pow(s.point_at(a[0], a[1]).distance(s.point_at(b[0], b[1])), 2))
                continue;
            for (int it = 0; it < 100 && std::abs(g) > 1e-9; ++it) {
                const double size = slope.dot(slope);
                if (size <= 0.0)
                    break;
                std::array<double, 2> step{-g * slope[0] / size, -g * slope[1] / size};
                const double over = std::max({1.0, std::abs(step[0]) * 4.0 / (b[0] - a[0]), std::abs(step[1]) * 4.0 / (b[1] - a[1])}), before = g;
                const std::array<double, 2> from = x;
                const auto along = [&](double k) { return std::array<double, 2>{std::clamp(from[0] + k * step[0] / over, a[0], b[0]), std::clamp(from[1] + k * step[1] / over, a[1], b[1])}; };
                // Newton that goes down too slowly goes on the same way, ever further; what rises again is brought back to the lowest point of the way (MinimizeDirection).
                const auto fall = [&](double value) { return value * (slope[0] * step[0] + slope[1] * step[1]) / over; };
                double k0 = 0.0, k1 = 1.0, d0 = fall(g), h = gap(along(k1)), d1 = fall(h);
                for (double more = 1.0; h * h > 0.005 * before * before && d1 < 0.0 && std::abs(h) < std::abs(g) && k1 < 1e3; more *= 1.7)
                    k0 = k1, g = h, d0 = d1, k1 += more, h = gap(along(k1)), d1 = fall(h);
                if (std::abs(h) >= std::abs(g)) {
                    const double low = g;
                    const bool once = k0 == 0.0 && d1 > 0.0;
                    double k = once ? d0 / (d0 - d1) : 0.5 * (k0 + k1);
                    h = gap(along(k));
                    for (int cut = 0; cut < 50 && !(once && h * h <= 0.2 * low * low); ++cut) {
                        (fall(h) < 0.0 ? k0 : k1) = k;
                        k = 0.5 * (k0 + k1);
                        h = gap(along(k));
                    }
                    k1 = k;
                }
                x = along(k1);
                g = gap(x);
                if (g * g > 0.95 * before * before)
                    break;
            }
            if (std::abs(g) > confusion)
                continue;
            start = s.point_at(x[0], x[1]);
            for (const bop_ff::Curve* c : on)
                if (c->curve.point_at(parameter(c->curve, start, c->curve.domain().first, c->curve.domain().second)).distance(start) <= std::max(c->tolerance, 5e-6) + ds.fuzzy)
                    return true;
            for (size_t k = 1; k < rest.size(); ++k)
                if (start.distance(rest[k - 1]) + start.distance(rest[k]) <= 1.05 * rest[k - 1].distance(rest[k]))
                    return true;
        }
        return false;
    }

    /// Whether a closed chain crosses a seam of either face: IntPatch starts the curve there, inside the other face or not
    bool crosses_seam(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain) const {
        for (int f : {ia, ib})
            for (int e : ds.faces[f].seams)
                for (size_t i = 0; i < curves.size(); ++i) {
                    if (loop[i] != chain || ds.edges[e].degenerated)
                        continue;
                    // A section cut at the seam ends on it: the intersection of two curves may miss a hit at an end.
                    const double reach = ds.edges[e].tolerance + curves[i].tolerance + ds.fuzzy;
                    for (double t : {curves[i].curve.domain().first, curves[i].curve.domain().second})
                        if (nearest(ds.edges[e], curves[i].curve.point_at(t)).distance(curves[i].curve.point_at(t)) <= reach)
                            return true;
                    try {
                        const NurbsCurve &na = ds.curve_of(ds.edges[e]).nurbs(), &nb = curves[i].curve.nurbs();
                        if (nurbs_spans_overlap(na, nb, reach) && !curve_intersection::intersect(na, nb, reach).points.empty())
                            return true;
                    } catch (const std::exception&) {
                    }
                }
        return false;
    }



    struct PendingSection {
        size_t curve = 0;
        std::array<bool, 2> bound{};
        const Point* origin = nullptr;
        std::vector<std::pair<int, int>> twins;
    };

    struct SectionBound {
        int curve = 0;
        Pave pave{};
        bool shared_crossing = false;
    };

    static std::vector<int> bound_vertices(const std::vector<SectionBound>& bounds, size_t from, size_t to) {
        std::vector<int> out;
        for (size_t k = from; k < to; ++k)
            if (out.empty() || out.back() != bounds[k].pave.vertex)
                out.push_back(bounds[k].pave.vertex);
        return out;
    }

    std::vector<int> section_candidates(int ia, int ib, const std::vector<int>* ef, std::array<std::vector<int>, 2>& both) const {
        std::vector<int> candidates;
        for (int f : {ia, ib}) {
            std::vector<int>& more = both[f == ib];
            more = face_vertices(ds.faces[f]);
            for (int b : face_blocks(ds.faces[f]))
                more.insert(more.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
            std::sort(more.begin(), more.end());
            candidates.insert(candidates.end(), more.begin(), more.end());
        }
        std::sort(candidates.begin(), candidates.end());
        candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
        const int sources = ds.vertex_offset[1] + ds.brep(1).vertex_count();
        if (ef && !ef->empty())
            std::stable_partition(std::lower_bound(candidates.begin(), candidates.end(), sources), candidates.end(),
                [&](int v) { return std::find(ef->begin(), ef->end(), ds.real(v)) != ef->end(); });
        return candidates;
    }

    /// Adaptor3d_Curve::Resolution: how far the parameter of a curve moves at least over a distance, at its greatest speed
    static double resolution(const Curve& w, double distance) {
        const auto [t0, t1] = w.domain();
        double speed = 1e-300;
        for (int k = 0; k <= 32; ++k)
            speed = std::max(speed, w.evaluate(t0 + (t1 - t0) * k / 32, 1)[1].magnitude());
        return distance / speed;
    }

    void put_curve_paves(PendingSection& ps, int ia, int ib, const std::vector<int>& candidates, const std::array<std::vector<int>, 2>& both,
                         const std::vector<int>* ef, std::map<int, double>& before) {
        Section& c = ds.curves[ps.curve];
        const Curve& w = *c.world;
        const auto [t0, t1] = w.domain();
        const bool closed = w.point_at(t0).distance(w.point_at(t1)) <= c.tolerance;
        const int sources = ds.vertex_offset[1] + ds.brep(1).vertex_count();
        const Box box = curve_box(w, t0, t1, c.tolerance);
        for (int v : candidates) {
            const int rv = ds.real(v);
            if (std::any_of(c.paves.begin(), c.paves.end(), [&](const Pave& p) { return ds.real(p.vertex) == rv; }))
                continue;
            const bool in_both = std::binary_search(both[0].begin(), both[0].end(), v) && std::binary_search(both[1].begin(), both[1].end(), v);
            const bool in_ef = ef && std::find(ef->begin(), ef->end(), rv) != ef->end();
            const double held_v = held_tol(before, v);
            // PutPavesOnCurve: a vertex of the operands that only one of the faces holds is no pave of their section; a new vertex of one face alone must overlap the curve's box at its own tolerance.
            if (v < sources && !in_both)
                continue;
            if (!in_both && !in_ef) {
                Box near_box;
                near_box.add(at(v), held_v + confusion + ds.fuzzy);
                if (!near_box.overlaps(box))
                    continue;
            }
            // ExtendedTolerance and IntTools_Context::IsVertexOnLine: twice the sum of the vertex's reach for this pair and the curve's tolerance.
            const int mode = in_ef ? 2 : 1;
            const double limit = 2.0 * (std::max(held_v, extended_reach(v, ia, ib, mode)) + c.tolerance + ds.fuzzy);
            Box ball;
            ball.add(at(v), limit);
            if (!ball.overlaps(box))
                continue;
            const double t = parameter(w, at(v), t0, t1);
            const Point q_on = w.point_at(t);
            const double d = q_on.distance(at(v));
            const double base_tol = held_tol(ff_held, rv, held_v);
            if (d > limit || !extent_covers(v, ia, ib, mode, q_on, c.tolerance, held_v))
                continue;
            const double tv = d > 2.0 * (base_tol + c.tolerance + ds.fuzzy) ? d : held_v;
            const double step = resolution(w, std::max(c.tolerance, tv));
            const auto taken = std::find_if(c.paves.begin(), c.paves.end(), [&](const Pave& p) { return std::abs(p.t - t) <= step; });
            if (taken != c.paves.end()) {
                before.emplace(rv, tol(v));
                ps.twins.push_back({ds.real(taken->vertex), v});
                continue;
            }
            before.emplace(rv, tol(v));
            grow(v, d);
            // A vertex over the bound of a closed curve that leaves it is the pave of both its ends.
            const double held = std::max({held_v, d, extended_reach(v, ia, ib, 0)}) + c.tolerance + ds.fuzzy;
            if (closed && section_leaves_vertex(w, v, held) && at(v).distance(w.point_at(t0)) <= std::max(held_v, d) + c.tolerance)
                c.paves.insert(c.paves.end(), {{v, t0}, {v, t1}});
            else
                c.paves.push_back({v, t});
        }
    }

    PendingSection prepare_section(int ia, int ib, const bop_ff::Curve& section, const Point* origin, const std::vector<int>& candidates,
                                   const std::array<std::vector<int>, 2>& both, const std::vector<int>* ef, std::map<int, double>& before) {
        const auto freeform = [&](int f) { const Surface::Kind k = form(ds.faces[f], f).kind(); return k == Surface::Kind::Nurbs || k == Surface::Kind::Revolution || k == Surface::Kind::Extrusion; };
        const double tol_ff = std::max({ds.faces[ia].tolerance, ds.faces[ib].tolerance, freeform(ia) || freeform(ib) ? 5e-6 : 0.0});
        Section c{ia, ib, std::make_shared<const Curve>(section.curve), std::make_shared<const Curve>(section.pcurve_a), std::make_shared<const Curve>(section.pcurve_b),
            std::max({section.tolerance, section.tangential, tol_ff, confusion}), {}, std::max({section.tolerance, tol_ff, confusion})};
        const size_t idx = ds.curves.size();
        ds.curves.push_back(std::move(c));
        PendingSection ps{idx, section.bound, origin, {}};
        put_curve_paves(ps, ia, ib, candidates, both, ef, before);
        return ps;
    }

    /// FilterPavesOnCurves: drop suspicious small-angle extended vertex projections when the same vertex fits another section curve of the pair much closer, and tighten its tolerance
    void filter_paves_on_curves(std::vector<PendingSection>& pending, const std::map<int, double>& before) {
        struct Entry {
            PendingSection* ps = nullptr;
            Point q;
            double t = 0.0;
            double sq_dist = 0.0;
            double sin_angle = 0.0;
            double tol_r3d = 0.0;
        };
        std::map<int, std::vector<Entry>> by_vertex;
        for (PendingSection& ps : pending) {
            const Section& c = ds.curves[ps.curve];
            const Curve& w = *c.world;
            for (const Pave& p : c.paves) {
                const int rv = ds.real(p.vertex);
                const Point pon = w.point_at(p.t);
                const Vector d1 = w.evaluate(p.t, 1)[1], proj = pon - at(rv);
                const double sq_dist = proj.dot(proj), sq_d1 = d1.dot(d1);
                const double sin_ang = (sq_dist > 1e-30 && sq_d1 > 1e-30) ? proj.cross(d1).magnitude() / std::sqrt(sq_dist * sq_d1) : 0.0;
                by_vertex[rv].push_back({&ps, pon, p.t, sq_dist, sin_ang, c.tolerance});
            }
        }
        for (const auto& [v, list] : by_vertex) {
            if (list.size() < 2)
                continue;
            const Entry* best = &list[0];
            for (const Entry& e : list)
                if (e.sq_dist < best->sq_dist)
                    best = &e;
            const Curve& w_best = *ds.curves[best->ps->curve].world;
            const auto [b0, b1] = w_best.domain();
            double max_kept = -1.0;
            bool removed = false;
            for (const Entry& e : list) {
                const Section& ec = ds.curves[e.ps->curve];
                const Curve& w = *ec.world;
                const auto [d0, d1] = w.domain();
                const bool at_end = e.t <= d0 + 1e-9 * (d1 - d0) || e.t >= d1 - 1e-9 * (d1 - d0);
                std::vector<std::pair<int, int>>& twins = e.ps->twins;
                const auto there = std::find_if(twins.begin(), twins.end(), [&](const auto& tw) { return ds.real(tw.first) == v && at(tw.second).distance(e.q) <= held_tol(before, tw.second) + e.tol_r3d + ds.fuzzy; });
                const double reach_v = std::max(held_tol(before, v), extended_reach(v, ec.face_a, ec.face_b, 0)) + e.tol_r3d + best->tol_r3d + ds.fuzzy;
                const bool junction = at_end && there == twins.end()
                    && best->q.distance(e.q) <= reach_v
                    && w_best.point_at(parameter(w_best, e.q, b0, b1)).distance(e.q) <= e.tol_r3d + best->tol_r3d + ds.fuzzy;
                const double check_dist = 100.0 * std::max(e.tol_r3d * e.tol_r3d, best->sq_dist);
                if (!junction && e.sq_dist > check_dist && e.sin_angle < 0.5) {
                    std::vector<Pave>& paves = ds.curves[e.ps->curve].paves;
                    if (there != twins.end())
                        paves.push_back({there->second, e.t});
                    std::erase_if(paves, [&](const Pave& p) { return ds.real(p.vertex) == v; });
                    std::erase_if(twins, [&](const auto& tw) { return ds.real(tw.first) == v; });
                    removed = true;
                } else
                    max_kept = std::max(max_kept, e.sq_dist);
            }
            if (removed && max_kept >= 0.0)
                if (const auto it = before.find(v); it != before.end())
                    ds.vertices[v].tolerance = std::max(it->second, std::sqrt(max_kept) + confusion);
        }
        // Two vertices that one section of the pair holds apart are not one on another.
        const auto holds = [&](const PendingSection& ps, int v) {
            const std::vector<Pave>& paves = ds.curves[ps.curve].paves;
            return std::any_of(paves.begin(), paves.end(), [&](const Pave& p) { return ds.real(p.vertex) == ds.real(v); });
        };
        for (PendingSection& ps : pending)
            std::erase_if(ps.twins, [&](const auto& twin) {
                return std::any_of(pending.begin(), pending.end(), [&](const PendingSection& other) { return holds(other, twin.first) && holds(other, twin.second); });
            });
    }

    void save_and_grow(std::map<int, double>& before, int v, double d) {
        before.emplace(ds.real(v), tol(v));
        grow(v, d);
    }

    bool section_leaves_vertex(const Curve& w, int v, double held) const {
        const auto [t0, t1] = w.domain();
        for (double k : {0.25, 0.5, 0.75})
            if (at(v).distance(w.point_at(t0 + k * (t1 - t0))) > held)
                return true;
        return false;
    }

    bool section_near_pave(const Section& c, double t) const {
        const Point p_at = c.world->point_at(t);
        for (const Pave& p : c.paves)
            if (at(p.vertex).distance(p_at) <= std::max(tol(p.vertex), extended_reach(p.vertex, c.face_a, c.face_b, 0)) + c.tolerance)
                return true;
        return false;
    }

    bool section_on_bound(const Section& c, double t, int side, bool widened_only) const {
        const Face& face = ds.faces[side ? c.face_b : c.face_a];
        const Surface& s = ds.surface_of(face);
        const Region& region = face.region;
        const Point uv = (side ? c.pcurve_b : c.pcurve_a)->point_at(t);
        for (int d = 0; d < 2; ++d) {
            const double period = region.period[d], lo = region.lo[d], hi = region.hi[d];
            if (period > 0.0 && hi - lo >= period - region.eps)
                continue;
            const bool bounded = widened_only && period == 0.0 && (s.kind() == Surface::Kind::Nurbs
                || (s.kind() == Surface::Kind::Extrusion && d == 0 && s.profile().kind() == Curve::Kind::Nurbs)
                || (s.kind() == Surface::Kind::Revolution && d == 1 && s.profile().kind() == Curve::Kind::Nurbs));
            const auto [dom_lo, dom_hi] = bounded ? s.domain(d) : std::pair{-1e300, 1e300};
            const double x = period > 0.0 ? lo + std::remainder(uv[d] - lo, period) : uv[d];
            if ((lo > dom_lo + region.eps && std::abs(x - lo) <= region.eps)
                || (hi < dom_hi - region.eps && (std::abs(x - hi) <= region.eps || (period > 0.0 && std::abs(x + period - hi) <= region.eps))))
                return true;
        }
        return false;
    }

    bool section_crease(const Section& c, double s) const {
        const Point ua = c.pcurve_a->point_at(s), ub = c.pcurve_b->point_at(s);
        Vector na = ds.surface_of(ds.faces[c.face_a]).normal_at(ua[0], ua[1]), nb = ds.surface_of(ds.faces[c.face_b]).normal_at(ub[0], ub[1]);
        na.normalize_self();
        nb.normalize_self();
        return 1.0 - std::abs(na.dot(nb)) <= 5e-9;
    }

    bool section_inside(const Section& s, int ia, int ib, double t, double next) const {
        for (const Pave& p : s.paves)
            next = (p.t - t) * (next - t) > 0.0 && std::abs(p.t - t) < std::abs(next - t) ? p.t : next;
        const double mid = 0.5 * (t + next);
        return ds.faces[ia].region.state(s.pcurve_a->point_at(mid)) >= 0 && ds.faces[ib].region.state(s.pcurve_b->point_at(mid)) >= 0;
    }

    /// PutStickPavesOnCurve: an end no vertex took, where the surfaces touch and the section vanishes in a crease, takes a vertex of both faces within 4.5e-4 that no section of the pair holds
    void put_stick_paves(Section& c, const std::vector<int>& candidates, std::map<int, double>& before) {
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const auto [t0, t1] = w.domain();
        const std::array<std::vector<int>, 2> held = {face_vertices(ds.faces[ia]), face_vertices(ds.faces[ib])};
        const auto shared = [&](int v) {
            return std::none_of(c.paves.begin(), c.paves.end(), [&](const Pave& p) { return ds.real(p.vertex) == v; })
                && std::all_of(held.begin(), held.end(), [&](const std::vector<int>& list) { return std::find(list.begin(), list.end(), v) != list.end(); });
        };
        const auto loose = [&](int v) {
            for (size_t k = ds.curves.size(); k-- > 0 && ds.curves[k].face_a == ia && ds.curves[k].face_b == ib;)
                for (const Pave& p : ds.curves[k].paves)
                    if (const auto [from, to] = ds.curves[k].world->domain(); ds.real(p.vertex) == v && (section_inside(ds.curves[k], ia, ib, p.t, from) || section_inside(ds.curves[k], ia, ib, p.t, to)))
                        return false;
            return true;
        };
        for (double t : {t0, t1}) {
            if (section_near_pave(c, t) || !section_inside(c, ia, ib, t, t0 + t1 - t))
                continue;
            int closest = -1;
            double off = 1e300;
            for (int v : candidates)
                if (const double d = at(v).distance(w.point_at(t)); d < off && shared(v) && (d < (w.kind() == Curve::Kind::Nurbs ? 1e-5 : 1e-6) || (d <= extended_reach(v, ia, ib, 3) && loose(v))))
                    closest = v, off = d;
            if (closest >= 0) {
                save_and_grow(before, closest, off);
                c.paves.push_back({closest, t});
                continue;
            }
            const bool on_end = section_crease(c, t);
            const bool overrun = !on_end && (ds.faces[ia].region.state(c.pcurve_a->point_at(t)) < 0 || ds.faces[ib].region.state(c.pcurve_b->point_at(t)) < 0);
            if (!on_end && !overrun)
                continue;
            double place = t;
            off = 1e300;
            for (int v : candidates) {
                if (!shared(v) || !loose(v))
                    continue;
                const double far = at(v).distance(w.point_at(t)), tp = on_end ? t : parameter(w, at(v), t0, t1), d = w.point_at(tp).distance(at(v));
                if (d < off && ((far * far <= 2e-7 && (on_end || section_crease(c, tp))) || one(c, w.point_at(tp), at(v))))
                    closest = v, place = tp, off = d;
            }
            if (closest >= 0) {
                save_and_grow(before, closest, off);
                c.paves.push_back({closest, place});
            }
        }
    }

    /// PutEFPavesOnCurve: the only section of a pair, a freeform curve, takes each EF vertex of the pair not yet on it where the curve turns toward or away from it
    void put_ef_paves(PendingSection& ps, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before) {
        Section& c = ds.curves[ps.curve];
        const Curve& w = *c.world;
        if (!put_ef || !ef || w.kind() != Curve::Kind::Nurbs)
            return;
        const auto [t0, t1] = w.domain();
        for (int v : *ef) {
            if (std::any_of(c.paves.begin(), c.paves.end(), [&](const Pave& p) { return ds.real(p.vertex) == ds.real(v); })
                || std::any_of(ps.twins.begin(), ps.twins.end(), [&](const auto& twin) { return twin.second == ds.real(v); }))
                continue;
            const double t = parameter(w, at(v), t0, t1);
            const auto slope = [&](double s) {
                const std::vector<Vector> d = w.evaluate(s, 1);
                return d[1].dot(Vector(d[0][0] - at(v)[0], d[0][1] - at(v)[1], d[0][2] - at(v)[2]));
            };
            bool turns = t > t0 && t < t1;
            for (int k = 0; k < 32 && !turns; ++k)
                turns = slope(t0 + (t1 - t0) * k / 32) * slope(t0 + (t1 - t0) * (k + 1) / 32) <= 0.0;
            if (!turns)
                continue;
            const Point foot = w.point_at(t);
            const double d = foot.distance(at(v)), step = resolution(w, std::max(d, tol(v)));
            if (d > std::min(foot.distance(w.point_at(t0)), foot.distance(w.point_at(t1))))
                continue;
            const auto taken = std::find_if(c.paves.begin(), c.paves.end(), [&](const Pave& p) { return std::abs(p.t - t) <= step; });
            before.emplace(ds.real(v), tol(v));
            if (taken != c.paves.end()) {
                ps.twins.push_back({ds.real(taken->vertex), ds.real(v)});
                continue;
            }
            save_and_grow(before, v, d);
            c.paves.push_back({v, t});
        }
    }

    /// PutClosingPaveOnCurve: a curve that leaves a vertex and comes back to it, or a closed curve with a pave on one end only, has that vertex at both its ends
    void put_closing_pave(Section& c, bool closed, std::map<int, double>& before) {
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const auto [t0, t1] = w.domain();
        const double span_p = std::max(1e-300, t1 - t0);
        const bool has_t0 = std::any_of(c.paves.begin(), c.paves.end(), [&](const Pave& q) { return q.t <= t0 + 1e-9 * span_p; });
        const bool has_t1 = std::any_of(c.paves.begin(), c.paves.end(), [&](const Pave& q) { return q.t >= t1 - 1e-9 * span_p; });
        const auto valid = [&](double t) { return ds.faces[ia].region.state(c.pcurve_a->point_at(t)) >= 0 && ds.faces[ib].region.state(c.pcurve_b->point_at(t)) >= 0; };
        const bool within = valid(t0) && valid(t1);
        for (const Pave& p : std::vector<Pave>(c.paves)) {
            const int v = ds.real(p.vertex);
            const double d0 = at(v).distance(w.point_at(t0)), d1 = at(v).distance(w.point_at(t1)), held = std::max(tol(v), within ? extended_reach(v, ia, ib, 0) : 0.0) + c.tolerance + ds.fuzzy;
            if (!section_leaves_vertex(w, v, held) || std::max(d0, d1) > held)
                continue;
            if (!closed) {
                save_and_grow(before, v, std::max(d0, d1));
                c.paves.insert(c.paves.end(), {{v, t0}, {v, t1}});
                break;
            }
            if ((p.t <= t0 + 1e-9 * span_p && !has_t1) || (p.t >= t1 - 1e-9 * span_p && !has_t0)) {
                save_and_grow(before, v, std::max(d0, d1));
                c.paves.push_back({v, p.t <= t0 + 1e-9 * span_p ? t1 : t0});
                break;
            }
        }
    }

    bool bound_covered_to_pave(const Section& c, double t) const {
        const int ia = c.face_a, ib = c.face_b;
        const Point q = c.world->point_at(t);
        for (int side : {0, 1}) {
            if (!section_on_bound(c, t, side, false))
                continue;
            const Face& other = ds.faces[side ? ia : ib];
            const Surface& so = ds.surface_of(other);
            for (int b : ds.face_blocks(side ? ib : ia)) {
                const PaveBlock& old = ds.blocks[b];
                if (old.edge < 0 || !on_block(old, q, ds.block_tolerance(old) + c.tolerance + ds.fuzzy))
                    continue;
                const Curve& oc = ds.block_curve(old);
                const double etol = ds.block_tolerance(old) + other.tolerance + ds.fuzzy;
                const double tq = parameter(oc, q, std::min(old.first.t, old.last.t), std::max(old.first.t, old.last.t));
                for (const Pave& end : {old.first, old.last}) {
                    if (ds.vertices[ds.real(end.vertex)].operand < 0)
                        continue;
                    bool stays = true;
                    for (int k = 1; k <= 8 && stays; ++k)
                        stays = so.distance(oc.point_at(tq + (end.t - tq) * k / 8.0)) <= etol;
                    if (stays)
                        return true;
                }
            }
        }
        return false;
    }

    /// A section leaves both its faces where it crosses a common block of bounding edges they share: a vertex stands there, and the block is cut at it
    void cut_shared_bounds(Section& c, std::set<int>& shared_crossings) {
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const auto [t0, t1] = w.domain();
        const auto common_edge_blocks = [&](int f) {
            std::vector<int> blocks;
            for (int e : ds.faces[f].edges)
                for (int b : ds.edges[e].blocks)
                    if (ds.blocks[b].common >= 0)
                        blocks.push_back(b);
            return blocks;
        };
        std::set<int> theirs, seen;
        for (int b : common_edge_blocks(ib))
            theirs.insert(ds.image(b));
        Curve section = w;
        const NurbsCurve* sn = !theirs.empty() && section.set_domain(t0, t1) ? &section.nurbs() : nullptr;
        if (!sn)
            return;
        for (int b : common_edge_blocks(ia)) {
            const PaveBlock old = ds.blocks[b];
            const int id = ds.image(b);
            if (old.edge < 0 || !theirs.count(id) || !seen.insert(id).second)
                continue;
            Curve along = ds.block_curve(old);
            const double reach = c.tolerance + ds.block_tolerance(old) + ds.fuzzy;
            std::vector<std::pair<double, double>> hits;
            try {
                if (!along.set_domain(std::min(old.first.t, old.last.t), std::max(old.first.t, old.last.t)))
                    continue;
                const NurbsCurve& an = along.nurbs();
                if (!nurbs_spans_overlap(*sn, an, reach))
                    continue;
                const curve_intersection::Result found = curve_intersection::intersect(*sn, an, reach);
                for (const curve_intersection::Hit& hit : found.points)
                    if (!hit.tangent && std::none_of(found.overlaps.begin(), found.overlaps.end(), [&](const curve_intersection::Overlap& o) { return (hit.a - o.a0) * (hit.a - o.a1) <= 0.0; }))
                        hits.push_back({true_parameter(section, hit.a), true_parameter(along, hit.b)});
            } catch (const std::exception&) {
                continue;
            }
            const Curve& oc = ds.block_curve(old);
            for (const auto& [t, s] : hits) {
                const Point q = w.point_at(t), r = oc.point_at(s);
                Vector u = w.tangent_at(t), z = oc.tangent_at(s);
                if (q.distance(r) > reach || !u.normalize_self() || !z.normalize_self() || u.cross(z).magnitude() <= 0.05 || section_near_pave(c, t)
                    || r.distance(at(old.first.vertex)) <= tol(old.first.vertex) + reach || r.distance(at(old.last.vertex)) <= tol(old.last.vertex) + reach)
                    continue;
                const int v = ds.add_vertex(q, c.tolerance);
                shared_crossings.insert(v);
                c.paves.push_back({v, t});
            }
        }
    }

    /// PutBoundPaveOnCurve: emit bound vertices at valid open ends and at the closed-loop origin
    void put_bound_paves(PendingSection& ps, bool closed, std::vector<SectionBound>& bounds) {
        const int curve = static_cast<int>(ps.curve);
        Section& c = ds.curves[ps.curve];
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const auto [t0, t1] = w.domain();
        const size_t made = ds.vertices.size();
        const Surface::Kind ka = ds.surface_of(ds.faces[ia]).kind(), kb = ds.surface_of(ds.faces[ib]).kind();
        const bool planes = form(ds.faces[ia], ia).kind() == Surface::Kind::Plane && form(ds.faces[ib], ib).kind() == Surface::Kind::Plane;
        const bool closed_cut = w.kind() != Curve::Kind::Nurbs || (ka >= Surface::Kind::Plane && ka <= Surface::Kind::Torus && kb >= Surface::Kind::Plane && kb <= Surface::Kind::Torus);
        const auto valid = [&](double t) { return ds.faces[ia].region.state(c.pcurve_a->point_at(t)) >= 0 && ds.faces[ib].region.state(c.pcurve_b->point_at(t)) >= 0; };
        const auto deep = [&](double t, bool cross) {
            double next = t0 + t1 - t;
            for (const Pave& p : c.paves)
                next = (p.t - t) * (next - t) > 0.0 && std::abs(p.t - t) < std::abs(next - t) ? p.t : next;
            const double mid = 0.5 * (t + next);
            return ds.faces[ia].region.state(c.pcurve_a->point_at(mid)) > 0 && ds.faces[ib].region.state(c.pcurve_b->point_at(mid)) > 0
                && !(cross && ((section_crease(c, t) && section_crease(c, mid)) || bound_covered_to_pave(c, t)));
        };
        const auto held_end = [&](double t) {
            return std::any_of(c.paves.begin(), c.paves.end(), [&](const Pave& p) {
                return at(p.vertex).distance(w.point_at(t)) <= 2.0 * (std::max(tol(p.vertex), extended_reach(p.vertex, ia, ib, 0)) + c.tolerance + ds.fuzzy);
            });
        };
        const auto ends = [&](double t) {
            if (section_near_pave(c, t) || !section_inside(c, ia, ib, t, t0 + t1 - t) || !valid(t))
                return false;
            if (planes)
                return true;
            const bool bound_a = section_on_bound(c, t, 0, false), bound_b = section_on_bound(c, t, 1, false);
            const bool any_bound = bound_a || bound_b, both_bounds = bound_a && bound_b;
            if (!closed_cut && !any_bound)
                return true;
            if (w.kind() == Curve::Kind::Nurbs && any_bound && held_end(t))
                return false;
            const bool widened_a = section_on_bound(c, t, 0, true), widened_b = section_on_bound(c, t, 1, true);
            if (closed_cut)
                return (!widened_a || !widened_b) && deep(t, any_bound);
            return deep(t, true) && ((!widened_a && !widened_b) || both_bounds || !section_crease(c, t));
        };
        if (ends(t0)) {
            const int v = ds.add_vertex(w.point_at(t0), c.tolerance);
            ds.vertices[v].joint = !ps.bound[0];
            c.paves.push_back({v, t0});
            if (closed)
                c.paves.push_back({v, t1});
        }
        if (ends(t1)) {
            c.paves.push_back({ds.add_vertex(w.point_at(t1), c.tolerance), t1});
            ds.vertices.back().joint = !ps.bound[1];
        }
        const double bound = ps.origin ? parameter(w, *ps.origin, t0, t1) : t0;
        if (ps.origin && w.point_at(bound).distance(*ps.origin) <= c.tolerance + confusion + ds.fuzzy) {
            bool found = false;
            for (const Pave& p : c.paves)
                if (at(p.vertex).distance(w.point_at(bound)) <= tol(p.vertex) + c.tolerance) {
                    ds.vertices[ds.real(p.vertex)].joint = false;
                    found = true;
                }
            if (!found)
                c.paves.push_back({ds.add_vertex(w.point_at(bound), c.tolerance), bound});
        }
        std::set<int> shared_crossings;
        cut_shared_bounds(c, shared_crossings);
        for (const Pave& p : c.paves)
            if (p.vertex >= static_cast<int>(made))
                bounds.push_back({curve, p, shared_crossings.count(p.vertex) > 0});
    }

    /// The paves at the ends of a section: PutStickPavesOnCurve, PutEFPavesOnCurve, PutClosingPaveOnCurve and PutBoundPaveOnCurve, whose own vertices go to `bounds`
    void end_section(PendingSection& ps, const std::vector<int>& candidates, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before, std::vector<SectionBound>& bounds) {
        Section& c = ds.curves[ps.curve];
        const auto [t0, t1] = c.world->domain();
        const bool closed = c.world->point_at(t0).distance(c.world->point_at(t1)) <= c.tolerance;
        put_stick_paves(c, candidates, before);
        put_ef_paves(ps, ef, put_ef, before);
        put_closing_pave(c, closed, before);
        put_bound_paves(ps, closed, bounds);
        std::sort(c.paves.begin(), c.paves.end(), [](const Pave& x, const Pave& y) { return x.t < y.t; });
        std::vector<Pave> paves;
        for (const Pave& p : c.paves) {
            if (!paves.empty() && ds.real(p.vertex) == ds.real(paves.back().vertex) && p.t - paves.back().t < 1e-9 * (t1 - t0))
                continue;
            paves.push_back({ds.real(p.vertex), p.t});
        }
        c.paves = std::move(paves);
    }

    /// The piece of a section between its paves i and i + 1
    PaveBlock section_piece(size_t curve, size_t i) const {
        const std::vector<Pave>& paves = ds.curves[curve].paves;
        return {-1, static_cast<int>(curve), {ds.real(paves[i].vertex), paves[i].t}, {ds.real(paves[i + 1].vertex), paves[i + 1].t}};
    }

    /// BRepLib::FindValidRange: whether a curve span lies inside the tolerance spheres of its end vertices and is no edge
    bool span_covered(const Curve& w, double held, double t1, int v1, double t2, int v2) const {
        if (std::abs(t2 - t1) < 1e-9)
            return true;
        const Point p1 = at(v1), p2 = at(v2);
        const double r1 = std::max(tol(v1), held), r2 = std::max(tol(v2), held);
        const auto exit_at = [&](double from, double to, const Point& pv, double r) {
            for (int i = 1; i <= 16; ++i) {
                const double t = from + (to - from) * i / 16;
                if (w.point_at(t).distance(pv) > r) {
                    double in = from + (to - from) * (i - 1) / 16, out = t;
                    for (int k = 0; k < 28; ++k) {
                        const double mid = 0.5 * (in + out);
                        (w.point_at(mid).distance(pv) > r ? out : in) = mid;
                    }
                    return 0.5 * (in + out);
                }
            }
            return to;
        };
        const double f = exit_at(t1, t2, p1, r1), l = exit_at(t2, t1, p2, r2);
        const double eps = std::max(0.1 * resolution(w, held), 1e-9);
        return t2 > t1 ? (t2 - f < eps || l - t1 < eps || f > l) : (f - t2 < eps || t1 - l < eps || f < l);
    }

    bool covered(const PaveBlock& piece) const {
        return span_covered(ds.block_curve(piece), ds.curves[piece.curve].tolerance, piece.first.t, piece.first.vertex, piece.last.t, piece.last.vertex);
    }

    /// Whether the faces of a section are one between two places, as far as it can tell: there it may run anywhere
    bool one(const Section& c, const Point& p, const Point& q) const {
        bool met = p.distance(q) <= 1e-3;
        for (double k : {0.25, 0.5, 0.75})
            for (int f : {c.face_a, c.face_b})
                met = met && ds.surface_of(ds.faces[f]).distance(p + (q - p) * k) <= c.tolerance + ds.fuzzy;
        return met;
    }

    /// IsValidBlockForFaces
    bool in_faces(const PaveBlock& piece) const {
        const Section& c = ds.curves[piece.curve];
        const double mid = 0.5 * (piece.first.t + piece.last.t);
        return ds.faces[c.face_a].region.state(c.pcurve_a->point_at(mid)) >= 0 && ds.faces[c.face_b].region.state(c.pcurve_b->point_at(mid)) >= 0;
    }

    /// IsExistingPaveBlock: the block of either face a piece of a section lies on, ends and middle (the closest when several reach), or -1; with `bounds` only one that ends with the piece, unless both faces hold it
    int existing_block(const PaveBlock& block, bool bounds) const {
        const Section& c = ds.curves[block.curve];
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const Point mid = ds.block_point(block, 0.5);
        int existing = -1;
        double best_off = 1e300;
        const bool block_closed = block.first.vertex == block.last.vertex;
        // Along an edge where the faces touch their section wanders as far as they are one: a piece of it that hangs on nothing there is that edge.
        const auto hangs = [&](int v) {
            int held = 0;
            for (size_t k = ds.curves.size(); k-- > 0 && ds.curves[k].face_a == ia && ds.curves[k].face_b == ib;)
                held += static_cast<int>(std::count_if(ds.curves[k].paves.begin(), ds.curves[k].paves.end(), [&](const Pave& p) { return ds.real(p.vertex) == ds.real(v); }));
            return ds.vertices[ds.real(v)].joint && held == 1;
        };
        const bool adrift = hangs(block.first.vertex) && hangs(block.last.vertex);
        // SharedEdges: a piece that keeps from end to end to edges that bound both faces, as closely as its vertices are held, is the one at its middle, wherever that one ends.
        const double held = std::max(tol(block.first.vertex), tol(block.last.vertex)) + ds.fuzzy;
        const auto rim = [&](int b, double k) { return face_bounded(ds.faces[ia], b) && face_bounded(ds.faces[ib], b) && on_block(ds.blocks[b], ds.block_point(block, k), std::max(held, ds.block_tolerance(ds.blocks[b]) + ds.fuzzy)); };
        const auto kept = [&] {
            const std::vector<int> around = face_blocks(ds.faces[ia]);
            bool along = true;
            for (int i = 0; i < 24 && along; ++i)
                along = std::any_of(around.begin(), around.end(), [&](int b) { return rim(b, i / 23.0); });
            return along;
        };
        for (int f : {ia, ib})
            for (int b : face_blocks(ds.faces[f])) {
                const PaveBlock& old = ds.blocks[b];
                const bool in_both = face_has(ds.faces[ia], b) && face_has(ds.faces[ib], b), strip = adrift && in_both;
                if (old.edge < 0 ? !in_both : ds.edges[old.edge].degenerated)
                    continue;
                if ((old.first.vertex == old.last.vertex) != block_closed && ((bounds && !in_both) || block_closed))
                    continue;
                // A block shared with a face or another edge may lie as far off as its vertices reach, twice that when both faces hold it; one between the same vertices running the same way, up to ten times the curve's tolerance.
                const bool same_ends = key(old) == key(block);
                const double fat = (same_ends ? std::max({tol(block.first.vertex), tol(block.last.vertex), tol(old.first.vertex), tol(old.last.vertex)}) : std::max(tol(old.first.vertex), tol(old.last.vertex))) + ds.fuzzy;
                double reach = ds.block_tolerance(old) + c.tolerance + ds.fuzzy;
                // Most blocks lie farther off than the most any of them may.
                const double off = off_block(old, mid);
                if (off > std::max({std::max(reach, fat) * (in_both ? 2.0 : 1.0), same_ends || strip ? 1e-3 : 0.0, in_both ? held : 0.0}))
                    continue;
                bool shared = old.common >= 0;
                for (const Face& g : ds.faces)
                    shared = shared || std::find(g.in_blocks.begin(), g.in_blocks.end(), b) != g.in_blocks.end();
                const Curve& oc = ds.block_curve(old);
                const double lo = std::min(old.first.t, old.last.t), hi = std::max(old.first.t, old.last.t);
                Vector t1 = w.tangent_at(0.5 * (block.first.t + block.last.t)), t2 = oc.tangent_at(parameter(oc, mid, lo, hi));
                const bool aligned = t1.magnitude() > 1e-15 && t2.magnitude() > 1e-15 && std::abs(t1.normalized().dot(t2.normalized())) >= 0.9063;
                if (shared)
                    reach = std::max(reach, fat) * (in_both ? 2.0 : 1.0);
                if (same_ends && (!straight(w) || !straight(oc)) && aligned) {
                    const Surface &sa_m = ds.surface_of(ds.faces[ia]), &sb_m = ds.surface_of(ds.faces[ib]);
                    const auto [ua_m, va_m] = sa_m.closest_parameters(mid);
                    const auto [ub_m, vb_m] = sb_m.closest_parameters(mid);
                    const double sin_ang = sa_m.normal_at(ua_m, va_m).normalized().cross(sb_m.normal_at(ub_m, vb_m).normalized()).magnitude();
                    const double tang_scale = std::clamp(1.0 / std::max(sin_ang, 0.01), 1.0, 100.0);
                    reach = std::max(reach, std::min(1e-3, std::max(2.0 * std::min(10.0 * (c.tolerance + ds.fuzzy), std::max(c.tolerance + ds.fuzzy, fat)), tang_scale * (c.tolerance + ds.fuzzy))));
                }
                const auto in_span = [&](const Point& p, double ptol) {
                    double t = oc.kind() != Curve::Kind::Nurbs ? parameter(oc, p, lo, hi) : oc.closest_parameter(p);
                    if (oc.kind() == Curve::Kind::Nurbs && (t < lo || t > hi)) {
                        NurbsCurve piece = oc.nurbs();
                        if (!piece.trim(lo, hi))
                            return false;
                        t = piece.closest_parameter(p);
                    }
                    const Point q = oc.point_at(t);
                    const double radial = 1e-12 * q.distance(p);
                    if ((t <= lo && (p - q).dot(oc.tangent_at(lo)) < -radial) || (t >= hi && (p - q).dot(oc.tangent_at(hi)) > radial))
                        return p.distance(at(old.first.vertex)) <= tol(old.first.vertex) + ptol + ds.fuzzy
                            || p.distance(at(old.last.vertex)) <= tol(old.last.vertex) + ptol + ds.fuzzy;
                    return q.distance(p) <= reach || (strip && one(c, p, q));
                };
                bool on = same_ends || (aligned && in_span(mid, c.tolerance));
                for (const Pave& end : {block.first, block.last})
                    on = on && (ds.real(end.vertex) == ds.real(old.first.vertex) || ds.real(end.vertex) == ds.real(old.last.vertex) || in_span(w.point_at(end.t), tol(end.vertex)));
                // HasSameBounds: a block of one face alone stands for the piece only where it ends with the piece; one both faces already hold covers any sub-piece along it.
                if (bounds && !in_both)
                    for (int v : {old.first.vertex, old.last.vertex})
                        on = on && (ds.real(v) == ds.real(block.first.vertex) || ds.real(v) == ds.real(block.last.vertex) || std::min(at(v).distance(at(block.first.vertex)), at(v).distance(at(block.last.vertex))) <= reach + tol(v) + fat);
                if (((on && (off <= reach || strip)) || (aligned && rim(b, 0.5) && kept())) && off < best_off)
                    existing = b, best_off = off;
            }
        return existing;
    }

    /// The vertices at the ends of the pieces of a section that are no existing edges (aMVI)
    void new_ends(size_t curve, std::set<int>& ends) const {
        for (size_t i = 0; i + 1 < ds.curves[curve].paves.size(); ++i)
            if (const PaveBlock piece = section_piece(curve, i); !covered(piece) && in_faces(piece) && existing_block(piece, false) < 0)
                ends.insert({piece.first.vertex, piece.last.vertex});
    }

    /// ProcessExistingPaveBlocks: a vertex made at the end of a section (PutBoundPaveOnCurve) cuts the edge block of either face it lies on where a new edge ends at it, and is no vertex of the result where none does
    void cut_blocks(int ia, int ib, const std::set<int>& ends, const std::vector<SectionBound>& bounds) {
        for (const SectionBound& bnd : bounds) {
            const Section& c = ds.curves[bnd.curve];
            const int v = ds.real(bnd.pave.vertex);
            if (!ends.count(v) || (!bnd.shared_crossing && (ds.faces[ia].region.state(c.pcurve_a->point_at(bnd.pave.t)) < 0 || ds.faces[ib].region.state(c.pcurve_b->point_at(bnd.pave.t)) < 0)))
                continue;
            for (int f : {ia, ib})
                for (int b : face_blocks(ds.faces[f])) {
                    const PaveBlock& old = ds.blocks[b];
                    if (old.edge < 0 || old.first.vertex == v || old.last.vertex == v || !on_block(old, at(v), tol(v) + ds.block_tolerance(old) + ds.fuzzy))
                        continue;
                    if (at(v).distance(at(old.first.vertex)) <= tol(v) + tol(old.first.vertex) || at(v).distance(at(old.last.vertex)) <= tol(v) + tol(old.last.vertex))
                        continue;
                    split_block(b, v);
                    ds.vertices[v].joint = false;
                }
        }
    }

    /// MakeBlocks: the pieces of a section that are edges, each an existing one or a new one
    void block_section(const PendingSection& ps, std::map<int, double>& before, const std::set<int>& ends, const std::vector<SectionBound>& bounds) {
        const Section& c = ds.curves[ps.curve];
        const int ia = c.face_a, ib = c.face_b;
        const Curve& w = *c.world;
        const std::pair<double, double> range = w.domain();
        // A vertex made at the end of a section goes with the covered piece it ends. Where a new edge ends at it as well, that piece was its only link to the vertex that covers it.
        const auto made = [&](int v) { return !ends.count(v) && std::any_of(bounds.begin(), bounds.end(), [&](const SectionBound& bound) { return ds.real(bound.pave.vertex) == v; }); };
        std::vector<std::pair<int, int>> fused;
        for (size_t i = 0; i + 1 < c.paves.size(); ++i) {
            const PaveBlock block = section_piece(ps.curve, i);
            if (covered(block)) {
                if (!made(block.first.vertex) && !made(block.last.vertex))
                    micro.push_back({block.first.vertex, block.last.vertex});
                continue;
            }
            if (!in_faces(block))
                continue;
            const Point mid = ds.block_point(block, 0.5);
            const Span pa = ranged(c.pcurve_a, range, block.first.t, block.last.t), pb = ranged(c.pcurve_b, range, block.first.t, block.last.t);
            int existing = existing_block(block, true);
            if (existing < 0) {
                existing = static_cast<int>(ds.blocks.size());
                ds.blocks.push_back(block);
                // BOPTools_AlgoTools::MakeEdge: the vertices of a new edge cover its tolerance.
                grow(block.first.vertex, c.tolerance);
                grow(block.last.vertex, c.tolerance);
                for (int v : {block.first.vertex, block.last.vertex}) {
                    for (const auto& [kept, twin] : ps.twins)
                        if (kept == v)
                            fused.push_back({kept, twin});
                    before.erase(v);
                }
            }
            // An existing edge that runs off the section keeps its own curve: its pcurve is its projection, as BuildPCurveForEdgeOnFace makes it.
            const PaveBlock& kept = ds.blocks[existing];
            const bool along = ds.real(kept.first.vertex) != ds.real(kept.last.vertex)
                ? ds.real(kept.first.vertex) == ds.real(block.first.vertex)
                : ds.block_point(kept, 0.25).distance(w.point_at(block.first.t + 0.25 * (block.last.t - block.first.t)))
                    <= ds.block_point(kept, 0.75).distance(w.point_at(block.first.t + 0.25 * (block.last.t - block.first.t)));
            bool same = key(kept) == key(block) && on_block(kept, mid, 2.0 * (c.tolerance + ds.fuzzy));
            if (same) {
                const Curve& kc = ds.block_curve(kept);
                for (double s : {0.25, 0.5, 0.75})
                    same = same && kc.point_at(kept.first.t + (along ? s : 1.0 - s) * (kept.last.t - kept.first.t)).distance(w.point_at(block.first.t + s * (block.last.t - block.first.t))) <= 2.0 * (c.tolerance + ds.fuzzy);
            }
            for (int f : {ia, ib})
                if (!face_has(ds.faces[f], existing)) {
                    ds.faces[f].sc_blocks.push_back(existing);
                    const Span& p = f == ia ? pa : pb;
                    ds.pcurves[{existing, f}] = !same ? owned(project(ds.block_curve(kept), kept.first.t, kept.last.t, ds.surface_of(ds.faces[f]))) : along ? p : p.reversed();
                }
        }
        // MakeBlocks: merge twins whose partner ended a section piece; unused saved tolerances are restored after all curves of the pair finish.
        for (const auto& [kept, twin] : fused)
            ds.merge({kept, twin});
    }

    void make_sections(int ia, int ib, std::vector<bop_ff::Curve>& curves, const std::vector<const Point*>& origins, const std::vector<int>* ef, bool allow_put_ef) {
        if (curves.empty())
            return;
        std::vector<SectionBound> bounds;
        std::array<std::vector<int>, 2> both;
        const std::vector<int> candidates = section_candidates(ia, ib, ef, both);
        std::map<int, double> before;
        std::vector<PendingSection> pending;
        pending.reserve(curves.size());
        for (size_t i = 0; i < curves.size(); ++i)
            pending.push_back(prepare_section(ia, ib, curves[i], origins[i], candidates, both, ef, before));
        if (pending.size() > 1)
            filter_paves_on_curves(pending, before);
        const bool put_ef = allow_put_ef && pending.size() == 1;
        std::set<int> ends;
        std::vector<size_t> seen;
        for (PendingSection& ps : pending) {
            std::vector<int> made = bound_vertices(bounds, 0, bounds.size());
            put_curve_paves(ps, ia, ib, made, {made, made}, ef, before);
            made.insert(made.begin(), candidates.begin(), candidates.end());
            end_section(ps, made, ef, put_ef, before, bounds);
            new_ends(ps.curve, ends);
            seen.push_back(bounds.size());
        }
        // PostTreatFF fuses the vertices at the ends of the sections of a pair: a section takes those made after it as it took those made before.
        for (size_t i = 0; i < pending.size(); ++i) {
            const std::vector<int> later = bound_vertices(bounds, seen[i], bounds.size());
            Section& c = ds.curves[pending[i].curve];
            const size_t had = c.paves.size();
            put_curve_paves(pending[i], ia, ib, later, {later, later}, ef, before);
            if (c.paves.size() == had)
                continue;
            std::sort(c.paves.begin(), c.paves.end(), [](const Pave& x, const Pave& y) { return x.t < y.t; });
            new_ends(pending[i].curve, ends);
        }
        cut_blocks(ia, ib, ends, bounds);
        for (const PendingSection& ps : pending)
            block_section(ps, before, ends, bounds);
        for (const auto& [v, held] : before)
            if (ds.vertices[v].sd < 0)
                ds.vertices[v].tolerance = held;
    }

    std::vector<int> active_sections() const {
        std::vector<int> secs;
        for (const Face& f : ds.faces)
            for (int b : f.sc_blocks)
                if (b >= 0 && b < static_cast<int>(ds.blocks.size()) && ds.blocks[b].curve >= 0)
                    secs.push_back(b);
        std::sort(secs.begin(), secs.end());
        secs.erase(std::unique(secs.begin(), secs.end()), secs.end());
        return secs;
    }

    Box section_box(int s) const {
        const PaveBlock& b = ds.blocks[s];
        return curve_box(ds.block_curve(b), b.first.t, b.last.t, ds.block_tolerance(b));
    }

    int split_section_block(int s, int v, double t) {
        v = ds.real(v);
        const PaveBlock b = ds.blocks[s];
        const int v0 = ds.real(b.first.vertex), v1 = ds.real(b.last.vertex);
        if (b.curve < 0 || v == v0 || v == v1)
            return -1;
        const double span = b.last.t - b.first.t;
        if (span <= 0.0 || t <= b.first.t + 1e-12 * span || t >= b.last.t - 1e-12 * span)
            return -1;
        if (at(v).distance(at(v0)) <= tol(v) + tol(v0) || at(v).distance(at(v1)) <= tol(v) + tol(v1))
            return -1;
        const Section& cc = ds.curves[b.curve];
        const Curve& w = *cc.world;
        const double bt = ds.block_tolerance(b);
        for (int half = 0; half < 2; ++half)
            if (span_covered(w, bt, half ? t : b.first.t, half ? v : v0, half ? b.last.t : t, half ? v1 : v))
                return -1;
        ds.blocks[s].last = {v, t};
        const int tail = static_cast<int>(ds.blocks.size());
        ds.blocks.push_back({-1, b.curve, {v, t}, b.last, -1, b.tolerance});
        grow(v, bt + w.point_at(t).distance(at(v)));
        const auto [d0, d1] = w.domain();
        for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
            for (std::vector<int>* list : {&ds.faces[f].sc_blocks, &ds.faces[f].in_blocks})
                if (std::find(list->begin(), list->end(), s) != list->end()) {
                    list->push_back(tail);
                    for (int x : {s, tail}) {
                        const PaveBlock& px = ds.blocks[x];
                        ds.pcurves[{x, f}] = (f == cc.face_a && cc.pcurve_a) ? ranged(cc.pcurve_a, {d0, d1}, px.first.t, px.last.t)
                            : (f == cc.face_b && cc.pcurve_b) ? ranged(cc.pcurve_b, {d0, d1}, px.first.t, px.last.t)
                            : owned(project(w, px.first.t, px.last.t, ds.surface_of(ds.faces[f])));
                    }
                }
        return tail;
    }

    /// PostTreatFF fuses the section edges, each an argument of its own, and the existing edges among them as one: their vertices first
    void fuse_section_ends() {
        std::map<int, std::set<int>> arguments;
        for (const Face& f : ds.faces)
            for (int b : f.sc_blocks)
                for (const Pave& p : {ds.blocks[b].first, ds.blocks[b].last})
                    arguments[ds.real(p.vertex)].insert(ds.blocks[b].curve >= 0 ? b : -1);
        std::vector<int> ends;
        for (const auto& [v, unused] : arguments)
            ends.push_back(v);
        fuse(ends, ends, std::max(ds.fuzzy, confusion), [&](int v, int w) { return arguments[v].size() > 1 || arguments[v] != arguments[w]; });
    }

    void apply_section_cuts(std::map<int, std::vector<std::pair<double, int>>>& cuts) {
        for (auto& [s, list] : cuts) {
            std::sort(list.begin(), list.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            int cur = s;
            for (const auto& [t, v] : list)
                if (const int next = split_section_block(cur, v, t); next >= 0)
                    cur = next;
        }
    }

    void intersect_section_blocks() {
        const std::vector<int> secs = active_sections();
        std::vector<Box> boxes(secs.size());
        std::vector<FlatBvh::Item> items;
        items.reserve(secs.size());
        for (size_t i = 0; i < secs.size(); ++i) {
            boxes[i] = section_box(secs[i]);
            items.push_back({boxes[i].lo, boxes[i].hi, static_cast<int>(i)});
        }
        FlatBvh bvh;
        bvh.build(std::move(items));
        std::map<int, std::vector<std::pair<double, int>>> cuts;
        std::vector<int> hits, created_verts;
        for (size_t i = 0; i < secs.size(); ++i) {
            const int sa = secs[i];
            const PaveBlock& ba = ds.blocks[sa];
            hits.clear();
            bvh.query_box(boxes[i].lo, boxes[i].hi, ds.fuzzy, [&](int j) {
                if (static_cast<size_t>(j) > i)
                    hits.push_back(j);
            });
            std::sort(hits.begin(), hits.end());
            for (int j : hits) {
                const int sb = secs[j];
                const PaveBlock& bb = ds.blocks[sb];
                if (ba.curve == bb.curve || !boxes[i].overlaps(boxes[j], ds.fuzzy))
                    continue;
                const Section &ca_sec = ds.curves[ba.curve], &cb_sec = ds.curves[bb.curve];
                if (ca_sec.face_a != cb_sec.face_a && ca_sec.face_a != cb_sec.face_b
                    && ca_sec.face_b != cb_sec.face_a && ca_sec.face_b != cb_sec.face_b)
                    continue;
                const double tol_ab = ds.block_tolerance(ba) + ds.block_tolerance(bb) + ds.fuzzy;
                Curve pa = *ca_sec.world, pb = *cb_sec.world;
                if (!pa.set_domain(ba.first.t, ba.last.t) || !pb.set_domain(bb.first.t, bb.last.t))
                    continue;
                std::vector<std::pair<double, double>> crossings;
                if (pa.kind() == Curve::Kind::Line && pb.kind() == Curve::Kind::Line) {
                    const Vector da = pa.x(), db = pb.x(), w = pa.origin() - pb.origin();
                    const double ab = da.dot(db), denom = 1.0 - ab * ab;
                    if (denom > 1e-10) {
                        const double ua = (ab * w.dot(db) - w.dot(da)) / denom, ub = (w.dot(db) - ab * w.dot(da)) / denom;
                        const auto [a0, a1] = pa.domain();
                        const auto [b0, b1] = pb.domain();
                        if (ua >= a0 - tol_ab && ua <= a1 + tol_ab && ub >= b0 - tol_ab && ub <= b1 + tol_ab) {
                            const Point qa = pa.origin() + da * std::clamp(ua, a0, a1), qb = pb.origin() + db * std::clamp(ub, b0, b1);
                            if (qa.distance(qb) <= tol_ab) {
                                const Point mid = qa + (qb - qa) * 0.5;
                                crossings.push_back({parameter(*ca_sec.world, mid, ba.first.t, ba.last.t), parameter(*cb_sec.world, mid, bb.first.t, bb.last.t)});
                            }
                        }
                    }
                } else {
                    try {
                        const NurbsCurve &na = pa.nurbs(), &nb = pb.nurbs();
                        if (nurbs_spans_overlap(na, nb, tol_ab)) {
                            const curve_intersection::Result found = curve_intersection::intersect(na, nb, tol_ab);
                            for (const curve_intersection::Hit& hit : found.points)
                                if (!hit.tangent)
                                    crossings.push_back({true_parameter(pa, hit.a), true_parameter(pb, hit.b)});
                        }
                    } catch (const std::exception&) {
                    }
                }
                for (const auto& [ta, tb] : crossings) {
                    const Point qa = ca_sec.world->point_at(ta), qb = cb_sec.world->point_at(tb);
                    const double d = qa.distance(qb);
                    if (d > tol_ab)
                        continue;
                    Vector t1 = ca_sec.world->tangent_at(ta), t2 = cb_sec.world->tangent_at(tb);
                    if (!t1.normalize_self() || !t2.normalize_self() || t1.cross(t2).magnitude() <= 0.05)
                        continue;
                    const Point mid = qa + (qb - qa) * 0.5;
                    const bool near_a = mid.distance(at(ba.first.vertex)) <= tol(ba.first.vertex) + tol_ab || mid.distance(at(ba.last.vertex)) <= tol(ba.last.vertex) + tol_ab;
                    const bool near_b = mid.distance(at(bb.first.vertex)) <= tol(bb.first.vertex) + tol_ab || mid.distance(at(bb.last.vertex)) <= tol(bb.last.vertex) + tol_ab;
                    if (near_a && near_b)
                        continue;
                    const bool lines = straight(pa) && straight(pb);
                    bool shared = false;
                    for (int va : {ds.real(ba.first.vertex), ds.real(ba.last.vertex)})
                        for (int vb : {ds.real(bb.first.vertex), ds.real(bb.last.vertex)})
                            shared = shared || (va == vb && (lines || mid.distance(at(va)) < 10.0 * (std::max(ds.block_tolerance(ba), ds.block_tolerance(bb)) + 0.5 * d + tol(va))));
                    if (shared)
                        continue;
                    bool in_all = true;
                    for (int fk : {ca_sec.face_a, ca_sec.face_b, cb_sec.face_a, cb_sec.face_b}) {
                        const auto [uk, vk] = ds.surface_of(ds.faces[fk]).closest_parameters(mid);
                        if (ds.faces[fk].region.state(Point(uk, vk, 0)) < 0) {
                            in_all = false;
                            break;
                        }
                    }
                    if (!in_all)
                        continue;
                    std::vector<int> cands = created_verts;
                    cands.insert(cands.end(), {ds.real(ba.first.vertex), ds.real(ba.last.vertex), ds.real(bb.first.vertex), ds.real(bb.last.vertex)});
                    for (int f : {ca_sec.face_a, ca_sec.face_b, cb_sec.face_a, cb_sec.face_b}) {
                        const std::vector<int> fv = face_vertices(ds.faces[f]);
                        cands.insert(cands.end(), fv.begin(), fv.end());
                        for (int b : ds.faces[f].sc_blocks)
                            cands.insert(cands.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
                    }
                    int v = find_vertex(cands, mid, tol_ab);
                    if (v < 0) {
                        v = ds.add_vertex(mid, std::max(ds.block_tolerance(ba), ds.block_tolerance(bb)) + 0.5 * d);
                        created_verts.push_back(v);
                    } else
                        grow(v, mid.distance(at(v)) + std::max(ds.block_tolerance(ba), ds.block_tolerance(bb)) + 0.5 * d);
                    if (!near_a)
                        cuts[sa].push_back({ta, v});
                    if (!near_b)
                        cuts[sb].push_back({tb, v});
                }
            }
        }
        apply_section_cuts(cuts);
    }

    void split_section_t_junctions() {
        const std::vector<int> secs = active_sections();
        std::vector<FlatBvh::Item> items;
        items.reserve(secs.size());
        std::vector<int> sec_verts;
        for (size_t i = 0; i < secs.size(); ++i) {
            const Box bx = section_box(secs[i]);
            items.push_back({bx.lo, bx.hi, static_cast<int>(i)});
            sec_verts.push_back(ds.real(ds.blocks[secs[i]].first.vertex));
            sec_verts.push_back(ds.real(ds.blocks[secs[i]].last.vertex));
        }
        std::sort(sec_verts.begin(), sec_verts.end());
        sec_verts.erase(std::unique(sec_verts.begin(), sec_verts.end()), sec_verts.end());
        FlatBvh bvh;
        bvh.build(std::move(items));
        std::map<int, std::vector<std::pair<double, int>>> cuts;
        std::vector<int> hits;
        for (int v : sec_verts) {
            Box vb;
            vb.add(at(v), tol(v));
            hits.clear();
            bvh.query_box(vb.lo, vb.hi, ds.fuzzy, [&](int idx) { hits.push_back(idx); });
            std::sort(hits.begin(), hits.end());
            for (int idx : hits) {
                const int s = secs[idx];
                const PaveBlock& b = ds.blocks[s];
                if (v == ds.real(b.first.vertex) || v == ds.real(b.last.vertex))
                    continue;
                const Curve& w = ds.block_curve(b);
                const double t = parameter(w, at(v), b.first.t, b.last.t);
                if (w.point_at(t).distance(at(v)) <= tol(v) + ds.block_tolerance(b) + ds.fuzzy) {
                    bool in_both = true;
                    if (b.curve >= 0)
                        for (int fk : {ds.curves[b.curve].face_a, ds.curves[b.curve].face_b}) {
                            const auto [uk, vk] = ds.surface_of(ds.faces[fk]).closest_parameters(at(v));
                            in_both = in_both && ds.faces[fk].region.state(Point(uk, vk, 0)) >= 0;
                        }
                    if (in_both)
                        cuts[s].push_back({t, v});
                }
            }
        }
        apply_section_cuts(cuts);
    }

    void unify_coincident_sections() {
        std::map<std::pair<int, int>, std::vector<int>> by_key;
        for (int s : active_sections())
            if (ds.real(ds.blocks[s].first.vertex) != ds.real(ds.blocks[s].last.vertex))
                by_key[key(ds.blocks[s])].push_back(s);
        std::vector<bool> gone(ds.blocks.size(), false);
        for (const auto& [ends, list] : by_key)
            for (size_t i = 0; i < list.size(); ++i) {
                const int sa = list[i];
                if (gone[sa])
                    continue;
                for (size_t j = i + 1; j < list.size(); ++j) {
                    const int sb = list[j];
                    if (gone[sb])
                        continue;
                    const PaveBlock &a = ds.blocks[sa], &b = ds.blocks[sb];
                    const double lim = ds.block_tolerance(a) + ds.block_tolerance(b) + ds.fuzzy + (a.curve != b.curve && alike(a, b) ? 2.0 * std::max(tol(ends.first), tol(ends.second)) : 0.0);
                    if (!coincide(a, b, lim))
                        continue;
                    gone[sb] = true;
                    PaveBlock& kept = ds.blocks[sa];
                    const Curve& ka = ds.block_curve(kept);
                    for (double k : {0.25, 0.5, 0.75}) {
                        const Point p = ds.block_point(b, k);
                        kept.tolerance = std::max(kept.tolerance, ds.block_tolerance(b) + ka.point_at(parameter(ka, p, kept.first.t, kept.last.t)).distance(p));
                    }
                    grow(kept.first.vertex, ds.block_tolerance(kept));
                    grow(kept.last.vertex, ds.block_tolerance(kept));
                    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f) {
                        Face& face = ds.faces[f];
                        const auto it = std::find(face.sc_blocks.begin(), face.sc_blocks.end(), sb);
                        if (it == face.sc_blocks.end())
                            continue;
                        face.sc_blocks.erase(it);
                        ds.pcurves.erase({sb, f});
                        if (!face_has(face, sa)) {
                            face.sc_blocks.push_back(sa);
                            ds.pcurves[{sa, f}] = owned(project(ka, kept.first.t, kept.last.t, ds.surface_of(face)));
                        }
                    }
                }
            }
    }

    /// PostTreatFF: intersect crossing section blocks from different FF pairs, split sections at section vertices lying along them, and unify coincident section blocks between the same vertices
    void post_treat_ff() {
        if (active_sections().size() < 2)
            return;
        intersect_section_blocks();
        split_section_t_junctions();
        unify_coincident_sections();
    }

    /// ForceInterfEE as PostTreatFF runs it on the section edges: a section piece and a block of one of its faces between the same two vertices that run alike in the middle are one edge when they lie within their tolerances and their slack; the block stands for the piece and takes the distance as its tolerance
    void force_sections() {
        for (size_t s = 0; s < ds.blocks.size(); ++s) {
            const PaveBlock piece = ds.blocks[s];
            if (piece.curve < 0 || piece.first.vertex == piece.last.vertex)
                continue;
            const Section& c = ds.curves[piece.curve];
            const Curve& w = *c.world;
            std::vector<int> holders;
            for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
                if (std::find(ds.faces[f].sc_blocks.begin(), ds.faces[f].sc_blocks.end(), static_cast<int>(s)) != ds.faces[f].sc_blocks.end())
                    holders.push_back(f);
            int found = -1;
            for (int f : holders)
                for (int b : face_blocks(ds.faces[f])) {
                    const PaveBlock& old = ds.blocks[b];
                    if (found >= 0 || old.edge < 0 || ds.edges[old.edge].degenerated || key(old) != key(piece))
                        continue;
                    if (!(straight(w) && straight(ds.block_curve(old))) && alike(piece, old) && coincide(piece, old, c.tolerance + ds.block_tolerance(old) + ds.fuzzy + slack(piece, old)))
                        found = b;
                }
            if (found < 0)
                continue;
            PaveBlock& kept = ds.blocks[found];
            const Curve& oc = ds.block_curve(kept);
            for (double k : {0.25, 0.5, 0.75}) {
                const Point p = ds.block_point(piece, k);
                kept.tolerance = std::max(kept.tolerance, oc.point_at(parameter(oc, p, kept.first.t, kept.last.t)).distance(p));
            }
            for (int f : holders) {
                Face& face = ds.faces[f];
                face.sc_blocks.erase(std::remove(face.sc_blocks.begin(), face.sc_blocks.end(), static_cast<int>(s)), face.sc_blocks.end());
                ds.pcurves.erase({static_cast<int>(s), f});
                if (!face_has(face, found)) {
                    face.sc_blocks.push_back(found);
                    ds.pcurves[{found, f}] = owned(project(oc, kept.first.t, kept.last.t, ds.surface_of(face)));
                }
            }
        }
    }

    /// PutSEInOtherFaces: a section block whose end vertices both lie on a third face and that runs on it becomes an In block of that face (ForceInterfEF with non-splittable blocks)
    void put_se_in_other_faces() {
        const std::vector<int> secs = active_sections();
        if (secs.empty())
            return;
        std::vector<Box> boxes(secs.size());
        std::vector<FlatBvh::Item> items;
        items.reserve(secs.size());
        for (size_t i = 0; i < secs.size(); ++i) {
            boxes[i] = section_box(secs[i]);
            items.push_back({boxes[i].lo, boxes[i].hi, static_cast<int>(i)});
        }
        FlatBvh bvh;
        bvh.build(std::move(items));
        std::vector<int> hits;
        for (int o = 0; o < 2; ++o)
            for (int fi : act_f[o]) {
                const int fid = ds.face_offset[o] + fi;
                Face& f = ds.faces[fid];
                hits.clear();
                bvh.query_box(f.box.lo, f.box.hi, ds.fuzzy, [&](int idx) { hits.push_back(idx); });
                if (hits.empty())
                    continue;
                std::sort(hits.begin(), hits.end());
                std::vector<int> known = face_vertices(f);
                for (int b : f.sc_blocks)
                    known.insert(known.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
                for (int b : f.in_blocks)
                    known.insert(known.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
                std::sort(known.begin(), known.end());
                const Surface& s = ds.surface_of(f);
                const bool flat = s.kind() == Surface::Kind::Plane || (s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 1 && s.nurbs().degree(1) == 1);
                for (int idx : hits) {
                    const int sb = secs[idx];
                    if (!boxes[idx].overlaps(f.box, ds.fuzzy))
                        continue;
                    PaveBlock& block = ds.blocks[sb];
                    if (block.curve >= 0 && (fid == ds.curves[block.curve].face_a || fid == ds.curves[block.curve].face_b))
                        continue;
                    const int v0 = ds.real(block.first.vertex), v1 = ds.real(block.last.vertex);
                    if (v0 == v1 || !std::binary_search(known.begin(), known.end(), v0) || !std::binary_search(known.begin(), known.end(), v1) || face_has(f, sb))
                        continue;
                    const Curve& c = ds.block_curve(block);
                    const double btol = ds.block_tolerance(block), check = 2.0 * std::max(tol(v0), tol(v1)), mid = 0.5 * (block.first.t + block.last.t);
                    if (!coincident_on_face(block, c, btol, c.kind() == Curve::Kind::Nurbs, f, flat, true))
                        continue;
                    const Point p_mid = c.point_at(mid);
                    const std::vector<int> existing = face_blocks(f);
                    if (std::any_of(existing.begin(), existing.end(), [&](int eb) { return off_block(ds.blocks[eb], p_mid) <= btol + ds.block_tolerance(ds.blocks[eb]) + ds.fuzzy + check; }))
                        continue;
                    f.in_blocks.push_back(sb);
                    ds.pcurves[{sb, fid}] = owned(project(c, block.first.t, block.last.t, s));
                    for (int i = 1; i <= 11; ++i) {
                        const Point p = ds.block_point(block, i / 12.0);
                        const auto [u, v] = s.closest_parameters(p);
                        block.tolerance = std::max(block.tolerance, f.tolerance + s.point_at(u, v).distance(p));
                    }
                    grow(v0, ds.block_tolerance(block));
                    grow(v1, ds.block_tolerance(block));
                }
            }
    }

    /// CorrectToleranceOfSE: the sections of planes go back from their tangential tolerance to their own, and the vertices their edges end at to what they held before the sections were made or what their edges need now: the distance to each at its pave with its tolerance, and to where its pcurves end on the faces it was put in. A vertex others were merged into stays.
    void correct_tolerances(const std::vector<double>& held) {
        std::vector<int> ends;
        for (const PaveBlock& b : ds.blocks)
            if (b.curve >= 0 && ds.curves[b.curve].reduced < ds.curves[b.curve].tolerance)
                ends.insert(ends.end(), {ds.real(b.first.vertex), ds.real(b.last.vertex)});
        if (ends.empty())
            return;
        for (Section& c : ds.curves)
            c.tolerance = c.reduced;
        std::vector<double> need(ds.vertices.size(), confusion);
        std::copy(held.begin(), held.end(), need.begin());
        for (const Vertex& v : ds.vertices)
            if (v.sd >= 0)
                need[ds.real(v.sd)] = 1e300;
        for (const PaveBlock& b : ds.blocks)
            for (const Pave& p : {b.first, b.last})
                if (b.edge < 0 || !ds.edges[b.edge].degenerated)
                    need[ds.real(p.vertex)] = std::max(need[ds.real(p.vertex)], at(p.vertex).distance(ds.block_curve(b).point_at(p.t)) + ds.block_tolerance(b));
        for (const auto& [key, span] : ds.pcurves)
            for (bool last : {false, true}) {
                const int v = ds.real((last ? ds.blocks[key.first].last : ds.blocks[key.first].first).vertex);
                const Point uv = span.at(last ? 1.0 : 0.0);
                need[v] = std::max(need[v], at(v).distance(ds.surface_of(ds.faces[key.second]).point_at(uv[0], uv[1])));
            }
        for (int v : ends)
            ds.vertices[v].tolerance = std::min(ds.vertices[v].tolerance, need[v]);
    }

    /// UpdatePaveBlocks and RemovePaveBlocks: resolve merged vertices on pave blocks and drop non-degenerated blocks that collapsed into a micro-edge
    void update_pave_blocks() {
        std::vector<bool> dead(ds.blocks.size(), false);
        bool any = false;
        for (size_t i = 0; i < ds.blocks.size(); ++i) {
            PaveBlock& b = ds.blocks[i];
            const bool regular = b.first.vertex != b.last.vertex && !(b.edge >= 0 && ds.edges[b.edge].degenerated);
            b.first.vertex = ds.real(b.first.vertex);
            b.last.vertex = ds.real(b.last.vertex);
            if (regular && b.first.vertex == b.last.vertex && ds.micro(b)) {
                dead[i] = any = true;
                if (b.common >= 0)
                    for (int k : ds.commons[b.common].blocks)
                        dead[k] = true;
            }
        }
        if (!any)
            return;
        const auto drop = [&](std::vector<int>& list) {
            list.erase(std::remove_if(list.begin(), list.end(), [&](int k) { return dead[k]; }), list.end());
        };
        for (Edge& e : ds.edges)
            drop(e.blocks);
        for (Face& f : ds.faces) {
            drop(f.in_blocks);
            drop(f.sc_blocks);
        }
        for (CommonBlock& cb : ds.commons) {
            drop(cb.blocks);
            if (cb.blocks.size() == 1) {
                ds.blocks[cb.blocks[0]].common = -1;
                cb.blocks.clear();
            }
        }
        for (auto it = ds.pcurves.begin(); it != ds.pcurves.end();)
            it = dead[it->first.first] ? ds.pcurves.erase(it) : std::next(it);
    }

    /// ProcessDE: a degenerated edge is cut where an In or Sc block of its face arrives at its vertex, at the parameter under the end of that block's pcurve (FillPaves)
    void process_de() {
        for (int fid = 0; fid < static_cast<int>(ds.faces.size()); ++fid) {
            const Face& f = ds.faces[fid];
            for (int e : f.edges) {
                Edge& edge = ds.edges[e];
                if (!edge.degenerated || edge.blocks.size() != 1)
                    continue;
                const Span own = ds.edge_pcurve(edge, f.local, BRepOrientation::Forward, edge.t0, edge.t1);
                const Point a = own.at(0.0), z = own.at(1.0);
                const int d = std::abs(z[0] - a[0]) > std::abs(z[1] - a[1]) ? 0 : 1, v = ds.real(ds.blocks[edge.blocks[0]].first.vertex);
                const double period = f.region.period[d];
                std::vector<double> cuts;
                for (const std::vector<int>* list : {&f.in_blocks, &f.sc_blocks})
                    for (int b : *list)
                        for (bool last : {false, true}) {
                            if (ds.real((last ? ds.blocks[b].last : ds.blocks[b].first).vertex) != v)
                                continue;
                            double x = ds.pcurves.at({b, fid}).at(last ? 1.0 : 0.0)[d];
                            if (period > 0.0)
                                x -= std::floor((x - std::min(a[d], z[d])) / period) * period;
                            const double k = (x - a[d]) / (z[d] - a[d]);
                            if (k > 1e-9 && k < 1.0 - 1e-9)
                                cuts.push_back(edge.t0 + k * (edge.t1 - edge.t0));
                        }
                std::sort(cuts.begin(), cuts.end());
                const Pave end = ds.blocks[edge.blocks[0]].last;
                for (double t : cuts) {
                    if (t - ds.blocks[edge.blocks.back()].first.t <= 1e-9 * (edge.t1 - edge.t0))
                        continue;
                    ds.blocks[edge.blocks.back()].last = {v, t};
                    edge.blocks.push_back(static_cast<int>(ds.blocks.size()));
                    ds.blocks.push_back({e, -1, {v, t}, end});
                }
            }
        }
    }

    void refine_block_ranges() {
        for (size_t bi = 0; bi < ds.blocks.size(); ++bi) {
            PaveBlock& b = ds.blocks[bi];
            b.first.vertex = ds.real(b.first.vertex);
            b.last.vertex = ds.real(b.last.vertex);
            if (ds.degenerated(b) || b.first.vertex == b.last.vertex)
                continue;
            const Curve& full_c = b.edge >= 0 ? ds.edge_curve(ds.edges[b.edge]) : *ds.curves[b.curve].world;
            const auto [dom0, dom1] = full_c.domain();
            const Point pf = ds.vertices[b.first.vertex].point, pl = ds.vertices[b.last.vertex].point;
            const double df0 = full_c.point_at(std::clamp(b.first.t, dom0, dom1)).distance(pf);
            const double dl0 = full_c.point_at(std::clamp(b.last.t, dom0, dom1)).distance(pl);
            if (std::max(df0, dl0) <= 1e-5)
                continue;
            double tf = b.first.t, tl = b.last.t;
            const double lo = b.edge >= 0 ? dom0 : std::min(b.first.t, b.last.t);
            const double hi = b.edge >= 0 ? dom1 : std::max(b.first.t, b.last.t);
            if (df0 > 1e-5) {
                const double cand = parameter(full_c, pf, lo, hi);
                if (full_c.point_at(cand).distance(pf) < 0.5 * df0)
                    tf = cand;
            }
            if (dl0 > 1e-5) {
                const double cand = parameter(full_c, pl, lo, hi);
                if (full_c.point_at(cand).distance(pl) < 0.5 * dl0)
                    tl = cand;
            }
            if (b.edge >= 0) {
                const Edge& ed = ds.edges[b.edge];
                for (const auto& ef : ds.ef_vertices) {
                    if (ef[0] != b.edge)
                        continue;
                    const Face& fc = ds.faces[ef[1]];
                    const Surface& sf = ds.surface_of(fc);
                    const double lim = ed.tolerance + fc.tolerance + ds.fuzzy + 1e-6;
                    if (tf != b.first.t && ds.vertices[b.first.vertex].operand < 0 && ds.real(ef[2]) == b.first.vertex && sf.distance(full_c.point_at(b.first.t)) <= lim && sf.distance(full_c.point_at(tf)) > lim)
                        tf = b.first.t;
                    if (tl != b.last.t && ds.vertices[b.last.vertex].operand < 0 && ds.real(ef[2]) == b.last.vertex && sf.distance(full_c.point_at(b.last.t)) <= lim && sf.distance(full_c.point_at(tl)) > lim)
                        tl = b.last.t;
                }
            }
            if ((b.last.t > b.first.t) ? !(tl > tf + 1e-12) : !(tf > tl + 1e-12))
                continue;
            if (tf == b.first.t && tl == b.last.t)
                continue;
            bool faces_ok = true;
            if (b.edge >= 0) {
                const Edge& ed = ds.edges[b.edge];
                for (const Face& fc : ds.faces) {
                    if (fc.operand != ed.operand || std::find(fc.edges.begin(), fc.edges.end(), b.edge) == fc.edges.end())
                        continue;
                    const Span sp = ds.edge_pcurve(ed, fc.local, BRepOrientation::Forward, tf, tl);
                    if (!sp.curve)
                        continue;
                    const auto [pd0, pd1] = sp.curve->domain();
                    if (std::min(sp.t0, sp.t1) < pd0 - 1e-9 || std::max(sp.t0, sp.t1) > pd1 + 1e-9)
                        faces_ok = false;
                }
            }
            const double allow = std::max({ds.vertices[b.first.vertex].tolerance, ds.vertices[b.last.vertex].tolerance, ds.block_tolerance(b)}) + ds.fuzzy;
            for (const auto& [k_pc, s_pc] : ds.pcurves)
                if (k_pc.first == static_cast<int>(bi)) {
                    const Surface& sf = ds.surface_of(ds.faces[k_pc.second]);
                    if (sf.distance(full_c.point_at(tf)) > allow || sf.distance(full_c.point_at(tl)) > allow || sf.distance(full_c.point_at(0.5 * (tf + tl))) > allow)
                        faces_ok = false;
                }
            if (!faces_ok)
                continue;
            b.first.t = tf;
            b.last.t = tl;
            for (auto& [k_pc, s_pc] : ds.pcurves)
                if (k_pc.first == static_cast<int>(bi))
                    s_pc = owned(project(full_c, tf, tl, ds.surface_of(ds.faces[k_pc.second])));
        }
    }
};

}

DS fill(const BRep& a, const BRep& b, double fuzzy) {
    DS ds;
    ds.fuzzy = fuzzy;
    Filler filler{ds};
    filler.init(a, b);
    filler.perform_vv();
    filler.perform_ve();
    filler.perform_ee();
    filler.perform_vf();
    filler.perform_ef();
    filler.make_blocks();
    filler.make_commons();
    filler.make_in_blocks();
    filler.common_tolerances();
    const std::vector<double> held = filler.snapshot_tolerances();
    filler.ff_held = held;
    filler.perform_ff();
    filler.fuse_section_ends();
    filler.update_pave_blocks();
    filler.post_treat_ff();
    filler.update_pave_blocks();
    filler.force_sections();
    filler.put_se_in_other_faces();
    filler.correct_tolerances(held);
    filler.process_de();
    filler.refine_block_ranges();
    return ds;
}

}
