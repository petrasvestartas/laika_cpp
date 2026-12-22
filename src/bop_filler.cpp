#include "bop_filler_internal.h"
#include "intersection_analytic.h"
#include <iterator>
#include <tuple>

namespace laika_cpp::bop::detail {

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
        return cut.nurbs().bare();
    }
    const NurbsSurface& s = form.nurbs();
    NurbsSurface result = s.bare();
    for (int d = 0; d < 2; ++d) {
        const auto [lo, hi] = s.domain(d);
        const double pad = 0.02 * (region.hi[d] - region.lo[d]) + 1e-9 * (hi - lo);
        const double a = std::max(lo, region.lo[d] - pad), b = std::min(hi, region.hi[d] + pad);
        if (region.loops.empty() || region.lo[d] < lo - pad || region.hi[d] > hi + pad || b - a >= (1 - 1e-9) * (hi - lo) || b <= a)
            continue;
        if (NurbsSurface cut; result.trimmed_bare(d, {a, b}, cut))
            result = std::move(cut);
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


/// PerformEE: the vertex of a common part of two edges where they come nearest, unless it holds one that both have already
template <class Holds> void Filler::ee_vertex(int ea, int eb, double ta, double tb, double reach, const Holds& holds) {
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

std::vector<double> Filler::snapshot_tolerances() const {
    std::vector<double> out(ds.vertices.size());
    for (size_t i = 0; i < ds.vertices.size(); ++i)
        out[i] = ds.vertices[i].tolerance;
    return out;
}

double Filler::held_tol(const std::vector<double>& held, int v, double fallback) const {
    const int rv = ds.real(v);
    return static_cast<size_t>(rv) < held.size() ? held[rv] : fallback;
}

double Filler::held_tol(const std::map<int, double>& before, int v) const {
    const auto it = before.find(ds.real(v));
    return it != before.end() ? it->second : tol(v);
}

bool Filler::extent_matches(const Extent& r, int rv, int ia, int ib, int mode) const {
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

bool Filler::extent_covers(int v, int ia, int ib, int mode, const Point& q, double ctol, double current_tol) const {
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

double Filler::extended_reach(int v, int ia, int ib, int mode) const {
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
const Curve& Filler::form(int e) {
    const Curve& c = ds.curve_of(ds.edges[e]);
    if (c.kind() != Curve::Kind::Nurbs)
        return c;
    const auto found = edge_forms.find(e);
    return found != edge_forms.end() ? found->second : edge_forms[e] = Curve::recognized(c.nurbs());
}

/// The plane, cylinder, cone, sphere or torus a face's surface is to rounding
const Surface& Filler::form(const Face& f, int id) {
    if (ds.surface_of(f).kind() != Surface::Kind::Nurbs)
        return ds.surface_of(f);
    const auto found = face_forms.find(id);
    if (found != face_forms.end())
        return found->second;
    const NurbsSurface& s = ds.surface_of(f).nurbs();
    const Box box = surface_box(s, 0.0);
    return face_forms[id] = Surface::recognized(s, 1e-10 * Point(box.lo[0], box.lo[1], box.lo[2]).distance(Point(box.hi[0], box.hi[1], box.hi[2])));
}

/// How far an edge's curve runs from a face it bounds: the edge tolerance of BRepLib::SameParameter, which loose files do not carry
double Filler::deviation(const BRep& brep, const BRepRef& use, int face) {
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

void Filler::init(const BRep& a, const BRep& b) {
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
std::vector<int> Filler::real_vertices(int o) const {
    std::vector<int> result;
    for (int v : act_v[o])
        result.push_back(ds.real(v));
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

bool Filler::has_pave(int e, int v) const {
    for (const Pave& p : ds.edges[e].paves)
        if (ds.real(p.vertex) == ds.real(v))
            return true;
    return false;
}

void Filler::add_pave(int e, int v, double t) {
    if (!has_pave(e, v))
        ds.edges[e].paves.push_back({v, std::clamp(t, ds.edges[e].t0, ds.edges[e].t1)});
}

void Filler::grow(int v, double tolerance) {
    Vertex& vertex = ds.vertices[ds.real(v)];
    vertex.tolerance = std::max(vertex.tolerance, tolerance);
}

/// The vertex among the candidates whose ball, grown by the tolerance, holds the point
int Filler::find_vertex(const std::vector<int>& candidates, const Point& p, double tolerance) const {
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

std::vector<int> Filler::edge_vertices(int e) const {
    std::vector<int> result;
    for (const Pave& p : ds.edges[e].paves)
        result.push_back(ds.real(p.vertex));
    return result;
}

/// The parameter step over which a crossing leaves the tolerance and a common part does not
double Filler::probe(const Curve& c, const Edge& edge, double tolerance) {
    const double length = c.point_at(edge.t0).distance(c.point_at(edge.t1)) + c.point_at(edge.t0).distance(c.point_at(0.5 * (edge.t0 + edge.t1)));
    return (edge.t1 - edge.t0) * std::max(1e-2, 4.0 * tolerance / std::max(length, 1e-300));
}

/// How far an edge runs, closed or not: its ends by way of its middle
double Filler::extent(const Curve& c, const Edge& edge) {
    const Point mid = c.point_at(0.5 * (edge.t0 + edge.t1));
    return c.point_at(edge.t0).distance(mid) + mid.distance(c.point_at(edge.t1));
}

/// An edge's ends and the knots of its curve between them
std::vector<double> Filler::spans(const Curve& c, const Edge& edge) {
    std::vector<double> stops{edge.t0};
    if (c.kind() == Curve::Kind::Nurbs)
        for (double t : c.nurbs().get_span_vector())
            if (t > edge.t0 && t < edge.t1)
                stops.push_back(t);
    stops.push_back(edge.t1);
    return stops;
}

/// Whether a knot parts two parameters; one they run along does not
bool Filler::parted(const std::vector<double>& knots, double a, double b) {
    return std::any_of(knots.begin(), knots.end(), [&](double k) { return std::min(a, b) < k && k < std::max(a, b) && std::min(std::abs(k - a), std::abs(k - b)) > 1e-6 * (knots.back() - knots.front()); });
}

/// How far a point of an edge is off a surface. Between one tolerance and a hundred, what the edge is off its own faces there does not count: one that was fitted to them weaves about a surface they lie on.
double Filler::off_face(int e, const Surface& s, const Point& q, double tolerance) const {
    const double d = s.closest_point(q).distance(q);
    double own = 0.0;
    if (d > tolerance && d <= 100.0 * tolerance)
        for (const Face& g : ds.faces)
            if (std::find(g.edges.begin(), g.edges.end(), e) != g.edges.end())
                own = std::max(own, ds.surface_of(g).closest_point(q).distance(q));
    return d - own;
}

/// How far a vertex at t stands for its edge (ExtendedTolerance): to the farther end of its common part
double Filler::reach_of(const Curve& c, double t, const std::array<double, 2>& part) {
    return std::max(c.point_at(t).distance(c.point_at(part[0])), c.point_at(t).distance(c.point_at(part[1])));
}

void Filler::perform_vv() {
    fuse(act_v[0], act_v[1], ds.fuzzy, [](int, int) { return true; });
}

void Filler::perform_ve() {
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
std::vector<Pave> Filler::ordered(const Edge& e) {
    std::vector<Pave> paves(e.paves.begin() + 2, e.paves.end());
    std::sort(paves.begin(), paves.end(), [](const Pave& x, const Pave& y) { return x.t < y.t; });
    paves.insert(paves.begin(), e.paves[0]);
    paves.push_back(e.paves[1]);
    return paves;
}

/// IntTools_EdgeEdge::IsCoincident: more than half of 24 points of a block are on another, none a hundred times as far
bool Filler::mostly_on(const PaveBlock& a, const PaveBlock& b, double tolerance) const {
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
bool Filler::held(int e, int g, double t) const {
    const auto found = lying.find({e, g});
    return found != lying.end() && std::any_of(found->second.begin(), found->second.end(), [&](const std::array<double, 2>& part) { return t > part[0] && t < part[1]; });
}

/// Parts of an edge in order, those that touch as one
std::vector<std::array<double, 2>> Filler::merged(std::vector<std::array<double, 2>> parts) {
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
bool Filler::line_on_line(int ea, int eb, double tolerance) {
    const Edge &a = ds.edges[ea], &b = ds.edges[eb];
    const Curve &ca = ds.curve_of(a), &cb = ds.curve_of(b);
    const Point o2 = cb.point_at(0.5 * (b.t0 + b.t1)), p1 = ca.point_at(a.t0), p2 = ca.point_at(a.t1);
    const Vector d2 = form(eb).x().normalized();
    return (p1 - o2).cross(d2).magnitude() <= tolerance && (p2 - o2).cross(d2).magnitude() <= tolerance;
}

/// The part of edge ea that runs within the tolerance of edge eb, where that is a quarter of it or more (the coincidence IntTools_EdgeEdge looks for before any crossing)
bool Filler::coincident_part(int ea, int eb, double tolerance, std::array<double, 2>& part) {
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
void Filler::carry_on(int ex, int ey, double tolerance, std::array<double, 2>& part) {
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

void Filler::perform_ee() {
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

/// IntTools_EdgeEdge::FindSolutions, for two edges that run a hair beside each other, where the exact search finds no end: every stretch of a within the tolerance of b. Between two places there is none where the way from edge to edge, drawn straight from place to place, passes farther off than it bends. False where b cannot be followed.
bool Filler::follow(const Edge& a, const Edge& b, double tolerance, std::vector<Stretch>& stretches) const {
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
    const auto off = [&](double t) {
        return place(t).off.magnitude();
    };
    std::vector<std::array<size_t, 2>> runs;

    for (size_t k = 0; k < seen.size(); ++k)
        if (seen[k].off.magnitude() <= tolerance) {
            if (!runs.empty() && (runs.back()[1] + 1 == k || seen[runs.back()[1]].p.distance(seen[k].p) <= 20.0 * tolerance))
                runs.back()[1] = k;
            else
                runs.push_back({k, k});
        }

    for (const std::array<size_t, 2>& run : runs) {
        const size_t first = run[0];
        const size_t last = run[1];
        const double from = seen[first > 0 ? first - 1 : 0].t;
        const double to = seen[std::min(last + 1, seen.size() - 1)].t;
        double best = seen[first].t;
        std::vector<double> met;

        for (int i = 0; i < 10; ++i) {
            double lo = from + (to - from) * i / 10;
            double hi = from + (to - from) * (i + 1) / 10;

            for (int k = 0; k < 40; ++k) {
                const double m1 = lo + (hi - lo) / 3;
                const double m2 = hi - (hi - lo) / 3;

                if (off(m1) < off(m2))
                    hi = m2;
                else
                    lo = m1;
            }

            const double t = 0.5 * (lo + hi);
            const double d = off(t);

            if (d < off(best))
                best = t;

            if (d < 1e-4 * tolerance)
                met.push_back(t);
        }

        if (met.size() > 1)
            best = 0.5 * (met.front() + met.back());

        stretches.push_back({best, place(best).s, {seen[first].t, seen[last].t}});
    }

    return left > 0;
}

bool Filler::analytic_ee(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant) {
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
bool Filler::circles(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant) {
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

int Filler::curve_type_rank(Curve::Kind k) {
    return k == Curve::Kind::Line ? 0 : (k == Curve::Kind::Parabola || k == Curve::Kind::Hyperbola) ? 1 : (k == Curve::Kind::Circle || k == Curve::Kind::Ellipse) ? 2 : 3;
}

double Filler::curve_deflection(const Curve& c, double t0, double t1) {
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
double Filler::ee_box_reach(const Edge& a, const Curve& ca, double ta, const Edge& b, const Curve& cb, double tb, const Point& p0, double reach0) const {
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
    // ExtendedTolerance: the vertex stands for the crossing on both edges, as far as its common part runs along either.
    const auto along = [&](const Curve& c, const Edge& e, const std::array<double, 2>& r) { return std::min(std::max(p0.distance(c.point_at(r[0])), p0.distance(c.point_at(r[1]))), extent(c, e)); };
    return std::max(along(ca, a, swap ? t2 : t1), along(cb, b, swap ? t1 : t2));
}

void Filler::ee_point(int ea, int eb, double ta, double tb) {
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
            reach = std::max(reach_of(ca, ta, part), reach_of(cb, tb, common_part(cb, b, tb, tolerance, [&](const Point& q) { return nearest(a, q).distance(q); })));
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

/// IntTools_EdgeEdge within the tolerance: local minima of the distance between two edges that come within it away from a common part, or in a part they share that is not all of the edge, the nearest first (MergeSolutions, FindBestSolution)
void Filler::tolerant_ee(int ea, int eb, double tolerance, const std::array<double, 2>* shared) {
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

/// Sort the paves of every edge, merge paves whose vertices touch, and cut the edge into pave blocks
void Filler::make_blocks() {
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

bool Filler::coincide(const PaveBlock& a, const PaveBlock& b, double tolerance) const {
    if (key(a) != key(b))
        return false;
    for (double s : {0.25, 0.5, 0.75})
        if (!on_block(b, ds.block_point(a, s), tolerance) || !on_block(a, ds.block_point(b, s), tolerance))
            return false;
    return true;
}

void Filler::join(int a, int b) {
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
bool Filler::alike(const PaveBlock& a, const PaveBlock& b, double s) const {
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
double Filler::slack(const PaveBlock& a, const PaveBlock& b) const {
    return alike(a, b, 0.0) && alike(a, b) && alike(a, b, 1.0) ? 2.0 * std::max(tol(a.first.vertex), tol(a.last.vertex)) : 0.0;
}

/// Common blocks of edges lying on each other (the EE common parts of PerformEE, and ForceInterfEE: blocks between the same two vertices, within their slack more; two edges of one operand only between vertices the interferences made)
void Filler::make_commons() {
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

/// ComputeToleranceOfCB as MakeSplitEdges gives it to the split edge and its end vertices (UpdateEdgeTolerance): the image of a common block reaches the other blocks at their tolerances and the faces it lies in at theirs, at eleven points along it
void Filler::common_tolerances() {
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
void Filler::split_block(int b, int v) {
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

/// UpdatePaveBlocks and RemovePaveBlocks: resolve merged vertices on pave blocks and drop non-degenerated blocks that collapsed into a micro-edge
void Filler::update_pave_blocks() {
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
void Filler::process_de() {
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

void Filler::refine_block_ranges() {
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

}

namespace laika_cpp::bop {

DS fill(const BRep& a, const BRep& b, double fuzzy) {
    DS ds;
    ds.fuzzy = fuzzy;
    detail::Filler filler{ds};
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
    filler.put_cut_blocks_in_faces();
    filler.put_se_in_other_faces();
    filler.correct_tolerances(held);
    filler.process_de();
    filler.refine_block_ranges();
    return ds;
}

}
