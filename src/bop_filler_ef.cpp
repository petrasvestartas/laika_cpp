#include "bop_filler_internal.h"
#include "intersection_analytic.h"

namespace laika_cpp::bop::detail {

/// IntTools_EdgeFace within the tolerance: runs of an edge lying on the face and isolated touches the exact intersection does not see
template <class Held> void Filler::tolerant_ef(int e, int fid, double tolerance, const curve_surface_intersection::Result& exact, const Held& held) {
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
        ef_point(e, fid, spot, uv, tolerance);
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
                ef_point(e, fid, 0.5 * (lo + hi), uv, tolerance);
            }
        } else if (!covered(t[i]))
            touch(i > 0 ? t[i - 1] : t[i], i < n ? t[i + 1] : t[i], false);
        i = j + 1;
    }
}

/// IntTools_BeanFaceIntersector::ComputeAroundExactIntersection: where an edge held more loosely than LOOSE crosses a face more than once within one tolerance common part, each shallow crossing is met within APART alone, so that no two become one.
static constexpr double APART = 3e-7, LOOSE = 1e-6;

static intersection_analytic::Result crossings(const Curve& curve, const Surface& surface, double tolerance) {
    const intersection_analytic::Result wide = intersection_analytic::curve_surface(curve, surface, tolerance);
    if (tolerance <= LOOSE || std::none_of(wide.points.begin(), wide.points.end(), [](const intersection_analytic::Hit& hit) { return hit.tangent; }))
        return wide;
    const intersection_analytic::Result exact = intersection_analytic::curve_surface(curve, surface, APART);
    return exact.points.size() > wide.points.size() ? exact : wide;
}

/// IntAna_IntConicQuad for an edge and a face that have forms: the clean crossings of the edge's range with the whole surface. False where there is no closed form, where the edge touches the surface or meets it at a shallow angle, or comes within the tolerance of it without crossing: those are the tolerant intersection's.
bool Filler::closed_form_ef(int e, int fid, double tolerance, curve_surface_intersection::Result& r, bool& need_tolerant) {
    need_tolerant = false;
    const Edge& edge = ds.edges[e];
    const Curve& curve = form(e);
    const Surface& surface = form(ds.faces[fid], fid);
    if (curve.kind() == Curve::Kind::Nurbs || surface.kind() == Surface::Kind::Nurbs)
        return false;
    const intersection_analytic::Result exact = crossings(curve, surface, tolerance);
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

void Filler::perform_vf() {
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

int Filler::vertex_at(int e, const Face& f, const Point& p, double tolerance) {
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
std::vector<std::array<double, 2>> Filler::on_parts(int e, int fid, double tolerance) const {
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
bool Filler::follow(const Edge& edge, const Surface& s, double tolerance, std::vector<curve_surface_intersection::Hit>& hits) const {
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

void Filler::perform_ef() {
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
                const auto on_face = [&](const curve_surface_intersection::Hit& hit) { return f.region.state(Point(hit.u, hit.v, 0)) >= 0; };
                const bool many = tolerance > LOOSE && std::count_if(r.points.begin(), r.points.end(), on_face) > 1;
                const auto nearness = [&](double t) {
                    if (!many)
                        return tolerance;
                    const std::array<double, 2> wide = common_part(c, edge, t, tolerance, [&](const Point& q) { return s.closest_point(q).distance(q); });
                    const double eps = 1e-9 * (edge.t1 - edge.t0);
                    return std::count_if(r.points.begin(), r.points.end(), [&](const curve_surface_intersection::Hit& h) { return on_face(h) && h.t >= wide[0] - eps && h.t <= wide[1] + eps; }) > 1 ? APART : tolerance;
                };
                for (size_t pass = 0; pass < (rises.empty() ? 1 : 2); ++pass)
                    for (const curve_surface_intersection::Hit& hit : r.points)
                        if (!on_edge(hit.t) && (std::none_of(parts.begin(), parts.end(), holds(hit.t)) || std::any_of(rises.begin(), rises.end(), holds(hit.t))))
                            ef_point(e, fid, hit.t, Point(hit.u, hit.v, 0), nearness(hit.t));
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
                if (!searched || cut || ef_need_tolerant || tolerance > LOOSE || (on < 5 && !exact && form(e).kind() != Curve::Kind::Nurbs && form(f, fid).kind() != Surface::Kind::Nurbs))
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

void Filler::treat_ef_vertices() {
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

void Filler::ef_point(int e, int fid, double t, Point uv, double nearness) {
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
        part = common_part(c, pb, t, nearness, gap);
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
    const bool flat = Filler::flat(s);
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

/// IntTools_EdgeFace::IsCoincident as PerformEF / ForceInterfEF / PutSEInOtherFaces evaluate a block between two face vertices
bool Filler::coincident_on_face(const PaveBlock& block, const Curve& c, double btol, const Face& f, bool flat, bool strict_interior) const {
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
    const double criterion = c.kind() == Curve::Kind::Nurbs ? (te > 100.0 * tf || tf > 100.0 * te ? std::max(te, tf) : 1.5 * te + tf) : te + tf;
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
void Filler::make_in_blocks() {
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
            const bool flat = Filler::flat(s);
            for (int e : hits) {
                const Edge& edge = ds.edges[e];
                if (edge.degenerated || !edge.box.overlaps(f.box, ds.fuzzy))
                    continue;
                const Curve& c = ds.curve_of(edge);
                for (int b : edge.blocks) {
                    const PaveBlock& block = ds.blocks[b];
                    if (!std::binary_search(known.begin(), known.end(), block.first.vertex) || !std::binary_search(known.begin(), known.end(), block.last.vertex) || face_has(f, b))
                        continue;
                    if (!coincident_on_face(block, c, edge.tolerance, f, flat, false))
                        continue;
                    f.in_blocks.push_back(b);
                    ds.pcurves[{b, fid}] = owned(project(c, block.first.t, block.last.t, s));
                }
            }
        }
}

/// Whether a block lies on a face from end to end, and somewhere inside its boundary.
bool Filler::runs_inside(const PaveBlock& block, const Face& face) const {

    const int samples = 24;
    const Surface& surface = ds.surface_of(face);
    const double tolerance = ds.edges[block.edge].tolerance + face.tolerance + ds.fuzzy;
    bool inside = false;

    for (int i = 0; i < samples; ++i) {
        const Point p = ds.block_point(block, (i + 0.5) / samples);
        const std::pair<double, double> uv = surface.closest_parameters(p);
        const Point foot = surface.point_at(uv.first, uv.second);
        const int state = face.region.state(Point(uv.first, uv.second, 0));

        if (state < 0 || foot.distance(p) > tolerance)
            return false;

        inside = inside || state == 1;
    }

    return inside;
}

/// UpdateExistingPaveBlocks: a piece a section cut off an edge is an In block of the section's other face where it lies on it.
void Filler::put_cut_blocks_in_faces() {

    for (const CutStretch& cut : cut_stretches) {
        const Edge& edge = ds.edges[cut.edge];
        Face& face = ds.faces[cut.face];

        for (int b : edge.blocks) {
            const PaveBlock& block = ds.blocks[b];
            const bool within = block.first.t >= cut.t0 && block.last.t <= cut.t1;

            if (!within || face_has(face, b) || !runs_inside(block, face))
                continue;

            const Curve pcurve = project(
                ds.curve_of(edge),
                block.first.t,
                block.last.t,
                ds.surface_of(face)
            );
            face.in_blocks.push_back(b);
            ds.pcurves[{b, cut.face}] = owned(pcurve);
        }
    }
}

/// PutSEInOtherFaces: a section block whose end vertices both lie on a third face and that runs on it becomes an In block of that face (ForceInterfEF with non-splittable blocks)
void Filler::put_se_in_other_faces() {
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
            const bool flat = Filler::flat(s);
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
                if (!coincident_on_face(block, c, btol, f, flat, true))
                    continue;
                const Point p_mid = c.point_at(mid);
                const std::vector<int> existing = face_blocks(f);
                if (std::any_of(existing.begin(), existing.end(), [&](int eb) {
                        const double lim = btol + ds.block_tolerance(ds.blocks[eb]) + ds.fuzzy + check;
                        return off_block(ds.blocks[eb], p_mid, lim) <= lim;
                    }))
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

}
