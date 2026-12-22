#include "bop_filler_internal.h"
#include "nurbs_implicit.h"
#include <iterator>
#include <tuple>

namespace laika_cpp::bop::detail {

void Filler::perform_ff() {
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
void Filler::join_pieces(int ia, int ib, size_t first) {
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

/// Whether a vertex lies within a section's tolerance of one of its paves, among the sections from `first` on.
bool Filler::beside_pave(size_t first, int v) const {

    for (size_t k = first; k < ds.curves.size(); ++k) {
        const Section& section = ds.curves[k];

        for (const Pave& pave : section.paves) {
            const double apart = at(pave.vertex).distance(at(v));

            if (apart <= tol(v) + section.tolerance)
                return true;
        }
    }

    return false;
}

/// The vertices both faces hold, where an edge of one crosses the other, that lie on no section of the pair and on no edge they share
std::vector<int> Filler::missed_sections(int ia, int ib, size_t first) {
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
        if (ds.vertices[v].reach > 0.0 && std::find(used.begin(), used.end(), v) == used.end() && !(on_boundary(ia, v) && on_boundary(ib, v)) && !beside_pave(first, v))
            missed.push_back(v);
    return missed;
}

/// Classify a 3D point against a same-domain target face, returning -1 when off its surface.
int Filler::same_domain_state(
    const Face& target,
    const Surface& target_surface,
    const Surface& source_surface,
    const Point& point,
    double edge_tolerance
) const {
    const std::pair<double, double> uv = target_surface.closest_parameters(point);
    const std::pair<double, double> own_uv = source_surface.closest_parameters(point);
    const double target_gap = target_surface.point_at(uv.first, uv.second).distance(point);
    const double own_gap = source_surface.point_at(own_uv.first, own_uv.second).distance(point);

    if (target_gap > own_gap + edge_tolerance + target.tolerance + ds.fuzzy)
        return -1;

    return target.region.state(Point(uv.first, uv.second, 0));
}

/// Bisect where an edge block on a same-domain surface crosses the target face boundary.
bool Filler::find_bound_crossing(
    const Face& f,
    const Surface& s,
    const Surface& own,
    const Curve& c,
    double edge_tolerance,
    const PaveBlock& block,
    Point& crossing
) const {
    const int n = 8;
    double in = 0.0;
    double out = 0.0;
    bool crossed = false;
    int previous = same_domain_state(
        f,
        s,
        own,
        c.point_at(block.first.t),
        edge_tolerance
    );

    for (int i = 1; i <= n && !crossed; ++i) {
        const double before = block.first.t + (block.last.t - block.first.t) * (i - 1) / n;
        const double t = block.first.t + (block.last.t - block.first.t) * i / n;
        const int current = same_domain_state(
            f,
            s,
            own,
            c.point_at(t),
            edge_tolerance
        );
        crossed = previous * current < 0 || (current == 0 && previous != 0);
        if (current == 0) {
            in = t;
            out = t;
        } else if (current > 0) {
            in = t;
            out = before;
        } else {
            in = before;
            out = t;
        }

        previous = current;
    }

    if (!crossed)
        return false;

    for (int k = 0; k < 50 && in != out; ++k) {
        const double m = 0.5 * (in + out);
        const int middle_state = same_domain_state(
            f,
            s,
            own,
            c.point_at(m),
            edge_tolerance
        );

        if (middle_state == 0) {
            in = m;
            out = m;
        } else if (middle_state > 0)
            in = m;
        else
            out = m;
    }

    crossing = c.point_at(0.5 * (in + out));

    return true;
}

/// Cut an edge block on a same-domain surface where it crosses the target face boundary.
void Filler::cut_at_bound(
    int target,
    int source,
    int e,
    int b
) {
    const Face& f = ds.faces[target];
    const Surface& s = ds.surface_of(f);
    const Surface& own = ds.surface_of(ds.faces[source]);
    const Curve& c = ds.curve_of(ds.edges[e]);
    const PaveBlock block = ds.blocks[b];
    Point p;

    if (!find_bound_crossing(
            f,
            s,
            own,
            c,
            ds.edges[e].tolerance,
            block,
            p
        ))
        return;

    int bound = -1;
    double nearest_off = 1e300;

    for (int fe : f.edges)
        for (int k : ds.edges[fe].blocks) {
            const double off = off_block(ds.blocks[k], p, nearest_off);

            if (off < nearest_off) {
                nearest_off = off;
                bound = k;
            }
        }

    if (bound < 0)
        return;

    const Edge& bedge = ds.edges[ds.blocks[bound].edge];
    const Point q = nearest(bedge, p);
    const std::pair<double, double> own_uv = own.closest_parameters(p);
    const std::pair<double, double> bound_uv = s.closest_parameters(q);
    const double own_gap = own.point_at(own_uv.first, own_uv.second).distance(p);
    const double bound_gap = s.point_at(bound_uv.first, bound_uv.second).distance(q);
    const double reach = own_gap + bound_gap + ds.edges[e].tolerance + bedge.tolerance
        + f.tolerance + ds.faces[source].tolerance + ds.fuzzy;

    if (p.distance(q) > 2.0 * reach)
        return;

    const Point middle = p + (q - p) * 0.5;
    const double tolerance = 0.5 * p.distance(q) + std::max(ds.edges[e].tolerance, bedge.tolerance) + ds.fuzzy;
    std::vector<int> candidates = face_vertices(f);
    const std::vector<int> own_vertices = edge_vertices(e);
    candidates.insert(candidates.end(), own_vertices.begin(), own_vertices.end());
    int v = find_vertex(candidates, middle, tolerance);

    if (v < 0)
        v = ds.add_vertex(middle, tolerance);
    else
        grow(v, std::max(at(v).distance(p), at(v).distance(q)) + ds.fuzzy);

    for (int k : {b, bound}) {
        const PaveBlock& x = ds.blocks[k];

        if (ds.real(x.first.vertex) == v || ds.real(x.last.vertex) == v)
            continue;

        if (at(v).distance(at(x.first.vertex)) <= tol(v) + tol(x.first.vertex) || at(v).distance(at(x.last.vertex)) <= tol(v) + tol(x.last.vertex))
            continue;

        split_block(k, v);
    }
}

/// Register same-domain edge blocks lying inside target face after cutting across its bounds.
void Filler::same_domain_in_blocks(int target, int source) {
    Face& f = ds.faces[target];
    const Surface& s = ds.surface_of(f);
    const Surface& own = ds.surface_of(ds.faces[source]);

    for (int e : ds.faces[source].edges) {
        if (ds.edges[e].degenerated)
            continue;

        for (size_t i = 0; i < ds.edges[e].blocks.size(); ++i) {
            const int b = ds.edges[e].blocks[i];

            if (face_has(f, b))
                continue;

            cut_at_bound(
                target,
                source,
                e,
                b
            );
            const Edge& edge = ds.edges[e];
            const PaveBlock& block = ds.blocks[b];
            const Point mid = ds.block_point(block, 0.5);

            if (same_domain_state(
                    f,
                    s,
                    own,
                    mid,
                    edge.tolerance
                ) != 1)
                continue;

            f.in_blocks.push_back(b);
            ds.pcurves[{b, target}] = owned(project(
                ds.curve_of(edge),
                block.first.t,
                block.last.t,
                s
            ));
        }
    }
}

/// Closed chains of section pieces: per piece the first piece of its chain, -1 for a piece of an open one
std::vector<int> Filler::loops(const std::vector<bop_ff::Curve>& curves) const {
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
bool Filler::loop_origin(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain, Point& origin) const {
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
bool Filler::walk_start(int ia, int ib, const std::vector<const bop_ff::Curve*>& on, Point& start) const {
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
bool Filler::crosses_seam(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain) const {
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

std::vector<int> Filler::bound_vertices(const std::vector<SectionBound>& bounds, size_t from, size_t to) {
    std::vector<int> out;
    for (size_t k = from; k < to; ++k)
        if (out.empty() || out.back() != bounds[k].pave.vertex)
            out.push_back(bounds[k].pave.vertex);
    return out;
}

std::vector<int> Filler::section_candidates(int ia, int ib, const std::vector<int>* ef, std::array<std::vector<int>, 2>& both) const {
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
double Filler::resolution(const Curve& w, double distance) {
    const auto [t0, t1] = w.domain();
    double speed = 1e-300;
    for (int k = 0; k <= 32; ++k)
        speed = std::max(speed, w.evaluate(t0 + (t1 - t0) * k / 32, 1)[1].magnitude());
    return distance / speed;
}

void Filler::put_curve_paves(PendingSection& ps, int ia, int ib, const std::vector<int>& candidates, const std::array<std::vector<int>, 2>& both,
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

Filler::PendingSection Filler::prepare_section(int ia, int ib, const bop_ff::Curve& section, const Point* origin, const std::vector<int>& candidates,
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
void Filler::filter_paves_on_curves(std::vector<PendingSection>& pending, const std::map<int, double>& before) {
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

void Filler::save_and_grow(std::map<int, double>& before, int v, double d) {
    before.emplace(ds.real(v), tol(v));
    grow(v, d);
}

bool Filler::section_leaves_vertex(const Curve& w, int v, double held) const {
    const auto [t0, t1] = w.domain();
    for (double k : {0.25, 0.5, 0.75})
        if (at(v).distance(w.point_at(t0 + k * (t1 - t0))) > held)
            return true;
    return false;
}

bool Filler::section_near_pave(const Section& c, double t) const {
    const Point p_at = c.world->point_at(t);
    for (const Pave& p : c.paves)
        if (at(p.vertex).distance(p_at) <= std::max(tol(p.vertex), extended_reach(p.vertex, c.face_a, c.face_b, 0)) + c.tolerance)
            return true;
    return false;
}

bool Filler::section_on_bound(const Section& c, double t, int side, bool widened_only) const {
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

bool Filler::section_crease(const Section& c, double s) const {
    const Point ua = c.pcurve_a->point_at(s), ub = c.pcurve_b->point_at(s);
    Vector na = ds.surface_of(ds.faces[c.face_a]).normal_at(ua[0], ua[1]), nb = ds.surface_of(ds.faces[c.face_b]).normal_at(ub[0], ub[1]);
    na.normalize_self();
    nb.normalize_self();
    return 1.0 - std::abs(na.dot(nb)) <= 5e-9;
}

bool Filler::section_inside(const Section& s, int ia, int ib, double t, double next) const {
    for (const Pave& p : s.paves)
        next = (p.t - t) * (next - t) > 0.0 && std::abs(p.t - t) < std::abs(next - t) ? p.t : next;
    const double mid = 0.5 * (t + next);
    return ds.faces[ia].region.state(s.pcurve_a->point_at(mid)) >= 0 && ds.faces[ib].region.state(s.pcurve_b->point_at(mid)) >= 0;
}

/// PutStickPavesOnCurve: an end no vertex took, where the surfaces touch and the section vanishes in a crease, takes a vertex of both faces within 4.5e-4 that no section of the pair holds
void Filler::put_stick_paves(Section& c, const std::vector<int>& candidates, std::map<int, double>& before) {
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
void Filler::put_ef_paves(PendingSection& ps, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before) {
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
void Filler::put_closing_pave(Section& c, bool closed, std::map<int, double>& before) {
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

bool Filler::bound_covered_to_pave(const Section& c, double t) const {
    const int ia = c.face_a, ib = c.face_b;
    const Point q = c.world->point_at(t);
    for (int side : {0, 1}) {
        if (!section_on_bound(c, t, side, false) || section_on_bound(c, t, 1 - side, false))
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
void Filler::cut_shared_bounds(Section& c, std::set<int>& shared_crossings) {
    const int ia = c.face_a, ib = c.face_b;
    const Curve& w = *c.world;
    const auto [t0, t1] = w.domain();
    if (section_crease(c, t0 + 0.25 * (t1 - t0)) && section_crease(c, 0.5 * (t0 + t1)) && section_crease(c, t0 + 0.75 * (t1 - t0)))
        return;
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
        const double step = std::min(0.05 * (t1 - t0), std::max(20.0 * resolution(w, reach), 2.0 * (t1 - t0) / std::max(1, sn->cv_count())));
        for (const auto& [t, s] : hits) {
            const Point q = w.point_at(t), r = oc.point_at(s);
            Vector u = w.tangent_at(t), sec = w.point_at(std::min(t1, t + step)) - w.point_at(std::max(t0, t - step)), z = oc.tangent_at(s);
            if (q.distance(r) > reach || !u.normalize_self() || !sec.normalize_self() || !z.normalize_self()
                || u.cross(z).magnitude() <= 0.05 || sec.cross(z).magnitude() <= 0.05 || section_near_pave(c, t)
                || q.distance(w.point_at(t0)) <= reach || q.distance(w.point_at(t1)) <= reach
                || r.distance(at(old.first.vertex)) <= tol(old.first.vertex) + reach || r.distance(at(old.last.vertex)) <= tol(old.last.vertex) + reach)
                continue;
            const int v = ds.add_vertex(q, c.tolerance);
            shared_crossings.insert(v);
            c.paves.push_back({v, t});
        }
    }
}

/// PutBoundPaveOnCurve: emit bound vertices at valid open ends and at the closed-loop origin
void Filler::put_bound_paves(PendingSection& ps, bool closed, std::vector<SectionBound>& bounds) {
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
void Filler::end_section(PendingSection& ps, const std::vector<int>& candidates, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before, std::vector<SectionBound>& bounds) {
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
PaveBlock Filler::section_piece(size_t curve, size_t i) const {
    const std::vector<Pave>& paves = ds.curves[curve].paves;
    return {-1, static_cast<int>(curve), {ds.real(paves[i].vertex), paves[i].t}, {ds.real(paves[i + 1].vertex), paves[i + 1].t}};
}

/// BRepLib::FindValidRange: whether a curve span lies inside the tolerance spheres of its end vertices and is no edge
bool Filler::span_covered(const Curve& w, double held, double t1, int v1, double t2, int v2) const {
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

bool Filler::covered(const PaveBlock& piece) const {
    return span_covered(ds.block_curve(piece), ds.curves[piece.curve].tolerance, piece.first.t, piece.first.vertex, piece.last.t, piece.last.vertex);
}

/// Whether the faces of a section are one between two places, as far as it can tell: there it may run anywhere
bool Filler::one(const Section& c, const Point& p, const Point& q) const {
    bool met = p.distance(q) <= 1e-3;
    for (double k : {0.25, 0.5, 0.75})
        for (int f : {c.face_a, c.face_b})
            met = met && ds.surface_of(ds.faces[f]).distance(p + (q - p) * k) <= c.tolerance + ds.fuzzy;
    return met;
}

/// IsValidBlockForFaces
bool Filler::in_faces(const PaveBlock& piece) const {
    const Section& c = ds.curves[piece.curve];
    const double mid = 0.5 * (piece.first.t + piece.last.t);
    return ds.faces[c.face_a].region.state(c.pcurve_a->point_at(mid)) >= 0 && ds.faces[c.face_b].region.state(c.pcurve_b->point_at(mid)) >= 0;
}

/// IsExistingPaveBlock: the block of either face a piece of a section lies on, ends and middle (the closest when several reach), or -1; with `bounds` only one that ends with the piece, unless both faces hold it
int Filler::existing_block(const PaveBlock& block, bool bounds) const {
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
            const double limit = std::max({std::max(reach, fat) * (in_both ? 2.0 : 1.0), same_ends || strip ? 1e-3 : 0.0, in_both ? held : 0.0});
            const double off = off_block(old, mid, limit);
            if (off > limit)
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
                    NurbsCurve piece;
                    if (!curve_intersection::trimmed_piece(oc.nurbs(), lo, hi, piece))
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
void Filler::new_ends(size_t curve, std::set<int>& ends) const {
    for (size_t i = 0; i + 1 < ds.curves[curve].paves.size(); ++i)
        if (const PaveBlock piece = section_piece(curve, i); !covered(piece) && in_faces(piece) && existing_block(piece, false) < 0)
            ends.insert({piece.first.vertex, piece.last.vertex});
}

/// ProcessExistingPaveBlocks: a vertex made at the end of a section (PutBoundPaveOnCurve) cuts the edge block of either face it lies on where a new edge ends at it, and is no vertex of the result where none does
void Filler::cut_blocks(int ia, int ib, const std::set<int>& ends, const std::vector<SectionBound>& bounds) {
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
                cut_stretches.push_back({
                    old.edge,
                    ia + ib - f,
                    old.first.t,
                    old.last.t
                });
                split_block(b, v);
                ds.vertices[v].joint = false;
            }
    }
}

/// Whether a block runs in both faces of a section within its tolerance (IntTools_EdgeFace::IsCoincident)
bool Filler::runs_in_faces(int b, const Section& c) const {
    const PaveBlock& block = ds.blocks[b];
    for (int f : {c.face_a, c.face_b})
        if (!face_has(ds.faces[f], b)
            && !coincident_on_face(
                block,
                ds.block_curve(block),
                c.tolerance,
                ds.faces[f],
                flat(ds.surface_of(ds.faces[f])),
                false
            ))
            return false;

    return true;
}

/// MakeBlocks: the pieces of a section that are edges, each an existing one or a new one
void Filler::block_section(const PendingSection& ps, std::map<int, double>& before, const std::set<int>& ends, const std::vector<SectionBound>& bounds) {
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
        if (existing < 0 && (made(block.first.vertex) || made(block.last.vertex))) {
            const int whole = existing_block(block, false);

            if (whole >= 0 && runs_in_faces(whole, c))
                existing = whole;
        }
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

void Filler::make_sections(int ia, int ib, std::vector<bop_ff::Curve>& curves, const std::vector<const Point*>& origins, const std::vector<int>* ef, bool allow_put_ef) {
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

std::vector<int> Filler::active_sections() const {
    std::vector<int> secs;
    for (const Face& f : ds.faces)
        for (int b : f.sc_blocks)
            if (b >= 0 && b < static_cast<int>(ds.blocks.size()) && ds.blocks[b].curve >= 0)
                secs.push_back(b);
    std::sort(secs.begin(), secs.end());
    secs.erase(std::unique(secs.begin(), secs.end()), secs.end());
    return secs;
}

Box Filler::section_box(int s) const {
    const PaveBlock& b = ds.blocks[s];
    return curve_box(ds.block_curve(b), b.first.t, b.last.t, ds.block_tolerance(b));
}

int Filler::split_section_block(int s, int v, double t) {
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
void Filler::fuse_section_ends() {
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

void Filler::apply_section_cuts(std::map<int, std::vector<std::pair<double, int>>>& cuts) {
    for (auto& [s, list] : cuts) {
        std::sort(list.begin(), list.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        int cur = s;
        for (const auto& [t, v] : list)
            if (const int next = split_section_block(cur, v, t); next >= 0)
                cur = next;
    }
}

void Filler::intersect_section_blocks() {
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

void Filler::split_section_t_junctions() {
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

void Filler::unify_coincident_sections() {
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
void Filler::post_treat_ff() {
    if (active_sections().size() < 2)
        return;
    intersect_section_blocks();
    split_section_t_junctions();
    unify_coincident_sections();
}

/// ProcessExistingPaveBlocks: whether an edge block belongs to each face, or lies on it within a section's tolerance and its own.
bool Filler::lies_on_all(int b, const std::vector<int>& faces, double tolerance) const {

    const PaveBlock& block = ds.blocks[b];
    const double reach = tolerance + ds.block_tolerance(block) + ds.fuzzy;

    for (int f : faces) {
        const Face& face = ds.faces[f];

        if (face_has(face, b))
            continue;

        for (double k : {0.25, 0.5, 0.75}) {
            const Point p = ds.block_point(block, k);

            if (ds.surface_of(face).distance(p) > reach)
                return false;
        }
    }

    return true;
}

/// ForceInterfEE as PostTreatFF runs it on the section edges: a section piece and a block of one of its faces between the same two vertices that run alike in the middle are one edge when they lie within their tolerances and their slack; the block stands for the piece and takes the distance as its tolerance
void Filler::force_sections() {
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
                if (found >= 0 || old.edge < 0 || ds.edges[old.edge].degenerated || key(old) != key(piece) || !lies_on_all(b, holders, c.tolerance))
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

/// CorrectToleranceOfSE: the sections of planes go back from their tangential tolerance to their own, and the vertices their edges end at to what they held before the sections were made or what their edges need now: the distance to each at its pave with its tolerance, and to where its pcurves end on the faces it was put in. A vertex others were merged into stays.
void Filler::correct_tolerances(const std::vector<double>& held) {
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

}
