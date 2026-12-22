#include "brep_draft.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_tweak.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>

namespace laika_cpp::brep_draft {
namespace {

using brep_edge_frame::require;

struct Bound {
    Vector n;
    Point o;
    double side(const Point& q) const { return n.dot(q - o); }
};

bool same_bound(const Bound& a, const Bound& b, double tol) {
    return a.n.dot(b.n) > 1.0 - 1e-11 && std::abs(a.n.dot(a.o - b.o)) <= 10.0 * tol;
}

Vector perp_unit(const Vector& n) {
    const Vector ref = std::abs(n[0]) <= std::abs(n[1]) && std::abs(n[0]) <= std::abs(n[2]) ? Vector(1, 0, 0) : (std::abs(n[1]) <= std::abs(n[2]) ? Vector(0, 1, 0) : Vector(0, 0, 1));
    return (ref - n * ref.dot(n)).normalized();
}

bool clip_convex_polyhedron(const std::vector<Bound>& bounds, const Point& centre, double reach, const std::vector<int>& must_keep, double tol, BRep& out) {
    std::vector<Bound> uniq;
    std::vector<int> rep(bounds.size(), -1);
    for (size_t i = 0; i < bounds.size(); ++i) {
        for (size_t j = 0; j < uniq.size(); ++j)
            if (same_bound(bounds[i], uniq[j], tol)) {
                rep[i] = int(j);
                break;
            }
        if (rep[i] < 0) {
            rep[i] = int(uniq.size());
            uniq.push_back(bounds[i]);
        }
    }
    std::vector<bool> has_poly(uniq.size(), false);
    std::vector<BRep> sheets;
    for (size_t i = 0; i < uniq.size(); ++i) {
        const Bound& h = uniq[i];
        const Vector ux = perp_unit(h.n), uy = h.n.cross(ux);
        const Point o = centre - h.n * h.side(centre);
        std::vector<Point> ring = {
            o - ux * reach - uy * reach,
            o + ux * reach - uy * reach,
            o + ux * reach + uy * reach,
            o - ux * reach + uy * reach
        };
        for (size_t j = 0; j < uniq.size() && !ring.empty(); ++j) {
            if (j == i)
                continue;
            const Bound& g = uniq[j];
            if (h.n.dot(g.n) > 1.0 - 1e-11) {
                if (g.n.dot(h.o - g.o) > 10.0 * tol)
                    ring.clear();
                continue;
            }
            std::vector<Point> kept;
            kept.reserve(ring.size() + 1);
            for (size_t m = 0; m < ring.size(); ++m) {
                const Point &a = ring[m], &b = ring[(m + 1) % ring.size()];
                const double ha = g.side(a), hb = g.side(b);
                if (ha <= 0.0)
                    kept.push_back(a);
                if ((ha < 0.0 && hb > 0.0) || (ha > 0.0 && hb < 0.0))
                    kept.push_back(a + (b - a) * (ha / (ha - hb)));
            }
            ring = std::move(kept);
        }
        std::vector<Point> clean;
        for (const Point& q : ring)
            if (clean.empty() || clean.back().distance(q) > 10.0 * tol)
                clean.push_back(q);
        if (clean.size() >= 3 && clean.front().distance(clean.back()) <= 10.0 * tol)
            clean.pop_back();
        if (clean.size() < 3)
            continue;
        Vector area_vec(0, 0, 0);
        for (size_t m = 1; m + 1 < clean.size(); ++m)
            area_vec += (clean[m] - clean[0]).cross(clean[m + 1] - clean[0]);
        if (0.5 * area_vec.magnitude() <= 100.0 * tol * tol)
            continue;
        has_poly[i] = true;
        sheets.push_back(brep_sweep::face(brep_sweep::polygon(clean), {}, tol));
    }
    if (sheets.size() < 4)
        return false;
    for (int idx : must_keep)
        if (!has_poly[rep[idx]])
            return false;
    try {
        out = brep_sew::solid(sheets, tol);
        return out.is_solid() && brep_check::check(out).valid();
    } catch (const std::exception&) {
        return false;
    }
}

struct P2 {
    double x = 0.0, y = 0.0;
};
P2 sub2(P2 a, P2 b) { return {a.x - b.x, a.y - b.y}; }
double cross2(P2 a, P2 b) { return a.x * b.y - a.y * b.x; }
double dot2(P2 a, P2 b) { return a.x * b.x + a.y * b.y; }
double len2(P2 a) { return std::hypot(a.x, a.y); }

struct Poly2D {
    std::vector<P2> pts;
    std::vector<Bound> bounds;
};

Poly2D simplify_poly(const Poly2D& in, double tol) {
    Poly2D q;
    const size_t n = in.pts.size();
    for (size_t i = 0; i < n; ++i) {
        if (len2(sub2(in.pts[(i + 1) % n], in.pts[i])) > 10.0 * tol) {
            q.pts.push_back(in.pts[i]);
            q.bounds.push_back(in.bounds[i]);
        }
    }
    bool changed = true;
    while (changed && q.pts.size() >= 3) {
        changed = false;
        const size_t m = q.pts.size();
        for (size_t i = 0; i < m; ++i) {
            const size_t prev = (i + m - 1) % m, next = (i + 1) % m;
            const P2 e0 = sub2(q.pts[i], q.pts[prev]), e1 = sub2(q.pts[next], q.pts[i]);
            if (std::abs(cross2(e0, e1)) <= 1e-9 * len2(e0) * len2(e1) && dot2(e0, e1) > 0.0 && same_bound(q.bounds[prev], q.bounds[i], tol)) {
                q.pts.erase(q.pts.begin() + int(i));
                q.bounds.erase(q.bounds.begin() + int(i));
                changed = true;
                break;
            }
        }
    }
    return q;
}

bool decompose_reflex(const Poly2D& raw, int depth, double tol, std::vector<Poly2D>& out) {
    if (depth > 16)
        return false;
    const Poly2D cur = simplify_poly(raw, tol);
    const size_t k = cur.pts.size();
    if (k < 3)
        return false;
    int r = -1;
    for (size_t i = 0; i < k; ++i) {
        const size_t prev = (i + k - 1) % k, next = (i + 1) % k;
        const P2 e0 = sub2(cur.pts[i], cur.pts[prev]), e1 = sub2(cur.pts[next], cur.pts[i]);
        if (cross2(e0, e1) < -1e-9 * len2(e0) * len2(e1)) {
            r = int(i);
            break;
        }
    }
    if (r < 0) {
        double area = 0.0;
        for (size_t i = 0; i < k; ++i)
            area += 0.5 * cross2(cur.pts[i], cur.pts[(i + 1) % k]);
        if (area > 100.0 * tol * tol)
            out.push_back(cur);
        return true;
    }
    const size_t prev = (size_t(r) + k - 1) % k, next = (size_t(r) + 1) % k;
    const auto ray_hit = [&](P2 dir, size_t& hit_j, double& hit_u, P2& hit_w) -> bool {
        double best_t = 1e300;
        bool found = false;
        for (size_t j = 0; j < k; ++j) {
            if (j == prev || j == size_t(r))
                continue;
            const P2 a = cur.pts[j], e = sub2(cur.pts[(j + 1) % k], a);
            const double el = len2(e);
            const double denom = cross2(dir, e);
            if (denom <= 1e-12 * el)
                continue;
            const P2 diff = sub2(a, cur.pts[r]);
            const double t = cross2(diff, e) / denom;
            const double u = cross2(diff, dir) / denom;
            if (t > 10.0 * tol && u >= -1e-7 && u <= 1.0 + 1e-7 && t < best_t) {
                best_t = t;
                hit_j = j;
                hit_u = std::clamp(u, 0.0, 1.0);
                hit_w = {cur.pts[r].x + dir.x * t, cur.pts[r].y + dir.y * t};
                found = true;
            }
        }
        return found;
    };

    const P2 v1 = sub2(cur.pts[r], cur.pts[prev]);
    const P2 d1 = {v1.x / len2(v1), v1.y / len2(v1)};
    size_t j1 = 0;
    double u1 = 0.0;
    P2 w1{};
    if (!ray_hit(d1, j1, u1, w1))
        return false;
    Poly2D sub_a;
    sub_a.pts.push_back(cur.pts[prev]);
    sub_a.bounds.push_back(cur.bounds[prev]);
    if (u1 >= 1.0 - 1e-7) {
        for (size_t idx = (j1 + 1) % k; idx != prev; idx = (idx + 1) % k) {
            sub_a.pts.push_back(cur.pts[idx]);
            sub_a.bounds.push_back(cur.bounds[idx]);
        }
    } else {
        sub_a.pts.push_back(u1 <= 1e-7 ? cur.pts[j1] : w1);
        sub_a.bounds.push_back(cur.bounds[j1]);
        for (size_t idx = (j1 + 1) % k; idx != prev; idx = (idx + 1) % k) {
            sub_a.pts.push_back(cur.pts[idx]);
            sub_a.bounds.push_back(cur.bounds[idx]);
        }
    }

    const P2 v2 = sub2(cur.pts[r], cur.pts[next]);
    const P2 d2 = {v2.x / len2(v2), v2.y / len2(v2)};
    size_t j2 = 0;
    double u2 = 0.0;
    P2 w2{};
    if (!ray_hit(d2, j2, u2, w2))
        return false;
    Poly2D sub_b;
    sub_b.pts.push_back(u2 <= 1e-7 ? cur.pts[j2] : (u2 >= 1.0 - 1e-7 ? cur.pts[(j2 + 1) % k] : w2));
    sub_b.bounds.push_back(cur.bounds[r]);
    const size_t stop2 = u2 <= 1e-7 ? j2 : (j2 + 1) % k;
    for (size_t idx = next; idx != stop2; idx = (idx + 1) % k) {
        sub_b.pts.push_back(cur.pts[idx]);
        sub_b.bounds.push_back(cur.bounds[idx]);
    }
    if (u2 > 1e-7 && u2 < 1.0 - 1e-7) {
        sub_b.pts.push_back(cur.pts[j2]);
        sub_b.bounds.push_back(cur.bounds[j2]);
    }

    return decompose_reflex(sub_a, depth + 1, tol, out) && decompose_reflex(sub_b, depth + 1, tol, out);
}

bool draft_closing(const BRep& solid, const std::map<int, Surface>& surfaces, const Vector& p, const Point& neutral, double angle, double tol, BRep& out) {
    const int nf = solid.face_count();
    if (!(angle > 0.0) || solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1 || nf < 4 || nf > 64)
        return false;
    for (int e = 0; e < solid.edge_count(); ++e)
        if (!solid.m_edges[e].degenerated && (solid.m_edges[e].curve_3d_index < 0 || solid.edge_curve(e).kind() != Curve::Kind::Line))
            return false;
    std::vector<Bound> old_b(nf), new_b(nf);
    for (int f = 0; f < nf; ++f) {
        if (solid.m_faces[f].wires.size() != 1)
            return false;
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() != Surface::Kind::Plane)
            return false;
        const double sign = solid.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
        old_b[f] = {s.normal_at(0, 0) * sign, s.origin()};
        auto it = surfaces.find(f);
        if (it != surfaces.end()) {
            new_b[f] = {it->second.normal_at(0, 0) * sign, it->second.origin()};
            if (new_b[f].n.dot(p) <= old_b[f].n.dot(p) + 1e-12)
                return false;
        } else
            new_b[f] = old_b[f];
    }

    int base = -1;
    for (int f = 0; f < nf; ++f) {
        if (surfaces.count(f) || old_b[f].n.dot(p) > -1.0 + 1e-7)
            continue;
        bool on_neutral = true;
        for (const BRepRef& r : solid.m_wires[solid.m_faces[f].wires[0].index].edges)
            if (std::abs((solid.m_vertices[solid.m_edges[r.index].start_vertex].point - neutral).dot(p)) > 10.0 * tol)
                on_neutral = false;
        if (on_neutral) {
            base = f;
            break;
        }
    }
    if (base < 0)
        return false;

    Point centre(0, 0, 0);
    for (const BRepVertex& v : solid.m_vertices)
        centre += Vector(v.point[0], v.point[1], v.point[2]) * (1.0 / solid.vertex_count());
    double max_r = 1.0;
    for (const BRepVertex& v : solid.m_vertices)
        max_r = std::max(max_r, v.point.distance(centre));
    const double reach = 4.0 * max_r + 10.0;

    bool convex = true;
    for (int f = 0; f < nf && convex; ++f)
        for (const BRepVertex& v : solid.m_vertices)
            if (old_b[f].side(v.point) > 10.0 * tol) {
                convex = false;
                break;
            }
    std::set<int> base_edges;
    for (const BRepRef& r : solid.m_wires[solid.m_faces[base].wires[0].index].edges)
        base_edges.insert(r.index);

    if (convex) {
        std::vector<int> must = {base};
        for (const auto& [f, _] : surfaces) {
            bool touches_base = false;
            for (const BRepRef& r : solid.m_wires[solid.m_faces[f].wires[0].index].edges)
                if (base_edges.count(r.index))
                    touches_base = true;
            if (!touches_base)
                return false;
            must.push_back(f);
        }
        return clip_convex_polyhedron(new_b, centre, reach, must, tol, out);
    }

    int top = -1;
    for (int f = 0; f < nf; ++f) {
        if (f == base)
            continue;
        if (!surfaces.count(f) && old_b[f].n.dot(p) >= 1.0 - 1e-7) {
            if (top >= 0)
                return false;
            top = f;
        } else if (std::abs(old_b[f].n.dot(p)) > 1e-6)
            return false;
    }
    if (top < 0 || (old_b[top].o - neutral).dot(p) <= 10.0 * tol)
        return false;

    const Vector ux = perp_unit(p), uy = p.cross(ux);
    Poly2D poly;
    for (const BRepRef& r : solid.wire_edges(solid.m_faces[base].wires[0])) {
        const BRepEdge& e = solid.m_edges[r.index];
        if (e.degenerated)
            continue;
        const int vs = r.orientation == BRepOrientation::Forward ? e.start_vertex : e.end_vertex;
        const Vector d = solid.m_vertices[vs].point - neutral;
        int wall = -1;
        for (const BRepRef& fr : solid.edge_faces(r.index))
            if (fr.index != base)
                wall = fr.index;
        if (wall < 0)
            return false;
        poly.pts.push_back({d.dot(ux), d.dot(uy)});
        poly.bounds.push_back(new_b[wall]);
    }
    const size_t m = poly.pts.size();
    if (m < 3)
        return false;
    double area2 = 0.0;
    for (size_t i = 0; i < m; ++i)
        area2 += 0.5 * cross2(poly.pts[i], poly.pts[(i + 1) % m]);
    if (std::abs(area2) <= 100.0 * tol * tol)
        return false;
    if (area2 < 0.0) {
        Poly2D rev;
        for (size_t k = 0; k < m; ++k) {
            rev.pts.push_back(poly.pts[m - 1 - k]);
            rev.bounds.push_back(poly.bounds[(2 * m - 2 - k) % m]);
        }
        poly = std::move(rev);
    }

    std::vector<Poly2D> pieces;
    if (!decompose_reflex(poly, 0, tol, pieces) || pieces.empty())
        return false;

    auto inside_convex = [&](const Poly2D& container, P2 q) {
        const size_t ck = container.pts.size();
        for (size_t i = 0; i < ck; ++i) {
            const P2 e = sub2(container.pts[(i + 1) % ck], container.pts[i]);
            if (cross2(e, sub2(q, container.pts[i])) < -10.0 * tol * len2(e))
                return false;
        }
        return true;
    };
    std::vector<bool> drop(pieces.size(), false);
    for (size_t i = 0; i < pieces.size(); ++i)
        for (size_t j = 0; j < pieces.size() && !drop[i]; ++j) {
            if (i == j || drop[j])
                continue;
            bool all_in = true;
            for (const P2& q : pieces[i].pts)
                if (!inside_convex(pieces[j], q)) {
                    all_in = false;
                    break;
                }
            if (all_in)
                drop[i] = true;
        }

    std::vector<BRep> roofs;
    for (size_t i = 0; i < pieces.size(); ++i) {
        if (drop[i])
            continue;
        std::vector<Bound> pb = {new_b[base], new_b[top]};
        std::vector<int> must = {0};
        for (const Bound& wb : pieces[i].bounds) {
            must.push_back(int(pb.size()));
            pb.push_back(wb);
        }
        BRep piece_solid;
        if (!clip_convex_polyhedron(pb, centre, reach, must, tol, piece_solid))
            return false;
        roofs.push_back(std::move(piece_solid));
    }
    if (roofs.empty())
        return false;
    BRep acc = roofs[0];
    for (size_t i = 1; i < roofs.size(); ++i) {
        bop::Report rep;
        acc = bop::apply(acc, roofs[i], bop::Operation::Union, 0.0, &rep);
        if (!rep.failure.empty() || !acc.is_solid())
            return false;
    }
    if (!brep_check::check(acc).valid())
        return false;
    out = std::move(acc);
    return true;
}

}

BRep draft(const BRep& solid, const std::vector<int>& faces, const Vector& pull, const Point& neutral, double angle, double tolerance) {
    require(pull.magnitude() > 0.0 && std::abs(angle) < 1.5, "A draft needs a pull direction and an angle under a quarter turn");
    const Vector p = pull.normalized();
    std::map<int, Surface> surfaces;
    for (int f : faces) {
        require(f >= 0 && f < solid.face_count(), "A face to draft is not of the solid");
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        const double out = solid.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
        if (s.kind() == Surface::Kind::Plane) {
            // Turned about its line in the neutral plane until its outward normal leans `angle` toward the pull.
            const Vector n = s.normal_at(0, 0) * out, line = p.cross(n);
            require(line.magnitude() > 1e-9, "A plane square to the pull is not drafted");
            const Vector l = line.normalized(), level = l.cross(p), up = l.cross(n);
            const Point o = s.origin(), on = o + up * ((neutral - o).dot(p) / up.dot(p));
            const double turn = angle - std::atan2(n.dot(p), n.dot(level));
            // About l a turn takes `level` toward l x level, which is -pull.
            const Xform about = Xform::translation(on[0], on[1], on[2]) * (Xform::rotation(l, -turn) * Xform::translation(-on[0], -on[1], -on[2]));
            surfaces[f] = s.transformed(about);
        } else if (s.kind() == Surface::Kind::Cylinder) {
            require(std::abs(std::abs(s.z().dot(p)) - 1.0) < 1e-12 && s.right_handed(), "A cylinder is drafted where its axis lies along the pull");
            // The cone through the cylinder's circle in the neutral plane: its radius falls, or about a hole grows, by tan(angle) per unit along the pull.
            const double along = s.z().dot(p), h = (neutral - s.origin()).dot(s.z());
            surfaces[f] = Surface::cone(s.origin() + s.z() * h, s.z(), s.x(), s.radius(), -out * along * angle);
        } else
            throw std::runtime_error("A draft takes planes and cylinders along the pull");
    }
    // An edge two drafted faces are tangent along: the line through its point in the neutral plane that leans with them.
    std::map<int, Curve> curves;
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> beside = solid.edge_faces(e);
        if (beside.size() != 2 || beside[0].index == beside[1].index || !surfaces.count(beside[0].index) || !surfaces.count(beside[1].index))
            continue;
        const brep_edge_frame::Spine spine = brep_edge_frame::spine(solid, e);
        const auto [t0, t1] = spine.curve.domain();
        const brep_edge_frame::Station st = brep_edge_frame::station(spine, 0.5 * (t0 + t1));
        if (st.n[0].cross(st.n[1]).magnitude() > 1e-9)
            continue;
        require(spine.curve.kind() == Curve::Kind::Line && std::abs(st.t.dot(p)) > 1e-9, "Drafted faces tangent along an edge need it straight and not level");
        const Point on = st.e + st.t * ((neutral - st.e).dot(p) / st.t.dot(p));
        const Vector level = (st.n[0] - p * st.n[0].dot(p)).normalized(), d = p * std::cos(angle) - level * std::sin(angle);
        const double reach = 2.0 * (t1 - t0) + 2.0 * on.distance(st.e);
        curves[e] = Curve::line(on - d * reach, on + d * reach);
    }
    try {
        return brep_tweak::replace(solid, surfaces, curves, tolerance);
    } catch (const std::runtime_error&) {
        BRep closed;
        if (draft_closing(solid, surfaces, p, neutral, angle, tolerance, closed))
            return closed;
        throw;
    }
}

}
