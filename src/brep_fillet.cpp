#include "brep_fillet.h"
#include "bop.h"
#include "brep_blend.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_make.h"
#include "brep_near.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_tweak.h"
#include "primitives.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

namespace laika_cpp::brep_fillet {
namespace {

using brep_blend::Cross;
using brep_blend::Tool;
using brep_edge_frame::require;
using brep_edge_frame::Spine;
using brep_edge_frame::Station;

/// The distance of a point from face i's surface along the normal out of the solid, and that normal.
double off(const Spine& s, int i, const Point& x, const Point& e, Vector& n) {
    const Surface& surface = s.surface[i];
    auto [u, v] = brep_edge_frame::foot(surface, x);
    if (surface.kind() == Surface::Kind::Nurbs) {
        const auto [u0, u1] = surface.domain(0);
        const auto [v0, v1] = surface.domain(1);
        for (int k = 0; k < 8; ++k) {
            const std::vector<Vector> D = surface.evaluate(u, v, 2);
            const Vector r = x - Point(D[0][0], D[0][1], D[0][2]);
            const Vector &Sv = D[1], &Svv = D[2], &Su = D[3], &Suv = D[4], &Suu = D[5];
            const double gu = Su.dot(r), gv = Sv.dot(r);
            if (std::abs(gu) < 1e-14 && std::abs(gv) < 1e-14)
                break;
            double huu = Su.dot(Su) - r.dot(Suu), huv = Su.dot(Sv) - r.dot(Suv), hvv = Sv.dot(Sv) - r.dot(Svv);
            double det = huu * hvv - huv * huv;
            if (det <= 1e-20) {
                huu = Su.dot(Su);
                huv = Su.dot(Sv);
                hvv = Sv.dot(Sv);
                det = huu * hvv - huv * huv;
                if (det <= 1e-30)
                    break;
            }
            const double du = (hvv * gu - huv * gv) / det;
            const double dv = (huu * gv - huv * gu) / det;
            const double un = std::clamp(u + du, u0, u1), vn = std::clamp(v + dv, v0, v1);
            if (std::abs(un - u) < 1e-15 * (u1 - u0) && std::abs(vn - v) < 1e-15 * (v1 - v0))
                break;
            u = un;
            v = vn;
        }
    }
    if (surface.kind() == Surface::Kind::Cylinder) {
        // On the axis every point round it is as close: the one toward the edge.
        const Vector z = surface.z(), w = (x - surface.origin()) - z * (x - surface.origin()).dot(z);
        if (w.magnitude() < 1e-6 * surface.radius())
            std::tie(u, v) = surface.closest_parameters(x + ((e - x) - z * (e - x).dot(z)) * 0.5);
    }
    n = surface.normal_at(u, v) * s.out[i];
    return (x - surface.point_at(u, v)).dot(n);
}

/// The rolling ball's section at an edge parameter: its centre in the plane square to the edge, the ball's radius from both faces, in the solid at a convex edge and outside it at a concave one.
Cross ball(const Spine& s, double t, double radius, bool convex) {
    const Station st = brep_edge_frame::station(s, t);
    if (radius <= 0.0)
        return {st.e, st.e, st.e, st.e, std::sqrt(0.5 * std::max(0.0, 1.0 + st.n[0].dot(st.n[1])))};
    const double side = convex ? -radius : radius;
    Point c = st.e + (st.n[0] + st.n[1]) * (side / (1.0 + st.n[0].dot(st.n[1])));
    std::array<Vector, 2> n{st.n[0], st.n[1]};
    double worst = 1e300;
    for (int k = 0; k < 60 && worst > 1e-14 * radius; ++k) {
        const std::array<double, 3> f{off(s, 0, c, st.e, n[0]) - side, off(s, 1, c, st.e, n[1]) - side, (c - st.e).dot(st.t)};
        worst = std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
        if (worst <= 1e-14 * radius)
            break;
        const Vector a = n[1].cross(st.t), b = st.t.cross(n[0]), d = n[0].cross(n[1]);
        const double det = n[0].dot(a);
        require(std::abs(det) > 1e-12, "No ball of the radius touches both faces of a rounded edge");
        c = c - (a * f[0] + b * f[1] + d * f[2]) * (1.0 / det);
    }
    require(worst < 1e-9 * radius, "No ball of the radius touches both faces of a rounded edge");
    const Point p = c - n[0] * side, q = c - n[1] * side, m = p + (q - p) * 0.5;
    const double reach = c.distance(m);
    require(reach > 1e-9 * radius, "The faces of a rounded edge are tangent along it");
    return {st.e, p, q, c + (m - c) * (radius * radius / (reach * reach)), reach / radius};
}

/// A block on the side of a plane its normal points to, wide enough to hold a ball of this size about the point.
BRep half(const Point& on, const Vector& normal, double size) {
    const Vector z = normal.normalized();
    const Point centre = on + z * size;
    BRep b = BRep::create_box(2 * size, 2 * size, 2 * size);
    if (z[2] < 1.0 - 1e-15)
        b.transform(z[2] < -1.0 + 1e-15 ? Xform::rotation_x(3.14159265358979323846) : Xform::rotation(Vector(-z[1], z[0], 0.0), std::atan2(std::hypot(z[0], z[1]), z[2])));
    b.transform(Xform::translation(centre[0], centre[1], centre[2]));
    return b;
}

BRep combined(const BRep& a, const BRep& b, bop::Operation operation) {
    bop::Report report;
    BRep result = bop::apply(a, b, operation, 0.0, &report);
    require(report.failure.empty(), "A rounded corner's block is not built: " + report.failure);
    return result;
}

bool halfspace_solid(const std::vector<std::pair<Point, Vector>>& keep, double size, double tolerance, BRep& out) {
    struct Half {
        Point on;
        Vector out;
    };
    std::vector<Half> planes;
    planes.reserve(keep.size());
    for (const auto& [on, inward] : keep) {
        const double len = inward.magnitude();
        if (len <= 1e-15)
            return false;
        planes.push_back({on, inward * (-1.0 / len)});
    }
    const double eps = std::max(tolerance, 1e-9 * size);
    std::vector<Point> pts;
    for (size_t i = 0; i < planes.size(); ++i)
        for (size_t j = i + 1; j < planes.size(); ++j)
            for (size_t k = j + 1; k < planes.size(); ++k) {
                const Vector &a = planes[i].out, &b = planes[j].out, &c = planes[k].out;
                const double det = a.dot(b.cross(c));
                if (std::abs(det) < 1e-10)
                    continue;
                const Point o = planes[i].on;
                const Point p = o + (c.cross(a) * b.dot(planes[j].on - o) + a.cross(b) * c.dot(planes[k].on - o)) * (1.0 / det);
                bool ok = true;
                for (const Half& h : planes)
                    if (h.out.dot(p - h.on) > 10.0 * eps) {
                        ok = false;
                        break;
                    }
                for (const Point& prev : pts)
                    if (prev.distance(p) <= 10.0 * eps) {
                        ok = false;
                        break;
                    }
                if (ok)
                    pts.push_back(p);
            }
    if (pts.size() < 4)
        return false;
    std::vector<BRep> sheets;
    for (const Half& h : planes) {
        std::vector<Point> ring;
        for (const Point& p : pts)
            if (std::abs(h.out.dot(p - h.on)) <= 10.0 * eps)
                ring.push_back(p);
        if (ring.size() < 3)
            continue;
        Point cm(0, 0, 0);
        for (const Point& p : ring)
            cm += Vector(p[0], p[1], p[2]) * (1.0 / ring.size());
        const Vector ref = std::abs(h.out[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
        const Vector ux = (ref - h.out * ref.dot(h.out)).normalized(), uy = h.out.cross(ux);
        std::vector<std::pair<double, Point>> sorted;
        sorted.reserve(ring.size());
        for (const Point& p : ring)
            sorted.push_back({std::atan2((p - cm).dot(uy), (p - cm).dot(ux)), p});
        std::sort(sorted.begin(), sorted.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<Point> poly;
        for (const auto& [ang, p] : sorted)
            if (poly.empty() || poly.back().distance(p) > 10.0 * eps)
                poly.push_back(p);
        if (poly.size() >= 3 && poly.front().distance(poly.back()) <= 10.0 * eps)
            poly.pop_back();
        if (poly.size() >= 3)
            sheets.push_back(brep_sweep::face(brep_sweep::polygon(poly), {}, tolerance));
    }
    if (sheets.size() < 4)
        return false;
    try {
        out = brep_sew::solid(sheets, std::max(tolerance, 20.0 * eps));
        return out.is_solid();
    } catch (const std::exception&) {
        return false;
    }
}

/// What a ball that touches every face at a vertex leaves of the corner past the rounds' ends, where every edge at the vertex, three or more, is rounded to one radius and they are all convex or all concave.
std::vector<std::pair<BRep, bool>> corners(const BRep& b, const brep_classify::Solid& classified, const std::vector<Edge>& edges, const std::vector<Tool>& tools, double tolerance) {
    std::map<int, std::vector<std::pair<int, int>>> at; // vertex -> (round, end)
    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepEdge& e = b.m_edges[edges[i].edge];
        if (e.start_vertex != e.end_vertex)
            for (int end = 0; end < 2; ++end)
                at[end ? e.end_vertex : e.start_vertex].push_back({int(i), end});
    }
    std::vector<std::pair<BRep, bool>> blocks;
    for (const auto& [vertex, uses] : at) {
        int incident = 0;
        for (const BRepEdge& e : b.m_edges)
            incident += !e.degenerated && (e.start_vertex == vertex || e.end_vertex == vertex);
        if (uses.size() < 3 || int(uses.size()) != incident)
            continue;
        const bool convex = tools[uses[0].first].convex;
        const double radius = edges[uses[0].first].radius;
        const Point v = b.m_vertices[vertex].point;
        // The ball's centre: the radius from every face, found from the centres the rounds end on.
        Point centre(0, 0, 0);
        std::vector<Vector> away;
        std::map<int, std::pair<Point, Vector>> planes;
        for (const auto& [i, end] : uses) {
            require(tools[i].convex == convex && edges[i].radius_end < 0.0 && std::abs(edges[i].radius - radius) < tolerance, "Rounds that meet at a vertex are closed where they are of one radius and all convex or all concave");
            const Spine s = brep_edge_frame::spine(b, edges[i].edge);
            const auto [t0, t1] = s.curve.domain();
            const Station st = brep_edge_frame::station(s, end ? t1 : t0);
            away.push_back(st.t * (end ? -1.0 : 1.0));
            for (int k = 0; k < 2; ++k) {
                require(s.surface[k].kind() == Surface::Kind::Plane, "Rounds that meet at a vertex are closed between planar faces");
                planes[s.face[k]] = {st.e, st.n[k]};
            }
        }
        // Least squares over the planes moved by the radius: three or more that cross in a point.
        double a[3][3] = {}, rhs[3] = {};
        for (const auto& [face, plane] : planes) {
            const Vector& n = plane.second;
            const double d = (plane.first - Point(0, 0, 0)).dot(n) + (convex ? -radius : radius);
            for (int r = 0; r < 3; ++r) {
                rhs[r] += d * n[r];
                for (int c = 0; c < 3; ++c)
                    a[r][c] += n[r] * n[c];
            }
        }
        const auto det3 = [](const double m[3][3]) { return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]); };
        const double det = det3(a);
        require(std::abs(det) > 1e-10, "The faces at a rounded vertex do not cross in a point");
        for (int k = 0; k < 3; ++k) {
            double m[3][3];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    m[r][c] = c == k ? rhs[r] : a[r][c];
            centre[k] = det3(m) / det;
        }
        for (const auto& [face, plane] : planes)
            require(std::abs(std::abs((centre - plane.first).dot(plane.second)) - radius) < tolerance, "No ball of the radius touches every face at a rounded vertex");
        // The corner past the planes through the centre square to each edge, less the ball.
        const double size = 4.0 * (centre.distance(v) + radius);
        if (!convex) {
            Point deepest = v;
            for (const auto& [face, plane] : planes)
                deepest = deepest - plane.second * (0.125 * radius);
            require(brep_classify::point(classified, deepest, tolerance) == brep_classify::State::Inside, "A rounded inside corner has no solid behind it");
        }
        std::vector<std::pair<Point, Vector>> keep = {
            {centre - Vector(size, 0, 0), Vector(1, 0, 0)}, {centre + Vector(size, 0, 0), Vector(-1, 0, 0)},
            {centre - Vector(0, size, 0), Vector(0, 1, 0)}, {centre + Vector(0, size, 0), Vector(0, -1, 0)},
            {centre - Vector(0, 0, size), Vector(0, 0, 1)}, {centre + Vector(0, 0, size), Vector(0, 0, -1)}
        };
        for (const Vector& w : away)
            keep.push_back({centre, w * -1.0});
        if (!convex)
            for (const auto& [face, plane] : planes)
                keep.push_back({v - plane.second * (0.125 * radius), plane.second});
        BRep block;
        if (!halfspace_solid(keep, size, tolerance, block)) {
            block = half(centre, away[0] * -1.0, size);
            for (size_t i = 1; i < away.size(); ++i)
                block = combined(block, half(centre, away[i] * -1.0, size), bop::Operation::Intersection);
            if (!convex)
                for (const auto& [face, plane] : planes)
                    block = combined(block, half(v - plane.second * (0.125 * radius), plane.second, size), bop::Operation::Intersection);
        }
        BRep sphere = BRep::create_sphere(radius);
        sphere.transform(Xform::translation(centre[0], centre[1], centre[2]));
        blocks.push_back({combined(block, sphere, bop::Operation::Difference), convex});
    }
    return blocks;
}

constexpr double PI = 3.14159265358979323846;
constexpr double TAU = 2.0 * PI;
constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;

Curve rec_curve(const BRep& b, int e) {
    const Curve raw = b.edge_curve(e);
    return raw.kind() == Curve::Kind::Nurbs ? Curve::recognized(raw.nurbs(), 1e-10) : raw;
}

Surface rec_surface(const BRep& b, int f) {
    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];
    if (raw.kind() != Surface::Kind::Nurbs)
        return raw;
    Surface rec = Surface::recognized(raw.nurbs(), 1e-9);
    return rec.kind() == Surface::Kind::Nurbs ? raw : rec;
}

bool sample_face_outward(const BRep& b, int face, Point& pt, Vector& outward) {
    if (face < 0 || face >= b.face_count())
        return false;
    const BRepFace& bf = b.m_faces[face];
    const Surface& s = b.m_surfaces[bf.surface_index];
    const double ori_sgn = b.face_orientation(face) == F ? 1.0 : -1.0;
    std::vector<std::pair<Point, Point>> segs;
    double umin = 1e300, umax = -1e300, vmin = 1e300, vmax = -1e300;
    bool uv_ok = !bf.wires.empty();
    for (size_t w = 0; w < bf.wires.size() && uv_ok; ++w) {
        std::vector<Point> poly;
        for (const BRepRef& r : b.wire_edges(bf.wires[w])) {
            if (r.orientation == BRepOrientation::Internal || r.orientation == BRepOrientation::External)
                continue;
            const BRepEdge& e = b.m_edges[r.index];
            const auto pc = std::find_if(e.pcurves.begin(), e.pcurves.end(),
                [&](const BRepCurveOnSurface& p) { return p.surface_index == bf.surface_index; });
            if (pc == e.pcurves.end()) { uv_ok = false; break; }
            const bool rev = r.orientation == R;
            const bool sec = rev && pc->curve_2d_index_2 >= 0;
            const int ci = sec ? pc->curve_2d_index_2 : pc->curve_2d_index;
            if (ci < 0) { uv_ok = false; break; }
            const auto [s0, s1] = b.pcurve_range(*pc, sec);
            if (!(s1 > s0)) { uv_ok = false; break; }
            const Curve2d& c2 = b.m_curves_2d[ci];
            const int ns = c2.kind() == Curve::Kind::Line ? 1 : 16;
            for (int k = 0; k < ns; ++k) {
                const double t = rev ? (s1 - (s1 - s0) * k / ns) : (s0 + (s1 - s0) * k / ns);
                const Point uv = c2.point_at(t);
                umin = std::min(umin, uv[0]); umax = std::max(umax, uv[0]);
                vmin = std::min(vmin, uv[1]); vmax = std::max(vmax, uv[1]);
                poly.push_back(uv);
            }
        }
        if (poly.size() >= 2)
            for (size_t i = 0; i < poly.size(); ++i)
                segs.push_back({poly[i], poly[(i + 1) % poly.size()]});
    }
    if (uv_ok && !segs.empty() && umax > umin && vmax > vmin) {
        for (int dir = 0; dir < 2; ++dir) {
            const int ax = dir == 0 ? 1 : 0, oth = 1 - ax;
            const double lo = ax == 0 ? umin : vmin, hi = ax == 0 ? umax : vmax;
            for (double frac : {0.5137, 0.3179, 0.7193, 0.2131, 0.8173}) {
                const double cut = lo + frac * (hi - lo);
                std::vector<double> hits;
                for (const auto& [p0, p1] : segs)
                    if ((p0[ax] <= cut && p1[ax] > cut) || (p1[ax] <= cut && p0[ax] > cut))
                        hits.push_back(p0[oth] + (p1[oth] - p0[oth]) * (cut - p0[ax]) / (p1[ax] - p0[ax]));
                if (hits.size() >= 2 && hits.size() % 2 == 0) {
                    std::sort(hits.begin(), hits.end());
                    size_t best_k = 0;
                    double best_w = -1.0;
                    for (size_t k = 0; k + 1 < hits.size(); k += 2)
                        if (hits[k + 1] - hits[k] > best_w) { best_w = hits[k + 1] - hits[k]; best_k = k; }
                    if (best_w > 1e-12) {
                        const double mid = 0.5 * (hits[best_k] + hits[best_k + 1]);
                        const double u = ax == 1 ? mid : cut, v = ax == 1 ? cut : mid;
                        const Vector n = s.normal_at(u, v) * ori_sgn;
                        if (n.magnitude() > 0.5) {
                            pt = s.point_at(u, v);
                            outward = n;
                            return true;
                        }
                    }
                }
            }
        }
    }
    return false;
}

BRep fillet_square_rims(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {
    require(solid.solid_count() == 1 && solid.m_solids[0].shells.size() == 1 && !edges.empty(), "Not single-shell solid");
    const double r = edges[0].radius;
    require(r > 10.0 * tolerance && edges[0].radius_end < 0.0, "Non-constant radius");
    std::set<int> picked;
    for (const Edge& e : edges) {
        require(e.edge >= 0 && e.edge < solid.edge_count() && !solid.m_edges[e.edge].degenerated, "Invalid picked edge");
        require(e.radius_end < 0.0 && std::abs(e.radius - r) <= 1e-12, "Varying fillet radii");
        require(picked.insert(e.edge).second, "Duplicate picked edge");
    }

    std::vector<Surface> sfs(solid.face_count());
    std::vector<Point> f_pt(solid.face_count());
    std::vector<Vector> f_out(solid.face_count());
    for (int f = 0; f < solid.face_count(); ++f) {
        sfs[f] = rec_surface(solid, f);
        require(sample_face_outward(solid, f, f_pt[f], f_out[f]), "Face sample missing");
    }

    // Identify cap faces: planar faces where picked edges on the face form complete wires of the face,
    // and where not every edge of every adjacent face is picked.
    std::set<int> cap_faces;
    std::map<int, std::set<int>> cap_picked_wires;
    for (int f = 0; f < solid.face_count(); ++f) {
        if (sfs[f].kind() != Surface::Kind::Plane)
            continue;
        bool any_picked_wire = false, partial_wire = false;
        std::set<int> pws;
        for (size_t wi = 0; wi < solid.m_faces[f].wires.size(); ++wi) {
            const auto& wes = solid.m_wires[solid.m_faces[f].wires[wi].index].edges;
            int cnt = 0;
            for (const BRepRef& u : wes)
                cnt += picked.count(u.index) > 0;
            if (cnt == int(wes.size()) && cnt > 0) {
                any_picked_wire = true;
                pws.insert(int(wi));
            } else if (cnt > 0) {
                partial_wire = true;
            }
        }
        if (any_picked_wire && !partial_wire) {
            cap_faces.insert(f);
            cap_picked_wires[f] = std::move(pws);
        }
    }
    require(!cap_faces.empty(), "No complete cap rim wire");

    std::set<int> wall_faces;
    std::map<int, std::pair<int, int>> picked_cap_wall; // edge -> (cap_face, wall_face)
    std::map<int, bool> edge_convex;
    for (int e : picked) {
        const std::vector<BRepRef> ef = solid.edge_faces(e);
        require(ef.size() == 2 && ef[0].index != ef[1].index, "Non-manifold picked edge");
        const bool c0 = cap_faces.count(ef[0].index) > 0, c1 = cap_faces.count(ef[1].index) > 0;
        require(c0 != c1, "Picked edge must lie between one cap face and one wall face");
        const int fc = c0 ? ef[0].index : ef[1].index, fw = c0 ? ef[1].index : ef[0].index;
        picked_cap_wall[e] = {fc, fw};
        wall_faces.insert(fw);
        const Spine sp = brep_edge_frame::spine(solid, e);
        const auto [t0, t1] = sp.curve.domain();
        const Station st = brep_edge_frame::station(sp, 0.5 * (t0 + t1));
        const double bend = st.g[1].dot(st.n[0]);
        require(std::abs(bend) > 1e-6, "Tangent edge");
        edge_convex[e] = bend < 0.0;
        if (sfs[fw].kind() == Surface::Kind::Plane)
            require(std::abs(f_out[fw].dot(f_out[fc])) <= 1e-6, "Planar wall not square to cap");
        else if (sfs[fw].kind() == Surface::Kind::Cylinder)
            require(sfs[fw].z().cross(f_out[fc]).magnitude() <= 1e-6, "Cylindrical wall not square to cap");
        else
            throw std::runtime_error("Unsupported wall surface kind");
    }

    // Validate wall faces and collect vertical upright/seam edges to shorten:
    struct UprightShift { Vector delta{0, 0, 0}; bool has = false; };
    std::map<int, UprightShift> v_shift; // original vertex on picked rim -> 3D shift along wall
    std::set<int> upright_edges;
    for (int fw : wall_faces) {
        require(solid.m_faces[fw].wires.size() == 1, "Wall face has inner loops");
        const auto& wes = solid.m_wires[solid.m_faces[fw].wires[0].index].edges;
        require(wes.size() == 4, "Wall face does not have 4 coedges");
        int p_cnt = 0;
        for (const BRepRef& u : wes) {
            if (picked.count(u.index)) {
                p_cnt++;
            } else {
                const Curve cv = rec_curve(solid, u.index);
                if (cv.kind() == Curve::Kind::Line) {
                    const auto [t0, t1] = cv.domain();
                    const Vector dir = (cv.point_at(t1) - cv.point_at(t0)).normalized();
                    // Check if vertical upright/seam (parallel to cap normal):
                    const int any_pe = picked.count(wes[0].index) ? wes[0].index : (picked.count(wes[1].index) ? wes[1].index : (picked.count(wes[2].index) ? wes[2].index : wes[3].index));
                    const Vector n_cap = f_out[picked_cap_wall[any_pe].first];
                    if (dir.cross(n_cap).magnitude() <= 1e-6)
                        upright_edges.insert(u.index);
                }
            }
        }
        require(p_cnt == 1 || p_cnt == 2, "Unexpected picked edge count on wall");
    }

    // Pre-validate every picked wire on every cap face:
    struct WireItem {
        int edge = -1, fw = -1;
        bool fwd = true;
        Curve crv;
        Point e0, e1;
        Vector t0, t1, a_wall0, a_wall1;
        bool is_circle = false;
        Point c_ctr;
        double c_rad = 0.0, sw_abs = 0.0, s_c = 1.0, r_spine = 0.0;
    };
    struct PickedWirePlan {
        int fc = -1, wi = -1;
        bool convex = true;
        double side = -1.0;
        Vector n_cap, a_cap;
        std::vector<WireItem> items;
        std::vector<int> orig_verts;
    };
    std::vector<PickedWirePlan> plans;

    for (int fc : cap_faces) {
        const Vector n_cap = f_out[fc].normalized();
        for (int wi : cap_picked_wires[fc]) {
            const BRepRef& wr = solid.m_faces[fc].wires[wi];
            const auto& raw_wes = solid.m_wires[wr.index].edges;
            const bool rev_loop = brep_compose(solid.face_orientation(fc), wr.orientation) == R;
            const size_t m = raw_wes.size();
            PickedWirePlan pl;
            pl.fc = fc;
            pl.wi = wi;
            pl.convex = edge_convex[raw_wes[0].index];
            pl.side = pl.convex ? -1.0 : 1.0;
            pl.n_cap = n_cap;
            pl.a_cap = n_cap * (-pl.side);
            for (size_t k = 0; k < m; ++k) {
                const BRepRef& u_ref = raw_wes[rev_loop ? (m - 1 - k) : k];
                const int e = u_ref.index;
                require(edge_convex[e] == pl.convex, "Mixed convex/concave edges in cap wire");
                const bool fwd = rev_loop ? (u_ref.orientation != F) : (u_ref.orientation == F);
                const int vs = fwd ? solid.m_edges[e].start_vertex : solid.m_edges[e].end_vertex;
                const int ve = fwd ? solid.m_edges[e].end_vertex : solid.m_edges[e].start_vertex;
                pl.orig_verts.push_back(vs);
                if (m == 1)
                    require(vs == ve, "1-edge wire is not closed");
                else
                    require(vs != ve, "Self-loop edge inside multi-edge wire");
                WireItem it;
                it.edge = e;
                it.fw = picked_cap_wall[e].second;
                it.fwd = fwd;
                const Curve raw_crv = solid.edge_curve(e);
                const auto [ta_raw, tb_raw] = raw_crv.domain();
                it.crv = rec_curve(solid, e);
                it.e0 = solid.m_vertices[vs].point;
                it.e1 = solid.m_vertices[ve].point;
                if (it.crv.kind() == Curve::Kind::Line) {
                    require(m >= 2, "Single line cannot close wire");
                    const double L = it.e0.distance(it.e1);
                    require(L > 10.0 * tolerance, "Short line in rim");
                    it.t0 = it.t1 = (it.e1 - it.e0) * (1.0 / L);
                    it.a_wall0 = it.a_wall1 = it.t0.cross(n_cap).normalized();
                    require(sfs[it.fw].kind() == Surface::Kind::Plane, "Line rim edge on non-planar wall");
                } else if (it.crv.kind() == Curve::Kind::Circle) {
                    it.is_circle = true;
                    it.c_ctr = it.crv.origin() + n_cap * (f_pt[fc] - it.crv.origin()).dot(n_cap);
                    it.c_rad = it.crv.radius();
                    require(it.crv.z().cross(n_cap).magnitude() <= 1e-6, "Circle rim not in cap plane");
                    const Vector d_start = raw_crv.evaluate(fwd ? ta_raw : tb_raw, 1)[1].normalized() * (fwd ? 1.0 : -1.0);
                    const Vector d_end = raw_crv.evaluate(fwd ? tb_raw : ta_raw, 1)[1].normalized() * (fwd ? 1.0 : -1.0);
                    it.t0 = d_start;
                    it.t1 = d_end;
                    const Vector er0 = (it.e0 - it.c_ctr) * (1.0 / it.c_rad);
                    const Vector er1 = (it.e1 - it.c_ctr) * (1.0 / it.c_rad);
                    it.s_c = n_cap.cross(er0).dot(it.t0) >= 0.0 ? 1.0 : -1.0;
                    if (m == 1) {
                        it.sw_abs = TAU;
                    } else {
                        const Vector ey0 = (n_cap * it.s_c).cross(er0);
                        double ang = std::atan2(er1.dot(ey0), er1.dot(er0));
                        if (ang <= 1e-9)
                            ang += TAU;
                        it.sw_abs = ang;
                        require(it.sw_abs < TAU - 1e-5, "Full circle in multi-edge wire");
                    }
                    it.a_wall0 = er0 * it.s_c;
                    it.a_wall1 = er1 * it.s_c;
                    it.r_spine = it.c_rad - it.s_c * r;
                    require(it.r_spine >= -10.0 * tolerance, "Fillet radius exceeds convex arc radius");
                    require(sfs[it.fw].kind() == Surface::Kind::Cylinder, "Circle rim edge on non-cylindrical wall");
                } else {
                    throw std::runtime_error("Rim edge is neither line nor circle");
                }
                const Vector shift_v = pl.a_cap * (-r);
                for (int vid : {vs, ve}) {
                    if (v_shift[vid].has)
                        require((v_shift[vid].delta - shift_v).magnitude() <= 10.0 * tolerance, "Conflicting vertex wall shifts");
                    v_shift[vid] = {shift_v, true};
                }
                pl.items.push_back(it);
            }
            if (m >= 2) {
                for (size_t k = 0; k < m; ++k) {
                    const size_t prev = (k + m - 1) % m;
                    const Vector &ap = pl.items[prev].a_wall1, &ac = pl.items[k].a_wall0;
                    if (pl.items[prev].t1.dot(pl.items[k].t0) >= 1.0 - 1e-5 && ap.dot(ac) >= 1.0 - 1e-5)
                        continue;
                    require(pl.n_cap.dot(ap.cross(ac)) > 1e-6 && ap.dot(ac) > -0.5, "Rim wire has non-miter sharp corner");
                }
            }
            plans.push_back(std::move(pl));
        }
    }

    // Verify every upright edge stays positive-length in its original direction:
    for (int eu : upright_edges) {
        const int va = solid.m_edges[eu].start_vertex, vb = solid.m_edges[eu].end_vertex;
        const Point pa_old = solid.m_vertices[va].point, pb_old = solid.m_vertices[vb].point;
        const Point pa_new = pa_old + (v_shift.count(va) ? v_shift[va].delta : Vector(0, 0, 0));
        const Point pb_new = pb_old + (v_shift.count(vb) ? v_shift[vb].delta : Vector(0, 0, 0));
        require(pa_new.distance(pb_new) > 10.0 * tolerance && (pb_new - pa_new).dot(pb_old - pa_old) > 0.0,
            "Wall too shallow for fillet radius");
    }

    // Also ensure no non-upright non-picked edge touches a shifted rim vertex (vertex degree 3 check on multi-edge rims):
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].degenerated || picked.count(e) || upright_edges.count(e))
            continue;
        require(!v_shift.count(solid.m_edges[e].start_vertex) && !v_shift.count(solid.m_edges[e].end_vertex),
            "Unpicked non-upright edge meets filleted rim vertex");
    }

    BRep out;
    const auto add_edge_3d = [&](const Curve& c, double t0, double t1, int va, int vb) {
        const int ci = out.add_curve_3d(c);
        BRepEdge ed;
        ed.curve_3d_index = ci;
        ed.start_vertex = va;
        ed.end_vertex = vb;
        ed.range = {t0, t1};
        ed.tolerance = tolerance;
        out.m_edges.push_back(ed);
        return int(out.m_edges.size()) - 1;
    };

    std::map<int, int> v_map, e_map;
    const auto map_vert = [&](int v_old) {
        if (v_map.count(v_old))
            return v_map[v_old];
        const Point p = solid.m_vertices[v_old].point + (v_shift.count(v_old) ? v_shift[v_old].delta : Vector(0, 0, 0));
        return v_map[v_old] = out.add_vertex(p);
    };
    const auto map_unpicked_edge = [&](int e_old) {
        if (e_map.count(e_old))
            return e_map[e_old];
        const BRepEdge& eo = solid.m_edges[e_old];
        if (eo.degenerated) {
            const int vn = map_vert(eo.start_vertex);
            BRepEdge ed;
            ed.degenerated = true;
            ed.start_vertex = vn;
            ed.end_vertex = vn;
            ed.range = eo.range;
            ed.tolerance = std::max(tolerance, eo.tolerance);
            out.m_edges.push_back(ed);
            return e_map[e_old] = int(out.m_edges.size()) - 1;
        }
        const int va = map_vert(eo.start_vertex), vb = map_vert(eo.end_vertex);
        if (upright_edges.count(e_old)) {
            const Point pa = out.m_vertices[va].point, pb = out.m_vertices[vb].point;
            return e_map[e_old] = add_edge_3d(Curve::line(pa, pb), 0.0, pa.distance(pb), va, vb);
        }
        return e_map[e_old] = add_edge_3d(solid.edge_curve(e_old), eo.range[0], eo.range[1], va, vb);
    };

    std::vector<BRepRef> built_faces;
    // 1. Copy all completely untouched faces verbatim (preserving exact pcurves and arbitrary surface types):
    for (int f = 0; f < solid.face_count(); ++f) {
        if (cap_faces.count(f) || wall_faces.count(f))
            continue;
        const int old_si = solid.m_faces[f].surface_index;
        const int new_si = out.add_surface(solid.m_surfaces[old_si]);
        std::vector<BRepRef> new_wires;
        for (const BRepRef& wr : solid.m_faces[f].wires) {
            std::vector<BRepRef> new_wes;
            for (const BRepRef& er : solid.m_wires[wr.index].edges) {
                const int ne = map_unpicked_edge(er.index);
                new_wes.push_back({ne, er.orientation});
                // Copy pcurves on old_si if not already attached for new_si:
                bool has_pc = false;
                for (const BRepCurveOnSurface& pc : out.m_edges[ne].pcurves)
                    if (pc.surface_index == new_si)
                        has_pc = true;
                if (!has_pc) {
                    for (const BRepCurveOnSurface& pc : solid.m_edges[er.index].pcurves)
                        if (pc.surface_index == old_si) {
                            BRepCurveOnSurface npc = pc;
                            npc.surface_index = new_si;
                            if (pc.curve_2d_index >= 0)
                                npc.curve_2d_index = out.add_curve_2d(solid.m_curves_2d[pc.curve_2d_index]);
                            if (pc.curve_2d_index_2 >= 0)
                                npc.curve_2d_index_2 = out.add_curve_2d(solid.m_curves_2d[pc.curve_2d_index_2]);
                            out.m_edges[ne].pcurves.push_back(npc);
                        }
                }
            }
            new_wires.push_back({out.add_wire(new_wes), wr.orientation});
        }
        const int nf = out.add_face(new_si, new_wires);
        out.m_faces[nf].tolerance = std::max(tolerance, solid.m_faces[f].tolerance);
        built_faces.push_back({nf, solid.face_orientation(f)});
    }

    // 2. Build blend faces, new cap wires, and shifted wall edges for each picked wire plan:
    std::map<int, int> picked_wall_edge; // old picked edge -> new wall-contact edge (same 3D orientation as old edge!)
    std::map<std::pair<int, int>, std::vector<brep_make::Use>> replaced_cap_wire;

    for (const PickedWirePlan& pl : plans) {
        const size_t m = pl.items.size();
        // Create wall contact vertices (via map_vert(orig_verts[k])), cap contact vertices, and meridian quarter-arcs:
        std::vector<int> v_wall(m), v_cap(m), q_arc(m);
        std::vector<bool> has_miter(m, false);
        for (size_t k = 0; k < m; ++k) {
            v_wall[k] = map_vert(pl.orig_verts[k]);
            const size_t prev = (k + m - 1) % m;
            if (m >= 2 && (pl.items[prev].t1.dot(pl.items[k].t0) < 1.0 - 1e-5 || pl.items[prev].a_wall1.dot(pl.items[k].a_wall0) < 1.0 - 1e-5)) {
                has_miter[k] = true;
                auto solve_miter_pt = [&](double theta) -> Point {
                    const double delta = r * (1.0 - std::sin(theta));
                    const double z_off = r * (1.0 - std::cos(theta));
                    Point p2 = pl.items[k].e0;
                    auto eval_item = [&](const WireItem& wi, const Point& p, double& f, Vector& grad) {
                        if (!wi.is_circle) {
                            f = (p - wi.e0).dot(wi.a_wall0) + delta;
                            grad = wi.a_wall0;
                        } else {
                            const Vector q = (p - wi.c_ctr) - pl.n_cap * (p - wi.c_ctr).dot(pl.n_cap);
                            const double rho = q.magnitude();
                            require(rho > 10.0 * tolerance, "Miter circle collapsed");
                            f = wi.s_c * (rho - wi.c_rad) + delta;
                            grad = q * (wi.s_c / rho);
                        }
                    };
                    for (int it = 0; it < 15; ++it) {
                        double f0 = 0.0, f1 = 0.0;
                        Vector g0, g1;
                        eval_item(pl.items[prev], p2, f0, g0);
                        eval_item(pl.items[k], p2, f1, g1);
                        if (std::max(std::abs(f0), std::abs(f1)) <= 1e-14 * r)
                            break;
                        const double det = pl.n_cap.dot(g0.cross(g1));
                        require(std::abs(det) > 1e-8, "Singular miter corner");
                        p2 = p2 - (g1.cross(pl.n_cap) * f0 + pl.n_cap.cross(g0) * f1) * (1.0 / det);
                    }
                    return p2 - pl.a_cap * z_off;
                };
                const Point pcap_m = solve_miter_pt(0.0);
                v_cap[k] = out.add_vertex(pcap_m);
                std::vector<Point> mpts(33);
                mpts[0] = pcap_m;
                for (int j = 1; j < 32; ++j)
                    mpts[j] = solve_miter_pt((0.5 * PI * j) / 32.0);
                mpts[32] = out.m_vertices[v_wall[k]].point;
                const NurbsCurve mc = NurbsCurve::create_interpolated(mpts, CurveNurbsKnotStyle::Chord, CurveInterpStyle::Occt);
                const auto [mt0, mt1] = mc.domain();
                q_arc[k] = add_edge_3d(Curve(mc), mt0, mt1, v_cap[k], v_wall[k]);
                continue;
            }
            // If this vertex lies between two arcs or lines, check if either incident item is a sphere corner (|r_spine| <= 10*tol):
            Point pcap_pt;
            int sphere_idx = -1;
            if (pl.items[k].is_circle && std::abs(pl.items[k].r_spine) <= 10.0 * tolerance)
                sphere_idx = int(k);
            else if (pl.items[prev].is_circle && std::abs(pl.items[prev].r_spine) <= 10.0 * tolerance)
                sphere_idx = int(prev);
            if (sphere_idx >= 0)
                pcap_pt = pl.items[sphere_idx].c_ctr;
            else
                pcap_pt = pl.items[k].e0 - pl.items[k].a_wall0 * r;
            // Share v_cap across both endpoints of a sphere corner (where R == r collapses the arc on cap to c_ctr!):
            if (sphere_idx >= 0 && k > 0 && sphere_idx == int(prev))
                v_cap[k] = v_cap[prev];
            else
                v_cap[k] = out.add_vertex(pcap_pt);
            const Point c_v = pl.items[k].e0 - pl.a_cap * r - pl.items[k].a_wall0 * r;
            q_arc[k] = add_edge_3d(Curve::circle(c_v, pl.a_cap, pl.items[k].a_wall0, r, 0.0, 0.5 * PI), 0.0, 0.5 * PI, v_cap[k], v_wall[k]);
        }
        // Fix wraparound if item m-1 was a sphere corner so v_cap[0] == v_cap[m-1]:
        if (m >= 2 && !has_miter[0] && pl.items[m - 1].is_circle && std::abs(pl.items[m - 1].r_spine) <= 10.0 * tolerance) {
            // Merge v_cap[m-1] into v_cap[0]:
            const int keep_v = v_cap[0], drop_v = v_cap[m - 1];
            if (keep_v != drop_v) {
                v_cap[m - 1] = keep_v;
                out.m_edges[q_arc[m - 1]].start_vertex = keep_v;
            }
        }

        std::vector<brep_make::Use> cap_uses;
        for (size_t k = 0; k < m; ++k) {
            const size_t next = (k + 1) % m;
            const WireItem& it = pl.items[k];
            const int vw0 = v_wall[k], vw1 = v_wall[next];
            const int vc0 = v_cap[k], vc1 = v_cap[next];
            const int qa0 = q_arc[k], qa1 = q_arc[next];
            const Point pw0 = out.m_vertices[vw0].point, pw1 = out.m_vertices[vw1].point;
            const Point pc0 = out.m_vertices[vc0].point, pc1 = out.m_vertices[vc1].point;

            // Create wall-contact edge (in WireItem's walking order vw0 -> vw1; store oriented wrt original edge in picked_wall_edge!):
            int e_on_wall = -1;
            if (!it.is_circle) {
                const double Lw = pw0.distance(pw1);
                e_on_wall = add_edge_3d(Curve::line(pw0, pw1), 0.0, Lw, vw0, vw1);
            } else {
                const Point cw_ctr = it.c_ctr - pl.a_cap * r;
                const Vector xw = (pw0 - cw_ctr) * (1.0 / it.c_rad);
                const Vector yw = (pl.n_cap * it.s_c).cross(xw);
                e_on_wall = add_edge_3d(Curve::circle(cw_ctr, xw, yw, it.c_rad, 0.0, it.sw_abs), 0.0, it.sw_abs, vw0, vw1);
            }
            picked_wall_edge[it.edge] = e_on_wall; // note: oriented along WireItem walk (which is it.fwd wrt old edge!)

            if (!it.is_circle) {
                const double Lc = pc0.distance(pc1);
                require(Lc > 10.0 * tolerance && (pc1 - pc0).dot(it.t0) > 0.0, "Cap line collapsed or reversed");
                const int e_on_cap = add_edge_3d(Curve::line(pc0, pc1), 0.0, Lc, vc0, vc1);
                cap_uses.push_back({e_on_cap, F, {}, {}, false});
                const bool neg_s = pl.side < 0.0;
                const Point c_ref = (neg_s ? it.e0 : it.e1) - pl.a_cap * r - it.a_wall0 * r;
                const Vector z_cyl = it.t0 * (-pl.side);
                const double vw0_uv = (pw0 - c_ref).dot(z_cyl), vw1_uv = (pw1 - c_ref).dot(z_cyl);
                const double vc0_uv = (pc0 - c_ref).dot(z_cyl), vc1_uv = (pc1 - c_ref).dot(z_cyl);
                const double vlo = std::min({vw0_uv, vw1_uv, vc0_uv, vc1_uv}), vhi = std::max({vw0_uv, vw1_uv, vc0_uv, vc1_uv});
                const int b_surf = out.add_surface(Surface::cylinder(c_ref, z_cyl, pl.a_cap, r, {0.0, 0.5 * PI, vlo, vhi}));
                built_faces.push_back(brep_make::face(out, b_surf, {{
                    {qa0, F, Point(0.0, vc0_uv, 0.0), Point(0.5 * PI, vw0_uv, 0.0), !has_miter[k]},
                    {e_on_wall, F, Point(0.5 * PI, vw0_uv, 0.0), Point(0.5 * PI, vw1_uv, 0.0), true},
                    {qa1, R, Point(0.5 * PI, vw1_uv, 0.0), Point(0.0, vc1_uv, 0.0), !has_miter[next]},
                    {e_on_cap, R, Point(0.0, vc1_uv, 0.0), Point(0.0, vc0_uv, 0.0), true}
                }}, tolerance));
            } else if (it.r_spine > 10.0 * tolerance) {
                const Vector er0 = (it.e0 - it.c_ctr) * (1.0 / it.c_rad);
                const Vector z_tor = pl.n_cap * it.s_c;
                const Vector y_tor = z_tor.cross(er0);
                double uc0_uv = has_miter[k] ? std::atan2((pc0 - it.c_ctr).dot(y_tor), (pc0 - it.c_ctr).dot(er0)) : 0.0;
                if (has_miter[k] && uc0_uv < -0.5 * PI)
                    uc0_uv += TAU;
                double uc1_uv = has_miter[next] ? std::atan2((pc1 - it.c_ctr).dot(y_tor), (pc1 - it.c_ctr).dot(er0)) : it.sw_abs;
                if (has_miter[next] && uc1_uv < uc0_uv)
                    uc1_uv += TAU;
                require(uc1_uv - uc0_uv > 1e-7 && uc1_uv - uc0_uv < TAU, "Cap arc collapsed or reversed");
                const Vector er_c0 = er0 * std::cos(uc0_uv) + y_tor * std::sin(uc0_uv);
                const int e_on_cap = add_edge_3d(Curve::circle(it.c_ctr, er_c0, z_tor.cross(er_c0), it.r_spine, 0.0, uc1_uv - uc0_uv), 0.0, uc1_uv - uc0_uv, vc0, vc1);
                cap_uses.push_back({e_on_cap, F, {}, {}, false});
                const double v_wall_uv = it.s_c > 0.0 ? 0.0 : PI;
                const double v_cap_uv = it.s_c > 0.0 ? (-pl.side > 0.0 ? 0.5 * PI : -0.5 * PI) : (-pl.side < 0.0 ? 0.5 * PI : 1.5 * PI);
                const double ulo = std::min({0.0, it.sw_abs, uc0_uv, uc1_uv}), uhi = std::max({0.0, it.sw_abs, uc0_uv, uc1_uv});
                const int b_surf = out.add_surface(Surface::torus(it.c_ctr - pl.a_cap * r, z_tor, er0, it.r_spine, r,
                    {ulo, uhi, std::min(v_cap_uv, v_wall_uv), std::max(v_cap_uv, v_wall_uv)}));
                built_faces.push_back(brep_make::face(out, b_surf, {{
                    {qa0, F, Point(uc0_uv, v_cap_uv, 0.0), Point(0.0, v_wall_uv, 0.0), !has_miter[k]},
                    {e_on_wall, F, Point(0.0, v_wall_uv, 0.0), Point(it.sw_abs, v_wall_uv, 0.0), true},
                    {qa1, R, Point(it.sw_abs, v_wall_uv, 0.0), Point(uc1_uv, v_cap_uv, 0.0), !has_miter[next]},
                    {e_on_cap, R, Point(uc1_uv, v_cap_uv, 0.0), Point(uc0_uv, v_cap_uv, 0.0), true}
                }}, tolerance));
            } else {
                // Sphere corner (R == r, s_c == +1, vc0 == vc1):
                require(vc0 == vc1 && it.s_c > 0.0 && m >= 2, "Invalid sphere corner");
                BRepEdge pole;
                pole.degenerated = true;
                pole.start_vertex = vc0;
                pole.end_vertex = vc0;
                pole.range = {0.0, it.sw_abs};
                pole.tolerance = tolerance;
                out.m_edges.push_back(pole);
                const int e_pole = int(out.m_edges.size()) - 1;
                const Vector er0 = (it.e0 - it.c_ctr) * (1.0 / it.c_rad);
                const double v_cap_uv = -pl.side > 0.0 ? 0.5 * PI : -0.5 * PI;
                const int b_surf = out.add_surface(Surface::sphere(it.c_ctr - pl.a_cap * r, pl.n_cap, er0, r,
                    {0.0, it.sw_abs, std::min(0.0, v_cap_uv), std::max(0.0, v_cap_uv)}));
                built_faces.push_back(brep_make::face(out, b_surf, {{
                    {qa0, F, Point(0.0, v_cap_uv, 0.0), Point(0.0, 0.0, 0.0), true},
                    {e_on_wall, F, Point(0.0, 0.0, 0.0), Point(it.sw_abs, 0.0, 0.0), true},
                    {qa1, R, Point(it.sw_abs, 0.0, 0.0), Point(it.sw_abs, v_cap_uv, 0.0), true},
                    {e_pole, R, Point(it.sw_abs, v_cap_uv, 0.0), Point(0.0, v_cap_uv, 0.0), true}
                }}, tolerance));
            }
        }
        require(!cap_uses.empty(), "Cap wire collapsed completely");
        replaced_cap_wire[{pl.fc, pl.wi}] = std::move(cap_uses);
    }

    // 3. Rebuild cap faces:
    for (int fc : cap_faces) {
        const Vector n_cap = f_out[fc].normalized();
        const Vector ref = std::abs(n_cap[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
        const Vector px = (ref - n_cap * ref.dot(n_cap)).normalized();
        const int p_surf = out.add_surface(Surface::plane(f_pt[fc], n_cap, px));
        const BRepOrientation fo = solid.face_orientation(fc);
        std::vector<std::vector<brep_make::Use>> loops;
        for (size_t wi = 0; wi < solid.m_faces[fc].wires.size(); ++wi) {
            if (replaced_cap_wire.count({fc, int(wi)})) {
                loops.push_back(replaced_cap_wire[{fc, int(wi)}]);
            } else {
                const BRepRef& wr = solid.m_faces[fc].wires[wi];
                const auto& raw_wes = solid.m_wires[wr.index].edges;
                const bool rev_loop = brep_compose(fo, wr.orientation) == R;
                std::vector<brep_make::Use> u_loop;
                for (size_t idx = 0; idx < raw_wes.size(); ++idx) {
                    const BRepRef& er = raw_wes[rev_loop ? (raw_wes.size() - 1 - idx) : idx];
                    const int ne = map_unpicked_edge(er.index);
                    const bool fwd = rev_loop ? (er.orientation != F) : (er.orientation == F);
                    u_loop.push_back({ne, fwd ? F : R, {}, {}, false});
                }
                loops.push_back(std::move(u_loop));
            }
        }
        built_faces.push_back(brep_make::face(out, p_surf, std::move(loops), tolerance));
    }

    // 4. Rebuild wall faces:
    for (int fw : wall_faces) {
        const BRepRef& wr = solid.m_faces[fw].wires[0];
        const auto& raw_wes = solid.m_wires[wr.index].edges;
        const bool rev_loop = brep_compose(solid.face_orientation(fw), wr.orientation) == R;
        // Map each coedge of fw to (new_edge, new_ori_in_3D_walk):
        struct WallCoedge { int ne; BRepOrientation ori; };
        std::vector<WallCoedge> wcs;
        for (size_t idx = 0; idx < raw_wes.size(); ++idx) {
            const BRepRef& er = raw_wes[rev_loop ? (raw_wes.size() - 1 - idx) : idx];
            const bool fwd_old = rev_loop ? (er.orientation != F) : (er.orientation == F);
            if (picked.count(er.index)) {
                wcs.push_back({picked_wall_edge[er.index], R});
            } else {
                wcs.push_back({map_unpicked_edge(er.index), fwd_old ? F : R});
            }
        }
        if (sfs[fw].kind() == Surface::Kind::Plane) {
            const Vector nw = f_out[fw].normalized();
            const Vector ref = std::abs(nw[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
            const Vector px = (ref - nw * ref.dot(nw)).normalized();
            const int w_surf = out.add_surface(Surface::plane(f_pt[fw], nw, px));
            std::vector<brep_make::Use> uses;
            for (const WallCoedge& wc : wcs)
                uses.push_back({wc.ne, wc.ori, {}, {}, false});
            built_faces.push_back(brep_make::face(out, w_surf, {std::move(uses)}, tolerance));
        } else {
            // Cylinder wall: check if full-turn (seam edge used twice) or partial arc (4 distinct edges):
            const Surface& oc = sfs[fw];
            const Vector zc = oc.z().normalized();
            const Point oc_o = oc.origin();
            const bool full_turn = (wcs[0].ne == wcs[2].ne) || (wcs[1].ne == wcs[3].ne);
            if (!full_turn) {
                Point arc_mid = f_pt[fw];
                for (const WallCoedge& wc : wcs) {
                    const Curve cc = out.edge_curve(wc.ne);
                    if (cc.kind() != Curve::Kind::Line) {
                        const auto [a0, a1] = cc.domain();
                        arc_mid = cc.point_at(0.5 * (a0 + a1));
                        break;
                    }
                }
                const Vector qm = (arc_mid - oc_o) - zc * (arc_mid - oc_o).dot(zc);
                const Vector xc = qm.normalized() * -1.0;
                const int w_surf = out.add_surface(Surface::cylinder(oc_o, zc, xc, oc.radius()));
                const Surface& cs = out.m_surfaces[w_surf];
                std::vector<brep_make::Use> uses;
                for (const WallCoedge& wc : wcs) {
                    const BRepEdge& ned = out.m_edges[wc.ne];
                    const Point p0 = out.m_vertices[wc.ori == F ? ned.start_vertex : ned.end_vertex].point;
                    const Point p1 = out.m_vertices[wc.ori == F ? ned.end_vertex : ned.start_vertex].point;
                    const auto [u0, v0] = cs.closest_parameters(p0);
                    const auto [u1, v1] = cs.closest_parameters(p1);
                    const bool is_nurbs = out.edge_curve(wc.ne).kind() == Curve::Kind::Nurbs;
                    uses.push_back({wc.ne, wc.ori, Point(u0, v0, 0.0), Point(u1, v1, 0.0), !is_nurbs});
                }
                built_faces.push_back(brep_make::face(out, w_surf, {std::move(uses)}, tolerance));
            } else {
                // Rotate wcs so wcs[1] and wcs[3] are the seam edge:
                std::vector<WallCoedge> rot = wcs;
                if (rot[0].ne == rot[2].ne)
                    std::rotate(rot.begin(), rot.begin() + 1, rot.end());
                require(rot[1].ne == rot[3].ne, "Cylinder wall seam mismatch");
                const int seam_e = rot[1].ne;
                const Point ps = out.m_vertices[out.m_edges[seam_e].start_vertex].point;
                const Vector xc = ((ps - oc_o) - zc * (ps - oc_o).dot(zc)).normalized();
                const Vector yc = zc.cross(xc);
                const int w_surf = out.add_surface(Surface::cylinder(oc_o, zc, xc, oc.radius()));
                const auto v_of = [&](const Point& p) { return (p - oc_o).dot(zc); };
                const BRepEdge& ce0 = out.m_edges[rot[0].ne];
                const Curve cc0 = out.edge_curve(rot[0].ne);
                const auto [c0a, c0b] = cc0.domain();
                const Vector tan0 = cc0.evaluate(rot[0].ori == F ? c0a : c0b, 1)[1] * (rot[0].ori == F ? 1.0 : -1.0);
                const bool plus_u = tan0.dot(yc) > 0.0;
                const double u_start = plus_u ? 0.0 : TAU, u_end = plus_u ? TAU : 0.0;
                const Point p0_start = out.m_vertices[ce0.start_vertex].point;
                const Point p2_start = out.m_vertices[out.m_edges[rot[2].ne].start_vertex].point;
                const double v0 = v_of(p0_start), v2 = v_of(p2_start);
                const bool s0 = cc0.kind() != Curve::Kind::Nurbs;
                const bool s1 = out.edge_curve(rot[1].ne).kind() != Curve::Kind::Nurbs;
                const bool s2 = out.edge_curve(rot[2].ne).kind() != Curve::Kind::Nurbs;
                built_faces.push_back(brep_make::face(out, w_surf, {{
                    {rot[0].ne, rot[0].ori, Point(u_start, v0, 0.0), Point(u_end, v0, 0.0), s0},
                    {rot[1].ne, rot[1].ori, Point(u_end, v0, 0.0), Point(u_end, v2, 0.0), s1},
                    {rot[2].ne, rot[2].ori, Point(u_end, v2, 0.0), Point(u_start, v2, 0.0), s2},
                    {rot[3].ne, rot[3].ori, Point(u_start, v2, 0.0), Point(u_start, v0, 0.0), s1}
                }}, tolerance));
            }
        }
    }

    brep_make::solid(out, built_faces, "Square rim fillet");
    return out;
}

bool all_planar_convex(const BRep& solid, double tol) {
    if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1 || solid.face_count() < 4)
        return false;
    for (int e = 0; e < solid.edge_count(); ++e)
        if (!solid.m_edges[e].degenerated && (solid.m_edges[e].curve_3d_index < 0 || solid.edge_curve(e).kind() != Curve::Kind::Line))
            return false;
    for (int f = 0; f < solid.face_count(); ++f) {
        if (solid.m_faces[f].wires.size() != 1)
            return false;
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() != Surface::Kind::Plane)
            return false;
        const Vector n = s.normal_at(0, 0) * (solid.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
        for (const BRepVertex& v : solid.m_vertices)
            if (n.dot(v.point - s.origin()) > 10.0 * tol)
                return false;
    }
    return true;
}

bool all_convex_sharp_edges_rounded(const BRep& solid, const std::vector<Edge>& edges, double& r_out, double tol) {
    if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1 || edges.empty())
        return false;
    const double r = edges[0].radius;
    if (r <= 10.0 * tol)
        return false;
    std::set<int> picked;
    for (const Edge& e : edges) {
        if (e.radius_end >= 0.0 || std::abs(e.radius - r) > 1e-12)
            return false;
        picked.insert(e.edge);
    }
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
        const Surface rec = raw.kind() == Surface::Kind::Nurbs ? Surface::recognized(raw.nurbs(), 1e-8) : raw;
        if (rec.kind() == Surface::Kind::Plane)
            continue;
        if (rec.kind() == Surface::Kind::Cylinder || rec.kind() == Surface::Kind::Sphere || rec.kind() == Surface::Kind::Cone) {
            if ((solid.face_orientation(f) == BRepOrientation::Forward) != rec.right_handed())
                return false;
            continue;
        }
        return false;
    }
    int sharp_count = 0;
    for (int ei = 0; ei < solid.edge_count(); ++ei) {
        if (solid.m_edges[ei].degenerated || solid.m_edges[ei].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> beside = solid.edge_faces(ei);
        if (beside.size() != 2 || beside[0].index == beside[1].index)
            continue;
        const Spine sp = brep_edge_frame::spine(solid, ei);
        const auto [t0, t1] = sp.curve.domain();
        const Station mid = brep_edge_frame::station(sp, 0.5 * (t0 + t1));
        if (mid.n[0].cross(mid.n[1]).magnitude() <= 1e-6)
            continue;
        if (!picked.count(ei) || mid.g[1].dot(mid.n[0]) >= -1e-6)
            return false;
        ++sharp_count;
    }
    if (sharp_count < 3)
        return false;
    r_out = r;
    return true;
}

bool try_swallow_narrow_face(const BRep& solid, const brep_classify::Solid& classified, const std::vector<Edge>& edges, size_t bad_idx, double tol, BRep& out) {
    const Edge& bad = edges[bad_idx];
    if (bad.radius_end >= 0.0 || bad.radius <= 10.0 * tol)
        return false;
    const std::vector<BRepRef> bf = solid.edge_faces(bad.edge);
    if (bf.size() != 2 || bf[0].index == bf[1].index)
        return false;
    for (size_t j = 0; j < edges.size(); ++j) {
        if (j == bad_idx || edges[j].edge == bad.edge || edges[j].radius_end >= 0.0 || std::abs(edges[j].radius - bad.radius) > 1e-12)
            continue;
        const std::vector<BRepRef> of = solid.edge_faces(edges[j].edge);
        if (of.size() != 2 || of[0].index == of[1].index)
            continue;
        int f_mid = -1;
        for (const BRepRef& r1 : bf)
            for (const BRepRef& r2 : of)
                if (r1.index == r2.index)
                    f_mid = r1.index;
        if (f_mid < 0)
            continue;
        const int f_a = bf[0].index == f_mid ? bf[1].index : bf[0].index;
        const int f_b = of[0].index == f_mid ? of[1].index : of[0].index;
        if (f_a == f_b)
            continue;
        bool third_on_mid = false;
        for (size_t k = 0; k < edges.size() && !third_on_mid; ++k) {
            if (k == bad_idx || k == j)
                continue;
            for (const BRepRef& rk : solid.edge_faces(edges[k].edge))
                if (rk.index == f_mid)
                    third_on_mid = true;
        }
        if (third_on_mid)
            continue;
        try {
            const Spine sa = brep_edge_frame::spine(solid, bad.edge);
            const Spine sb = brep_edge_frame::spine(solid, edges[j].edge);
            const int ka = sa.face[0] == f_a ? 0 : 1;
            const int kb = sb.face[0] == f_b ? 0 : 1;
            const auto [ta0, ta1] = sa.curve.domain();
            const auto [tb0, tb1] = sb.curve.domain();
            const bool same_dir = sa.curve.evaluate(0.5 * (ta0 + ta1), 1)[1].dot(sb.curve.evaluate(0.5 * (tb0 + tb1), 1)[1]) >= 0.0;
            Spine sm;
            sm.face = {f_a, f_b};
            sm.surface = {sa.surface[ka], sb.surface[kb]};
            for (Surface& s : sm.surface)
                if (s.kind() == Surface::Kind::Plane) {
                    s.set_domain(0, -1e5, 1e5);
                    s.set_domain(1, -1e5, 1e5);
                }
            sm.out = {sa.out[ka], sb.out[kb]};
            sm.use = {sa.use[ka], same_dir ? sb.use[kb] : -sb.use[kb]};

            const auto meet = [&](double t, Point& pt_out) -> bool {
                const Point e0 = sa.curve.point_at(t);
                const Vector tan = sa.curve.evaluate(t, 1)[1].normalized();
                Point p = e0;
                Vector n0, n1;
                double worst = 1e300;
                for (int it = 0; it < 30 && worst > 1e-13; ++it) {
                    const double f0 = off(sm, 0, p, e0, n0), f1 = off(sm, 1, p, e0, n1), f2 = (p - e0).dot(tan);
                    worst = std::max({std::abs(f0), std::abs(f1), std::abs(f2)});
                    if (worst <= 1e-13)
                        break;
                    const Vector a = n1.cross(tan), b = tan.cross(n0), d = n0.cross(n1);
                    const double det = n0.dot(a);
                    if (std::abs(det) <= 1e-12)
                        return false;
                    p = p - (a * f0 + b * f1 + d * f2) * (1.0 / det);
                }
                pt_out = p;
                return worst <= 1e-9;
            };
            if (sa.curve.kind() == Curve::Kind::Line && sm.surface[0].kind() == Surface::Kind::Plane && sm.surface[1].kind() == Surface::Kind::Plane) {
                Point p0, p1;
                if (!meet(ta0, p0) || !meet(ta1, p1) || p0.distance(p1) <= tol)
                    continue;
                sm.curve = Curve::line(p0, p1);
            } else {
                std::vector<Point> pts;
                std::vector<double> params;
                bool ok = true;
                for (int k = 0; k <= 16 && ok; ++k) {
                    const double t = ta0 + (ta1 - ta0) * k / 16.0;
                    Point pk;
                    ok = meet(t, pk);
                    pts.push_back(pk);
                    params.push_back(t);
                }
                if (!ok)
                    continue;
                sm.curve = Curve::recognized(NurbsCurve::create_interpolated(pts, params), 1e-8);
            }

            Point p_mid;
            Vector n_mid;
            if (!brep_near::face_interior_sample(solid, f_mid, p_mid, n_mid))
                p_mid = sa.curve.point_at(0.5 * (ta0 + ta1));
            const auto [tm0, tm1] = sm.curve.domain();
            const double tm = 0.5 * (tm0 + tm1);
            const Station st = brep_edge_frame::station(sm, tm);
            const bool conv = st.g[1].dot(st.n[0]) < 0.0;
            const Cross cb = ball(sm, tm, bad.radius, conv);
            const auto [u0, v0] = sm.surface[0].closest_parameters(cb.p);
            const Vector np0 = sm.surface[0].normal_at(u0, v0) * sm.out[0];
            const Point c_ball = cb.p + np0 * (conv ? -bad.radius : bad.radius);
            const Point p_proj = p_mid - st.t * (p_mid - c_ball).dot(st.t);
            const double sign_dir = (p_proj - c_ball).dot(st.n[0] + st.n[1]) * (conv ? 1.0 : -1.0);
            if (p_proj.distance(c_ball) <= bad.radius + tol || sign_dir <= 0.0)
                continue;

            const Tool merged_tool = brep_blend::wedge(solid, sm, bad.edge, [&](double t) { return ball(sm, t, bad.radius, conv); }, tol, &classified);
            const BRep next_solid = brep_blend::applied(solid, {merged_tool}, {}, "A rounded solid", tol);
            if (edges.size() == 2) {
                out = next_solid;
                return true;
            }
            std::vector<Edge> remapped;
            for (size_t k = 0; k < edges.size(); ++k) {
                if (k == bad_idx || k == j)
                    continue;
                const Curve ck = solid.edge_curve(edges[k].edge);
                const Point mk = ck.point_at(0.5 * (ck.domain().first + ck.domain().second));
                remapped.push_back({brep_edge_frame::edge_at(next_solid, mk, 100.0 * tol), edges[k].radius, edges[k].radius_end});
            }
            out = fillet(next_solid, remapped, tol);
            return true;
        } catch (const std::exception&) {
        }
    }
    return false;
}

NurbsSurface extend_nurbs_surface(NurbsSurface s, double frac) {
    if (!s.is_valid())
        return s;
    for (int dir = 0; dir < 2; ++dir) {
        if (s.is_closed(dir) || s.is_periodic(dir))
            continue;
        const auto [d0, d1] = s.domain(dir);
        const double pad = frac * (d1 - d0);
        if (pad <= 0.0)
            continue;
        const int other = 1 - dir, size = s.cv_size();
        NurbsCurve crv(size * s.m_cv_count[other], false, s.m_order[dir], s.m_cv_count[dir]);
        crv.m_nurbsknot = s.m_nurbsknot[dir];
        double* dst = crv.m_cv.data();
        for (int i = 0; i < s.m_cv_count[dir]; ++i)
            for (int j = 0; j < s.m_cv_count[other]; ++j, dst += size)
                std::copy_n(&s.m_cv[dir ? j * s.m_cv_stride[0] + i * s.m_cv_stride[1] : i * s.m_cv_stride[0] + j * s.m_cv_stride[1]], size, dst);
        if (!crv.extend(d0 - pad, d1 + pad))
            continue;
        const int count = crv.m_cv_count, row = size * (dir ? count : s.m_cv_count[1]);
        std::vector<double> cvs(static_cast<size_t>(count) * s.m_cv_count[other] * size);
        for (int i = 0; i < count; ++i) {
            const double* src = crv.cv(i);
            for (int j = 0; j < s.m_cv_count[other]; ++j)
                std::copy_n(&src[j * size], size, &cvs[dir ? j * row + i * size : i * row + j * size]);
        }
        s.m_order[dir] = crv.m_order;
        s.m_cv_count[dir] = count;
        s.m_cv_stride[0] = row;
        s.m_cv_stride[1] = size;
        s.m_nurbsknot[dir] = crv.m_nurbsknot;
        s.m_cv = std::move(cvs);
        s.m_mesh = Mesh();
        s.m_mesh_key.clear();
    }
    return s;
}

Surface recognize_any_surface(const BRep& b, int f) {
    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];
    if (raw.kind() != Surface::Kind::Nurbs && raw.kind() != Surface::Kind::Extrusion && raw.kind() != Surface::Kind::Revolution)
        return raw;
    Surface rec = Surface::recognized(raw.nurbs(), 1e-9);
    return rec.kind() == Surface::Kind::Nurbs ? raw : rec;
}

bool on_face_rim(const BRep& b, int face, int except, const Point& x, double tol) {
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& e : b.m_wires[w.index].edges) {
            if (e.index == except || b.m_edges[e.index].curve_3d_index < 0)
                continue;
            const Curve c = b.edge_curve(e.index);
            const auto [t0, t1] = c.domain();
            if (c.point_at(std::clamp(c.closest_parameter(x), t0, t1)).distance(x) < tol)
                return true;
        }
    return false;
}

/// Hold each edge of a sewn wedge to within twice its distance off the nearest of the faces a rail may run on.
void hold_rails_to_faces(BRep& wedge, const std::vector<Surface>& faces, double tol) {
    for (int k = 0; k < wedge.edge_count(); ++k) {
        BRepEdge& e = wedge.m_edges[k];
        if (e.curve_3d_index < 0)
            continue;
        const Curve c = wedge.edge_curve(k);
        std::vector<double> at;
        if (c.kind() == Curve::Kind::Nurbs) {
            const std::vector<double>& knots = c.nurbs().m_nurbsknot;
            for (size_t i = 1; i < knots.size(); ++i)
                for (int q = 1; q < 4 && knots[i - 1] < knots[i]; ++q)
                    at.push_back(knots[i - 1] + (knots[i] - knots[i - 1]) * q / 4);
        } else
            for (int q = 1; q < 32; ++q)
                at.push_back(c.domain().first + (c.domain().second - c.domain().first) * q / 32);
        double worst = 0.0;
        for (double t : at) {
            const Point x = c.point_at(t);
            double least = 1e300;
            for (const Surface& face : faces)
                least = std::min(least, face.distance(x));
            worst = std::max(worst, least);
        }
        if (worst > tol && worst < 1e-3)
            e.tolerance = std::max(e.tolerance, 2.0 * worst);
    }
}

bool append_wedge_segment(const std::function<Cross(double)>& eval_cross, double u0, double u1, double beyond, double tol, std::vector<BRep>& sheets, int depth = 0, const bool* allow_kink_split = nullptr) {
    const auto apex_of = [beyond](const Cross& x) {
        const Point middle = x.p + (x.q - x.p) * 0.5;
        return x.w + (x.w - middle) * beyond;
    };
    const auto weighted = [&](double u) {
        const Cross x = eval_cross(u);
        return std::vector<Point>{x.p, x.q, apex_of(x), Point(x.w[0] * x.weight, x.w[1] * x.weight, x.w[2] * x.weight), Point(x.weight, 0.0, 0.0)};
    };
    std::array<Vector, 5> d0{}, d1{};
    const double du = 1e-3 * (u1 - u0);
    std::array<std::vector<Point>, 5> s0, s1;
    for (int j = 0; j < 5; ++j) {
        s0[j] = weighted(u0 + j * du);
        s1[j] = weighted(u1 - j * du);
    }
    for (int i = 0; i < 5; ++i) {
        d0[i] = (Vector(s0[0][i][0], s0[0][i][1], s0[0][i][2]) * -25.0 + Vector(s0[1][i][0], s0[1][i][1], s0[1][i][2]) * 48.0
            + Vector(s0[2][i][0], s0[2][i][1], s0[2][i][2]) * -36.0 + Vector(s0[3][i][0], s0[3][i][1], s0[3][i][2]) * 16.0
            + Vector(s0[4][i][0], s0[4][i][1], s0[4][i][2]) * -3.0) * (1.0 / (12.0 * du));
        d1[i] = (Vector(s1[0][i][0], s1[0][i][1], s1[0][i][2]) * 25.0 + Vector(s1[1][i][0], s1[1][i][1], s1[1][i][2]) * -48.0
            + Vector(s1[2][i][0], s1[2][i][1], s1[2][i][2]) * 36.0 + Vector(s1[3][i][0], s1[3][i][1], s1[3][i][2]) * -16.0
            + Vector(s1[4][i][0], s1[4][i][1], s1[4][i][2]) * 3.0) * (1.0 / (12.0 * du));
    }
    std::array<NurbsCurve, 5> rails;
    const double h_min = (u1 - u0) / 512.0;
    std::vector<double> parameters;
    if (u0 < -1e-5 && u1 > 1e-5) {
        parameters.push_back(u0);
        if (-u0 > 2.0 * h_min)
            parameters.push_back(0.5 * u0);
    }
    const double core_a = (u0 < -1e-5 && u1 > 1e-5) ? 0.0 : u0;
    const double core_b = (u0 < 1.0 - 1e-5 && u1 > 1.0 + 1e-5) ? 1.0 : u1;
    for (int j = 0; j <= 8; ++j)
        parameters.push_back(core_a + (core_b - core_a) * j / 8);
    if (u0 < 1.0 - 1e-5 && u1 > 1.0 + 1e-5) {
        if (u1 - 1.0 > 2.0 * h_min)
            parameters.push_back(0.5 * (1.0 + u1));
        parameters.push_back(u1);
    }
    std::vector<std::vector<Point>> cached(parameters.size());
    for (size_t j = 0; j < parameters.size(); ++j)
        cached[j] = weighted(parameters[j]);
    double prev_off = 1e300;
    for (int round = 0;; ++round) {
        const int m_seg = static_cast<int>(parameters.size()) - 1;
        if (m_seg > 512)
            return false;
        std::array<std::vector<Point>, 5> points;
        for (int i = 0; i < 5; ++i) {
            points[i].resize(m_seg + 1);
            for (int j = 0; j <= m_seg; ++j)
                points[i][j] = cached[j][i];
            rails[i] = NurbsCurve::create_interpolated_with_end_derivatives(points[i], parameters, d0[i], d1[i]);
        }
        std::vector<std::vector<Point>> mids(m_seg);
        for (int j = 0; j < m_seg; ++j)
            mids[j] = weighted(0.5 * (parameters[j] + parameters[j + 1]));
        for (int i = 4; i >= 0; --i) {
            const double rail_tol = i == 2 ? 100.0 * tol : 0.15 * tol;
            auto eval_err = [&](const NurbsCurve& crv) {
                double mx = 0.0;
                for (int j = 0; j < m_seg; ++j) {
                    const double uu = 0.5 * (parameters[j] + parameters[j + 1]);
                    const auto& x = mids[j];
                    if (i == 3) {
                        const Point p3 = crv.point_at(uu);
                        const double om = std::max(1e-12, rails[4].point_at(uu)[0]), xom = std::max(1e-12, x[4][0]);
                        mx = std::max(mx, Point(p3[0] / om, p3[1] / om, p3[2] / om).distance(Point(x[3][0] / xom, x[3][1] / xom, x[3][2] / xom)));
                    } else {
                        mx = std::max(mx, crv.point_at(uu).distance(x[i]));
                    }
                }
                return mx;
            };
            const double err = eval_err(rails[i]);
            if (err >= rail_tol || !rails[i].is_valid()) {
                NurbsCurve alt = NurbsCurve::create_interpolated(points[i], parameters);
                if (alt.is_valid()) {
                    const double alt_err = eval_err(alt);
                    if (!rails[i].is_valid() || alt_err < err)
                        rails[i] = std::move(alt);
                }
            }
        }
        const double accept = (round >= 6 ? 25.0 : round >= 5 ? 10.0 : round >= 4 ? 2.0 : round >= 3 ? 0.5 : 0.15) * tol;
        double off_max = 0.0;
        int j_max = 0;
        std::vector<bool> split_seg(m_seg, false);
        bool any_split = false;
        for (int j = 0; j < m_seg; ++j) {
            const double uu = 0.5 * (parameters[j] + parameters[j + 1]);
            const auto& x = mids[j];
            double seg_err = 0.0;
            for (int i = 0; i < 5; ++i) {
                double d_i = 0.0;
                if (i == 3) {
                    const Point p3 = rails[3].point_at(uu);
                    const double om = std::max(1e-12, rails[4].point_at(uu)[0]), xom = std::max(1e-12, x[4][0]);
                    d_i = Point(p3[0] / om, p3[1] / om, p3[2] / om).distance(Point(x[3][0] / xom, x[3][1] / xom, x[3][2] / xom));
                } else {
                    d_i = rails[i].point_at(uu).distance(x[i]);
                }
                if (i != 2 || d_i >= 100.0 * tol)
                    seg_err = std::max(seg_err, i == 2 ? d_i * 0.001 : d_i);
            }
            if (seg_err > off_max) {
                off_max = seg_err;
                j_max = j;
            }
            if (seg_err >= accept && (parameters[j + 1] - parameters[j]) > 1.01 * h_min) {
                split_seg[j] = true;
                any_split = true;
            }
        }
        if (!any_split || (round >= 3 && off_max < 20.0 * tol && off_max > 0.65 * prev_off)) {
            if (!any_split && depth < 3 && off_max >= 30.0 * tol && m_seg >= 4 && allow_kink_split && *allow_kink_split) {
                const double ka = parameters[std::max(0, j_max - 2)];
                const double kb = parameters[std::min(m_seg, j_max + 3)];
                const double eps = 0.05 * (kb - ka);
                if (eps > 1e-12) {
                    const auto deriv3 = [&](double ua, double ub) {
                        const Cross ca = eval_cross(ua), cb = eval_cross(ub);
                        const double inv = 1.0 / (ub - ua);
                        return std::array<Vector, 3>{(cb.p - ca.p) * inv, (cb.q - ca.q) * inv, (cb.w - ca.w) * inv};
                    };
                    const auto vl = deriv3(ka, ka + eps), vr = deriv3(kb - eps, kb);
                    const std::array<Vector, 3> dv{vr[0] - vl[0], vr[1] - vl[1], vr[2] - vl[2]};
                    const double dv2 = dv[0].dot(dv[0]) + dv[1].dot(dv[1]) + dv[2].dot(dv[2]);
                    if (dv2 > 1e-4) {
                        double a = ka + eps, b = kb - eps;
                        const double delta = std::max(1e-5 * (u1 - u0), 1e-7);
                        for (int bi = 0; bi < 18; ++bi) {
                            const double mid = 0.5 * (a + b);
                            const auto tm = deriv3(mid - delta, mid + delta);
                            const double num = (tm[0] - vl[0]).dot(dv[0]) + (tm[1] - vl[1]).dot(dv[1]) + (tm[2] - vl[2]).dot(dv[2]);
                            if (num < 0.5 * dv2)
                                a = mid;
                            else
                                b = mid;
                        }
                        const double u_kink = 0.5 * (a + b);
                        const double loc_h = std::max(0.1 * h_min, 4.0 * delta);
                        const Cross c_k0 = eval_cross(u0), c_kk = eval_cross(u_kink), c_k1 = eval_cross(u1);
                        const double min_arm = std::min(
                            std::max(c_kk.p.distance(c_k0.p), c_kk.q.distance(c_k0.q)),
                            std::max(c_kk.p.distance(c_k1.p), c_kk.q.distance(c_k1.q)));
                        const double min_split_len = 0.25 * std::max(c_kk.p.distance(c_kk.q), 100.0 * tol);
                        if (min_arm >= min_split_len && u_kink > u0 + std::max(2.0 * h_min, 2.0 * loc_h) && u_kink < u1 - std::max(2.0 * h_min, 2.0 * loc_h)) {
                            const auto v_loc_l = deriv3(u_kink - 2.0 * loc_h, u_kink - loc_h);
                            const auto v_loc_r = deriv3(u_kink + loc_h, u_kink + 2.0 * loc_h);
                            const std::array<Vector, 3> dv_loc{v_loc_r[0] - v_loc_l[0], v_loc_r[1] - v_loc_l[1], v_loc_r[2] - v_loc_l[2]};
                            const double dv_loc2 = dv_loc[0].dot(dv_loc[0]) + dv_loc[1].dot(dv_loc[1]) + dv_loc[2].dot(dv_loc[2]);
                            if (dv_loc2 >= 0.25 * dv2) {
                                std::vector<BRep> sub_sheets;
                                if (append_wedge_segment(eval_cross, u0, u_kink, beyond, tol, sub_sheets, depth + 1, allow_kink_split)
                                    && append_wedge_segment(eval_cross, u_kink, u1, beyond, tol, sub_sheets, depth + 1, allow_kink_split)) {
                                    for (BRep& s : sub_sheets)
                                        sheets.push_back(std::move(s));
                                    return true;
                                }
                            }
                        }
                    }
                }
            }
            if (off_max >= std::max(500.0 * tol, 1e-3))
                return false;
            break;
        }
        prev_off = off_max;
        for (bool graded = true; graded;) {
            graded = false;
            for (int j = 0; j < m_seg; ++j) {
                if (!split_seg[j])
                    continue;
                const double wj = parameters[j + 1] - parameters[j];
                if (j > 0 && !split_seg[j - 1] && (parameters[j] - parameters[j - 1]) > 2.01 * wj) {
                    split_seg[j - 1] = true;
                    graded = true;
                }
                if (j + 1 < m_seg && !split_seg[j + 1] && (parameters[j + 2] - parameters[j + 1]) > 2.01 * wj) {
                    split_seg[j + 1] = true;
                    graded = true;
                }
            }
        }
        std::vector<double> next_p;
        std::vector<std::vector<Point>> next_c;
        next_p.reserve(2 * m_seg + 1);
        next_c.reserve(2 * m_seg + 1);
        for (int j = 0; j < m_seg; ++j) {
            next_p.push_back(parameters[j]);
            next_c.push_back(std::move(cached[j]));
            if (split_seg[j]) {
                next_p.push_back(0.5 * (parameters[j] + parameters[j + 1]));
                next_c.push_back(std::move(mids[j]));
            }
        }
        next_p.push_back(parameters[m_seg]);
        next_c.push_back(std::move(cached[m_seg]));
        parameters = std::move(next_p);
        cached = std::move(next_c);
    }
    const Cross c_u0 = eval_cross(u0), c_um = eval_cross(0.5 * (u0 + u1)), c_u1 = eval_cross(u1);
    const bool pinch_0 = c_u0.p.distance(c_u0.q) <= tol;
    const bool pinch_1 = c_u1.p.distance(c_u1.q) <= tol;
    const bool pole_p = !pinch_0 && !pinch_1 && c_u0.p.distance(c_u1.p) <= tol && c_u0.p.distance(c_um.p) <= tol;
    const bool pole_q = !pinch_0 && !pinch_1 && !pole_p && c_u0.q.distance(c_u1.q) <= tol && c_u0.q.distance(c_um.q) <= tol;
    if (pole_p || pole_q) {
        const Point pole = pole_q ? c_u0.q : c_u0.p;
        const Point ap0 = apex_of(c_u0), ap1 = apex_of(c_u1);
        NurbsCurve line_ap = Curve::line(ap0, ap1).nurbs();
        line_ap.set_domain(u0, u1);
        rails[2] = line_ap;
        for (int i = 0; i < rails[0].cv_count(); ++i)
            rails[pole_q ? 1 : 0].set_cv(i, pole);
    }
    if (pinch_0) {
        for (int r_i = 0; r_i < 3; ++r_i)
            rails[r_i].set_cv(0, c_u0.p);
    }
    if (pinch_1) {
        const int last_cv = rails[0].cv_count() - 1;
        for (int r_i = 0; r_i < 3; ++r_i)
            rails[r_i].set_cv(last_cv, c_u1.p);
    }
    NurbsSurface conics(3, true, rails[0].order(), 3, rails[0].cv_count(), 3);
    for (int i = 0; i < conics.nurbsknot_count(0); ++i)
        conics.set_nurbsknot(0, i, rails[0].nurbsknot(i));
    for (int j = 0; j < 4; ++j)
        conics.set_nurbsknot(1, j, j < 2 ? 0.0 : 1.0);
    for (int i = 0; i < rails[0].cv_count(); ++i) {
        if (pinch_0 && i == 0) {
            conics.set_cv(0, 0, c_u0.p);
            conics.set_cv(0, 1, c_u0.p);
            conics.set_cv(0, 2, c_u0.p);
            conics.set_weight(0, 1, 1.0);
            continue;
        }
        if (pinch_1 && i + 1 == rails[0].cv_count()) {
            conics.set_cv(i, 0, c_u1.p);
            conics.set_cv(i, 1, c_u1.p);
            conics.set_cv(i, 2, c_u1.p);
            conics.set_weight(i, 1, 1.0);
            continue;
        }
        const Point w = rails[3].get_cv(i);
        const double omega = rails[4].get_cv(i)[0];
        if (omega <= 0.0)
            return false;
        conics.set_cv(i, 0, pole_p ? c_u0.p : rails[0].get_cv(i));
        conics.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega));
        conics.set_cv(i, 2, pole_q ? c_u0.q : rails[1].get_cv(i));
        conics.set_weight(i, 1, omega);
    }
    sheets.push_back(brep_sew::face(conics, tol));
    if (pole_q)
        sheets.push_back(brep_sweep::face(brep_sweep::polygon({c_u0.q, apex_of(c_u0), apex_of(c_u1)}), {}, tol));
    else
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[1], rails[2]), tol));
    if (pole_p)
        sheets.push_back(brep_sweep::face(brep_sweep::polygon({c_u0.p, apex_of(c_u1), apex_of(c_u0)}), {}, tol));
    else
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[2], rails[0]), tol));
    return true;
}

Curve end_conic_arc(const Cross& x) {
    const Point m = x.p + (x.q - x.p) * 0.5;
    const double sag = x.weight / (1.0 + x.weight);
    if (std::abs(x.p.distance(x.w) - x.q.distance(x.w)) < 1e-8 * x.p.distance(x.q) && x.weight < 1.0 && std::abs(x.weight - x.p.distance(m) / x.p.distance(x.w)) < 1e-8)
        return brep_sweep::arc(x.p, m + (x.w - m) * sag, x.q);
    NurbsCurve c(3, true, 3, 3);
    for (int i = 0; i < 4; ++i)
        c.set_nurbsknot(i, i < 2 ? 0.0 : 1.0);
    c.set_cv(0, x.p);
    c.set_cv_4d(1, x.w[0] * x.weight, x.w[1] * x.weight, x.w[2] * x.weight, x.weight);
    c.set_cv(2, x.q);
    return Curve(c);
}

bool try_open_end_capped_wedge(const BRep& solid, const brep_classify::Solid& classified, const std::vector<Edge>& edges, size_t idx, const Spine& s, bool convex, Tool& tool_out, double tol) {
    if (edges[idx].radius_end >= 0.0 || edges[idx].radius <= 10.0 * tol)
        return false;
    const int e_id = edges[idx].edge;
    const BRepEdge& be = solid.m_edges[e_id];
    if (be.start_vertex == be.end_vertex)
        return false;
    const double r = edges[idx].radius;
    const auto [t0, t1] = s.curve.domain();
    const std::array<Cross, 2> orig_ends{ball(s, t0, r, convex), ball(s, t1, r, convex)};
    std::array<bool, 2> orig_open{false, false};
    const auto harmless = convex ? brep_classify::State::Outside : brep_classify::State::Inside;
    for (int end = 0; end < 2; ++end) {
        const Cross& x = orig_ends[end];
        if (x.p.distance(x.q) <= tol)
            continue;
        if (s.curve.kind() != Curve::Kind::Nurbs) {
            const Vector d = s.curve.evaluate(end ? t1 : t0, 1)[1] * (end ? 1.0 : -1.0);
            const double reach = std::max(x.e.distance(x.p), x.e.distance(x.q));
            if (reach > tol && brep_classify::point(classified, x.p + (x.q - x.p) * 0.5 + d.normalized() * (0.01 * reach), tol) == harmless)
                continue;
        }
        orig_open[end] = !on_face_rim(solid, s.face[0], e_id, x.p, tol) || !on_face_rim(solid, s.face[1], e_id, x.q, tol);
    }
    if (!orig_open[0] && !orig_open[1])
        return false;

    std::array<bool, 2> ext{false, false};
    std::array<double, 2> dt{0.0, 0.0};
    std::array<Point, 2> cap_v;
    std::array<Vector, 2> cap_n;
    for (int end = 0; end < 2; ++end) {
        if (!orig_open[end])
            continue;
        const int v_end = end ? be.end_vertex : be.start_vertex;
        bool shared = false;
        for (size_t j = 0; j < edges.size() && !shared; ++j)
            if (j != idx) {
                const BRepEdge& oj = solid.m_edges[edges[j].edge];
                shared = oj.start_vertex == v_end || oj.end_vertex == v_end;
            }
        if (shared)
            continue;
        const Point V = solid.m_vertices[v_end].point;
        const Vector vel = s.curve.evaluate(end ? t1 : t0, 1)[1] * (end ? 1.0 : -1.0);
        const double speed = vel.magnitude();
        if (speed <= 1e-12)
            return false;
        const Vector d = vel * (1.0 / speed);
        std::set<int> adj[2];
        for (int oe = 0; oe < solid.edge_count(); ++oe) {
            if (oe == e_id || solid.m_edges[oe].degenerated)
                continue;
            if (solid.m_edges[oe].start_vertex != v_end && solid.m_edges[oe].end_vertex != v_end)
                continue;
            const std::vector<BRepRef> ef = solid.edge_faces(oe);
            for (int k = 0; k < 2; ++k)
                if (std::any_of(ef.begin(), ef.end(), [&](const BRepRef& r_f) { return r_f.index == s.face[k]; }))
                    for (const BRepRef& r_f : ef)
                        if (r_f.index != s.face[0] && r_f.index != s.face[1])
                            adj[k].insert(r_f.index);
        }
        int fc_found = -1;
        Vector n_found(0, 0, 0);
        for (int fc : adj[0]) {
            if (!adj[1].count(fc) || recognize_any_surface(solid, fc).kind() != Surface::Kind::Plane)
                continue;
            const Surface& raw_fc = solid.m_surfaces[solid.m_faces[fc].surface_index];
            const auto [uc, vc] = raw_fc.closest_parameters(V);
            const Vector n_cap = (raw_fc.normal_at(uc, vc) * (solid.face_orientation(fc) == F ? 1.0 : -1.0)).normalized();
            if (n_cap.dot(d) > 0.1) {
                fc_found = fc;
                n_found = n_cap;
                break;
            }
        }
        if (fc_found < 0)
            continue;
        const Cross& xe = orig_ends[end];
        const double reach = std::max({r, xe.e.distance(xe.p), xe.e.distance(xe.q), xe.e.distance(xe.w)});
        const double behind = std::max({0.0, -(xe.e - V).dot(n_found), -(xe.p - V).dot(n_found), -(xe.q - V).dot(n_found), -(xe.w - V).dot(n_found)});
        dt[end] = (behind + 0.75 * reach) / (speed * n_found.dot(d));
        cap_v[end] = V;
        cap_n[end] = n_found;
        ext[end] = true;
    }
    if (!ext[0] && !ext[1])
        return false;
    try {
        Spine s_ext = s;
        const Point mid_pt = s.curve.point_at(0.5 * (t0 + t1));
        for (int k = 0; k < 2; ++k) {
            if (s_ext.surface[k].kind() == Surface::Kind::Plane) {
                s_ext.surface[k].set_domain(0, -1e5, 1e5);
                s_ext.surface[k].set_domain(1, -1e5, 1e5);
            } else if (s_ext.surface[k].kind() == Surface::Kind::Nurbs || s_ext.surface[k].kind() == Surface::Kind::Extrusion || s_ext.surface[k].kind() == Surface::Kind::Revolution) {
                Surface rec = Surface::recognized(s_ext.surface[k].nurbs(), 1e-9);
                if (rec.kind() != Surface::Kind::Nurbs) {
                    const auto [ur, vr] = s.surface[k].closest_parameters(mid_pt);
                    const Vector n_true = s.surface[k].normal_at(ur, vr) * s.out[k];
                    const auto [u1, v1] = rec.closest_parameters(mid_pt);
                    s_ext.out[k] = rec.normal_at(u1, v1).dot(n_true) >= 0.0 ? 1.0 : -1.0;
                    if (rec.kind() == Surface::Kind::Plane) {
                        rec.set_domain(0, -1e5, 1e5);
                        rec.set_domain(1, -1e5, 1e5);
                    }
                    s_ext.surface[k] = rec;
                } else {
                    s_ext.surface[k] = Surface(extend_nurbs_surface(s_ext.surface[k].nurbs(), 0.35));
                }
            }
        }
        const double ta = t0 - (ext[0] ? dt[0] : 0.0), tb = t1 + (ext[1] ? dt[1] : 0.0);
        const double tm = 0.5 * (ta + tb);
        if (tm <= t0 + 0.05 * (t1 - t0) || tm >= t1 - 0.05 * (t1 - t0))
            return false;
        NurbsCurve nc = s.curve.nurbs();
        if (!nc.extend(ta, tb))
            return false;
        s_ext.curve = Curve(nc);

        const Cross xm = ball(s_ext, tm, r, convex);
        if (brep_classify::point(classified, xm.p, tol) != brep_classify::State::Boundary ||
            brep_classify::point(classified, xm.q, tol) != brep_classify::State::Boundary)
            return false;
        for (int end = 0; end < 2; ++end) {
            if (!ext[end])
                continue;
            const Cross xe = ball(s_ext, end ? tb : ta, r, convex);
            for (const Point& pt : {xe.e, xe.p, xe.q, xe.w})
                if ((pt - cap_v[end]).dot(cap_n[end]) <= 10.0 * tol)
                    return false;
            const Point mid_pq = xe.p + (xe.q - xe.p) * 0.5;
            const Point arc_m = xe.weight > 0.0 ? mid_pq + (xe.w - mid_pq) * (xe.weight / (1.0 + xe.weight)) : mid_pq;
            for (const Point& probe : {xe.p, xe.q, mid_pq, arc_m, xe.w})
                if (brep_classify::point(classified, probe, tol) != harmless)
                    return false;
        }
        const auto apex_of = [](const Cross& x, double k_val) {
            const Point middle = x.p + (x.q - x.p) * 0.5;
            return x.w + (x.w - middle) * k_val;
        };
        double beyond = 0.0;
        for (double cand : {1.0, 0.5, 2.0, 0.25}) {
            if (brep_classify::point(classified, apex_of(xm, cand), tol) == harmless &&
                brep_classify::point(classified, apex_of(ball(s_ext, ta, r, convex), cand), tol) == harmless &&
                brep_classify::point(classified, apex_of(ball(s_ext, tb, r, convex), cand), tol) == harmless) {
                beyond = cand;
                break;
            }
        }
        if (beyond <= 0.0)
            return false;
        std::vector<double> breaks{ta};
        const double d_sp = 1e-7 * (tb - ta);
        for (double knot : nc.get_span_vector())
            if (knot > breaks.back() + 10.0 * d_sp && knot < tb - 10.0 * d_sp) {
                const Vector dl = nc.evaluate(knot - d_sp, 1)[1].normalized(), dr = nc.evaluate(knot + d_sp, 1)[1].normalized();
                if (dl.dot(dr) < 1.0 - 1e-8)
                    breaks.push_back(knot);
            }
        breaks.push_back(tb);
        std::vector<BRep> sheets;
        for (size_t piece = 0; piece + 1 < breaks.size(); ++piece)
            if (!append_wedge_segment([&](double u) { return ball(s_ext, u, r, convex); }, breaks[piece], breaks[piece + 1], beyond, tol, sheets))
                return false;
        for (double t_cap : {ta, tb}) {
            const Cross xc = ball(s_ext, t_cap, r, convex);
            const Point ap = apex_of(xc, beyond);
            if (xc.p.distance(xc.q) > tol)
                sheets.push_back(brep_sweep::face({end_conic_arc(xc), Curve::line(xc.q, ap), Curve::line(ap, xc.p)}, {}, tol));
        }
        Tool ext_tool{brep_sew::solid(sheets, tol), convex, orig_ends, orig_open};
        for (int end = 0; end < 2; ++end)
            if (ext[end])
                ext_tool.open[end] = false;
        tool_out = std::move(ext_tool);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

Spine recognized_spine(const BRep& solid, int edge) {
    Spine s = brep_edge_frame::spine(solid, edge);
    const auto [t0, t1] = s.curve.domain();
    const Point mid = s.curve.point_at(0.5 * (t0 + t1));
    for (int k = 0; k < 2; ++k) {
        const Surface& raw = s.surface[k];
        Surface rec = recognize_any_surface(solid, s.face[k]);
        if (rec.kind() != Surface::Kind::Nurbs && rec.kind() != raw.kind()) {
            const auto [u0, v0] = raw.closest_parameters(mid);
            const Vector n_true = raw.normal_at(u0, v0) * s.out[k];
            const auto [u1, v1] = rec.closest_parameters(mid);
            s.out[k] = rec.normal_at(u1, v1).dot(n_true) >= 0.0 ? 1.0 : -1.0;
            s.surface[k] = rec;
        }
        if (s.surface[k].kind() == Surface::Kind::Plane) {
            s.surface[k].set_domain(0, -1e5, 1e5);
            s.surface[k].set_domain(1, -1e5, 1e5);
        } else if (s.surface[k].kind() == Surface::Kind::Cylinder) {
            s.surface[k].set_domain(0, 0.0, TAU);
            s.surface[k].set_domain(1, -1e5, 1e5);
        }
    }
    return s;
}

Cross cross_from_ball(const Point& c, const Vector& n0, const Vector& n1, double r, double side) {
    const Point p = c - n0 * side, q = c - n1 * side, m = p + (q - p) * 0.5;
    const double reach = c.distance(m);
    require(reach > 1e-9 * r, "The faces of a rounded edge are tangent along it");
    const Point w = c + (m - c) * (r * r / (reach * reach));
    return {w, p, q, w, reach / r};
}

bool make_local_wall_slab(const BRep& solid, int fc, const Point& v_pt, double reach_r, bool toward_inside, double tol, BRep& clipper_out) {
    try {
        const Surface s_fc = recognize_any_surface(solid, fc);
        const Surface& raw_fc = solid.m_surfaces[solid.m_faces[fc].surface_index];
        const auto [ur, vr] = raw_fc.closest_parameters(v_pt);
        const Vector n_out = (raw_fc.normal_at(ur, vr) * (solid.face_orientation(fc) == F ? 1.0 : -1.0)).normalized();
        const Vector dir_n = toward_inside ? (n_out * -1.0) : n_out;
        if (s_fc.kind() == Surface::Kind::Plane) {
            clipper_out = half(raw_fc.point_at(ur, vr), dir_n, 2.0 * reach_r);
            return clipper_out.is_solid();
        }
        NurbsSurface patch;
        if (s_fc.kind() == Surface::Kind::Cylinder) {
            const auto [uc, vc] = s_fc.closest_parameters(v_pt);
            const double du = std::min(1.2, (2.0 * reach_r) / std::max(1e-3, s_fc.radius())), dv = 2.0 * reach_r;
            patch = Surface::cylinder(s_fc.origin(), s_fc.z(), s_fc.x(), s_fc.radius(), {uc - du, uc + du, vc - dv, vc + dv}).nurbs();
        } else {
            NurbsSurface ext_s = extend_nurbs_surface(raw_fc.nurbs(), 0.25);
            const auto [eu0, eu1] = ext_s.domain(0);
            const auto [ev0, ev1] = ext_s.domain(1);
            const auto [ue, ve] = ext_s.closest_parameters(v_pt);
            const Point p_c = ext_s.point_at(ue, ve);
            const double hu = std::max(1e-8, 1e-4 * (eu1 - eu0)), hv = std::max(1e-8, 1e-4 * (ev1 - ev0));
            const double spd_u = ext_s.point_at(std::min(eu1, ue + hu), ve).distance(ext_s.point_at(std::max(eu0, ue - hu), ve)) /
                                 std::max(1e-12, std::min(eu1, ue + hu) - std::max(eu0, ue - hu));
            const double spd_v = ext_s.point_at(ue, std::min(ev1, ve + hv)).distance(ext_s.point_at(ue, std::max(ev0, ve - hv))) /
                                 std::max(1e-12, std::min(ev1, ve + hv) - std::max(ev0, ve - hv));
            (void)p_c;
            const double du = (2.0 * reach_r) / std::max(1e-4, spd_u);
            const double dv = (2.0 * reach_r) / std::max(1e-4, spd_v);
            patch = ext_s;
            if (ue - du > eu0 || ue + du < eu1)
                patch.trim(0, {std::max(eu0, ue - du), std::min(eu1, ue + du)});
            if (ve - dv > ev0 || ve + dv < ev1)
                patch.trim(1, {std::max(ev0, ve - dv), std::min(ev1, ve + dv)});
        }
        NurbsSurface back = patch;
        const double depth = 2.5 * reach_r;
        back.transform(Xform::translation(dir_n[0] * depth, dir_n[1] * depth, dir_n[2] * depth));
        const auto [u0, u1] = patch.domain(0);
        const auto [v0, v1] = patch.domain(1);
        auto bridge = [&](int dir, double c_param) {
            const NurbsCurve c0 = patch.iso_curve(dir, c_param);
            const NurbsCurve c1 = back.iso_curve(dir, c_param);
            return brep_sew::face(Primitives::create_ruled(c0, c1), tol);
        };
        clipper_out = brep_sew::solid({
            brep_sew::face(patch, tol),
            brep_sew::face(back, tol),
            bridge(1, u0),
            bridge(1, u1),
            bridge(0, v0),
            bridge(0, v1)
        }, tol);
        return clipper_out.is_solid();
    } catch (const std::exception&) {
        return false;
    }
}

bool make_cap_clipper(const BRep& solid, int fc, const Point& v_pt, double r, double tol, BRep& clipper_out) {
    return make_local_wall_slab(solid, fc, v_pt, 3.0 * r, true, tol, clipper_out);
}

bool needs_g1_closed_loop(const BRep& solid, const std::vector<Edge>& edges, double tol) {
    if (edges.size() < 2)
        return false;
    const double r = edges[0].radius;
    if (r <= 10.0 * tol)
        return false;
    std::map<int, std::vector<size_t>> v_inc;
    for (size_t i = 0; i < edges.size(); ++i) {
        const int eid = edges[i].edge;
        if (eid < 0 || eid >= solid.edge_count() || solid.m_edges[eid].degenerated || edges[i].radius_end >= 0.0 || std::abs(edges[i].radius - r) > 1e-12)
            return false;
        const BRepEdge& be = solid.m_edges[eid];
        if (be.start_vertex == be.end_vertex)
            return false;
        v_inc[be.start_vertex].push_back(i);
        v_inc[be.end_vertex].push_back(i);
    }
    for (const auto& [v, inc] : v_inc) {
        (void)v;
        if (inc.size() > 2)
            return false;
    }
    try {
        std::vector<std::array<Cross, 2>> ends(edges.size());
        for (size_t i = 0; i < edges.size(); ++i) {
            const Spine s = brep_edge_frame::spine(solid, edges[i].edge);
            const auto [t0, t1] = s.curve.domain();
            const Station mid = brep_edge_frame::station(s, 0.5 * (t0 + t1));
            const bool convex = mid.g[1].dot(mid.n[0]) < 0.0;
            ends[i] = {ball(s, t0, r, convex), ball(s, t1, r, convex)};
        }
        for (const auto& [v, inc] : v_inc) {
            if (inc.size() != 2)
                continue;
            const size_t a = inc[0], b = inc[1];
            const int ea = solid.m_edges[edges[a].edge].end_vertex == v ? 1 : 0;
            const int eb = solid.m_edges[edges[b].edge].end_vertex == v ? 1 : 0;
            const Cross &x = ends[a][ea], &y = ends[b][eb];
            const bool match = x.w.distance(y.w) < tol && ((x.p.distance(y.p) < tol && x.q.distance(y.q) < tol) || (x.p.distance(y.q) < tol && x.q.distance(y.p) < tol));
            if (!match)
                return true;
        }
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

bool try_g1_closed_loop(const BRep& solid, const brep_classify::Solid& classified, const std::vector<Edge>& edges, double tol, BRep& out, bool reject_uncapped_g1 = false) {
    if (edges.empty())
        return false;
    const double r = edges[0].radius;
    if (r <= 10.0 * tol)
        return false;
    std::set<int> seen_e;
    std::map<int, std::vector<size_t>> v_inc;
    for (size_t i = 0; i < edges.size(); ++i) {
        const int eid = edges[i].edge;
        if (eid < 0 || eid >= solid.edge_count() || solid.m_edges[eid].degenerated || edges[i].radius_end >= 0.0 || std::abs(edges[i].radius - r) > 1e-12)
            return false;
        const BRepEdge& be = solid.m_edges[eid];
        if (be.start_vertex == be.end_vertex || !seen_e.insert(eid).second)
            return false;
        v_inc[be.start_vertex].push_back(i);
        v_inc[be.end_vertex].push_back(i);
    }
    for (const auto& [v, inc] : v_inc) {
        (void)v;
        if (inc.size() > 2)
            return false;
    }

    try {
        struct Comp {
            std::vector<size_t> order;
            std::vector<int> verts;
            std::vector<bool> fwd;
            int v_last = -1;
            bool closed = true;
        };
        std::vector<Comp> comps;
        std::vector<bool> used(edges.size(), false);
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t start_i = 0; start_i < edges.size(); ++start_i) {
                if (used[start_i])
                    continue;
                const BRepEdge& sbe = solid.m_edges[edges[start_i].edge];
                int v_cur = -1;
                if (pass == 0) {
                    if (v_inc[sbe.start_vertex].size() == 1)
                        v_cur = sbe.start_vertex;
                    else if (v_inc[sbe.end_vertex].size() == 1)
                        v_cur = sbe.end_vertex;
                    else
                        continue;
                } else {
                    v_cur = sbe.start_vertex;
                }
                Comp cp;
                cp.closed = (pass == 1);
                size_t cur = start_i;
                const int v_start = v_cur;
                while (true) {
                    used[cur] = true;
                    cp.order.push_back(cur);
                    cp.verts.push_back(v_cur);
                    const BRepEdge& be = solid.m_edges[edges[cur].edge];
                    const bool is_fwd = be.start_vertex == v_cur;
                    cp.fwd.push_back(is_fwd);
                    const int v_next = is_fwd ? be.end_vertex : be.start_vertex;
                    if (cp.closed) {
                        if (v_next == v_start) {
                            cp.v_last = v_start;
                            break;
                        }
                    } else if (v_inc[v_next].size() == 1) {
                        cp.v_last = v_next;
                        break;
                    }
                    const auto& inc = v_inc[v_next];
                    const size_t nxt = inc[0] == cur ? inc[1] : inc[0];
                    if (used[nxt])
                        return false;
                    cur = nxt;
                    v_cur = v_next;
                }
                if (cp.closed && cp.order.size() < 2)
                    return false;
                comps.push_back(std::move(cp));
            }
        }

        std::vector<std::array<int, 3>> edge_f(solid.edge_count(), {-1, -1, 0});
        for (int fi = 0; fi < solid.face_count(); ++fi)
            for (const BRepRef& wr : solid.m_faces[fi].wires)
                for (const BRepRef& er : solid.m_wires[wr.index].edges)
                    if (er.orientation == BRepOrientation::Forward || er.orientation == BRepOrientation::Reversed) {
                        auto& slot_f = edge_f[er.index];
                        if (slot_f[0] != fi && slot_f[1] != fi) {
                            if (slot_f[2] < 2)
                                slot_f[slot_f[2]] = fi;
                            ++slot_f[2];
                        }
                    }

        std::vector<Tool> loop_tools;
        for (const Comp& cp : comps) {
            const auto& order = cp.order;
            const auto& verts = cp.verts;
            const auto& fwd = cp.fwd;
            const bool is_closed_comp = cp.closed;
            const int v_last = cp.v_last;
            const size_t m = order.size();

            std::vector<Spine> sp(m);
            std::vector<double> ta(m), tb(m);
            std::vector<Station> sta(m), stb(m);
            bool convex = false;
            for (size_t k = 0; k < m; ++k) {
                sp[k] = recognized_spine(solid, edges[order[k]].edge);
                const auto [t0, t1] = sp[k].curve.domain();
                ta[k] = fwd[k] ? t0 : t1;
                tb[k] = fwd[k] ? t1 : t0;
                const Station mid = brep_edge_frame::station(sp[k], 0.5 * (t0 + t1));
                const double bend = mid.g[1].dot(mid.n[0]);
                if (std::abs(bend) <= 1e-6)
                    return false;
                if (k == 0)
                    convex = bend < 0.0;
                else if ((bend < 0.0) != convex)
                    return false;
                sta[k] = brep_edge_frame::station(sp[k], ta[k]);
                stb[k] = brep_edge_frame::station(sp[k], tb[k]);
                if (k > 0) {
                    const auto swap_k = [&]() {
                        std::swap(sp[k].face[0], sp[k].face[1]);
                        std::swap(sp[k].surface[0], sp[k].surface[1]);
                        std::swap(sp[k].out[0], sp[k].out[1]);
                        std::swap(sp[k].use[0], sp[k].use[1]);
                        std::swap(sta[k].n[0], sta[k].n[1]);
                        std::swap(sta[k].g[0], sta[k].g[1]);
                        std::swap(stb[k].n[0], stb[k].n[1]);
                        std::swap(stb[k].g[0], stb[k].g[1]);
                    };
                    if (stb[k - 1].n[0].dot(sta[k].n[0]) > 1.0 - 1e-4 && stb[k - 1].n[1].dot(sta[k].n[1]) > 1.0 - 1e-4) {
                    } else if (stb[k - 1].n[0].dot(sta[k].n[1]) > 1.0 - 1e-4 && stb[k - 1].n[1].dot(sta[k].n[0]) > 1.0 - 1e-4) {
                        swap_k();
                    } else if (sp[k - 1].face[0] == sp[k].face[0] || sp[k - 1].face[1] == sp[k].face[1]) {
                    } else if (sp[k - 1].face[0] == sp[k].face[1] || sp[k - 1].face[1] == sp[k].face[0]) {
                        swap_k();
                    } else if (std::max(stb[k - 1].n[0].dot(sta[k].n[1]), stb[k - 1].n[1].dot(sta[k].n[0])) >
                               std::max(stb[k - 1].n[0].dot(sta[k].n[0]), stb[k - 1].n[1].dot(sta[k].n[1]))) {
                        swap_k();
                    }
                    const bool g1_0 = stb[k - 1].n[0].dot(sta[k].n[0]) > 1.0 - 1e-4;
                    const bool g1_1 = stb[k - 1].n[1].dot(sta[k].n[1]) > 1.0 - 1e-4;
                    if (!g1_0 && !g1_1)
                        return false;
                }
            }
            if (is_closed_comp && !(stb[m - 1].n[0].dot(sta[0].n[0]) > 1.0 - 1e-4 || stb[m - 1].n[1].dot(sta[0].n[1]) > 1.0 - 1e-4))
                return false;

            const double side = convex ? -r : r;
            double loop_tol = tol;
            for (size_t k = 0; k < m; ++k) {
                const BRepEdge& ek = solid.m_edges[edges[order[k]].edge];
                loop_tol = std::max({loop_tol, ek.tolerance, solid.m_vertices[ek.start_vertex].tolerance, solid.m_vertices[ek.end_vertex].tolerance});
            }
            const double fit_tol = tol;
            const double bnd_tol = std::max(10.0 * loop_tol, 1e-5);
            std::map<int, std::vector<Spine>> g1_neighbors;
            std::map<int, std::vector<Curve>> seam_curves;
            for (size_t k = 0; k < m; ++k) {
                for (int slot = 0; slot < 2; ++slot) {
                    const int root_f = sp[k].face[slot];
                    if (g1_neighbors.count(root_f))
                        continue;
                    auto& list = g1_neighbors[root_f];
                    auto& sc_list = seam_curves[root_f];
                    std::set<int> visited{root_f}, seen_sc;
                    std::vector<int> queue{root_f};
                    for (size_t qi = 0; qi < queue.size() && queue.size() <= 64; ++qi) {
                        const int cf = queue[qi];
                        for (const BRepRef& wr : solid.m_faces[cf].wires) {
                            for (const BRepRef& er : solid.m_wires[wr.index].edges) {
                                const int oe = er.index;
                                if (solid.m_edges[oe].degenerated || seen_e.count(oe))
                                    continue;
                                const auto& ef = edge_f[oe];
                                if (ef[2] != 2)
                                    continue;
                                const int nf = ef[0] == cf ? ef[1] : ef[0];
                                const Spine seam_sp = recognized_spine(solid, oe);
                                const auto [st0, st1] = seam_sp.curve.domain();
                                const Station sst = brep_edge_frame::station(seam_sp, 0.5 * (st0 + st1));
                                if (sst.n[0].dot(sst.n[1]) < 1.0 - 1e-3)
                                    continue;
                                if (seen_sc.insert(oe).second)
                                    sc_list.push_back(solid.edge_curve(oe));
                                if (visited.count(nf))
                                    continue;
                                visited.insert(nf);
                                queue.push_back(nf);
                                const int nf_slot = seam_sp.face[0] == nf ? 0 : 1;
                                Spine alt;
                                alt.face[0] = nf;
                                alt.surface[0] = seam_sp.surface[nf_slot];
                                if (alt.surface[0].kind() == Surface::Kind::Cylinder)
                                    alt.surface[0] = Surface::cylinder(alt.surface[0].origin(), alt.surface[0].z(), alt.surface[0].x(), alt.surface[0].radius());
                                alt.out[0] = seam_sp.out[nf_slot];
                                list.push_back(std::move(alt));
                            }
                        }
                    }
                }
            }
            std::vector<Surface> rail_faces;
            {
                std::set<int> rail_face_ids;
                for (size_t k = 0; k < m; ++k)
                    for (int slot = 0; slot < 2; ++slot) {
                        if (rail_face_ids.insert(sp[k].face[slot]).second)
                            rail_faces.push_back(sp[k].surface[slot]);
                        for (const Spine& alt : g1_neighbors[sp[k].face[slot]])
                            if (rail_face_ids.insert(alt.face[0]).second)
                                rail_faces.push_back(alt.surface[0]);
                    }
            }
            auto foot_on_face = [&](int fi, const Point& foot) -> bool {
                const Surface& ns = classified.brep.m_surfaces[classified.brep.m_faces[fi].surface_index];
                const auto [fu, fv] = ns.closest_parameters(foot);
                if (ns.point_at(fu, fv).distance(foot) > bnd_tol)
                    return false;
                std::array<xyz, 6> jet;
                double uv_tol = bnd_tol;
                if (ns.nurbs().jet(fu, fv, 1, jet)) {
                    const double max_spd = std::max(jet[1].length(), jet[2].length());
                    if (std::isfinite(max_spd) && max_spd > 1e-6)
                        uv_tol = bnd_tol / max_spd;
                }
                auto ok_uv = [&](double qu, double qv) {
                    const auto st = brep_classify::face_uv(classified, fi, Point(qu, qv, 0.0), uv_tol);
                    return st == brep_classify::State::Inside || st == brep_classify::State::Boundary;
                };
                if (ok_uv(fu, fv))
                    return true;
                if (ns.nurbs().is_closed(0)) {
                    const auto [du0, du1] = ns.domain(0);
                    const double per = du1 - du0;
                    if (ok_uv(fu + per, fv) || ok_uv(fu - per, fv))
                        return true;
                }
                return false;
            };
            bool used_g1_alt = false;
            std::array<int, 2> contact_face{-1, -1}; // The face under each contact of the last ball solved, -2 for an edge.
            auto off_loop = [&](size_t k, int slot, const Point& x, const Point& e, Vector& n) -> double {
                const double d0 = off(sp[k], slot, x, e, n);
                const Point foot0 = x - n * d0;
                contact_face[slot] = sp[k].face[slot];
                if (foot_on_face(sp[k].face[slot], foot0))
                    return d0;
                const auto it = g1_neighbors.find(sp[k].face[slot]);
                if (it != g1_neighbors.end()) {
                    double best_fdist = 1e300, best_d = 0.0;
                    int best_face = -1;
                    Vector best_n;
                    const double max_box_r = 3.0 * r;
                    for (const Spine& alt : it->second) {
                        const auto& bx = classified.boxes[classified.brep.m_faces[alt.face[0]].surface_index];
                        const double reach = std::min(best_fdist, max_box_r);
                        if (foot0[0] < bx[0][0] - reach || foot0[0] > bx[1][0] + reach ||
                            foot0[1] < bx[0][1] - reach || foot0[1] > bx[1][1] + reach ||
                            foot0[2] < bx[0][2] - reach || foot0[2] > bx[1][2] + reach)
                            continue;
                        Vector n_alt;
                        const double d_alt = off(alt, 0, x, e, n_alt);
                        if (n_alt.dot(n) <= 0.0)
                            continue;
                        const Point foot_alt = x - n_alt * d_alt;
                        const double fdist = foot0.distance(foot_alt);
                        if (fdist < best_fdist && foot_on_face(alt.face[0], foot_alt)) {
                            best_fdist = fdist;
                            best_d = d_alt;
                            best_face = alt.face[0];
                            best_n = n_alt;
                        }
                    }
                    if (best_fdist < 1e200) {
                        used_g1_alt = true;
                        contact_face[slot] = best_face;
                        n = best_n;
                        return best_d;
                    }
                }
                const auto sc_it = seam_curves.find(sp[k].face[slot]);
                if (sc_it != seam_curves.end()) {
                    double best_d = 1e300;
                    Point best_p;
                    for (const Curve& sc : sc_it->second) {
                        const auto [t0, t1] = sc.domain();
                        const double tc = std::clamp(sc.closest_parameter(x), t0, t1);
                        const Point pc = sc.point_at(tc);
                        const double dc = x.distance(pc);
                        if (dc < best_d && dc > 1e-12) {
                            best_d = dc;
                            best_p = pc;
                        }
                    }
                    if (best_d < 3.0 * r) {
                        const Vector dir_to_p = (best_p - x) * (1.0 / best_d);
                        if ((convex ? dir_to_p.dot(n) : -dir_to_p.dot(n)) > 0.5) {
                            used_g1_alt = true;
                            contact_face[slot] = -2;
                            n = convex ? dir_to_p : dir_to_p * -1.0;
                            return convex ? -best_d : best_d;
                        }
                    }
                }
                return d0;
            };
            auto solve_ball_loop = [&](size_t k, const Point& g_pt, const Vector& g_dir, Vector& n0, Vector& n1) -> Point {
                Point c = g_pt;
                double worst = 1e300;
                for (int it = 0; it < 60 && worst > 1e-14 * r; ++it) {
                    const std::array<double, 3> f{off(sp[k], 0, c, g_pt, n0) - side, off(sp[k], 1, c, g_pt, n1) - side, (c - g_pt).dot(g_dir)};
                    worst = std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
                    if (worst <= 1e-14 * r)
                        break;
                    const Vector a = n1.cross(g_dir), b = g_dir.cross(n0), d = n0.cross(n1);
                    const double det = n0.dot(a);
                    if (std::abs(det) <= 1e-12) {
                        worst = 1e300;
                        break;
                    }
                    c = c - (a * f[0] + b * f[1] + d * f[2]) * (1.0 / det);
                }
                if (worst < 1e-9 * r) {
                    const double d0 = off(sp[k], 0, c, g_pt, n0);
                    const double d1 = off(sp[k], 1, c, g_pt, n1);
                    const bool ok0 = g1_neighbors[sp[k].face[0]].empty() || foot_on_face(sp[k].face[0], c - n0 * d0);
                    const bool ok1 = ok0 && (g1_neighbors[sp[k].face[1]].empty() || foot_on_face(sp[k].face[1], c - n1 * d1));
                    if (ok0 && ok1) {
                        contact_face = {sp[k].face[0], sp[k].face[1]};
                        return c;
                    }
                }
                c = g_pt;
                Point best_c = c;
                double best_worst = 1e300;
                worst = 1e300;
                for (int it = 0; it < 60 && worst > 1e-14 * r; ++it) {
                    const std::array<double, 3> f{off_loop(k, 0, c, g_pt, n0) - side, off_loop(k, 1, c, g_pt, n1) - side, (c - g_pt).dot(g_dir)};
                    worst = std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
                    if (worst < best_worst) {
                        best_worst = worst;
                        best_c = c;
                    }
                    if (worst <= 1e-14 * r)
                        break;
                    const Vector a = n1.cross(g_dir), b = g_dir.cross(n0), d = n0.cross(n1);
                    const double det = n0.dot(a);
                    if (std::abs(det) <= 1e-12 && n0.dot(n1) > 1.0 - 1e-8) {
                        const auto [ct0, ct1] = sp[k].curve.domain();
                        const Point pe = sp[k].curve.point_at(std::clamp(sp[k].curve.closest_parameter(g_pt), ct0, ct1));
                        n0 = n1 = (n0 + n1).normalized();
                        return pe + n0 * side;
                    }
                    require(std::abs(det) > 1e-12, "No ball of the radius touches both faces of a rounded edge");
                    const double damp = it >= 20 ? 0.5 : 1.0;
                    c = c - (a * f[0] + b * f[1] + d * f[2]) * (damp / det);
                }
                c = best_c;
                require(best_worst < std::max(1e-6 * r, 10.0 * loop_tol), "No ball of the radius touches both faces of a rounded edge");
                off_loop(k, 0, c, g_pt, n0);
                off_loop(k, 1, c, g_pt, n1);
                return c;
            };

            struct Pivot {
                bool active = false;
                int chg = 0, opp = 1;
                Curve cs;
                double us0 = 0.0, us1 = 0.0, ua = 0.0, ub = 0.0;
                Vector na, nb;
            };
            std::vector<Pivot> pivots(m);
            std::vector<bool> miter_split(m, false);
            std::vector<bool> miter_reentrant(m, false);
            std::vector<int> miter_chg(m, 0);
            std::vector<double> miter_ext_need(m, 0.0);
            std::vector<Point> c_start(m), c_end(m);
            std::vector<Cross> cross_start(m), cross_end(m);
            if (!is_closed_comp) {
                auto has_unselected_g1_continuation = [&](size_t k_idx, bool is_hi) {
                    const Station& st_end = is_hi ? stb[k_idx] : sta[k_idx];
                    if (st_end.n[0].dot(st_end.n[1]) > 1.0 - 1e-2)
                        return false;
                    const int v_id = is_hi ? v_last : verts[0];
                    const Point V = solid.m_vertices[v_id].point;
                    for (int fi = 0; fi < solid.face_count(); ++fi) {
                        bool has_v = false;
                        for (const BRepRef& wr : solid.m_faces[fi].wires)
                            for (const BRepRef& er : solid.m_wires[wr.index].edges)
                                if (solid.m_edges[er.index].start_vertex == v_id || solid.m_edges[er.index].end_vertex == v_id)
                                    has_v = true;
                        if (!has_v)
                            continue;
                        const Surface& s_fi = solid.m_surfaces[solid.m_faces[fi].surface_index];
                        const auto [uf, vf] = s_fi.closest_parameters(V);
                        const Vector nf = (s_fi.normal_at(uf, vf) * (solid.face_orientation(fi) == F ? 1.0 : -1.0)).normalized();
                        if (nf.dot(st_end.n[0]) < 1.0 - 1e-2 && nf.dot(st_end.n[1]) < 1.0 - 1e-2)
                            return false;
                    }
                    const auto [kt0, kt1] = sp[k_idx].curve.domain();
                    const bool k_at_t0 = sp[k_idx].curve.point_at(kt0).distance(V) <= sp[k_idx].curve.point_at(kt1).distance(V);
                    const Vector d_out = st_end.t * (k_at_t0 ? -1.0 : 1.0);
                    for (int oe = 0; oe < solid.edge_count(); ++oe) {
                        if (seen_e.count(oe) || solid.m_edges[oe].degenerated || edge_f[oe][2] != 2)
                            continue;
                        const BRepEdge& be = solid.m_edges[oe];
                        if (be.start_vertex != v_id && be.end_vertex != v_id)
                            continue;
                        const Spine osp = recognized_spine(solid, oe);
                        const auto [ot0, ot1] = osp.curve.domain();
                        const bool at_ot0 = osp.curve.point_at(ot0).distance(V) <= osp.curve.point_at(ot1).distance(V);
                        const Station ost = brep_edge_frame::station(osp, at_ot0 ? ot0 : ot1);
                        if (ost.n[0].dot(ost.n[1]) > 1.0 - 1e-2)
                            continue;
                        const Vector o_dir = ost.t * (at_ot0 ? 1.0 : -1.0);
                        if (o_dir.dot(d_out) < 1.0 - 1e-3)
                            continue;
                        const bool same_n = (ost.n[0].dot(st_end.n[0]) > 1.0 - 1e-3 && ost.n[1].dot(st_end.n[1]) > 1.0 - 1e-3)
                            || (ost.n[0].dot(st_end.n[1]) > 1.0 - 1e-3 && ost.n[1].dot(st_end.n[0]) > 1.0 - 1e-3);
                        if (same_n)
                            return true;
                    }
                    return false;
                };
                if (reject_uncapped_g1 && (has_unselected_g1_continuation(0, false) || has_unselected_g1_continuation(m - 1, true)))
                    return false;
                auto solve_open_end = [&](size_t k_idx, const Station& st_end, int v_id, Point& c_o, Cross& x_o) {
                    const Point V = solid.m_vertices[v_id].point;
                    if (st_end.n[0].dot(st_end.n[1]) > 1.0 - 1e-2) {
                        const Vector n_avg = (st_end.n[0] + st_end.n[1]).normalized();
                        c_o = V + n_avg * side;
                        x_o = Cross{V, V, V, V, 1.0};
                        return;
                    }
                    const Vector t_dir = st_end.t * (fwd[k_idx] ? 1.0 : -1.0);
                    Vector n0, n1;
                    c_o = solve_ball_loop(k_idx, V + (st_end.n[0] + st_end.n[1]) * (side / (1.0 + st_end.n[0].dot(st_end.n[1]))), t_dir, n0, n1);
                    x_o = cross_from_ball(c_o, n0, n1, r, side);
                };
                solve_open_end(0, sta[0], verts[0], c_start[0], cross_start[0]);
                solve_open_end(m - 1, stb[m - 1], v_last, c_end[m - 1], cross_end[m - 1]);
            }
            for (size_t k = (is_closed_comp ? 0 : 1); k < m; ++k) {
                const size_t prev = (k + m - 1) % m;
                const int v_id = verts[k];
                const Point V = solid.m_vertices[v_id].point;
                const Vector t_prev = stb[prev].t * (fwd[prev] ? 1.0 : -1.0);
                const Vector t_curr = sta[k].t * (fwd[k] ? 1.0 : -1.0);
                const bool is_g1 = t_prev.dot(t_curr) >= 1.0 - 1e-4
                    && stb[prev].n[0].dot(sta[k].n[0]) > 1.0 - 1e-4
                    && stb[prev].n[1].dot(sta[k].n[1]) > 1.0 - 1e-4;
                const bool is_g1_both = t_prev.dot(t_curr) >= 1.0 - 1e-3
                    && stb[prev].n[0].dot(sta[k].n[0]) > 1.0 - 1e-3
                    && stb[prev].n[1].dot(sta[k].n[1]) > 1.0 - 1e-3;
                const bool chg0 = sp[prev].face[0] != sp[k].face[0];
                const bool chg1 = sp[prev].face[1] != sp[k].face[1];
                if (!chg0 && !chg1) {
                    if (!is_g1)
                        return false;
                    Vector n0, n1;
                    const Point c_cur = solve_ball_loop(k, V + (sta[k].n[0] + sta[k].n[1]) * (side / (1.0 + sta[k].n[0].dot(sta[k].n[1]))), t_curr, n0, n1);
                    c_end[prev] = c_start[k] = c_cur;
                    cross_end[prev] = cross_start[k] = cross_from_ball(c_cur, n0, n1, r, side);
                    continue;
                }
                if (chg0 && chg1) {
                    if (!is_g1_both)
                        return false;
                    Vector n0, n1;
                    const Point c_cur = solve_ball_loop(k, V + (sta[k].n[0] + sta[k].n[1]) * (side / (1.0 + sta[k].n[0].dot(sta[k].n[1]))), t_curr, n0, n1);
                    c_end[prev] = c_start[k] = c_cur;
                    cross_end[prev] = cross_start[k] = cross_from_ball(c_cur, n0, n1, r, side);
                    continue;
                }
                const int chg = chg0 ? 0 : 1;
                const int opp = 1 - chg;
                if (stb[prev].n[opp].dot(sta[k].n[opp]) <= 1.0 - 1e-4)
                    return false;
                int e_seam = -1;
                for (int oe = 0; oe < solid.edge_count(); ++oe) {
                    if (solid.m_edges[oe].degenerated || oe == edges[order[prev]].edge || oe == edges[order[k]].edge)
                        continue;
                    if (solid.m_edges[oe].start_vertex != v_id && solid.m_edges[oe].end_vertex != v_id)
                        continue;
                    const auto& ef = edge_f[oe];
                    if (ef[2] == 2 && ((ef[0] == sp[prev].face[chg] && ef[1] == sp[k].face[chg]) ||
                                       (ef[1] == sp[prev].face[chg] && ef[0] == sp[k].face[chg]))) {
                        e_seam = oe;
                        break;
                    }
                }
                if (e_seam < 0)
                    return false;
                const Curve cs = solid.edge_curve(e_seam);
                const auto [us0, us1] = cs.domain();
                const double us_v = cs.point_at(us0).distance(V) <= cs.point_at(us1).distance(V) ? us0 : us1;
                const double h_fd = std::max(1e-8, 1e-6 * (us1 - us0));
                const double seam_tol = std::max({1e-7 * r, 2.0 * tol, 2.0 * solid.m_vertices[v_id].tolerance, 2.0 * solid.m_edges[e_seam].tolerance});
                if (!is_g1) {
                    const double corner_sgn = (t_prev.dot(sta[k].n[chg])) * side;
                    if (std::abs(corner_sgn) <= 1e-6 || stb[prev].n[chg].dot(sta[k].n[chg]) < -0.5)
                        return false;
                    auto solve_side = [&](size_t side_idx, double& u_out, Point& c_out, Vector& n_chg_out, Vector& n_opp_out) -> bool {
                        double u_s = us_v;
                        auto eval_one = [&](double u_val, Point& co, Vector& nc, Vector& no, double& fo) {
                            const Point p_chg = cs.point_at(u_val);
                            const double d_c = off(sp[side_idx], chg, p_chg, p_chg, nc);
                            co = p_chg - nc * d_c + nc * side;
                            fo = off_loop(side_idx, opp, co, p_chg, no) - side;
                        };
                        double fv = 1e300;
                        for (int it = 0; it < 40; ++it) {
                            eval_one(u_s, c_out, n_chg_out, n_opp_out, fv);
                            if (std::abs(fv) <= 1e-13 * r)
                                break;
                            const double u_lo = cs.kind() == Curve::Kind::Nurbs ? std::max(us0, u_s - h_fd) : u_s - h_fd;
                            const double u_hi = cs.kind() == Curve::Kind::Nurbs ? std::min(us1, u_s + h_fd) : u_s + h_fd;
                            Point cp, cm; Vector ncp, nop, ncm, nom; double fp = 0.0, fm = 0.0;
                            if (u_hi - u_lo <= 1e-15)
                                return false;
                            eval_one(u_hi, cp, ncp, nop, fp);
                            eval_one(u_lo, cm, ncm, nom, fm);
                            const double slope = (fp - fm) / (u_hi - u_lo);
                            if (std::abs(slope) <= 1e-12)
                                return false;
                            u_s -= fv / slope;
                        }
                        if (std::abs(fv) > std::max(1e-9 * r, seam_tol) || u_s < us0 - 10.0 * seam_tol || u_s > us1 + 10.0 * seam_tol)
                            return false;
                        u_out = u_s;
                        return true;
                    };
                    double ua = 0.0, ub = 0.0;
                    Point ca_pt, cb_pt;
                    Vector na0, no0, nb1, no1;
                    if (!solve_side(prev, ua, ca_pt, na0, no0) || !solve_side(k, ub, cb_pt, nb1, no1))
                        return false;
                    c_end[prev] = ca_pt;
                    c_start[k] = cb_pt;
                    cross_end[prev] = chg == 0 ? cross_from_ball(ca_pt, na0, no0, r, side) : cross_from_ball(ca_pt, no0, na0, r, side);
                    cross_start[k] = chg == 0 ? cross_from_ball(cb_pt, nb1, no1, r, side) : cross_from_ball(cb_pt, no1, nb1, r, side);
                    if (corner_sgn > 1e-6 && stb[prev].n[chg].dot(sta[k].n[chg]) > 0.85) {
                        pivots[k] = {true, chg, opp, cs, us0, us1, ua, ub, na0, nb1};
                    } else {
                        miter_split[k] = true;
                        miter_reentrant[k] = corner_sgn > 1e-6;
                        miter_chg[k] = chg;
                        const Point p_opp_a = chg == 0 ? cross_end[prev].q : cross_end[prev].p;
                        const Point p_opp_b = chg == 0 ? cross_start[k].q : cross_start[k].p;
                        const Vector ta_dir = t_prev.normalized(), tb_dir = (t_curr * -1.0).normalized();
                        const Vector dp_opp = p_opp_b - p_opp_a;
                        const double cab = ta_dir.dot(tb_dir), den = 1.0 - cab * cab;
                        if (den > 1e-4) {
                            const double sa = (dp_opp.dot(ta_dir) - cab * dp_opp.dot(tb_dir)) / den;
                            const double sb = (cab * dp_opp.dot(ta_dir) - dp_opp.dot(tb_dir)) / den;
                            miter_ext_need[k] = std::min(4.0 * r, std::max({0.0, sa, sb}));
                        }
                    }
                    continue;
                }
                double us = us_v;
                auto eval_seam = [&](double u_val, Point& c_out, Vector& n_chg_out, Vector& n_opp_out, double& f_out) -> bool {
                    const Point p_chg = cs.point_at(u_val);
                    Vector na, nb;
                    const double da = off_loop(prev, chg, p_chg, p_chg, na);
                    const double db = off_loop(k, chg, p_chg, p_chg, nb);
                    if (na.dot(nb) < 1.0 - 1e-3)
                        return false;
                    n_chg_out = (na + nb).normalized();
                    c_out = p_chg - (na * da + nb * db) * 0.5 + n_chg_out * side;
                    f_out = off_loop(k, opp, c_out, p_chg, n_opp_out) - side;
                    return true;
                };
                Point c_cur;
                Vector n_chg, n_opp;
                double f_val = 1e300;
                for (int it = 0; it < 40; ++it) {
                    if (!eval_seam(us, c_cur, n_chg, n_opp, f_val))
                        return false;
                    if (std::abs(f_val) <= 1e-13 * r)
                        break;
                    Point cp, cm;
                    Vector ncp, nop, ncm, nom;
                    double fp = 0.0, fm = 0.0;
                    const double u_lo = cs.kind() == Curve::Kind::Nurbs ? std::max(us0, us - h_fd) : us - h_fd;
                    const double u_hi = cs.kind() == Curve::Kind::Nurbs ? std::min(us1, us + h_fd) : us + h_fd;
                    if (u_hi - u_lo <= 1e-15 || !eval_seam(u_hi, cp, ncp, nop, fp) || !eval_seam(u_lo, cm, ncm, nom, fm))
                        return false;
                    const double slope = (fp - fm) / (u_hi - u_lo);
                    if (std::abs(slope) <= 1e-12)
                        return false;
                    us -= f_val / slope;
                }
                if (std::abs(f_val) > std::max(1e-9 * r, seam_tol) || us < us0 - 10.0 * seam_tol || us > us1 + 10.0 * seam_tol)
                    return false;
                Vector chk_n;
                if (std::abs(off_loop(prev, 0, c_cur, V, chk_n) - side) > seam_tol ||
                    std::abs(off_loop(prev, 1, c_cur, V, chk_n) - side) > seam_tol ||
                    std::abs(off_loop(k, 0, c_cur, V, chk_n) - side) > seam_tol ||
                    std::abs(off_loop(k, 1, c_cur, V, chk_n) - side) > seam_tol)
                    return false;
                c_end[prev] = c_start[k] = c_cur;
                cross_end[prev] = cross_start[k] = chg == 0 ? cross_from_ball(c_cur, n_chg, n_opp, r, side)
                                                            : cross_from_ball(c_cur, n_opp, n_chg, r, side);
            }

            std::vector<NurbsCurve> guides(m);
            std::vector<bool> is_pole_seg(m, false);
            std::vector<int> pole_mov_slot(m, 0);
            for (size_t k = 0; k < m; ++k) {
                if (c_start[k].distance(c_end[k]) <= 100.0 * loop_tol) {
                    const double dp = cross_start[k].p.distance(cross_end[k].p);
                    const double dq = cross_start[k].q.distance(cross_end[k].q);
                    if ((dp <= 100.0 * loop_tol) != (dq <= 100.0 * loop_tol)) {
                        is_pole_seg[k] = true;
                        pole_mov_slot[k] = dp > dq ? 0 : 1;
                        continue;
                    }
                }
                constexpr int NG = 8;
                std::vector<Point> ca(NG + 1), seeds(NG + 1);
                std::vector<double> up(NG + 1);
                for (int j = 0; j <= NG; ++j) {
                    up[j] = double(j) / NG;
                    const Station st = brep_edge_frame::station(sp[k], ta[k] + (tb[k] - ta[k]) * up[j]);
                    ca[j] = st.e + (st.n[0] + st.n[1]) * (side / (1.0 + st.n[0].dot(st.n[1])));
                }
                const Vector d0 = c_start[k] - ca[0], d1 = c_end[k] - ca[NG];
                for (int j = 0; j <= NG; ++j)
                    seeds[j] = ca[j] + d0 * (1.0 - up[j]) + d1 * up[j];
                seeds[0] = c_start[k];
                seeds[NG] = c_end[k];
                std::vector<Point> refined = seeds;
                for (int j = 1; j < NG; ++j) {
                    const Vector dir = (seeds[j + 1] - seeds[j - 1]).normalized();
                    Vector n0, n1;
                    refined[j] = solve_ball_loop(k, seeds[j], dir, n0, n1);
                }
                double a11 = 0.0, a12 = 0.0, a22 = 0.0;
                Vector rhs1(0, 0, 0), rhs2(0, 0, 0);
                for (int j = 1; j < NG; ++j) {
                    const double t = up[j], omt = 1.0 - t;
                    const double b0 = omt * omt * omt, b1 = 3.0 * omt * omt * t, b2 = 3.0 * omt * t * t, b3 = t * t * t;
                    const Vector rem = Vector(refined[j][0], refined[j][1], refined[j][2])
                        - Vector(refined[0][0], refined[0][1], refined[0][2]) * b0
                        - Vector(refined[NG][0], refined[NG][1], refined[NG][2]) * b3;
                    a11 += b1 * b1;
                    a12 += b1 * b2;
                    a22 += b2 * b2;
                    rhs1 += rem * b1;
                    rhs2 += rem * b2;
                }
                const double det_b = a11 * a22 - a12 * a12;
                const Vector v1 = (rhs1 * a22 - rhs2 * a12) * (1.0 / det_b);
                const Vector v2 = (rhs2 * a11 - rhs1 * a12) * (1.0 / det_b);
                guides[k] = NurbsCurve::create(false, 3, {refined[0], Point(v1[0], v1[1], v1[2]), Point(v2[0], v2[2 - 1], v2[2]), refined[NG]});
                guides[k].set_domain(0.0, 1.0);
                if (!guides[k].is_valid())
                    return false;
            }

            auto seg_cross = [&](size_t k, double u) -> Cross {
                if (u <= 1e-15)
                    return cross_start[k];
                if (u >= 1.0 - 1e-15)
                    return cross_end[k];
                if (is_pole_seg[k]) {
                    const Point c_p = c_start[k] + (c_end[k] - c_start[k]) * u;
                    const int mv = pole_mov_slot[k], st_s = 1 - mv;
                    const Point p_st = st_s == 0 ? cross_start[k].p : cross_start[k].q;
                    const Point p_m0 = mv == 0 ? cross_start[k].p : cross_start[k].q;
                    const Point p_m1 = mv == 0 ? cross_end[k].p : cross_end[k].q;
                    const Vector n_st = ((c_p - p_st) * (1.0 / side)).normalized();
                    const Vector nm0 = ((c_start[k] - p_m0) * (1.0 / side)).normalized();
                    const Vector nm1 = ((c_end[k] - p_m1) * (1.0 / side)).normalized();
                    const double ang = std::acos(std::clamp(nm0.dot(nm1), -1.0, 1.0));
                    const Vector n_mv = ang > 1e-8
                        ? (nm0 * (std::sin((1.0 - u) * ang) / std::sin(ang)) + nm1 * (std::sin(u * ang) / std::sin(ang))).normalized()
                        : (nm0 * (1.0 - u) + nm1 * u).normalized();
                    return mv == 0 ? cross_from_ball(c_p, n_mv, n_st, r, side) : cross_from_ball(c_p, n_st, n_mv, r, side);
                }
                const std::vector<Vector> ev = guides[k].evaluate(u, 1);
                const Point g_pt(ev[0][0], ev[0][1], ev[0][2]);
                const Vector g_dir = ev[1].normalized();
                Vector n0, n1;
                const Point c = solve_ball_loop(k, g_pt, g_dir, n0, n1);
                return cross_from_ball(c, n0, n1, r, side);
            };
            auto piv_cross = [&](size_t k, double w) -> Cross {
                const size_t prev = (k + m - 1) % m;
                if (w <= 1e-15)
                    return cross_end[prev];
                if (w >= 1.0 - 1e-15)
                    return cross_start[k];
                const Pivot& pv = pivots[k];
                double u_s = pv.ua * (1.0 - w) + pv.ub * w;
                const double h_fd = std::max(1e-8, 1e-6 * (pv.us1 - pv.us0));
                const Vector n_blend = pv.na * (1.0 - w) + pv.nb * w;
                auto eval_p = [&](double u_val, Point& co, Vector& nr, Vector& no, double& fo) {
                    const std::vector<Vector> ev = pv.cs.evaluate(u_val, 1);
                    const Point p_chg(ev[0][0], ev[0][1], ev[0][2]);
                    const Vector tau = ev[1].normalized();
                    nr = (n_blend - tau * n_blend.dot(tau)).normalized();
                    co = p_chg + nr * side;
                    fo = off_loop(k, pv.opp, co, p_chg, no) - side;
                };
                Point co;
                Vector nr, no;
                double fv = 1e300;
                for (int it = 0; it < 30; ++it) {
                    eval_p(u_s, co, nr, no, fv);
                    if (std::abs(fv) <= 1e-13 * r)
                        break;
                    const double u_lo = pv.cs.kind() == Curve::Kind::Nurbs ? std::max(pv.us0, u_s - h_fd) : u_s - h_fd;
                    const double u_hi = pv.cs.kind() == Curve::Kind::Nurbs ? std::min(pv.us1, u_s + h_fd) : u_s + h_fd;
                    Point cp, cm; Vector nrp, nop, nrm, nom; double fp = 0.0, fm = 0.0;
                    eval_p(u_hi, cp, nrp, nop, fp);
                    eval_p(u_lo, cm, nrm, nom, fm);
                    const double slope = (fp - fm) / std::max(1e-15, u_hi - u_lo);
                    if (std::abs(slope) <= 1e-12)
                        break;
                    u_s -= fv / slope;
                }
                return pv.chg == 0 ? cross_from_ball(co, nr, no, r, side) : cross_from_ball(co, no, nr, r, side);
            };

            const auto harmless = convex ? brep_classify::State::Outside : brep_classify::State::Inside;
            const auto on_slot_surface = [&](size_t k, int slot, const Point& pt) {
                if (foot_on_face(sp[k].face[slot], pt))
                    return true;
                const auto it = g1_neighbors.find(sp[k].face[slot]);
                if (it != g1_neighbors.end())
                    for (const Spine& alt : it->second) {
                        const auto& bx = classified.boxes[classified.brep.m_faces[alt.face[0]].surface_index];
                        if (pt[0] < bx[0][0] - bnd_tol || pt[0] > bx[1][0] + bnd_tol ||
                            pt[1] < bx[0][1] - bnd_tol || pt[1] > bx[1][1] + bnd_tol ||
                            pt[2] < bx[0][2] - bnd_tol || pt[2] > bx[1][2] + bnd_tol)
                            continue;
                        if (foot_on_face(alt.face[0], pt))
                            return true;
                    }
                return brep_classify::point(classified, pt, bnd_tol) == brep_classify::State::Boundary;
            };
            std::vector<Cross> mid_cross(m);
            for (size_t k = 0; k < m; ++k) {
                for (double u : {0.15, 0.5, 0.85}) {
                    const Cross x = seg_cross(k, u);
                    if (u == 0.5)
                        mid_cross[k] = x;
                    if (!on_slot_surface(k, 0, x.p) || !on_slot_surface(k, 1, x.q))
                        return false;
                }
            }

            const auto apex_of = [](const Cross& x, double k_val) {
                const Point middle = x.p + (x.q - x.p) * 0.5;
                return x.w + (x.w - middle) * k_val;
            };
            double beyond = 0.0;
            for (double cand : {0.5, 1.0, 0.25, 2.0, 0.15, 0.1, 0.05}) {
                bool ok = true, any_chk = false;
                for (int pass_u = 0; pass_u < 2 && ok; ++pass_u)
                    for (size_t k = 0; k < m && ok; ++k) {
                        const Cross& xc = pass_u == 0 ? mid_cross[k] : cross_start[k];
                        const Point mid_pq = xc.p + (xc.q - xc.p) * 0.5;
                        if (xc.p.distance(xc.q) <= 10.0 * loop_tol || xc.w.distance(mid_pq) * cand <= 4.0 * loop_tol)
                            continue;
                        any_chk = true;
                        const auto ast = brep_classify::point(classified, apex_of(xc, cand), loop_tol);
                        if (ast != harmless) {
                            ok = false;
                            break;
                        }
                    }
                if (ok && any_chk) {
                    beyond = cand;
                    break;
                }
            }
            if (beyond <= 0.0)
                return false;

            const auto contact_at = [&](size_t k, double u) {
                (void)seg_cross(k, u);
                return contact_face;
            };
            const auto seam_crossing = [&](
                size_t k,
                int slot,
                double ua,
                double ub,
                int from,
                int to
            ) {
                const bool leaving = from >= 0;
                const int face = leaving ? from : to;
                const auto inside = [&](double u) {
                    const Cross x = seg_cross(k, u);
                    const Point& pt = slot == 0 ? x.p : x.q;
                    const Surface& ns = classified.brep.m_surfaces[classified.brep.m_faces[face].surface_index];
                    const std::pair<double, double> uv = ns.closest_parameters(pt);
                    const brep_classify::State state = brep_classify::face_uv(
                        classified,
                        face,
                        Point(uv.first, uv.second, 0.0),
                        1e-12
                    );

                    return state == brep_classify::State::Inside;
                };
                double a = ua;
                double b = ub;

                if (inside(a) != leaving)
                    a = std::max(0.0, ua - (ub - ua));

                for (int i = 0; i < 48 && b - a > 1e-13; ++i) {
                    const double mid = 0.5 * (a + b);

                    if (inside(mid) == leaving)
                        a = mid;
                    else
                        b = mid;
                }

                return 0.5 * (a + b);
            };
            const auto append_split = [&](
                size_t k,
                const std::function<Cross(double)>& eval,
                double ua,
                double ub,
                std::vector<BRep>& sheets,
                const bool* kink
            ) {
                std::vector<double> cuts;
                if (!is_pole_seg[k]) {
                    constexpr int N = 32;
                    const double lo = std::max(ua, 0.0);
                    const double hi = std::min(ub, 1.0);
                    const auto at = [&](int i) { return std::clamp(lo + (hi - lo) * i / N, lo + 1e-9, hi - 1e-9); };
                    std::array<int, 2> prev = contact_at(k, at(0));
                    for (int i = 1; i <= N && hi > lo; ++i) {
                        const std::array<int, 2> next = contact_at(k, at(i));
                        for (int slot = 0; slot < 2; ++slot)
                            if (next[slot] != prev[slot])
                                cuts.push_back(seam_crossing(
                                    k,
                                    slot,
                                    at(i - 1),
                                    at(i),
                                    prev[slot],
                                    next[slot]
                                ));
                        prev = next;
                    }
                }
                std::sort(cuts.begin(), cuts.end());
                double from = ua;
                for (double cut : cuts) {
                    if (cut - from < 1e-4 * (ub - ua) || ub - cut < 1e-4 * (ub - ua))
                        continue;
                    const bool fitted = append_wedge_segment(
                        eval,
                        from,
                        cut,
                        beyond,
                        fit_tol,
                        sheets,
                        0,
                        kink
                    );

                    if (!fitted)
                        return false;
                    from = cut;
                }
                return append_wedge_segment(
                    eval,
                    from,
                    ub,
                    beyond,
                    fit_tol,
                    sheets,
                    0,
                    kink
                );
            };

            std::vector<size_t> splits;
            for (size_t k = 0; k < m; ++k)
                if (miter_split[k])
                    splits.push_back(k);

            if (is_closed_comp && splits.empty()) {
                std::vector<BRep> sheets;
                for (size_t k = 0; k < m; ++k) {
                    if (pivots[k].active && !append_wedge_segment([&](double w) { return piv_cross(k, w); }, 0.0, 1.0, beyond, fit_tol, sheets))
                        return false;
                    used_g1_alt = false;
                    const bool fitted = append_split(
                        k,
                        [&](double u) { return seg_cross(k, u); },
                        0.0,
                        1.0,
                        sheets,
                        &used_g1_alt
                    );

                    if (!fitted)
                        return false;
                }
                BRep loop_solid = brep_sew::solid(sheets, tol);
                hold_rails_to_faces(loop_solid, rail_faces, tol);
                loop_tools.push_back({std::move(loop_solid), convex, {cross_start[0], cross_start[0]}, {false, false}});
            } else {
                struct SubChain {
                    size_t k_first = 0, k_last = 0;
                    bool miter_lo = false, miter_hi = false;
                    bool reent_lo = false, reent_hi = false;
                    size_t split_lo = 0, split_hi = 0;
                    int chg_lo = -1, chg_hi = -1;
                    double ext_lo = 0.0, ext_hi = 0.0;
                };
                std::vector<SubChain> subchains;
                if (is_closed_comp) {
                    for (size_t si = 0; si < splits.size(); ++si) {
                        const size_t kf = splits[si], ks = splits[(si + 1) % splits.size()];
                        subchains.push_back({
                            kf, (ks + m - 1) % m,
                            true, true,
                            miter_reentrant[kf], miter_reentrant[ks],
                            kf, ks,
                            miter_chg[kf], miter_chg[ks],
                            miter_ext_need[kf], miter_ext_need[ks]
                        });
                    }
                } else {
                    std::vector<size_t> bnds{0};
                    for (size_t s_idx : splits)
                        bnds.push_back(s_idx);
                    bnds.push_back(m);
                    for (size_t bi = 0; bi + 1 < bnds.size(); ++bi) {
                        const bool m_lo = bi > 0, m_hi = bi + 2 < bnds.size();
                        subchains.push_back({
                            bnds[bi], bnds[bi + 1] - 1,
                            m_lo, m_hi,
                            m_lo ? miter_reentrant[bnds[bi]] : false,
                            m_hi ? miter_reentrant[bnds[bi + 1]] : false,
                            m_lo ? bnds[bi] : 0,
                            m_hi ? bnds[bi + 1] : 0,
                            m_lo ? miter_chg[bnds[bi]] : -1,
                            m_hi ? miter_chg[bnds[bi + 1]] : -1,
                            m_lo ? miter_ext_need[bnds[bi]] : 0.0,
                            m_hi ? miter_ext_need[bnds[bi + 1]] : 0.0
                        });
                    }
                }

                std::vector<Spine> sp_ext = sp;
                std::vector<bool> need_ext(m, false);
                for (const SubChain& sc : subchains) {
                    need_ext[sc.k_first] = true;
                    need_ext[sc.k_last] = true;
                }
                for (size_t k = 0; k < m; ++k) {
                    if (!need_ext[k])
                        continue;
                    for (int slot = 0; slot < 2; ++slot)
                        if (sp_ext[k].surface[slot].kind() == Surface::Kind::Nurbs || sp_ext[k].surface[slot].kind() == Surface::Kind::Extrusion || sp_ext[k].surface[slot].kind() == Surface::Kind::Revolution)
                            sp_ext[k].surface[slot] = Surface(extend_nurbs_surface(sp_ext[k].surface[slot].nurbs(), 0.25));
                }
                auto seg_cross_ext = [&](size_t k, double u, int chg_slot) -> Cross {
                    if (u >= 0.0 && u <= 1.0)
                        return seg_cross(k, u);
                    require(!is_pole_seg[k], "Cannot extend pole segment");
                    const Vector vel = guides[k].evaluate(u < 0.0 ? 0.0 : 1.0, 1)[1];
                    const Point g_pt = (u < 0.0 ? c_start[k] : c_end[k]) + vel * (u < 0.0 ? u : (u - 1.0));
                    const Vector g_dir = vel.normalized();
                    Point c = g_pt, best_c = g_pt;
                    Vector n0, n1;
                    double worst = 1e300, best_worst = 1e300;
                    auto eval_slot = [&](int slot, const Point& x, Vector& n_out) {
                        return (chg_slot < 0 || slot == chg_slot) ? off(sp_ext[k], slot, x, g_pt, n_out) : off_loop(k, slot, x, g_pt, n_out);
                    };
                    for (int it = 0; it < 60 && worst > 1e-14 * r; ++it) {
                        const std::array<double, 3> f{eval_slot(0, c, n0) - side, eval_slot(1, c, n1) - side, (c - g_pt).dot(g_dir)};
                        worst = std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
                        if (worst < best_worst) {
                            best_worst = worst;
                            best_c = c;
                        }
                        if (worst <= 1e-14 * r)
                            break;
                        const Vector a = n1.cross(g_dir), b = g_dir.cross(n0), d = n0.cross(n1);
                        const double det = n0.dot(a);
                        require(std::abs(det) > 1e-12, "No ball of the radius touches both faces of a rounded edge");
                        const double damp = it >= 20 ? 0.5 : 1.0;
                        c = c - (a * f[0] + b * f[1] + d * f[2]) * (damp / det);
                    }
                    c = best_c;
                    require(best_worst < std::max(1e-6 * r, 10.0 * loop_tol), "No ball of the radius touches both faces of a rounded edge");
                    eval_slot(0, c, n0);
                    eval_slot(1, c, n1);
                    return cross_from_ball(c, n0, n1, r, side);
                };
                auto arc_mid_of = [](const Cross& x) {
                    const Point m_pq = x.p + (x.q - x.p) * 0.5;
                    return m_pq + (x.w - m_pq) * (x.weight / (1.0 + x.weight));
                };

                std::vector<BRep> raw_wedges(subchains.size());
                std::vector<std::array<Cross, 2>> sc_ends(subchains.size());
                std::vector<std::array<bool, 2>> sc_open(subchains.size(), {false, false});

                for (size_t si = 0; si < subchains.size(); ++si) {
                    const SubChain& sc = subchains[si];
                    const size_t k_first = sc.k_first, k_last = sc.k_last;
                    double u_lo = 0.0, u_hi = 1.0;
                    std::array<bool, 2> open_ends{false, false};
                    std::vector<BRep> clippers;

                    auto resolve_end = [&](bool is_hi) -> bool {
                        const size_t k_e = is_hi ? k_last : k_first;
                        const bool is_miter = is_hi ? sc.miter_hi : sc.miter_lo;
                        const bool is_reent = is_hi ? sc.reent_hi : sc.reent_lo;
                        const int chg_e = is_hi ? sc.chg_hi : sc.chg_lo;
                        double& u_target = is_hi ? u_hi : u_lo;
                        const Cross& x_base = is_hi ? cross_end[k_e] : cross_start[k_e];
                        if (!is_miter && x_base.p.distance(x_base.q) <= 10.0 * loop_tol)
                            return true;
                        if (is_pole_seg[k_e]) {
                            if (is_miter)
                                return false;
                            const int eid = edges[order[k_e]].edge;
                            open_ends[is_hi ? 1 : 0] = !on_face_rim(solid, sp[k_e].face[0], eid, x_base.p, tol) || !on_face_rim(solid, sp[k_e].face[1], eid, x_base.q, tol);
                            return !open_ends[is_hi ? 1 : 0];
                        }
                        const double spd = std::max(1e-6, guides[k_e].evaluate(is_hi ? 1.0 : 0.0, 1)[1].magnitude());
                        if (is_miter) {
                            const double base_d = is_hi ? sc.ext_hi : sc.ext_lo;
                            if (is_reent) {
                                for (double pad_d : {0.35 * r, 0.25 * r, 0.15 * r, 0.08 * r}) {
                                    const double ext_d = base_d + pad_d;
                                    const double du = std::min(5.0, ext_d / spd);
                                    const double cand_u = is_hi ? (1.0 + du) : -du;
                                    try {
                                        (void)seg_cross_ext(k_e, cand_u, chg_e);
                                        u_target = cand_u;
                                        return true;
                                    } catch (const std::exception&) {}
                                }
                                return false;
                            }
                            for (int pass_b = 0; pass_b < (base_d > 0.0 ? 2 : 1); ++pass_b) {
                                const double b_off = pass_b == 0 ? base_d : 0.0;
                                for (double pad_d : {0.25 * r, 0.15 * r, 0.08 * r, 0.03 * r}) {
                                    const double ext_d = b_off + pad_d;
                                    const double du = std::min(5.0, ext_d / spd);
                                    const double cand_u = is_hi ? (1.0 + du) : -du;
                                    try {
                                        const Cross xc = seg_cross_ext(k_e, cand_u, chg_e);
                                        const Point& p_chg = chg_e == 0 ? xc.p : xc.q;
                                        if (brep_classify::point(classified, p_chg, tol) == harmless && brep_classify::point(classified, apex_of(xc, beyond), loop_tol) == harmless) {
                                            u_target = cand_u;
                                            return true;
                                        }
                                    } catch (const std::exception&) {}
                                }
                            }
                            return false;
                        }
                        for (double ext_d : {0.15 * r, 0.3 * r, 0.5 * r, 0.8 * r, 1.1 * r, 1.5 * r, 2.0 * r, 2.6 * r, 3.2 * r}) {
                            const double du = std::min(6.0, ext_d / spd);
                            const double cand_u = is_hi ? (1.0 + du) : -du;
                            try {
                                const Cross xc = seg_cross_ext(k_e, cand_u, -1);
                                const auto st_p = brep_classify::point(classified, xc.p, tol);
                                const auto st_q = brep_classify::point(classified, xc.q, tol);
                                const auto st_m = brep_classify::point(classified, arc_mid_of(xc), tol);
                                const auto st_a = brep_classify::point(classified, apex_of(xc, beyond), loop_tol);
                                if (st_p == harmless && st_q == harmless && st_m == harmless && st_a == harmless) {
                                    u_target = cand_u;
                                    return true;
                                }
                            } catch (const std::exception&) {}
                        }
                        const int eid = edges[order[k_e]].edge;
                        if (on_face_rim(solid, sp[k_e].face[0], eid, x_base.p, tol) && on_face_rim(solid, sp[k_e].face[1], eid, x_base.q, tol))
                            return true;
                        if (!convex) {
                            const int v_id = is_hi ? v_last : verts[0];
                            const Point V = solid.m_vertices[v_id].point;
                            const Vector d_out = (is_hi ? stb[k_e].t : sta[k_e].t) * ((fwd[k_e] == is_hi) ? 1.0 : -1.0);
                            int best_fc = -1;
                            double best_dot = 0.15;
                            for (int fi = 0; fi < solid.face_count(); ++fi) {
                                if (fi == sp[k_e].face[0] || fi == sp[k_e].face[1])
                                    continue;
                                bool has_v = false;
                                for (const BRepRef& wr : solid.m_faces[fi].wires)
                                    for (const BRepRef& er : solid.m_wires[wr.index].edges)
                                        if (solid.m_edges[er.index].start_vertex == v_id || solid.m_edges[er.index].end_vertex == v_id)
                                            has_v = true;
                                if (!has_v)
                                    continue;
                                const Surface& s_fi = solid.m_surfaces[solid.m_faces[fi].surface_index];
                                const auto [uf, vf] = s_fi.closest_parameters(V);
                                const Vector nf = (s_fi.normal_at(uf, vf) * (solid.face_orientation(fi) == F ? 1.0 : -1.0)).normalized();
                                if (nf.dot(d_out) > best_dot) {
                                    best_dot = nf.dot(d_out);
                                    best_fc = fi;
                                }
                            }
                            if (best_fc >= 0) {
                                BRep clp;
                                if (make_cap_clipper(solid, best_fc, V, r, tol, clp)) {
                                    for (double ext_d : {1.2 * r, 0.8 * r, 0.5 * r, 0.3 * r, 0.15 * r, 0.08 * r, 0.04 * r}) {
                                        const double du = std::min(4.0, ext_d / spd);
                                        const double cand_u = is_hi ? (1.0 + du) : -du;
                                        try {
                                            (void)seg_cross_ext(k_e, cand_u, -1);
                                            u_target = cand_u;
                                            clippers.push_back(std::move(clp));
                                            return true;
                                        } catch (const std::exception&) {}
                                    }
                                }
                            }
                        }
                        return false;
                    };

                    if (!resolve_end(false) || !resolve_end(true))
                        return false;

                    std::vector<BRep> chain_sheets;
                    size_t k = k_first;
                    bool first_seg = true;
                    while (true) {
                        if (!first_seg && pivots[k].active && !append_wedge_segment([&](double w) { return piv_cross(k, w); }, 0.0, 1.0, beyond, fit_tol, chain_sheets))
                            return false;
                        if (first_seg && sc.reent_lo && u_lo < -1e-9 && !append_wedge_segment([&](double u) { return seg_cross_ext(k, u, sc.chg_lo); }, u_lo, 0.0, beyond, fit_tol, chain_sheets))
                            return false;
                        const double seg_u0 = (first_seg && !sc.reent_lo) ? u_lo : 0.0;
                        const double seg_u1 = (k == k_last && !sc.reent_hi) ? u_hi : 1.0;
                        auto eval_seg = [&](double u) -> Cross {
                            if (u < 0.0)
                                return seg_cross_ext(k, u, sc.chg_lo);
                            if (u > 1.0)
                                return seg_cross_ext(k, u, sc.chg_hi);
                            return seg_cross(k, u);
                        };
                        used_g1_alt = false;
                        const bool fitted = append_split(
                            k,
                            eval_seg,
                            seg_u0,
                            seg_u1,
                            chain_sheets,
                            &used_g1_alt
                        );

                        if (!fitted)
                            return false;
                        if (k == k_last && sc.reent_hi && u_hi > 1.0 + 1e-9 && !append_wedge_segment([&](double u) { return seg_cross_ext(k, u, sc.chg_hi); }, 1.0, u_hi, beyond, fit_tol, chain_sheets))
                            return false;
                        if (k == k_last)
                            break;
                        first_seg = false;
                        k = (k + 1) % m;
                    }
                    const Cross x_lo = u_lo < 0.0 ? seg_cross_ext(k_first, u_lo, sc.chg_lo) : cross_start[k_first];
                    const Cross x_hi = u_hi > 1.0 ? seg_cross_ext(k_last, u_hi, sc.chg_hi) : cross_end[k_last];
                    for (const Cross& xc : {x_lo, x_hi}) {
                        const Point ap = apex_of(xc, beyond);
                        if (xc.p.distance(xc.q) > tol)
                            chain_sheets.push_back(brep_sweep::face({end_conic_arc(xc), Curve::line(xc.q, ap), Curve::line(ap, xc.p)}, {}, tol));
                    }
                    BRep w_solid = brep_sew::solid(chain_sheets, tol);
                    hold_rails_to_faces(w_solid, rail_faces, tol);
                    for (const BRep& clp : clippers)
                        w_solid = combined(w_solid, clp, bop::Operation::Intersection);
                    raw_wedges[si] = std::move(w_solid);
                    sc_ends[si] = {x_lo, x_hi};
                    sc_open[si] = open_ends;
                }

                std::vector<BRep> final_wedges = raw_wedges;
                for (size_t si = 0; si < subchains.size(); ++si) {
                    const SubChain& sc_a = subchains[si];
                    if (!sc_a.miter_hi || !sc_a.reent_hi)
                        continue;
                    const size_t sj = is_closed_comp ? ((si + 1) % subchains.size()) : (si + 1);
                    if (sj >= subchains.size())
                        continue;
                    const SubChain& sc_b = subchains[sj];
                    const size_t sp_idx = sc_a.split_hi;
                    const Point V_mit = solid.m_vertices[verts[sp_idx]].point;
                    const int chg = miter_chg[sp_idx];
                    const int wall_a = sp[sc_a.k_last].face[chg];
                    const int wall_b = sp[sc_b.k_first].face[chg];
                    const double reach_r = std::max(2.5 * r, miter_ext_need[sp_idx] + 1.5 * r);
                    BRep slab_a, slab_b;
                    if (!make_local_wall_slab(solid, wall_a, V_mit, reach_r, convex, tol, slab_a) ||
                        !make_local_wall_slab(solid, wall_b, V_mit, reach_r, convex, tol, slab_b))
                        return false;
                    const BRep keep_b = combined(slab_b, raw_wedges[sj], bop::Operation::Difference);
                    const BRep keep_a = combined(slab_a, raw_wedges[si], bop::Operation::Difference);
                    final_wedges[si] = combined(final_wedges[si], keep_b, bop::Operation::Difference);
                    final_wedges[sj] = combined(final_wedges[sj], keep_a, bop::Operation::Difference);
                }

                for (size_t si = 0; si < subchains.size(); ++si)
                    loop_tools.push_back({std::move(final_wedges[si]), convex, sc_ends[si], sc_open[si]});
            }
        }
        out = brep_blend::applied(solid, loop_tools, {}, "A rounded solid", tol);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

}

BRep fillet(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {
    require(solid.is_solid(), "A fillet needs a solid");
    require(!edges.empty(), "A fillet needs an edge");
    if (int(edges.size()) == solid.edge_count() && solid.solid_count() == 1 && solid.m_solids[0].shells.size() == 1) {
        const double r = edges[0].radius;
        if (r > 10.0 * tolerance && std::all_of(edges.begin(), edges.end(), [&](const Edge& e) {
            return e.radius_end < 0.0 && std::abs(e.radius - r) <= 1e-12;
        })) {
            const bool convex_poly = all_planar_convex(solid, tolerance);
            try {
                BRep inner;
                if (convex_poly)
                    inner = solid.offset_convex(-r, tolerance);
                else {
                    try {
                        std::map<int, double> mv;
                        for (int f = 0; f < solid.face_count(); ++f)
                            mv[f] = -r;
                        inner = brep_tweak::move(solid, mv, tolerance);
                    } catch (const std::exception&) {
                        inner = solid.offset_convex(-r, tolerance);
                    }
                }
                if ((convex_poly && inner.is_solid() && inner.face_count() >= 4) ||
                    (inner.face_count() == solid.face_count() && inner.edge_count() == solid.edge_count() && inner.vertex_count() == solid.vertex_count()))
                    return brep_near::grown_convex_polyhedron(inner, r, tolerance);
            } catch (const std::exception&) {
                if (convex_poly)
                    throw;
            }
        }
    }
    try {
        return fillet_square_rims(solid, edges, tolerance);
    } catch (const std::exception&) {}
    try {
        const BRep nurbs_solid = solid.is_nurbs() ? solid : solid.as_nurbs(false);
        const brep_classify::Solid classified(nurbs_solid, false);
        const bool tried_g1 = needs_g1_closed_loop(solid, edges, tolerance);
        if (tried_g1) {
            BRep looped;
            if (try_g1_closed_loop(solid, classified, edges, tolerance, looped))
                return looped;
        }
        try {
            std::vector<Tool> tools;
            for (size_t i = 0; i < edges.size(); ++i) {
                const Edge& e = edges[i];
                require(e.radius > 0.0 || e.radius_end > 0.0, "A fillet needs a radius");
                const Spine s = brep_edge_frame::spine(solid, e.edge);
                const auto [t0, t1] = s.curve.domain();
                const Station mid = brep_edge_frame::station(s, 0.5 * (t0 + t1));
                const bool convex = mid.g[1].dot(mid.n[0]) < 0.0;
                try {
                    Tool tool;
                    if (!try_open_end_capped_wedge(solid, classified, edges, i, s, convex, tool, tolerance))
                        tool = brep_blend::wedge(solid, s, e.edge, [&](double t) { return ball(s, t, e.radius_end < 0.0 ? e.radius : e.radius + (e.radius_end - e.radius) * (t - t0) / (t1 - t0), convex); }, tolerance, &classified);
                    tools.push_back(std::move(tool));
                } catch (const std::runtime_error& err) {
                    BRep swallowed;
                    if (std::string(err.what()) == "A blend runs off a face of its edge" && try_swallow_narrow_face(solid, classified, edges, i, tolerance, swallowed))
                        return swallowed;
                    throw;
                }
            }
            return brep_blend::applied(solid, tools, corners(solid, classified, edges, tools, tolerance), "A rounded solid", tolerance);
        } catch (const std::runtime_error& err) {
            BRep looped;
            const bool unmet_end = std::string(err.what()).find("takes it on with the same section") != std::string::npos;
            if (!tried_g1 && try_g1_closed_loop(solid, classified, edges, tolerance, looped, unmet_end))
                return looped;
            throw;
        }
    } catch (const std::runtime_error&) {
        double r_all = 0.0;
        if (all_convex_sharp_edges_rounded(solid, edges, r_all, tolerance)) {
            const BRep inner = brep_near::offset_solid(solid, -r_all, tolerance);
            require(inner.is_solid() && inner.face_count() >= 2 && brep_check::check(inner).valid(), "No ball of the radius fits inside the solid");
            const BRep outer = brep_near::offset_solid(inner, r_all, tolerance);
            require(outer.is_solid() && brep_check::check(outer).valid(), "The rounded convex solid is not valid");
            return outer;
        }
        throw;
    }
}

BRep conic(const BRep& solid, int edge, double first, double second, double rho, int face, double tolerance) {
    require(solid.is_solid() && rho > 0.0 && rho < 1.0 && first > 0.0 && second > 0.0, "A conic blend needs a solid, two distances and a fullness between 0 and 1");
    const Spine s = brep_edge_frame::spine(solid, edge, face);
    const Tool tool = brep_blend::wedge(solid, s, edge, [&](double t) {
        const Station st = brep_edge_frame::station(s, t);
        const Point p = brep_edge_frame::reach(s.surface[0], st, 0, first), q = brep_edge_frame::reach(s.surface[1], st, 1, second);
        // Where the faces' tangents at p and q cross, in the plane square to the edge: 2 x 2 in that plane.
        Vector n[2];
        for (int i = 0; i < 2; ++i) {
            const auto [u, v] = s.surface[i].closest_parameters(i ? q : p);
            n[i] = s.surface[i].normal_at(u, v);
        }
        const Vector d0 = n[0].cross(st.t), d1 = n[1].cross(st.t), between = q - p;
        const double det = d0.cross(d1).dot(st.t);
        brep_edge_frame::require(std::abs(det) > 1e-12, "The faces of a blended edge are tangent along it");
        return Cross{st.e, p, q, p + d0 * (between.cross(d1).dot(st.t) / det), rho / (1.0 - rho)};
    }, tolerance);
    return brep_blend::applied(solid, {tool}, {}, "A solid with a conic blend", tolerance);
}

}
