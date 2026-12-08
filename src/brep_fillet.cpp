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
std::vector<std::pair<BRep, bool>> corners(const BRep& b, const std::vector<Edge>& edges, const std::vector<Tool>& tools, double tolerance) {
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
            require(brep_classify::point(b, deepest, tolerance) == brep_classify::State::Inside, "A rounded inside corner has no solid behind it");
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
                    require(pl.items[prev].t1.dot(pl.items[k].t0) >= 1.0 - 1e-5, "Rim wire is not G1 smooth");
                    require(pl.items[prev].a_wall1.dot(pl.items[k].a_wall0) >= 1.0 - 1e-5, "Wall normals jump at vertex");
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
        for (size_t k = 0; k < m; ++k) {
            v_wall[k] = map_vert(pl.orig_verts[k]);
            // If this vertex lies between two arcs or lines, check if either incident item is a sphere corner (|r_spine| <= 10*tol):
            const size_t prev = (k + m - 1) % m;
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
        if (m >= 2 && pl.items[m - 1].is_circle && std::abs(pl.items[m - 1].r_spine) <= 10.0 * tolerance) {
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
                const Point c0 = it.e0 - pl.a_cap * r - it.a_wall0 * r;
                const Point c1 = it.e1 - pl.a_cap * r - it.a_wall0 * r;
                const bool neg_s = pl.side < 0.0;
                const int b_surf = out.add_surface(Surface::cylinder(neg_s ? c0 : c1, it.t0 * (-pl.side), pl.a_cap, r, {0.0, 0.5 * PI, 0.0, Lc}));
                const double vs_uv = neg_s ? 0.0 : Lc, ve_uv = neg_s ? Lc : 0.0;
                built_faces.push_back(brep_make::face(out, b_surf, {{
                    {q_arc[k], F, Point(0.0, vs_uv, 0.0), Point(0.5 * PI, vs_uv, 0.0), true},
                    {e_on_wall, F, Point(0.5 * PI, vs_uv, 0.0), Point(0.5 * PI, ve_uv, 0.0), true},
                    {q_arc[next], R, Point(0.5 * PI, ve_uv, 0.0), Point(0.0, ve_uv, 0.0), true},
                    {e_on_cap, R, Point(0.0, ve_uv, 0.0), Point(0.0, vs_uv, 0.0), true}
                }}, tolerance));
            } else if (it.r_spine > 10.0 * tolerance) {
                const Vector er0 = (it.e0 - it.c_ctr) * (1.0 / it.c_rad);
                const Vector z_tor = pl.n_cap * it.s_c;
                const Vector y_tor = z_tor.cross(er0);
                const int e_on_cap = add_edge_3d(Curve::circle(it.c_ctr, er0, y_tor, it.r_spine, 0.0, it.sw_abs), 0.0, it.sw_abs, vc0, vc1);
                cap_uses.push_back({e_on_cap, F, {}, {}, false});
                const double v_wall_uv = it.s_c > 0.0 ? 0.0 : PI;
                const double v_cap_uv = it.s_c > 0.0 ? (-pl.side > 0.0 ? 0.5 * PI : -0.5 * PI) : (-pl.side < 0.0 ? 0.5 * PI : 1.5 * PI);
                const int b_surf = out.add_surface(Surface::torus(it.c_ctr - pl.a_cap * r, z_tor, er0, it.r_spine, r,
                    {0.0, it.sw_abs, std::min(v_cap_uv, v_wall_uv), std::max(v_cap_uv, v_wall_uv)}));
                built_faces.push_back(brep_make::face(out, b_surf, {{
                    {q_arc[k], F, Point(0.0, v_cap_uv, 0.0), Point(0.0, v_wall_uv, 0.0), true},
                    {e_on_wall, F, Point(0.0, v_wall_uv, 0.0), Point(it.sw_abs, v_wall_uv, 0.0), true},
                    {q_arc[next], R, Point(it.sw_abs, v_wall_uv, 0.0), Point(it.sw_abs, v_cap_uv, 0.0), true},
                    {e_on_cap, R, Point(it.sw_abs, v_cap_uv, 0.0), Point(0.0, v_cap_uv, 0.0), true}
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
                    {q_arc[k], F, Point(0.0, v_cap_uv, 0.0), Point(0.0, 0.0, 0.0), true},
                    {e_on_wall, F, Point(0.0, 0.0, 0.0), Point(it.sw_abs, 0.0, 0.0), true},
                    {q_arc[next], R, Point(it.sw_abs, 0.0, 0.0), Point(it.sw_abs, v_cap_uv, 0.0), true},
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
    } catch (const std::exception&) {
    }
    try {
        const brep_classify::Solid classified(solid, false);
        std::vector<Tool> tools;
        for (size_t i = 0; i < edges.size(); ++i) {
            const Edge& e = edges[i];
            require(e.radius > 0.0 || e.radius_end > 0.0, "A fillet needs a radius");
            const Spine s = brep_edge_frame::spine(solid, e.edge);
            const auto [t0, t1] = s.curve.domain();
            const Station mid = brep_edge_frame::station(s, 0.5 * (t0 + t1));
            const bool convex = mid.g[1].dot(mid.n[0]) < 0.0;
            try {
                tools.push_back(brep_blend::wedge(solid, s, e.edge, [&](double t) { return ball(s, t, e.radius_end < 0.0 ? e.radius : e.radius + (e.radius_end - e.radius) * (t - t0) / (t1 - t0), convex); }, tolerance, &classified));
            } catch (const std::runtime_error& err) {
                BRep swallowed;
                if (std::string(err.what()) == "A blend runs off a face of its edge" && try_swallow_narrow_face(solid, classified, edges, i, tolerance, swallowed))
                    return swallowed;
                throw;
            }
        }
        return brep_blend::applied(solid, tools, corners(solid, edges, tools, tolerance), "A rounded solid", tolerance);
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
