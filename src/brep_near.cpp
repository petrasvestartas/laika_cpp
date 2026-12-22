#include "brep_near.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_edge_frame.h"
#include "brep_fillet.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_thicken.h"
#include "brep_tweak.h"
#include "primitives.h"
#include "xform.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace laika_cpp::brep_near {
namespace {

constexpr double PI = 3.14159265358979323846;
constexpr double TAU = 2.0 * PI;
constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;

void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

double rem_euclid(double a, double m) {
    const double r = std::fmod(a, m);
    return r < 0.0 ? r + m : r;
}

struct Vec2 {
    double x = 0.0, y = 0.0;
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double cross(const Vec2& o) const { return x * o.y - y * o.x; }
    double norm() const { return std::hypot(x, y); }
    double dist(const Vec2& o) const { return std::hypot(x - o.x, y - o.y); }
    Vec2 perp() const { return {-y, x}; }
};

BRep bop_op(const BRep& a, const BRep& b, bop::Operation op) {
    bop::Report report;
    BRep out = bop::apply(a, b, op, 0.0, &report);
    require(report.failure.empty(), "Boolean operation failed: " + report.failure);
    return out;
}

struct Box3 {
    Point lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    void add(const Point& p) {
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    }
};

Box3 brep_box(const BRep& b) {
    Box3 box;
    for (const BRepVertex& v : b.m_vertices)
        box.add(v.point);
    for (const Surface& s : b.m_surfaces) {
        const AABB sb = s.aabb();
        box.add(sb.min_point());
        box.add(sb.max_point());
    }
    return box;
}

bool boxes_overlap(const Box3& a, const Box3& b, double pad = 1e-5) {
    for (int d = 0; d < 3; ++d)
        if (a.hi[d] + pad < b.lo[d] || b.hi[d] + pad < a.lo[d])
            return false;
    return true;
}

Box3 merge_box(const Box3& a, const Box3& b) {
    Box3 out = a;
    out.add(b.lo);
    out.add(b.hi);
    return out;
}

BRep union_all(std::vector<BRep> parts) {
    parts.erase(std::remove_if(parts.begin(), parts.end(), [](const BRep& b) { return b.face_count() == 0; }), parts.end());
    require(!parts.empty(), "No solid parts to unite");
    std::vector<Box3> boxes;
    boxes.reserve(parts.size());
    for (const BRep& p : parts)
        boxes.push_back(brep_box(p));
    while (parts.size() > 1) {
        // A part apart from all the others waits for one that reaches it: only when no two overlap are they joined as they are.
        bool apart = true;
        for (size_t i = 0; apart && i < parts.size(); ++i)
            for (size_t j = i + 1; apart && j < parts.size(); ++j)
                apart = !boxes_overlap(boxes[i], boxes[j]);
        std::vector<BRep> next;
        std::vector<Box3> next_boxes;
        std::vector<bool> used(parts.size(), false);
        for (size_t i = 0; i < parts.size(); ++i) {
            if (used[i])
                continue;
            used[i] = true;
            size_t partner = parts.size();
            for (size_t j = i + 1; j < parts.size(); ++j)
                if (!used[j] && boxes_overlap(boxes[i], boxes[j])) {
                    partner = j;
                    break;
                }
            if (partner == parts.size() && apart) {
                for (size_t j = i + 1; j < parts.size(); ++j)
                    if (!used[j]) {
                        partner = j;
                        break;
                    }
            }
            if (partner < parts.size()) {
                used[partner] = true;
                next.push_back(bop_op(parts[i], parts[partner], bop::Operation::Union));
                next_boxes.push_back(merge_box(boxes[i], boxes[partner]));
            } else {
                next.push_back(std::move(parts[i]));
                next_boxes.push_back(boxes[i]);
            }
        }
        parts = std::move(next);
        boxes = std::move(next_boxes);
    }
    return std::move(parts[0]);
}

Curve recognized_edge_curve(const BRep& b, int edge) {
    const Curve raw = b.edge_curve(edge);
    if (raw.kind() != Curve::Kind::Nurbs)
        return raw;
    return Curve::recognized(raw.nurbs(), 1e-10);
}

Surface recognized_face_surface(const BRep& b, int face, double* normal_flip = nullptr) {
    const Surface& raw = b.m_surfaces[b.m_faces[face].surface_index];
    if (normal_flip)
        *normal_flip = 1.0;
    if (raw.kind() != Surface::Kind::Nurbs)
        return raw;
    Surface rec = Surface::recognized(raw.nurbs(), 1e-9);
    if (rec.kind() == Surface::Kind::Nurbs)
        return raw;
    const auto [u0, u1] = raw.domain(0);
    const auto [v0, v1] = raw.domain(1);
    const Point pm = raw.point_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    const Vector nr = raw.normal_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    const auto [ur, vr] = rec.closest_parameters(pm);
    if (nr.magnitude() > 0.5 && rec.normal_at(ur, vr).dot(nr) < 0.0) {
        if (normal_flip)
            *normal_flip = -1.0;
    }
    return rec;
}

}

bool face_interior_sample(const BRep& b, int face, Point& pt, Vector& outward) {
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
            if (pc == e.pcurves.end()) {
                uv_ok = false;
                break;
            }
            const bool rev = r.orientation == R;
            const bool sec = rev && pc->curve_2d_index_2 >= 0;
            const int ci = sec ? pc->curve_2d_index_2 : pc->curve_2d_index;
            if (ci < 0) {
                uv_ok = false;
                break;
            }
            const auto [s0, s1] = b.pcurve_range(*pc, sec);
            if (!(s1 > s0)) {
                uv_ok = false;
                break;
            }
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
        if (poly.size() >= 2) {
            for (size_t i = 0; i < poly.size(); ++i)
                segs.push_back({poly[i], poly[(i + 1) % poly.size()]});
        }
    }
    if (uv_ok && !segs.empty() && umax > umin && vmax > vmin) {
        for (int dir = 0; dir < 2; ++dir) {
            const int ax = dir == 0 ? 1 : 0, oth = 1 - ax;
            const double lo = ax == 0 ? umin : vmin, hi = ax == 0 ? umax : vmax;
            for (double frac : {0.5137, 0.3179, 0.7193, 0.2131, 0.8173}) {
                const double cut = lo + frac * (hi - lo);
                std::vector<double> hits;
                for (const auto& [p0, p1] : segs) {
                    if ((p0[ax] <= cut && p1[ax] > cut) || (p1[ax] <= cut && p0[ax] > cut))
                        hits.push_back(p0[oth] + (p1[oth] - p0[oth]) * (cut - p0[ax]) / (p1[ax] - p0[ax]));
                }
                if (hits.size() >= 2 && hits.size() % 2 == 0) {
                    std::sort(hits.begin(), hits.end());
                    size_t best_k = 0;
                    double best_w = -1.0;
                    for (size_t k = 0; k + 1 < hits.size(); k += 2)
                        if (hits[k + 1] - hits[k] > best_w) {
                            best_w = hits[k + 1] - hits[k];
                            best_k = k;
                        }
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
    const std::vector<Mesh> meshes = b.face_meshes();
    if (face >= int(meshes.size()))
        return false;
    const auto [pts, tris] = meshes[face].to_vertices_and_faces();
    if (tris.empty())
        return false;
    size_t best = 0;
    double best_area = -1.0;
    for (size_t i = 0; i < tris.size(); ++i) {
        if (tris[i].size() < 3)
            continue;
        const double area = (pts[tris[i][1]] - pts[tris[i][0]]).cross(pts[tris[i][2]] - pts[tris[i][0]]).magnitude();
        if (area > best_area) {
            best_area = area;
            best = i;
        }
    }
    if (best_area <= 0.0)
        return false;
    const Point c = pts[tris[best][0]] + ((pts[tris[best][1]] - pts[tris[best][0]]) + (pts[tris[best][2]] - pts[tris[best][0]])) * (1.0 / 3.0);
    const auto [u, v] = s.closest_parameters(c);
    pt = s.point_at(u, v);
    outward = s.normal_at(u, v) * ori_sgn;
    return outward.magnitude() > 0.5;
}

namespace {

Vector face_outward_at(const BRep& b, int face, const Point& p) {
    const Surface& s = b.m_surfaces[b.m_faces[face].surface_index];
    const auto [u, v] = brep_edge_frame::foot(s, p);
    return s.normal_at(u, v) * (b.face_orientation(face) == F ? 1.0 : -1.0);
}

void classify_edges(const BRep& b, std::vector<int>& convex, std::vector<int>& concave) {
    convex.clear();
    concave.clear();
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated || b.m_edges[e].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> uses = b.edge_faces(e);
        if (uses.size() != 2 || uses[0].index == uses[1].index)
            continue;
        const brep_edge_frame::Spine sp = brep_edge_frame::spine(b, e);
        const auto [t0, t1] = sp.curve.domain();
        const brep_edge_frame::Station st = brep_edge_frame::station(sp, 0.5 * (t0 + t1));
        const double bend = st.g[1].dot(st.n[0]);
        if (bend < -1e-6)
            convex.push_back(e);
        else if (bend > 1e-6)
            concave.push_back(e);
    }
}

bool cone_convex_apex(const BRep& b, int face) {
    double flip = 1.0;
    const Surface s = recognized_face_surface(b, face, &flip);
    if (s.kind() != Surface::Kind::Cone)
        return false;
    Point pt;
    Vector out;
    if (!face_interior_sample(b, face, pt, out))
        return false;
    const Vector off = pt - s.origin();
    const Vector rad = off - s.z() * off.dot(s.z());
    return out.dot(rad) > 0.0;
}

bool cone_concave_apex(const BRep& b, int face) {
    const Surface s = recognized_face_surface(b, face);
    return s.kind() == Surface::Kind::Cone && !cone_convex_apex(b, face);
}

std::vector<int> corner_vertices(const BRep& b, const std::vector<int>& edges, const std::function<bool(int)>& apex_face) {
    std::map<int, std::vector<Vector>> leaving;
    for (int e : edges) {
        const BRepEdge& edge = b.m_edges[e];
        if (edge.degenerated || edge.curve_3d_index < 0)
            continue;
        const Curve c = b.edge_curve(e);
        const auto [t0, t1] = c.domain();
        const Vector d0 = c.evaluate(t0, 1)[1].normalized();
        const Vector d1 = c.evaluate(t1, 1)[1].normalized() * -1.0;
        leaving[edge.start_vertex].push_back(d0);
        leaving[edge.end_vertex].push_back(d1);
    }
    std::set<int> out;
    for (const auto& [v, dirs] : leaving) {
        const bool smooth = dirs.size() == 2 && dirs[0].dot(dirs[1]) <= -1.0 + 1e-5;
        if (!smooth)
            out.insert(v);
    }
    for (int f = 0; f < b.face_count(); ++f) {
        if (!apex_face(f))
            continue;
        for (const BRepRef& w : b.m_faces[f].wires)
            for (const BRepRef& u : b.m_wires[w.index].edges)
                if (b.m_edges[u.index].degenerated)
                    out.insert(b.m_edges[u.index].start_vertex);
    }
    return std::vector<int>(out.begin(), out.end());
}

BRep ball_at(const Point& center, double radius) {
    BRep s = BRep::create_sphere(radius);
    // Tilt pole axis away from standard coordinate axes so planar/cylindrical caps rarely hit poles.
    const Vector axis = Vector(0.23145502494, 0.37139067635, 0.89910885732).normalized();
    const Vector rot_axis = Vector(0, 0, 1).cross(axis).normalized();
    const double rot_ang = std::acos(std::clamp(axis[2], -1.0, 1.0));
    s.transform(Xform::rotation(rot_axis, rot_ang));
    s.transform(Xform::translation(center[0], center[1], center[2]));
    return s;
}

BRep make_cylinder_along(const Point& p0, const Vector& dir, double length, double radius) {
    const Vector z = dir.normalized();
    BRep c = BRep::create_cylinder(radius, length);
    if (z[2] < 1.0 - 1e-15) {
        if (z[2] < -1.0 + 1e-15)
            c.transform(Xform::rotation_x(PI));
        else
            c.transform(Xform::rotation(Vector(-z[1], z[0], 0.0).normalized(), std::acos(std::clamp(z[2], -1.0, 1.0))));
    }
    c.transform(Xform::translation(p0[0], p0[1], p0[2]));
    return c;
}

struct Stretch2D {
    std::function<std::array<Vec2, 3>(double)> eval;
    double start = 0.0, end = 1.0;
    bool closed = false;
    std::vector<double> breaks;

    double span() const { return end - start; }
    double wrap(double u) const { return closed ? start + rem_euclid(u - start, span()) : u; }
    double apart(double a, double b) const {
        if (!closed)
            return std::abs(a - b);
        const double r = rem_euclid(a - b, span());
        return std::min(r, span() - r);
    }
    std::array<Vec2, 3> at(double u) const { return eval(wrap(u)); }
    std::pair<Vec2, Vec2> parallel(double u, double side, double d) const {
        const auto [p, dp, ddp] = at(u);
        const double len = dp.norm();
        const Vec2 n = dp.perp() * (side / std::max(len, 1e-300));
        const double k = n.dot(ddp) / std::max(dp.dot(dp), 1e-300);
        return {p + n * d, dp * (1.0 - d * k)};
    }
    double bend(double u, double side) const {
        const auto [p, dp, ddp] = at(u);
        (void)p;
        const Vec2 n = dp.perp() * (side / std::max(dp.norm(), 1e-300));
        return n.dot(ddp) / std::max(dp.dot(dp), 1e-300);
    }
    std::vector<double> samples(int n, const std::vector<double>& extra = {}) const {
        const double step = span() / n;
        const int last = closed ? n - 1 : n;
        std::vector<double> us;
        us.reserve(last + 1 + breaks.size() + extra.size());
        for (int i = 0; i <= last; ++i)
            us.push_back(start + step * i);
        for (double b : breaks)
            if (b > start && b < end)
                us.push_back(b);
        for (double b : extra)
            if (b > start && b < end)
                us.push_back(b);
        std::sort(us.begin(), us.end());
        us.erase(std::unique(us.begin(), us.end(), [&](double a, double b) { return std::abs(a - b) <= 1e-14 * span(); }), us.end());
        return us;
    }
    std::vector<double> cusps(double side, double d) const {
        const auto g = [&](double u) { return d * bend(u, side) - 1.0; };
        std::vector<double> us = samples(512);
        if (closed)
            us.push_back(end);
        std::vector<double> gs(us.size());
        for (size_t i = 0; i < us.size(); ++i)
            gs[i] = g(us[i]);
        const auto root = [&](double lo, double hi) {
            const bool up = g(lo) <= 0.0;
            for (int it = 0; it < 120; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (mid <= lo || mid >= hi)
                    break;
                if ((g(mid) <= 0.0) == up)
                    lo = mid;
                else
                    hi = mid;
            }
            return 0.5 * (lo + hi);
        };
        std::vector<double> out;
        for (size_t i = 0; i + 1 < us.size(); ++i)
            if ((gs[i] <= 0.0) != (gs[i + 1] <= 0.0))
                out.push_back(root(us[i], us[i + 1]));
        const size_t m = closed ? us.size() - 1 : us.size();
        for (size_t i = 0; i < m; ++i) {
            size_t prev = 0, next = 0;
            if (closed) {
                prev = (i + m - 1) % m;
                next = (i + 1) % m;
            } else if (i > 0 && i + 1 < m) {
                prev = i - 1;
                next = i + 1;
            } else
                continue;
            const double a = gs[prev], b = gs[i], c = gs[next];
            const bool peak = b >= a && b >= c && b <= 0.0;
            const bool dip = b <= a && b <= c && b > 0.0;
            if (!peak && !dip)
                continue;
            double lo = closed ? us[i] - rem_euclid(us[i] - us[prev], span()) : us[prev];
            double hi = closed ? us[i] + rem_euclid(us[next] - us[i], span()) : us[next];
            const double l0 = lo, h0 = hi, sign = peak ? 1.0 : -1.0, gr = 0.5 * (std::sqrt(5.0) - 1.0);
            double x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo);
            double f1 = sign * g(x1), f2 = sign * g(x2);
            for (int it = 0; it < 80 && hi - lo > 1e-15 * span(); ++it) {
                if (f1 > f2) {
                    hi = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = hi - gr * (hi - lo);
                    f1 = sign * g(x1);
                } else {
                    lo = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = lo + gr * (hi - lo);
                    f2 = sign * g(x2);
                }
            }
            const double mid = 0.5 * (lo + hi);
            if ((g(mid) <= 0.0) != (b <= 0.0)) {
                out.push_back(root(l0, mid));
                out.push_back(root(mid, h0));
            }
        }
        for (double& u : out)
            u = wrap(u);
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end(), [&](double a, double b) { return std::abs(a - b) <= 1e-12 * span(); }), out.end());
        return out;
    }
    double distance(Vec2 p) const {
        const std::vector<double> us = samples(2048);
        double best = std::numeric_limits<double>::infinity();
        size_t idx = 0;
        for (size_t i = 0; i < us.size(); ++i) {
            const double dist = at(us[i])[0].dist(p);
            if (dist < best) {
                best = dist;
                idx = i;
            }
        }
        const double step = span() / 2048.0;
        const double lo = idx > 0 ? us[idx - 1] : (closed ? us[idx] - step : us[idx]);
        const double hi = idx + 1 < us.size() ? us[idx + 1] : (closed ? us[idx] + step : us[idx]);
        double u = us[idx];
        for (int it = 0; it < 40; ++it) {
            const auto [q, dq, ddq] = at(u);
            const double g = (q - p).dot(dq);
            const double dg = dq.dot(dq) + (q - p).dot(ddq);
            if (dg <= 0.0)
                break;
            const double next = std::clamp(u - g / dg, lo, hi);
            if (std::abs(next - u) <= 1e-15 * span()) {
                u = next;
                break;
            }
            u = next;
        }
        return std::min(best, at(u)[0].dist(p));
    }
};

bool segs_cross(Vec2 p0, Vec2 p1, Vec2 q0, Vec2 q1, double& sa, double& sb) {
    const Vec2 dp = p1 - p0, dq = q1 - q0;
    const double den = dp.cross(dq);
    if (den == 0.0)
        return false;
    sa = (q0 - p0).cross(dq) / den;
    sb = (q0 - p0).cross(dp) / den;
    return sa >= 0.0 && sa < 1.0 && sb >= 0.0 && sb < 1.0;
}

bool refine_parallel_crossing(const Stretch2D& curve, double side, double d, double a, double b, std::pair<double, double>& out) {
    bool converged = false;
    for (int it = 0; it < 60; ++it) {
        const auto [pa, da] = curve.parallel(a, side, d);
        const auto [pb, db] = curve.parallel(b, side, d);
        const Vec2 f = pa - pb;
        if (f.norm() <= 1e-13 * (1.0 + d)) {
            converged = true;
            break;
        }
        const double det = db.cross(da);
        if (std::abs(det) <= 1e-300)
            break;
        a += f.cross(db) / det;
        b += f.cross(da) / det;
        if (!std::isfinite(a) || !std::isfinite(b))
            return false;
    }
    if (!converged && curve.parallel(a, side, d).first.dist(curve.parallel(b, side, d).first) > 1e-8 * (1.0 + d))
        return false;
    if (curve.apart(a, b) <= 1e-9 * curve.span())
        return false;
    if (!curve.closed && (a < curve.start || a > curve.end || b < curve.start || b > curve.end))
        return false;
    out = curve.closed || a < b ? std::make_pair(a, b) : std::make_pair(b, a);
    return true;
}

std::vector<std::vector<std::pair<double, double>>> parallel_trimmed(const Stretch2D& curve, double side, double d) {
    const double span = curve.span();
    const std::vector<double> cusps = curve.cusps(side, d);
    std::vector<double> cuts;
    const auto add_cut = [&](double u) {
        u = curve.wrap(u);
        for (double c : cuts)
            if (curve.apart(c, u) <= 1e-9 * span)
                return;
        cuts.push_back(u);
    };
    const auto g = [&](double u) { return d * curve.bend(u, side) - 1.0; };
    for (size_t i = 0; i < cusps.size(); ++i) {
        const double c1 = cusps[i];
        double c2 = 0.0;
        if (i + 1 < cusps.size())
            c2 = cusps[i + 1];
        else if (curve.closed)
            c2 = cusps[0] + span;
        else
            break;
        if (c2 <= c1 || g(0.5 * (c1 + c2)) <= 0.0)
            continue;
        double window = 3.0 * (c2 - c1);
        while (true) {
            const double lo = curve.closed ? c1 - window : std::max(curve.start, c1 - window);
            const double hi = curve.closed ? c2 + window : std::min(curve.end, c2 + window);
            std::vector<std::pair<double, Vec2>> left(65), right(65);
            for (int k = 0; k <= 64; ++k) {
                const double ul = lo + (c1 - lo) * k / 64.0, ur = c2 + (hi - c2) * k / 64.0;
                left[k] = {ul, curve.parallel(ul, side, d).first};
                right[k] = {ur, curve.parallel(ur, side, d).first};
            }
            bool hit = false;
            for (int a = 0; a < 64 && !hit; ++a)
                for (int b = 0; b < 64 && !hit; ++b) {
                    double sa = 0.0, sb = 0.0;
                    if (segs_cross(left[a].second, left[a + 1].second, right[b].second, right[b + 1].second, sa, sb)) {
                        std::pair<double, double> ab;
                        if (refine_parallel_crossing(curve, side, d,
                                left[a].first + (left[a + 1].first - left[a].first) * sa,
                                right[b].first + (right[b + 1].first - right[b].first) * sb, ab)
                            && ab.first < c1 && ab.second > c2) {
                            add_cut(ab.first);
                            add_cut(ab.second);
                            hit = true;
                        }
                    }
                }
            if (hit || hi - lo >= 2.0 * span || (!curve.closed && lo <= curve.start && hi >= curve.end))
                break;
            window *= 2.0;
        }
    }
    const std::vector<double> us = curve.samples(2048, cusps);
    std::vector<Vec2> pts(us.size());
    for (size_t i = 0; i < us.size(); ++i)
        pts[i] = curve.parallel(us[i], side, d).first;
    const size_t n = pts.size(), cnt = curve.closed ? n : n - 1;
    std::vector<size_t> order(cnt);
    for (size_t i = 0; i < cnt; ++i)
        order[i] = i;
    const auto seg = [&](size_t i) { return std::make_pair(pts[i], pts[(i + 1) % n]); };
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return std::min(seg(a).first.x, seg(a).second.x) < std::min(seg(b).first.x, seg(b).second.x);
    });
    std::vector<size_t> active;
    for (size_t i : order) {
        const double loi = std::min(seg(i).first.x, seg(i).second.x);
        active.erase(std::remove_if(active.begin(), active.end(), [&](size_t j) {
            return std::max(seg(j).first.x, seg(j).second.x) < loi;
        }), active.end());
        for (size_t j : active) {
            if ((i + 1) % n == j || (j + 1) % n == i)
                continue;
            double sa = 0.0, sb = 0.0;
            if (segs_cross(seg(i).first, seg(i).second, seg(j).first, seg(j).second, sa, sb)) {
                const auto next_u = [&](size_t k) { return k + 1 < us.size() ? us[k + 1] : us[0] + span; };
                std::pair<double, double> ab;
                if (refine_parallel_crossing(curve, side, d,
                        us[i] + (next_u(i) - us[i]) * sa,
                        us[j] + (next_u(j) - us[j]) * sb, ab)) {
                    add_cut(ab.first);
                    add_cut(ab.second);
                }
            }
        }
        active.push_back(i);
    }
    if (!curve.closed)
        cuts.erase(std::remove_if(cuts.begin(), cuts.end(), [&](double c) {
            return c <= curve.start + 1e-12 * span || c >= curve.end - 1e-12 * span;
        }), cuts.end());
    if (cuts.empty()) {
        require(cusps.empty(), "Parallel curve folds without crossing");
        return {{{curve.start, curve.end}}};
    }
    std::sort(cuts.begin(), cuts.end());
    std::vector<std::pair<double, double>> pieces;
    if (curve.closed) {
        for (size_t k = 0; k < cuts.size(); ++k)
            pieces.push_back({cuts[k], k + 1 < cuts.size() ? cuts[k + 1] : cuts[0] + span});
    } else {
        double at = curve.start;
        for (double c : cuts) {
            pieces.push_back({at, c});
            at = c;
        }
        pieces.push_back({at, curve.end});
    }
    std::vector<std::pair<double, double>> kept;
    for (size_t k = 0; k < pieces.size(); ++k) {
        const auto [u0, u1] = pieces[k];
        if (curve.distance(curve.parallel(0.5 * (u0 + u1), side, d).first) < d * (1.0 - 1e-6)) {
            require(curve.closed || (k != 0 && k + 1 != pieces.size()), "Parallel curve cut away at open end");
            continue;
        }
        for (double c : cusps)
            for (double x : {c, c + span, c - span})
                require(!(x > u0 + 1e-12 * span && x < u1 - 1e-12 * span), "Trimmed parallel piece still folds");
        kept.push_back({u0, u1});
    }
    if (kept.empty())
        return {};
    const auto start_pt = [&](std::pair<double, double> r) { return curve.parallel(r.first, side, d).first; };
    const auto end_pt = [&](std::pair<double, double> r) { return curve.parallel(r.second, side, d).first; };
    const auto close = [&](Vec2 a, Vec2 b) { return a.dist(b) <= 1e-5 * (1.0 + d); };
    if (!curve.closed) {
        std::vector<std::pair<double, double>> chain = {kept.front()};
        kept.erase(kept.begin());
        while (chain.back().second < curve.end) {
            const Vec2 at = end_pt(chain.back());
            auto it = std::find_if(kept.begin(), kept.end(), [&](const auto& r) { return close(start_pt(r), at); });
            require(it != kept.end(), "Trimmed open parallel pieces do not chain");
            chain.push_back(*it);
            kept.erase(it);
        }
        require(kept.empty(), "Trimmed open parallel has disconnected piece");
        return {chain};
    }
    std::vector<std::vector<std::pair<double, double>>> chains;
    while (!kept.empty()) {
        std::vector<std::pair<double, double>> lp = {kept.back()};
        kept.pop_back();
        while (!close(end_pt(lp.back()), start_pt(lp.front()))) {
            const Vec2 at = end_pt(lp.back());
            auto it = std::find_if(kept.begin(), kept.end(), [&](const auto& r) { return close(start_pt(r), at); });
            require(it != kept.end(), "Trimmed closed parallel pieces do not close");
            lp.push_back(*it);
            kept.erase(it);
        }
        chains.push_back(std::move(lp));
    }
    return chains;
}

Curve fit_parallel_3d(const std::function<Point(double)>& at, double u0, double u1, bool reversed, double tolerance) {
    for (int n = 16;; n *= 2) {
        require(n <= 2048, "Parallel curve fit exceeded sample limit");
        std::vector<Point> pts(n + 1);
        std::vector<double> params(n + 1);
        for (int k = 0; k <= n; ++k) {
            const double t = reversed ? (u1 - (u1 - u0) * k / n) : (u0 + (u1 - u0) * k / n);
            params[k] = double(k) / n;
            pts[k] = at(t);
        }
        NurbsCurve fit = NurbsCurve::create_interpolated(pts, params);
        if (!fit.is_valid())
            continue;
        double err = 0.0;
        const int step = std::max(1, n / 32);
        for (int k = 0; k < n; k += step) {
            const double s = (k + 0.5) / n;
            const double t = reversed ? (u1 - (u1 - u0) * s) : (u0 + (u1 - u0) * s);
            err = std::max(err, fit.point_at(s).distance(at(t)));
        }
        if (err <= 0.05 * tolerance)
            return Curve(fit);
    }
}

std::vector<std::vector<Vec2>> clip_polygon_rho_pos(const std::vector<Vec2>& poly) {
    std::vector<Vec2> out;
    for (size_t i = 0; i < poly.size(); ++i) {
        const Vec2 a = poly[i], b = poly[(i + 1) % poly.size()];
        if (a.x >= -1e-12)
            out.push_back({std::max(0.0, a.x), a.y});
        if ((a.x > 1e-12 && b.x < -1e-12) || (a.x < -1e-12 && b.x > 1e-12)) {
            const double t = a.x / (a.x - b.x);
            out.push_back({0.0, a.y + (b.y - a.y) * t});
        }
    }
    std::vector<Vec2> clean;
    for (const Vec2& p : out)
        if (clean.empty() || clean.back().dist(p) > 1e-11)
            clean.push_back(p);
    if (clean.size() >= 2 && clean.front().dist(clean.back()) <= 1e-11)
        clean.pop_back();
    if (clean.size() < 3)
        return {};
    double area2 = 0.0;
    for (size_t i = 0; i < clean.size(); ++i)
        area2 += clean[i].cross(clean[(i + 1) % clean.size()]);
    if (std::abs(area2) <= 1e-14)
        return {};
    if (area2 < 0.0)
        std::reverse(clean.begin(), clean.end());
    return {clean};
}

BRep turned_slab(const BRep& b, int face, const Surface& sf, double by, double tolerance, double back_by = 0.0) {
    const Point origin = sf.origin();
    const Vector axis = sf.z().normalized();
    const Vector sx = sf.x(), sy = sf.y();
    const auto half_plane = [&](const Point& p) -> Vec2 {
        const Vector q = p - origin;
        const double z = q.dot(axis);
        const double rho = (q - axis * z).magnitude();
        return {rho, z};
    };
    const auto angle_of = [&](const Point& p) {
        const Vector q = p - origin;
        return std::atan2(q.dot(sy), q.dot(sx));
    };
    std::map<int, int> uses;
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& u : b.m_wires[w.index].edges)
            ++uses[u.index];
    std::vector<double> meridians;
    std::vector<Vec2> ends;
    const auto add_end = [&](Vec2 at) {
        for (const Vec2& q : ends)
            if (q.dist(at) <= 10.0 * tolerance)
                return;
        ends.push_back(at);
    };
    for (const auto& [e, cnt] : uses) {
        const BRepEdge& edge = b.m_edges[e];
        if (edge.degenerated || edge.curve_3d_index < 0) {
            add_end(half_plane(b.m_vertices[edge.start_vertex].point));
            continue;
        }
        const Curve c = recognized_edge_curve(b, e);
        const auto [t0, t1] = c.domain();
        if (c.kind() == Curve::Kind::Circle && c.z().cross(axis).magnitude() <= 1e-6
            && (c.origin() - origin).cross(axis).magnitude() <= 10.0 * tolerance) {
            add_end({c.radius(), (c.origin() - origin).dot(axis)});
            continue;
        }
        if (cnt == 2)
            continue;
        std::array<Point, 5> ps;
        int off_idx = -1;
        for (int k = 0; k < 5; ++k) {
            ps[k] = c.point_at(t0 + (t1 - t0) * k / 4.0);
            if (off_idx < 0 && half_plane(ps[k]).x > 10.0 * tolerance)
                off_idx = k;
        }
        require(off_idx >= 0, "Face of revolution has non-parallel non-meridian edge");
        const Vector plane_n = axis.cross(ps[off_idx] - origin).normalized();
        for (int k = 0; k < 5; ++k)
            require(std::abs((ps[k] - origin).dot(plane_n)) <= 10.0 * tolerance, "Face of revolution bounded by oblique edge");
        const double ang = angle_of(ps[off_idx]);
        bool dup = false;
        for (double prev : meridians)
            if (std::abs(rem_euclid(ang - prev + PI, TAU) - PI) <= 1e-5)
                dup = true;
        if (!dup)
            meridians.push_back(ang);
    }
    Point p_in;
    Vector out3;
    require(face_interior_sample(b, face, p_in, out3), "Face of revolution has no interior sample");
    const Vec2 inner = half_plane(p_in);
    const Vector q_in = (p_in - origin) - axis * (p_in - origin).dot(axis);
    const Vector rad_dir = q_in.magnitude() > 1e-12 ? q_in.normalized() : sx;
    const Vec2 n2 = Vec2{out3.dot(rad_dir), out3.dot(axis)} * (by >= 0.0 ? 1.0 : -1.0);
    const double t = std::abs(by);
    double from_turn = 0.0, turn = TAU;
    if (meridians.size() == 2) {
        const double mid = angle_of(p_in);
        double a = meridians[0], c = meridians[1];
        if (rem_euclid(mid - a, TAU) >= rem_euclid(c - a, TAU))
            std::swap(a, c);
        from_turn = a;
        turn = rem_euclid(c - a, TAU);
    } else {
        require(meridians.empty(), "Face of revolution bounded by neither 0 nor 2 meridians");
    }
    const Vector start_rad = (sx * std::cos(from_turn) + sy * std::sin(from_turn)).normalized();
    const auto to3d_dir = [&](Vec2 m, const Vector& rdir) { return origin + rdir * m.x + axis * m.y; };

    std::vector<BRep> parts;
    if (sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone) {
        Vec2 a{sf.radius(), 0.0}, dir{0.0, 1.0};
        if (sf.kind() == Surface::Kind::Cone)
            dir = {std::sin(sf.minor()), std::cos(sf.minor())};
        require(!ends.empty(), "Unbounded revolved face");
        double lo = 1e300, hi = -1e300;
        for (const Vec2& p : ends) {
            const double s = (p - a).dot(dir);
            lo = std::min(lo, s);
            hi = std::max(hi, s);
        }
        require(hi - lo > tolerance, "Zero-length revolved face meridian");
        const Vec2 p = a + dir * lo, q = a + dir * hi;
        Vec2 m{-dir.y, dir.x};
        if (m.dot(n2) < 0.0)
            m = m * -1.0;
        const std::vector<Vec2> raw = {p - m * back_by, q - m * back_by, q + m * t, p + m * t};
        std::vector<Vec2> raw_neg;
        raw_neg.reserve(raw.size());
        for (int idx = int(raw.size()) - 1; idx >= 0; --idx)
            raw_neg.push_back({-raw[idx].x, raw[idx].y});
        for (const auto& [src_poly, rdir] : {std::pair{raw, start_rad}, std::pair{raw_neg, start_rad * -1.0}}) {
            for (const auto& poly : clip_polygon_rho_pos(src_poly)) {
                std::vector<Point> pts3;
                for (const Vec2& v : poly)
                    pts3.push_back(to3d_dir(v, rdir));
                parts.push_back(brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon(pts3), {}, tolerance), origin, axis, turn, tolerance));
            }
        }
    } else {
        const Vec2 c = sf.kind() == Surface::Kind::Sphere ? Vec2{0.0, 0.0} : Vec2{sf.radius(), 0.0};
        const double r = sf.kind() == Surface::Kind::Sphere ? sf.radius() : sf.minor();
        const auto ang = [&](Vec2 p) { return std::atan2(p.y - c.y, p.x - c.x); };
        const double mid = ang(inner);
        std::vector<double> cuts;
        for (const Vec2& p : ends)
            cuts.push_back(ang(p));
        std::sort(cuts.begin(), cuts.end(), [&](double x, double y) {
            return rem_euclid(x - mid, TAU) < rem_euclid(y - mid, TAU);
        });
        double from = mid, sweep = TAU;
        if (cuts.size() >= 2) {
            const double to = mid + rem_euclid(cuts.front() - mid, TAU);
            from = mid - (TAU - rem_euclid(cuts.back() - mid, TAU));
            sweep = to - from;
        } else if (cuts.size() == 1) {
            from = cuts[0];
        }
        const bool out = n2.dot(inner - c) > 0.0;
        const double r0 = out ? r - back_by : r - t, r1 = out ? r + t : r + back_by;
        if (r1 <= tolerance && r0 >= -tolerance)
            return BRep();
        if (sweep >= TAU - 1e-6 && r0 > tolerance && c.x > r1 + tolerance) {
            const Point ctr = origin + start_rad * c.x + axis * c.y;
            const Curve outer = Curve::circle(ctr, start_rad, axis, r1);
            const Curve inner_c = Curve::circle(ctr, start_rad * -1.0, axis, r0);
            return brep_sweep::revolve(brep_sweep::face({outer}, {{inner_c}}, tolerance), origin, axis, turn, tolerance);
        }
        const int k = std::max(1, int(std::ceil(sweep / PI)));
        const auto polar = [&](double rad, double a) -> Vec2 { return {c.x + rad * std::cos(a), c.y + rad * std::sin(a)}; };
        const auto add_sector = [&](double rad_lo, double rad_hi, double a0, double a1, const Vector& rdir) {
            const auto to3 = [&](Vec2 m) { return to3d_dir(m, rdir); };
            const auto arc3 = [&](double rad, double x0, double x1) {
                return brep_sweep::arc(to3(polar(rad, x0)), to3(polar(rad, 0.5 * (x0 + x1))), to3(polar(rad, x1)));
            };
            std::vector<std::pair<double, double>> sub = {{a0, a1}};
            if (rad_hi > c.x + tolerance) {
                const double da = std::acos(std::clamp(-c.x / rad_hi, -1.0, 1.0));
                std::vector<double> splits = {a0, a1};
                for (int m = -2; m <= 2; ++m)
                    for (double cr : {da + m * TAU, -da + m * TAU})
                        if (cr > a0 + 1e-9 && cr < a1 - 1e-9)
                            splits.push_back(cr);
                std::sort(splits.begin(), splits.end());
                sub.clear();
                for (size_t j = 0; j + 1 < splits.size(); ++j)
                    sub.push_back({splits[j], splits[j + 1]});
            }
            for (const auto& [s0, s1] : sub) {
                const double sm = 0.5 * (s0 + s1);
                if (polar(rad_hi, sm).x <= tolerance)
                    continue;
                if (turn < TAU - 1e-6)
                    require(polar(std::max(0.0, rad_lo), s0).x >= -tolerance && polar(std::max(0.0, rad_lo), s1).x >= -tolerance,
                        "Partial revolution slab crosses axis");
                std::vector<Curve> loop;
                if (rad_lo > tolerance && polar(rad_lo, s0).x >= -tolerance && polar(rad_lo, sm).x >= -tolerance && polar(rad_lo, s1).x >= -tolerance) {
                    const Point p10 = to3(polar(rad_hi, s0)), p11 = to3(polar(rad_hi, s1));
                    const Point p01 = to3(polar(rad_lo, s1)), p00 = to3(polar(rad_lo, s0));
                    loop.push_back(arc3(rad_hi, s0, s1));
                    loop.push_back(Curve::line(p11, p01));
                    loop.push_back(arc3(rad_lo, s1, s0));
                    loop.push_back(Curve::line(p00, p10));
                } else if (rad_lo <= tolerance && c.x >= -tolerance) {
                    Vec2 ctr{std::max(0.0, c.x), c.y};
                    const Point p10 = to3(polar(rad_hi, s0)), p11 = to3(polar(rad_hi, s1)), pc = to3(ctr);
                    loop.push_back(arc3(rad_hi, s0, s1));
                    if (p11.distance(pc) > tolerance)
                        loop.push_back(Curve::line(p11, pc));
                    if (pc.distance(p10) > tolerance)
                        loop.push_back(Curve::line(pc, p10));
                } else {
                    require(rad_lo <= c.x + tolerance, "Clipped torus inner arc requires exact root split");
                }
                if (!loop.empty())
                    parts.push_back(brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), origin, axis, turn, tolerance));
            }
        };
        for (int i = 0; i < k; ++i) {
            const double a0 = from + sweep * i / k, a1 = from + sweep * (i + 1) / k;
            if (r1 > tolerance)
                add_sector(std::max(0.0, r0), r1, a0, a1, start_rad);
            if (sf.kind() == Surface::Kind::Sphere && r0 < -tolerance)
                add_sector(0.0, -r0, -a1, -a0, start_rad * -1.0);
        }
    }
    return union_all(std::move(parts));
}

bool detect_extrusion(const Surface& srf, Curve& base_curve, Vector& up, bool& u_is_profile) {
    if (srf.kind() == Surface::Kind::Extrusion) {
        base_curve = srf.profile();
        up = srf.z().normalized();
        u_is_profile = true;
        return base_curve.is_valid();
    }
    if (srf.kind() != Surface::Kind::Nurbs)
        return false;
    const NurbsSurface& ns = srf.nurbs();
    for (int dir = 1; dir >= 0; --dir) {
        if (ns.degree(dir) != 1 || ns.cv_count(dir) != 2)
            continue;
        const int other = 1 - dir;
        const auto [a0, a1] = ns.domain(dir);
        NurbsCurve c0 = ns.iso_curve(other, a0), c1 = ns.iso_curve(other, a1);
        if (!c0.is_valid() || !c1.is_valid())
            continue;
        const Vector delta = c1.point_at(c1.domain_start()) - c0.point_at(c0.domain_start());
        const double h = delta.magnitude();
        if (h <= 1e-12)
            continue;
        const Vector axis = delta * (1.0 / h);
        bool ok = true;
        const auto [u0, u1] = c0.domain();
        const Point p0 = c0.point_at(u0);
        for (int k = 0; k <= 16 && ok; ++k) {
            const double u = u0 + (u1 - u0) * k / 16.0;
            if ((c1.point_at(u) - c0.point_at(u) - delta).magnitude() > 1e-8 * (1.0 + h))
                ok = false;
            if (std::abs((c0.point_at(u) - p0).dot(axis)) > 1e-8 * (1.0 + h))
                ok = false;
        }
        if (ok) {
            base_curve = Curve::recognized(c0, 1e-10);
            up = axis;
            u_is_profile = (other == 0);
            return true;
        }
    }
    return false;
}

BRep extruded_slab(const BRep& b, int face, const Curve& curve, const Vector& up, double by, double tolerance) {
    const auto [u0, u1] = curve.domain();
    const double period = curve.period() > 0.0 ? curve.period() : (curve.is_closed() ? (u1 - u0) : 0.0);
    require(period > 0.0, "Open extrusion slab falls back to sewn face thicken");
    const Point base = curve.point_at(u0);
    const auto height = [&](const Point& p) { return (p - base).dot(up); };
    double lo = 1e300, hi = -1e300;
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& u : b.m_wires[w.index].edges) {
            const BRepEdge& edge = b.m_edges[u.index];
            require(!edge.degenerated && edge.curve_3d_index >= 0, "Extrusion face has pole");
            const Curve ec = recognized_edge_curve(b, u.index);
            const auto [t0, t1] = ec.domain();
            const double h0 = height(ec.point_at(t0)), hm = height(ec.point_at(0.5 * (t0 + t1))), h1 = height(ec.point_at(t1));
            if (std::abs(h0 - hm) <= 10.0 * tolerance && std::abs(h1 - hm) <= 10.0 * tolerance) {
                lo = std::min(lo, hm);
                hi = std::max(hi, hm);
            } else {
                require(ec.kind() == Curve::Kind::Line && ec.x().cross(up).magnitude() <= 1e-6,
                    "Extrusion face bounded by oblique edge");
            }
        }
    require(hi - lo > tolerance, "Extrusion face has zero height");
    const Point frame_o = base + up * lo;
    const Vector ref = std::abs(up[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
    const Vector fx = (ref - up * ref.dot(up)).normalized(), fy = up.cross(fx);
    const auto to2d = [&](const Point& p) -> Vec2 {
        const Vector q = p - frame_o;
        return {q.dot(fx), q.dot(fy)};
    };
    const auto vec2d = [&](const Vector& v) -> Vec2 { return {v.dot(fx), v.dot(fy)}; };
    const auto to3d = [&](Vec2 q) -> Point { return frame_o + fx * q.x + fy * q.y; };

    Point p_in;
    Vector out3;
    require(face_interior_sample(b, face, p_in, out3), "Extrusion face has no interior");
    const double u_in = curve.closest_parameter(frame_o + fx * to2d(p_in).x + fy * to2d(p_in).y);
    const Vec2 dp_in = vec2d(curve.evaluate(u_in, 1)[1]);
    const Vec2 out2 = vec2d(out3);
    const double side = (dp_in.perp().dot(out2) >= 0.0 ? 1.0 : -1.0) * (by >= 0.0 ? 1.0 : -1.0);
    const double d = std::abs(by);

    std::vector<double> breaks;
    if (curve.kind() == Curve::Kind::Nurbs)
        breaks = curve.nurbs().get_span_vector();
    Stretch2D st{
        [&](double u) -> std::array<Vec2, 3> {
            const std::vector<Vector> dv = curve.evaluate(u, 2);
            return {to2d(Point(dv[0][0], dv[0][1], dv[0][2])), vec2d(dv[1]), vec2d(dv[2])};
        },
        u0, u0 + period, true, breaks
    };

    Curve base_at_lo = curve.transformed(Xform::translation(up[0] * lo, up[1] * lo, up[2] * lo));
    std::vector<std::pair<double, std::vector<Curve>>> loops_with_area;
    const auto loop_area = [&](double a, double b, bool par) {
        double area = 0.0;
        const int m = 128;
        for (int k = 0; k < m; ++k) {
            const double t0 = a + (b - a) * k / m, t1 = a + (b - a) * (k + 1) / m;
            const Vec2 p0 = par ? st.parallel(t0, side, d).first : st.at(t0)[0];
            const Vec2 p1 = par ? st.parallel(t1, side, d).first : st.at(t1)[0];
            area += p0.cross(p1);
        }
        return std::abs(area);
    };
    loops_with_area.push_back({loop_area(u0, u0 + period, false), {base_at_lo}});

    for (auto ranges : parallel_trimmed(st, side, d)) {
        if (ranges.size() == 1 && ranges[0].second - ranges[0].first < period - 1e-9) {
            const double mid = 0.5 * (ranges[0].first + ranges[0].second);
            ranges = {{ranges[0].first, mid}, {mid, ranges[0].second}};
        }
        std::vector<Curve> segs;
        double area = 0.0;
        for (const auto& [a, c] : ranges) {
            segs.push_back(fit_parallel_3d([&](double u) { return to3d(st.parallel(u, side, d).first); }, a, c, false, tolerance));
            const int m = 64;
            for (int k = 0; k < m; ++k) {
                const Vec2 p0 = st.parallel(a + (c - a) * k / m, side, d).first;
                const Vec2 p1 = st.parallel(a + (c - a) * (k + 1) / m, side, d).first;
                area += p0.cross(p1);
            }
        }
        loops_with_area.push_back({std::abs(area), std::move(segs)});
    }
    std::sort(loops_with_area.begin(), loops_with_area.end(), [](const auto& a, const auto& c) { return a.first > c.first; });
    std::vector<std::vector<Curve>> holes;
    for (size_t i = 1; i < loops_with_area.size(); ++i)
        holes.push_back(std::move(loops_with_area[i].second));
    return brep_sweep::extrude(brep_sweep::face(loops_with_area[0].second, holes, tolerance), up * (hi - lo), tolerance);
}

bool detect_revolution(const Surface& srf, Point& origin, Vector& axis, Curve& meridian) {
    if (srf.kind() == Surface::Kind::Revolution) {
        origin = srf.origin();
        axis = srf.z().normalized();
        meridian = srf.profile();
        return meridian.is_valid();
    }
    if (srf.kind() != Surface::Kind::Nurbs)
        return false;
    const NurbsSurface& ns = srf.nurbs();
    for (int rot = 0; rot < 2; ++rot) {
        const int mer = 1 - rot;
        const auto [v0, v1] = ns.domain(mer);
        std::vector<Curve> circles;
        for (double f : {0.25, 0.5, 0.75}) {
            const NurbsCurve iso = ns.iso_curve(rot, v0 + (v1 - v0) * f);
            const Curve rec = Curve::recognized(iso, 1e-9);
            if (rec.kind() != Curve::Kind::Circle || !rec.is_closed()) {
                circles.clear();
                break;
            }
            circles.push_back(rec);
        }
        if (circles.size() != 3)
            continue;
        const Vector z = circles[1].z().normalized();
        const Point o = circles[1].origin();
        if (circles[0].z().cross(z).magnitude() > 1e-6 || circles[2].z().cross(z).magnitude() > 1e-6)
            continue;
        if ((circles[0].origin() - o).cross(z).magnitude() > 1e-6 || (circles[2].origin() - o).cross(z).magnitude() > 1e-6)
            continue;
        const NurbsCurve mer_iso = ns.iso_curve(mer, ns.domain(rot).first);
        if (!mer_iso.is_valid())
            continue;
        Vector radial(0, 0, 0);
        for (int k = 0; k <= 16; ++k) {
            const Point p = mer_iso.point_at(v0 + (v1 - v0) * k / 16.0);
            const Vector off = (p - o) - z * (p - o).dot(z);
            if (off.magnitude() > radial.magnitude())
                radial = off;
        }
        if (radial.magnitude() <= 1e-9)
            continue;
        radial = radial.normalized();
        const Vector normal = z.cross(radial);
        bool in_half_plane = true;
        for (int k = 0; k <= 32 && in_half_plane; ++k) {
            const Point p = mer_iso.point_at(v0 + (v1 - v0) * k / 32.0);
            const Vector off = (p - o) - z * (p - o).dot(z);
            if (std::abs(off.dot(normal)) > 1e-7 * (1.0 + radial.magnitude()) || off.dot(radial) < -1e-7)
                in_half_plane = false;
        }
        if (in_half_plane) {
            origin = o;
            axis = z;
            meridian = Curve::recognized(mer_iso, 1e-10);
            return true;
        }
    }
    return false;
}

BRep revolved_slab(const BRep& b, int face, const Point& origin, const Vector& axis, const Curve& meridian, double by, double tolerance) {
    std::map<int, int> uses;
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& u : b.m_wires[w.index].edges)
            ++uses[u.index];
    for (const auto& [e, cnt] : uses) {
        const BRepEdge& edge = b.m_edges[e];
        if (edge.degenerated || cnt == 2)
            continue;
        const Curve c = recognized_edge_curve(b, e);
        require(c.kind() == Curve::Kind::Circle && c.z().cross(axis).magnitude() <= 1e-6
            && (c.origin() - origin).cross(axis).magnitude() <= 10.0 * tolerance,
            "Surface of revolution face has non-parallel edge");
    }
    const auto [v0_all, v1_all] = meridian.domain();
    double v0 = v0_all, v1 = v1_all;
    // Narrow [v0, v1] to the face's actual vertices/circles along meridian if trimmed between parallels.
    double lo_v = v1_all, hi_v = v0_all;
    for (const auto& [e, cnt] : uses) {
        if (cnt == 2 && !b.m_edges[e].degenerated)
            continue;
        const Point p = b.m_vertices[b.m_edges[e].start_vertex].point;
        const double z = (p - origin).dot(axis);
        const double rho = ((p - origin) - axis * z).magnitude();
        Vector rad(0, 0, 0);
        for (int k = 0; k <= 16; ++k) {
            const Point mp = meridian.point_at(v0_all + (v1_all - v0_all) * k / 16.0);
            const Vector off = (mp - origin) - axis * (mp - origin).dot(axis);
            if (off.magnitude() > rad.magnitude())
                rad = off;
        }
        rad = rad.normalized();
        const double vm = meridian.closest_parameter(origin + rad * rho + axis * z);
        lo_v = std::min(lo_v, vm);
        hi_v = std::max(hi_v, vm);
    }
    if (hi_v > lo_v + 1e-9) {
        v0 = lo_v;
        v1 = hi_v;
    }
    Vector radial(0, 0, 0);
    for (int k = 0; k <= 16; ++k) {
        const Point mp = meridian.point_at(v0 + (v1 - v0) * k / 16.0);
        const Vector off = (mp - origin) - axis * (mp - origin).dot(axis);
        if (off.magnitude() > radial.magnitude())
            radial = off;
    }
    require(radial.magnitude() > tolerance, "Revolution meridian lies on axis");
    radial = radial.normalized();
    const auto to2d = [&](const Point& p) -> Vec2 {
        const Vector q = p - origin;
        return {q.dot(radial), q.dot(axis)};
    };
    const auto vec2d = [&](const Vector& v) -> Vec2 { return {v.dot(radial), v.dot(axis)}; };
    const auto to3d = [&](Vec2 q) -> Point { return origin + radial * std::max(0.0, q.x) + axis * q.y; };

    Point p_in;
    Vector out3;
    require(face_interior_sample(b, face, p_in, out3), "Revolution face has no interior");
    const Vector q_in = (p_in - origin) - axis * (p_in - origin).dot(axis);
    const Vector out_rad = q_in.magnitude() > 1e-12 ? q_in.normalized() : radial;
    const Vec2 n2{out3.dot(out_rad), out3.dot(axis)};
    const double v_in = meridian.closest_parameter(origin + radial * q_in.magnitude() + axis * (p_in - origin).dot(axis));
    const Vec2 dp_in = vec2d(meridian.evaluate(v_in, 1)[1]);
    const double side = (dp_in.perp().dot(n2) >= 0.0 ? 1.0 : -1.0) * (by >= 0.0 ? 1.0 : -1.0);
    const double d = std::abs(by);

    std::vector<double> breaks;
    if (meridian.kind() == Curve::Kind::Nurbs)
        breaks = meridian.nurbs().get_span_vector();
    Stretch2D st{
        [&](double v) -> std::array<Vec2, 3> {
            const std::vector<Vector> dv = meridian.evaluate(v, 2);
            return {to2d(Point(dv[0][0], dv[0][1], dv[0][2])), vec2d(dv[1]), vec2d(dv[2])};
        },
        v0, v1, false, breaks
    };
    const auto chains = parallel_trimmed(st, side, d);
    require(!chains.empty() && !chains[0].empty(), "Revolution meridian parallel vanished");
    const auto& pieces = chains[0];
    for (const auto& [a, c] : pieces)
        for (int k = 0; k <= 64; ++k)
            require(st.parallel(a + (c - a) * k / 64.0, side, d).first.x >= -tolerance,
                "Revolution meridian parallel carried past axis");

    Curve own = meridian;
    own.set_domain(v0, v1);
    std::vector<Curve> segs = {own};
    const Point c1 = to3d(st.at(v1)[0]), q1 = to3d(st.parallel(v1, side, d).first);
    if (c1.distance(q1) > tolerance)
        segs.push_back(Curve::line(c1, q1));
    for (auto it = pieces.rbegin(); it != pieces.rend(); ++it)
        segs.push_back(fit_parallel_3d([&](double v) { return to3d(st.parallel(v, side, d).first); }, it->first, it->second, true, tolerance));
    const Point c0 = to3d(st.at(v0)[0]), q0 = to3d(st.parallel(v0, side, d).first);
    if (q0.distance(c0) > tolerance)
        segs.push_back(Curve::line(q0, c0));
    return brep_sweep::revolve(brep_sweep::face(segs, {}, tolerance), origin, axis, TAU, tolerance);
}

BRep torus_parallel_solid(const Surface& torus, double distance, double tolerance) {
    const double R_maj = torus.radius(), r_new = torus.minor() + distance;
    require(r_new >= R_maj - 10.0 * tolerance, "Not a horn or spindle torus");
    const Point o = torus.origin();
    const Vector z = torus.z().normalized(), x = torus.x().normalized();
    const auto at = [&](double rho, double h) { return o + x * rho + z * h; };
    if (std::abs(r_new - R_maj) <= 10.0 * tolerance) {
        const double r = R_maj;
        const std::vector<Curve> loop = {
            brep_sweep::arc(at(0.0, 0.0), at(r, -r), at(2.0 * r, 0.0)),
            brep_sweep::arc(at(2.0 * r, 0.0), at(r, r), at(0.0, 0.0))
        };
        return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), o, z, TAU, tolerance);
    }
    const double h = std::sqrt(r_new * r_new - R_maj * R_maj);
    const std::vector<Curve> loop = {
        brep_sweep::arc(at(0.0, -h), at(R_maj + r_new, 0.0), at(0.0, h)),
        Curve::line(at(0.0, h), at(0.0, -h))
    };
    return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), o, z, TAU, tolerance);
}

struct CanalRingParts {
    std::vector<BRep> conics;
    std::vector<NurbsCurve> rail0;
    std::vector<NurbsCurve> rail1;
};

CanalRingParts build_canal_ring_parts(const std::function<std::pair<Point, std::pair<Vector, Vector>>(double)>& spine_normals,
                                      double ta, double tb, double d, double tolerance, const std::vector<double>& span_knots = {}, int min_n = 16) {
    const auto weighted = [&](double u) {
        const auto [c, nn] = spine_normals(u);
        const Vector n0 = nn.first.normalized(), n1 = nn.second.normalized();
        const Point p = c + n0 * d, q = c + n1 * d, m = p + (q - p) * 0.5;
        const double reach = c.distance(m);
        require(reach > 1e-9 * d, "Canal wedge faces are opposite");
        const double omega = reach / d;
        const Point w = c + (m - c) * (d * d / (reach * reach));
        return std::array<Point, 4>{p, q, Point(w[0] * omega, w[1] * omega, w[2] * omega), Point(omega, 0.0, 0.0)};
    };
    std::vector<double> breaks = {ta};
    for (double kn : span_knots)
        if (kn > breaks.back() + 1e-9 * (tb - ta) && kn < tb - 1e-9 * (tb - ta))
            breaks.push_back(kn);
    if (breaks.size() == 1)
        breaks.push_back(0.5 * (ta + tb));
    breaks.push_back(tb);
    CanalRingParts out;
    const double fit_tol = 0.05 * tolerance;
    for (size_t piece = 0; piece + 1 < breaks.size(); ++piece) {
        const double u0 = breaks[piece], u1 = breaks[piece + 1];
        const double du = 1e-3 * (u1 - u0);
        std::array<std::array<Point, 4>, 5> s0, s1;
        for (int m = 0; m < 5; ++m) {
            s0[m] = weighted(u0 + m * du);
            s1[m] = weighted(u1 - m * du);
        }
        std::array<Vector, 4> d0{}, d1{};
        for (int i = 0; i < 4; ++i) {
            const auto v0 = [&](int m) { return Vector(s0[m][i][0], s0[m][i][1], s0[m][i][2]); };
            const auto v1 = [&](int m) { return Vector(s1[m][i][0], s1[m][i][1], s1[m][i][2]); };
            d0[i] = (v0(0) * -25.0 + v0(1) * 48.0 + v0(2) * -36.0 + v0(3) * 16.0 + v0(4) * -3.0) * (1.0 / (12.0 * du));
            d1[i] = (v1(0) * 25.0 + v1(1) * -48.0 + v1(2) * 36.0 + v1(3) * -16.0 + v1(4) * 3.0) * (1.0 / (12.0 * du));
        }
        std::array<NurbsCurve, 4> rails;
        std::vector<std::array<Point, 4>> cached;
        for (int n = std::max(16, min_n);; n *= 2) {
            require(n <= 2048, "Canal wedge surface could not meet tolerance");
            if (cached.empty()) {
                cached.resize(n + 1);
                for (int k = 0; k <= n; ++k)
                    cached[k] = weighted(u0 + (u1 - u0) * k / n);
            }
            std::vector<double> params(n + 1);
            std::array<std::vector<Point>, 4> pts;
            for (int i = 0; i < 4; ++i)
                pts[i].resize(n + 1);
            for (int k = 0; k <= n; ++k) {
                params[k] = u0 + (u1 - u0) * k / n;
                for (int i = 0; i < 4; ++i)
                    pts[i][k] = cached[k][i];
            }
            for (int i = 0; i < 4; ++i)
                rails[i] = NurbsCurve::create_interpolated_with_end_derivatives(pts[i], params, d0[i], d1[i]);
            double worst = 0.0;
            const int step = std::max(1, n / 16);
            std::vector<std::pair<int, std::array<Point, 4>>> probes;
            for (int k = 0; k < n; k += step)
                probes.push_back({k, weighted(u0 + (u1 - u0) * (k + 0.5) / n)});
            for (int i = 0; i < 4; ++i) {
                double err = 0.0;
                for (const auto& [k, x] : probes)
                    err = std::max(err, rails[i].point_at(u0 + (u1 - u0) * (k + 0.5) / n).distance(x[i]));
                if (err >= fit_tol || !rails[i].is_valid()) {
                    NurbsCurve alt = NurbsCurve::create_interpolated(pts[i], params);
                    if (alt.is_valid()) {
                        double alt_err = 0.0;
                        for (const auto& [k, x] : probes)
                            alt_err = std::max(alt_err, alt.point_at(u0 + (u1 - u0) * (k + 0.5) / n).distance(x[i]));
                        if (!rails[i].is_valid() || alt_err < err) {
                            rails[i] = std::move(alt);
                            err = alt_err;
                        }
                    }
                }
                worst = std::max(worst, err);
            }
            if (worst < fit_tol)
                break;
            std::vector<std::array<Point, 4>> next(2 * n + 1);
            std::vector<bool> filled(2 * n + 1, false);
            for (int k = 0; k <= n; ++k) { next[2 * k] = cached[k]; filled[2 * k] = true; }
            for (const auto& [k, x] : probes) { next[2 * k + 1] = x; filled[2 * k + 1] = true; }
            for (int k = 0; k < n; ++k)
                if (!filled[2 * k + 1])
                    next[2 * k + 1] = weighted(u0 + (u1 - u0) * (k + 0.5) / n);
            cached = std::move(next);
        }
        NurbsSurface conics(3, true, rails[0].order(), 3, rails[0].cv_count(), 3);
        for (int i = 0; i < conics.nurbsknot_count(0); ++i)
            conics.set_nurbsknot(0, i, rails[0].nurbsknot(i));
        for (int j = 0; j < 4; ++j)
            conics.set_nurbsknot(1, j, j < 2 ? 0.0 : 1.0);
        for (int i = 0; i < rails[0].cv_count(); ++i) {
            const Point w = rails[2].get_cv(i);
            const double omega = rails[3].get_cv(i)[0];
            require(omega > 0.0, "Canal wedge weight non-positive");
            conics.set_cv(i, 0, rails[0].get_cv(i));
            conics.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega));
            conics.set_cv(i, 2, rails[1].get_cv(i));
            conics.set_weight(i, 1, omega);
        }
        out.conics.push_back(brep_sew::face(conics, tolerance));
        out.rail0.push_back(std::move(rails[0]));
        out.rail1.push_back(std::move(rails[1]));
    }
    return out;
}

BRep direct_sewn_canal_cylinder(const CanalRingParts& bot, const CanalRingParts& top, double tolerance) {
    require(bot.rail1.size() == top.rail1.size() && !bot.rail1.empty(), "Mismatched canal piece counts");
    std::vector<BRep> sheets;
    std::vector<Curve> bot_cap, top_cap;
    for (const NurbsCurve& c : bot.rail0)
        bot_cap.push_back(Curve(c));
    for (const NurbsCurve& c : top.rail0)
        top_cap.push_back(Curve(c));
    sheets.push_back(brep_sweep::face(bot_cap, {}, tolerance));
    sheets.push_back(brep_sweep::face(top_cap, {}, tolerance));
    // The cap that looks away from the other goes first: sewn from a face that looks out, the solid is the right way out at once.
    Point at;
    Vector out;
    if (face_interior_sample(sheets[0], 0, at, out) && out.dot(top.rail0[0].point_at(top.rail0[0].domain_start()) - at) > 0.0)
        std::swap(sheets[0], sheets[1]);
    for (const BRep& f : bot.conics)
        sheets.push_back(f);
    for (const BRep& f : top.conics)
        sheets.push_back(f);
    for (size_t i = 0; i < bot.rail1.size(); ++i)
        sheets.push_back(brep_sew::face(Primitives::create_ruled(bot.rail1[i], top.rail1[i]), tolerance));
    return brep_sew::solid(sheets, tolerance);
}

BRep build_canal_wedge_ring(const std::function<std::pair<Point, std::pair<Vector, Vector>>(double)>& spine_normals,
                            double ta, double tb, double d, double tolerance, const std::vector<double>& span_knots = {}) {
    const auto weighted = [&](double u) {
        const auto [c, nn] = spine_normals(u);
        const Vector n0 = nn.first.normalized(), n1 = nn.second.normalized();
        const Point p = c + n0 * d, q = c + n1 * d, m = p + (q - p) * 0.5;
        const double reach = c.distance(m);
        require(reach > 1e-9 * d, "Canal wedge faces are opposite");
        const double omega = reach / d;
        const Point w = c + (m - c) * (d * d / (reach * reach));
        const Point apex = w + (w - m) * 2.0;
        return std::array<Point, 5>{p, q, apex, Point(w[0] * omega, w[1] * omega, w[2] * omega), Point(omega, 0.0, 0.0)};
    };
    std::vector<double> breaks = {ta};
    for (double kn : span_knots)
        if (kn > breaks.back() + 1e-9 * (tb - ta) && kn < tb - 1e-9 * (tb - ta))
            breaks.push_back(kn);
    if (breaks.size() == 1)
        breaks.push_back(0.5 * (ta + tb));
    breaks.push_back(tb);
    std::vector<BRep> sheets;
    for (size_t piece = 0; piece + 1 < breaks.size(); ++piece) {
        const double u0 = breaks[piece], u1 = breaks[piece + 1];
        const double du = 1e-3 * (u1 - u0);
        std::array<std::array<Point, 5>, 5> s0, s1;
        for (int m = 0; m < 5; ++m) {
            s0[m] = weighted(u0 + m * du);
            s1[m] = weighted(u1 - m * du);
        }
        std::array<Vector, 5> d0{}, d1{};
        for (int i = 0; i < 5; ++i) {
            const auto v0 = [&](int m) { return Vector(s0[m][i][0], s0[m][i][1], s0[m][i][2]); };
            const auto v1 = [&](int m) { return Vector(s1[m][i][0], s1[m][i][1], s1[m][i][2]); };
            d0[i] = (v0(0) * -25.0 + v0(1) * 48.0 + v0(2) * -36.0 + v0(3) * 16.0 + v0(4) * -3.0) * (1.0 / (12.0 * du));
            d1[i] = (v1(0) * 25.0 + v1(1) * -48.0 + v1(2) * 36.0 + v1(3) * -16.0 + v1(4) * 3.0) * (1.0 / (12.0 * du));
        }
        std::array<NurbsCurve, 5> rails;
        std::vector<std::array<Point, 5>> cached;
        for (int n = 16;; n *= 2) {
            require(n <= 2048, "Canal wedge surface could not meet tolerance");
            if (cached.empty()) {
                cached.resize(n + 1);
                for (int k = 0; k <= n; ++k)
                    cached[k] = weighted(u0 + (u1 - u0) * k / n);
            }
            std::vector<double> params(n + 1);
            std::array<std::vector<Point>, 5> pts;
            for (int i = 0; i < 5; ++i)
                pts[i].resize(n + 1);
            for (int k = 0; k <= n; ++k) {
                params[k] = u0 + (u1 - u0) * k / n;
                for (int i = 0; i < 5; ++i)
                    pts[i][k] = cached[k][i];
            }
            for (int i = 0; i < 5; ++i)
                rails[i] = NurbsCurve::create_interpolated_with_end_derivatives(pts[i], params, d0[i], d1[i]);
            double worst = 0.0;
            const int step = std::max(1, n / 16);
            std::vector<std::pair<int, std::array<Point, 5>>> probes;
            for (int k = 0; k < n; k += step)
                probes.push_back({k, weighted(u0 + (u1 - u0) * (k + 0.5) / n)});
            for (int i = 0; i < 5; ++i) {
                double err = 0.0;
                for (const auto& [k, x] : probes)
                    err = std::max(err, rails[i].point_at(u0 + (u1 - u0) * (k + 0.5) / n).distance(x[i]));
                if (err >= 0.01 * tolerance || !rails[i].is_valid()) {
                    NurbsCurve alt = NurbsCurve::create_interpolated(pts[i], params);
                    if (alt.is_valid()) {
                        double alt_err = 0.0;
                        for (const auto& [k, x] : probes)
                            alt_err = std::max(alt_err, alt.point_at(u0 + (u1 - u0) * (k + 0.5) / n).distance(x[i]));
                        if (!rails[i].is_valid() || alt_err < err) {
                            rails[i] = std::move(alt);
                            err = alt_err;
                        }
                    }
                }
                worst = std::max(worst, err);
            }
            if (worst < 0.01 * tolerance)
                break;
            std::vector<std::array<Point, 5>> next(2 * n + 1);
            std::vector<bool> filled(2 * n + 1, false);
            for (int k = 0; k <= n; ++k) { next[2 * k] = cached[k]; filled[2 * k] = true; }
            for (const auto& [k, x] : probes) { next[2 * k + 1] = x; filled[2 * k + 1] = true; }
            for (int k = 0; k < n; ++k)
                if (!filled[2 * k + 1])
                    next[2 * k + 1] = weighted(u0 + (u1 - u0) * (k + 0.5) / n);
            cached = std::move(next);
        }
        NurbsSurface conics(3, true, rails[0].order(), 3, rails[0].cv_count(), 3);
        for (int i = 0; i < conics.nurbsknot_count(0); ++i)
            conics.set_nurbsknot(0, i, rails[0].nurbsknot(i));
        for (int j = 0; j < 4; ++j)
            conics.set_nurbsknot(1, j, j < 2 ? 0.0 : 1.0);
        for (int i = 0; i < rails[0].cv_count(); ++i) {
            const Point w = rails[3].get_cv(i);
            const double omega = rails[4].get_cv(i)[0];
            require(omega > 0.0, "Canal wedge weight non-positive");
            conics.set_cv(i, 0, rails[0].get_cv(i));
            conics.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega));
            conics.set_cv(i, 2, rails[1].get_cv(i));
            conics.set_weight(i, 1, omega);
        }
        sheets.push_back(brep_sew::face(conics, tolerance));
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[1], rails[2]), tolerance));
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[2], rails[0]), tolerance));
    }
    return brep_sew::solid(sheets, tolerance);
}

BRep extruded_prism_grown(const BRep& s, double d, double tolerance) {
    require(d > 0.0 && s.face_count() == 3, "Not a 3-face extruded prism");
    int ext_face = -1;
    Curve base_curve;
    Vector up;
    bool u_prof = true;
    for (int f = 0; f < 3; ++f) {
        const Surface& raw = s.m_surfaces[s.m_faces[f].surface_index];
        if (recognized_face_surface(s, f).kind() == Surface::Kind::Plane)
            continue;
        require(ext_face < 0 && detect_extrusion(raw, base_curve, up, u_prof), "Prism wall is not an extrusion");
        ext_face = f;
    }
    require(ext_face >= 0, "No extrusion wall in prism");
    const auto [u0, u1] = base_curve.domain();
    const double period = base_curve.period() > 0.0 ? base_curve.period() : (base_curve.is_closed() ? (u1 - u0) : 0.0);
    require(period > 0.0, "Open extrusion prism");
    const Point base = base_curve.point_at(u0);
    double lo = 1e300, hi = -1e300;
    for (int f = 0; f < 3; ++f) {
        if (f == ext_face)
            continue;
        Point p_in;
        Vector out3;
        require(face_interior_sample(s, f, p_in, out3) && out3.cross(up).magnitude() <= 1e-6, "Prism cap is not perpendicular to extrusion");
        const double h = (p_in - base).dot(up);
        lo = std::min(lo, h);
        hi = std::max(hi, h);
    }
    require(hi - lo > tolerance, "Zero-height prism");
    const Point frame_o = base + up * (lo - d);
    const Vector ref = std::abs(up[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
    const Vector fx = (ref - up * ref.dot(up)).normalized(), fy = up.cross(fx);
    const auto to2d = [&](const Point& p) -> Vec2 { const Vector q = p - frame_o; return {q.dot(fx), q.dot(fy)}; };
    const auto vec2d = [&](const Vector& v) -> Vec2 { return {v.dot(fx), v.dot(fy)}; };
    const auto to3d = [&](Vec2 q) -> Point { return frame_o + fx * q.x + fy * q.y; };
    Point p_in;
    Vector out3;
    require(face_interior_sample(s, ext_face, p_in, out3), "Extrusion wall has no interior");
    const double u_in = base_curve.closest_parameter(frame_o + fx * to2d(p_in).x + fy * to2d(p_in).y);
    const double side = vec2d(base_curve.evaluate(u_in, 1)[1]).perp().dot(vec2d(out3)) >= 0.0 ? 1.0 : -1.0;
    std::vector<double> breaks;
    if (base_curve.kind() == Curve::Kind::Nurbs)
        breaks = base_curve.nurbs().get_span_vector();
    else
        for (int q = 1; q < 8; ++q)
            breaks.push_back(u0 + period * q / 8.0);
    Stretch2D st{
        [&](double u) -> std::array<Vec2, 3> {
            const std::vector<Vector> dv = base_curve.evaluate(u, 2);
            return {to2d(Point(dv[0][0], dv[0][1], dv[0][2])), vec2d(dv[1]), vec2d(dv[2])};
        },
        u0, u0 + period, true, breaks
    };
    require(st.cusps(side, d).empty(), "Extrusion parallel has cusps");
    const auto loops = parallel_trimmed(st, side, d);
    require(loops.size() == 1 && loops[0].size() == 1 && std::abs((loops[0][0].second - loops[0][0].first) - period) <= 1e-7 * period,
        "Extrusion parallel self-intersects");
    try {
        const auto ring_for_cap = [&](bool is_top, int min_n) {
            const Point cap_o = base + up * (is_top ? hi : lo);
            const Vector n_cap = up * (is_top ? 1.0 : -1.0);
            return build_canal_ring_parts([&](double u) -> std::pair<Point, std::pair<Vector, Vector>> {
                const auto [p2, dp2, ddp2] = st.at(u);
                (void)ddp2;
                const Vec2 nw = dp2.perp() * (side / std::max(dp2.norm(), 1e-300));
                return {cap_o + fx * p2.x + fy * p2.y, {n_cap, fx * nw.x + fy * nw.y}};
            }, u0, u0 + period, d, tolerance, breaks, min_n);
        };
        CanalRingParts bot = ring_for_cap(false, 16), top = ring_for_cap(true, 16);
        for (size_t i = 0; i < bot.rail1.size(); ++i)
            if (bot.rail1[i].cv_count() != top.rail1[i].cv_count()) {
                const int target_n = std::max(bot.rail1[i].cv_count(), top.rail1[i].cv_count()) - 3;
                bot = ring_for_cap(false, target_n);
                top = ring_for_cap(true, target_n);
                break;
            }
        return direct_sewn_canal_cylinder(bot, top, tolerance);
    } catch (const std::exception&) {
    }
    const auto eval_p3 = [&](double u) { return to3d(st.parallel(u, side, d).first); };
    std::vector<double> cuts = {u0};
    for (double kn : breaks)
        if (kn > cuts.back() + 1e-9 * period && kn < u0 + period - 1e-9 * period)
            cuts.push_back(kn);
    if (cuts.size() == 1)
        cuts.push_back(u0 + 0.5 * period);
    cuts.push_back(u0 + period);
    std::vector<Curve> par_segs;
    for (size_t i = 0; i + 1 < cuts.size(); ++i)
        par_segs.push_back(fit_parallel_3d(eval_p3, cuts[i], cuts[i + 1], false, 0.1 * tolerance));
    BRep res = brep_sweep::extrude(brep_sweep::face(par_segs, {}, tolerance), up * (hi - lo + 2.0 * d), tolerance);
    for (int cap = 0; cap < 2; ++cap) {
        const Point cap_o = base + up * (cap ? hi : lo);
        const Vector n_cap = up * (cap ? 1.0 : -1.0);
        const BRep wedge = build_canal_wedge_ring([&](double u) -> std::pair<Point, std::pair<Vector, Vector>> {
            const auto [p2, dp2, ddp2] = st.at(u);
            (void)ddp2;
            const Vec2 nw = dp2.perp() * (side / std::max(dp2.norm(), 1e-300));
            return {cap_o + fx * p2.x + fy * p2.y, {n_cap, fx * nw.x + fy * nw.y}};
        }, u0, u0 + period, d, tolerance, breaks);
        res = bop_op(res, wedge, bop::Operation::Difference);
    }
    return res;
}

BRep extruded_prism_shrunk(const BRep& s, double t, double tolerance) {
    require(t > 0.0 && s.face_count() == 3, "Not a 3-face extruded prism");
    int ext_face = -1;
    Curve base_curve;
    Vector up;
    bool u_prof = true;
    for (int f = 0; f < 3; ++f) {
        const Surface& raw = s.m_surfaces[s.m_faces[f].surface_index];
        if (recognized_face_surface(s, f).kind() == Surface::Kind::Plane)
            continue;
        require(ext_face < 0 && detect_extrusion(raw, base_curve, up, u_prof), "Prism wall is not an extrusion");
        ext_face = f;
    }
    require(ext_face >= 0, "No extrusion wall in prism");
    const auto [u0, u1] = base_curve.domain();
    const double period = base_curve.period() > 0.0 ? base_curve.period() : (base_curve.is_closed() ? (u1 - u0) : 0.0);
    require(period > 0.0, "Open extrusion prism");
    const Point base = base_curve.point_at(u0);
    double lo = 1e300, hi = -1e300;
    for (int f = 0; f < 3; ++f) {
        if (f == ext_face)
            continue;
        Point p_in;
        Vector out3;
        require(face_interior_sample(s, f, p_in, out3) && out3.cross(up).magnitude() <= 1e-6, "Prism cap is not perpendicular to extrusion");
        const double h = (p_in - base).dot(up);
        lo = std::min(lo, h);
        hi = std::max(hi, h);
    }
    const double new_h = hi - lo - 2.0 * t;
    require(new_h > 2.0 * tolerance, "Shrunk prism height vanishes");
    const Point frame_o = base + up * (lo + t);
    const Vector ref = std::abs(up[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
    const Vector fx = (ref - up * ref.dot(up)).normalized(), fy = up.cross(fx);
    const auto to2d = [&](const Point& p) -> Vec2 { const Vector q = p - frame_o; return {q.dot(fx), q.dot(fy)}; };
    const auto vec2d = [&](const Vector& v) -> Vec2 { return {v.dot(fx), v.dot(fy)}; };
    const auto to3d = [&](Vec2 q) -> Point { return frame_o + fx * q.x + fy * q.y; };
    Point p_in;
    Vector out3;
    require(face_interior_sample(s, ext_face, p_in, out3), "Extrusion wall has no interior");
    const double u_in = base_curve.closest_parameter(frame_o + fx * to2d(p_in).x + fy * to2d(p_in).y);
    const double in_side = -(vec2d(base_curve.evaluate(u_in, 1)[1]).perp().dot(vec2d(out3)) >= 0.0 ? 1.0 : -1.0);
    std::vector<double> breaks;
    if (base_curve.kind() == Curve::Kind::Nurbs)
        breaks = base_curve.nurbs().get_span_vector();
    else
        for (int q = 1; q < 8; ++q)
            breaks.push_back(u0 + period * q / 8.0);
    Stretch2D st{
        [&](double u) -> std::array<Vec2, 3> {
            const std::vector<Vector> dv = base_curve.evaluate(u, 2);
            return {to2d(Point(dv[0][0], dv[0][1], dv[0][2])), vec2d(dv[1]), vec2d(dv[2])};
        },
        u0, u0 + period, true, breaks
    };
    const auto loops = parallel_trimmed(st, in_side, t);
    require(!loops.empty(), "Extrusion prism shrunk to empty");
    const brep_classify::Solid classified(s, false);
    const auto eval_p3 = [&](double u) { return to3d(st.parallel(u, in_side, t).first); };
    std::vector<BRep> parts;
    for (const auto& lp : loops) {
        const double um = 0.5 * (lp[0].first + lp[0].second);
        const Point test_pt = eval_p3(um) + up * (0.5 * new_h);
        if (brep_classify::point(classified, test_pt, tolerance) != brep_classify::State::Inside)
            continue;
        std::vector<Curve> segs;
        for (const auto& [ua, ub] : lp) {
            std::vector<double> cuts = {ua};
            for (int sh = -1; sh <= 1; ++sh)
                for (double kn : breaks) {
                    const double x = kn + sh * period;
                    if (x > cuts.back() + 1e-9 * period && x < ub - 1e-9 * period)
                        cuts.push_back(x);
                }
            if (cuts.size() == 1 && lp.size() == 1)
                cuts.push_back(0.5 * (ua + ub));
            cuts.push_back(ub);
            for (size_t i = 0; i + 1 < cuts.size(); ++i)
                segs.push_back(fit_parallel_3d(eval_p3, cuts[i], cuts[i + 1], false, 0.05 * tolerance));
        }
        parts.push_back(brep_sweep::extrude(brep_sweep::face(segs, {}, tolerance), up * new_h, tolerance));
    }
    require(!parts.empty(), "Extrusion prism shrunk to empty");
    return union_all(std::move(parts));
}

BRep oblique_cylinder_grown_direct(const BRep& s, double d, double tolerance) {
    require(d > 0.0 && s.face_count() == 3, "Not a 3-face cylinder");
    int cyl_face = -1;
    std::vector<int> plane_faces;
    Surface cyl;
    for (int f = 0; f < 3; ++f) {
        const Surface sf = recognized_face_surface(s, f);
        if (sf.kind() == Surface::Kind::Plane)
            plane_faces.push_back(f);
        else if (sf.kind() == Surface::Kind::Cylinder && cyl_face < 0) {
            cyl_face = f;
            cyl = sf;
        }
    }
    require(cyl_face >= 0 && plane_faces.size() == 2, "Not a cylinder between two planes");
    Point cp;
    Vector n_cyl_in;
    require(face_interior_sample(s, cyl_face, cp, n_cyl_in), "Cylinder has no sample");
    const Vector axis = cyl.z().normalized(), ex = cyl.x().normalized(), ey = axis.cross(ex).normalized();
    const Point c_o = cyl.origin();
    const double R_cyl = cyl.radius();
    require(n_cyl_in.dot((cp - c_o) - axis * (cp - c_o).dot(axis)) > 0.0, "Inner cylinder");
    Point pp[2];
    Vector np[2];
    double lean[2];
    for (int i = 0; i < 2; ++i) {
        require(face_interior_sample(s, plane_faces[i], pp[i], np[i]), "Plane has no sample");
        lean[i] = axis.dot(np[i]);
        require(std::abs(lean[i]) > 1e-5, "Plane parallel to cylinder axis");
    }
    if (lean[0] > 0.0 && lean[1] < 0.0) {
        std::swap(pp[0], pp[1]);
        std::swap(np[0], np[1]);
        std::swap(lean[0], lean[1]);
    }
    require(lean[0] < 0.0 && lean[1] > 0.0, "Cylinder planes face the same way");
    for (int k = 0; k < 32; ++k) {
        const double th = TAU * k / 32.0;
        const Vector er = ex * std::cos(th) + ey * std::sin(th);
        const double h0 = (pp[0] - c_o - er * R_cyl).dot(np[0]) / lean[0];
        const double h1 = (pp[1] - c_o - er * R_cyl).dot(np[1]) / lean[1];
        require(h1 > h0 + 10.0 * tolerance, "Cylinder planes cross inside cylinder");
    }
    const std::vector<double> halves = {PI};
    const auto build_end = [&](int i, int min_n) {
        return build_canal_ring_parts([&](double th) -> std::pair<Point, std::pair<Vector, Vector>> {
            const Vector er = ex * std::cos(th) + ey * std::sin(th);
            const double h = (pp[i] - c_o - er * R_cyl).dot(np[i]) / lean[i];
            return {c_o + er * R_cyl + axis * h, {np[i], er}};
        }, 0.0, TAU, d, tolerance, halves, min_n);
    };
    int max_n = 16;
    CanalRingParts bot = build_end(0, max_n), top = build_end(1, max_n);
    for (size_t i = 0; i < bot.rail1.size(); ++i)
        max_n = std::max({max_n, bot.rail1[i].cv_count() - 3, top.rail1[i].cv_count() - 3});
    if (bot.rail1[0].cv_count() - 3 != max_n || top.rail1[0].cv_count() - 3 != max_n) {
        bot = build_end(0, max_n);
        top = build_end(1, max_n);
    }
    return direct_sewn_canal_cylinder(bot, top, tolerance);
}

BRep closed_revolution_solid_offset(const BRep& s, double distance, double tolerance) {
    require(s.face_count() == 1, "Not a 1-face revolution solid");
    const Surface& raw = s.m_surfaces[s.m_faces[0].surface_index];
    Point origin;
    Vector axis;
    Curve meridian;
    require(detect_revolution(raw, origin, axis, meridian), "Not a surface of revolution");
    for (int e = 0; e < s.edge_count(); ++e)
        if (!s.m_edges[e].degenerated)
            require(s.edge_faces(e).size() == 2 && s.edge_faces(e)[0].index == 0 && s.edge_faces(e)[1].index == 0,
                "1-face revolution has non-seam boundary");
    const auto [v0, v1] = meridian.domain();
    const Point m0 = meridian.point_at(v0), m1 = meridian.point_at(v1);
    const auto rho_of = [&](const Point& p) { return ((p - origin) - axis * (p - origin).dot(axis)).magnitude(); };
    require(rho_of(m0) <= 10.0 * tolerance && rho_of(m1) <= 10.0 * tolerance, "Revolution meridian does not end on axis");
    Vector radial(0, 0, 0);
    for (int k = 0; k <= 16; ++k) {
        const Point mp = meridian.point_at(v0 + (v1 - v0) * k / 16.0);
        const Vector off = (mp - origin) - axis * (mp - origin).dot(axis);
        if (off.magnitude() > radial.magnitude())
            radial = off;
    }
    require(radial.magnitude() > tolerance, "Degenerate meridian");
    radial = radial.normalized();
    const auto to2d = [&](const Point& p) -> Vec2 { const Vector q = p - origin; return {q.dot(radial), q.dot(axis)}; };
    const auto vec2d = [&](const Vector& v) -> Vec2 { return {v.dot(radial), v.dot(axis)}; };
    Point p_in;
    Vector out3;
    require(face_interior_sample(s, 0, p_in, out3), "Revolution has no interior sample");
    const Vector q_in = (p_in - origin) - axis * (p_in - origin).dot(axis);
    const Vector out_rad = q_in.magnitude() > 1e-12 ? q_in.normalized() : radial;
    const Vec2 n2{out3.dot(out_rad), out3.dot(axis)};
    const double v_in = meridian.closest_parameter(origin + radial * q_in.magnitude() + axis * (p_in - origin).dot(axis));
    const double side = (vec2d(meridian.evaluate(v_in, 1)[1]).perp().dot(n2) >= 0.0 ? 1.0 : -1.0) * (distance >= 0.0 ? 1.0 : -1.0);
    const double d = std::abs(distance);
    std::vector<double> breaks;
    if (meridian.kind() == Curve::Kind::Nurbs)
        breaks = meridian.nurbs().get_span_vector();
    Stretch2D st{
        [&](double v) -> std::array<Vec2, 3> {
            const std::vector<Vector> dv = meridian.evaluate(v, 2);
            return {to2d(Point(dv[0][0], dv[0][1], dv[0][2])), vec2d(dv[1]), vec2d(dv[2])};
        },
        v0, v1, false, breaks
    };
    require(st.cusps(side, d).empty(), "Revolution meridian parallel has cusps");
    const Vec2 p_start = st.parallel(v0, side, d).first, p_end = st.parallel(v1, side, d).first;
    require(std::abs(p_start.x) <= 10.0 * tolerance && std::abs(p_end.x) <= 10.0 * tolerance, "Revolution poles leave axis");
    for (int k = 1; k < 64; ++k)
        require(st.parallel(v0 + (v1 - v0) * k / 64.0, side, d).first.x > tolerance, "Revolution meridian crosses axis");
    const auto eval3 = [&](double v) {
        if (v <= v0 + 1e-15)
            return origin + axis * p_start.y;
        if (v >= v1 - 1e-15)
            return origin + axis * p_end.y;
        const Vec2 q = st.parallel(v, side, d).first;
        return origin + radial * std::max(0.0, q.x) + axis * q.y;
    };
    std::vector<double> cuts = {v0};
    for (double kn : breaks)
        if (kn > cuts.back() + 1e-9 * (v1 - v0) && kn < v1 - 1e-9 * (v1 - v0))
            cuts.push_back(kn);
    cuts.push_back(v1);
    std::vector<Curve> loop;
    for (size_t i = 0; i + 1 < cuts.size(); ++i)
        loop.push_back(fit_parallel_3d(eval3, cuts[i], cuts[i + 1], false, 0.1 * tolerance));
    loop.push_back(Curve::line(origin + axis * p_end.y, origin + axis * p_start.y));
    return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), origin, axis, TAU, tolerance);
}

BRep convex_turned_grown(const BRep& s, double d, double tolerance) {
    require(d > 0.0 && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1, "Not a single-shell solid");
    std::vector<int> convex, concave;
    classify_edges(s, convex, concave);
    require(concave.empty(), "Has concave edge");
    Point ax_o(0, 0, 0);
    Vector ax_z(0, 0, 0), ax_r(0, 0, 0);
    bool found_axis = false;
    for (int e = 0; e < s.edge_count() && !found_axis; ++e) {
        if (s.m_edges[e].degenerated || s.m_edges[e].curve_3d_index < 0 || s.m_edges[e].start_vertex != s.m_edges[e].end_vertex)
            continue;
        const Curve c = recognized_edge_curve(s, e);
        if (c.kind() == Curve::Kind::Circle && c.is_closed() && s.edge_faces(e).size() == 2 && s.edge_faces(e)[0].index != s.edge_faces(e)[1].index) {
            ax_o = c.origin();
            ax_z = c.z().normalized();
            ax_r = c.x().normalized();
            found_axis = true;
        }
    }
    require(found_axis, "No coaxial circle ring");
    const auto height = [&](const Point& p) { return (p - ax_o).dot(ax_z); };
    const auto mer_pt = [&](const Point& p) -> Vec2 {
        const double z = height(p);
        return {((p - ax_o) - ax_z * z).magnitude(), z};
    };
    const auto to3d = [&](Vec2 m) { return ax_o + ax_r * m.x + ax_z * m.y; };
    struct End { int ring = -1; Vec2 pt{}; bool operator==(const End& o) const { return ring == o.ring && (ring >= 0 || pt.dist(o.pt) <= 1e-7); } };
    std::vector<std::vector<End>> ends(s.face_count());
    for (int f = 0; f < s.face_count(); ++f) {
        const Surface sf = recognized_face_surface(s, f);
        std::vector<int> rings;
        std::vector<Vec2> poles;
        for (const BRepRef& w : s.m_faces[f].wires)
            for (const BRepRef& u : s.m_wires[w.index].edges) {
                const int e = u.index;
                if (s.m_edges[e].degenerated) {
                    const Vec2 mp = mer_pt(s.m_vertices[s.m_edges[e].start_vertex].point);
                    if (std::none_of(poles.begin(), poles.end(), [&](const Vec2& q) { return q.dist(mp) <= 10.0 * tolerance; }))
                        poles.push_back(mp);
                    continue;
                }
                const std::vector<BRepRef> ef = s.edge_faces(e);
                require(ef.size() == 2, "Non-manifold edge");
                if (ef[0].index == f && ef[1].index == f)
                    continue;
                const Curve c = recognized_edge_curve(s, e);
                require(c.kind() == Curve::Kind::Circle && s.m_edges[e].start_vertex == s.m_edges[e].end_vertex
                    && c.z().cross(ax_z).magnitude() <= 1e-6 && (c.origin() - ax_o).cross(ax_z).magnitude() <= 10.0 * tolerance,
                    "Non-coaxial edge");
                if (std::find(rings.begin(), rings.end(), e) == rings.end())
                    rings.push_back(e);
            }
        if (rings.size() == 2 && poles.empty())
            ends[f] = {{rings[0], {}}, {rings[1], {}}};
        else if (rings.size() == 1 && poles.empty() && sf.kind() == Surface::Kind::Plane && sf.z().cross(ax_z).magnitude() <= 1e-6)
            ends[f] = {{rings[0], {}}, {-1, {0.0, height(sf.origin())}}};
        else if (rings.size() == 1 && poles.size() == 1 && (sf.kind() == Surface::Kind::Cone || sf.kind() == Surface::Kind::Sphere) && poles[0].x <= 10.0 * tolerance)
            ends[f] = {{rings[0], {}}, {-1, {0.0, poles[0].y}}};
        else
            throw std::runtime_error("Face is not a turned band or cap");
    }
    std::vector<int> caps;
    for (int f = 0; f < s.face_count(); ++f)
        if (ends[f].size() == 2 && ends[f][1].ring < 0)
            caps.push_back(f);
    require(caps.size() == 2, "Not two axis caps");
    const auto ring_pt = [&](int e) -> Vec2 { const Curve c = recognized_edge_curve(s, e); return {c.radius(), height(c.origin())}; };
    const auto end_pt = [&](const End& e) -> Vec2 { return e.ring >= 0 ? ring_pt(e.ring) : e.pt; };
    const auto norm2 = [&](int f, Vec2 m) -> Vec2 {
        const Vector n = face_outward_at(s, f, to3d(m));
        return {n.dot(ax_r), n.dot(ax_z)};
    };
    struct Piece { bool arc = false; Vec2 a, b, c; double r = 0.0, from = 0.0, sweep = 0.0; };
    const auto make_piece = [&](int f, Vec2 a, Vec2 b) -> Piece {
        const Surface sf = recognized_face_surface(s, f);
        const bool on_ax = (sf.origin() - ax_o).cross(ax_z).magnitude() <= 10.0 * tolerance;
        if ((sf.kind() == Surface::Kind::Plane && sf.z().cross(ax_z).magnitude() <= 1e-6)
            || ((sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone) && sf.z().cross(ax_z).magnitude() <= 1e-6 && on_ax)) {
            const double len = a.dist(b);
            require(len > tolerance, "Zero-length meridian line");
            const Vec2 t = (b - a) * (1.0 / len);
            require(norm2(f, (a + b) * 0.5).dot({t.y, -t.x}) >= 1.0 - 1e-6, "Meridian line normal on wrong side");
            return {false, a, b, {}, 0.0, 0.0, 0.0};
        }
        Vec2 c{};
        double r = 0.0;
        if (sf.kind() == Surface::Kind::Sphere && on_ax) { c = {0.0, height(sf.origin())}; r = sf.radius(); }
        else if (sf.kind() == Surface::Kind::Torus && sf.z().cross(ax_z).magnitude() <= 1e-6 && on_ax) { c = {sf.radius(), height(sf.origin())}; r = sf.minor(); }
        else throw std::runtime_error("Unsupported turned surface");
        require(std::abs(a.dist(c) - r) <= 10.0 * tolerance && std::abs(b.dist(c) - r) <= 10.0 * tolerance, "Arc ends off circle");
        const double from = std::atan2(a.y - c.y, a.x - c.x);
        const double sweep = rem_euclid(std::atan2(b.y - c.y, b.x - c.x) - from, TAU);
        require(sweep > 1e-6, "Zero-sweep meridian arc");
        const double mid = from + 0.5 * sweep;
        const Vec2 m = c + Vec2{std::cos(mid), std::sin(mid)} * r;
        require(m.x > tolerance && norm2(f, m).dot({std::cos(mid), std::sin(mid)}) >= 1.0 - 1e-6, "Non-convex meridian arc");
        return {true, a, b, c, r, from, sweep};
    };
    struct Step { Piece pc; End from, to; };
    const auto walk = [&](int start_f) {
        std::vector<Step> out;
        int f = start_f;
        End from = ends[f][1];
        while (true) {
            const End to = (ends[f][0] == from) ? ends[f][1] : ends[f][0];
            out.push_back({make_piece(f, end_pt(from), end_pt(to)), from, to});
            if (to.ring < 0)
                break;
            const std::vector<BRepRef> ef = s.edge_faces(to.ring);
            f = (ef[0].index == f) ? ef[1].index : ef[0].index;
            from = to;
            require(int(out.size()) <= s.face_count(), "Meridian cycle");
        }
        require(int(out.size()) == s.face_count(), "Disconnected meridian");
        return out;
    };
    std::vector<Step> chain;
    try { chain = walk(caps[0]); } catch (const std::exception&) { chain = walk(caps[1]); }
    const auto n_angles = [](const Piece& p) -> std::pair<double, double> {
        if (!p.arc) { const Vec2 t = p.b - p.a; const double n = std::atan2(t.y, t.x) - 0.5 * PI; return {n, n}; }
        return {p.from, p.from + p.sweep};
    };
    const auto polar_arc = [&](Vec2 ctr, double rad, double a0, double sw) {
        const auto at = [&](double a) { return to3d({ctr.x + rad * std::cos(a), ctr.y + rad * std::sin(a)}); };
        return brep_sweep::arc(at(a0), at(a0 + 0.5 * sw), at(a0 + sw));
    };
    std::vector<Curve> loop;
    double normal = n_angles(chain[0].pc).first;
    require(normal >= -0.5 * PI - 1e-6, "Meridian leaves axis outward of square");
    const Vec2 start_pt = chain[0].from.pt;
    if ((normal + 0.5 * PI) * d > 0.1 * tolerance)
        loop.push_back(polar_arc(start_pt, d, -0.5 * PI, normal + 0.5 * PI));
    for (size_t k = 0; k < chain.size(); ++k) {
        const auto [a0, a1] = n_angles(chain[k].pc);
        if (k > 0) {
            const double turn = rem_euclid(a0 - normal + PI, TAU) - PI;
            require(turn >= -1e-6, "Non-convex turned transition");
            if (turn * d > 0.1 * tolerance)
                loop.push_back(polar_arc(ring_pt(chain[k - 1].to.ring), d, normal, turn));
            normal += turn;
        }
        normal += a1 - a0;
        if (!chain[k].pc.arc) {
            const Vec2 off{std::cos(a0) * d, std::sin(a0) * d};
            loop.push_back(Curve::line(to3d(chain[k].pc.a + off), to3d(chain[k].pc.b + off)));
        } else {
            loop.push_back(polar_arc(chain[k].pc.c, chain[k].pc.r + d, chain[k].pc.from, chain[k].pc.sweep));
        }
        if (chain[k].to.ring < 0) {
            require(normal <= 0.5 * PI + 1e-6, "Meridian meets axis outward of square");
            const Vec2 end_p = chain[k].to.pt;
            if ((0.5 * PI - normal) * d > 0.1 * tolerance)
                loop.push_back(polar_arc(end_p, d, normal, 0.5 * PI - normal));
            loop.push_back(Curve::line(to3d({0.0, end_p.y + d}), to3d({0.0, start_pt.y - d})));
        }
    }
    return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), ax_o, ax_z, TAU, tolerance);
}

BRep coaxial_turned_offset(const BRep& s, double by, double tolerance) {
    require(by != 0.0 && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1, "Not a single-shell solid");
    Point ax_o(0, 0, 0);
    Vector ax_z(0, 0, 0), ax_r(0, 0, 0);
    bool found_axis = false;
    for (int e = 0; e < s.edge_count() && !found_axis; ++e) {
        if (s.m_edges[e].degenerated || s.m_edges[e].curve_3d_index < 0 || s.m_edges[e].start_vertex != s.m_edges[e].end_vertex)
            continue;
        const Curve c = recognized_edge_curve(s, e);
        if (c.kind() == Curve::Kind::Circle && c.is_closed() && s.edge_faces(e).size() == 2 && s.edge_faces(e)[0].index != s.edge_faces(e)[1].index) {
            ax_o = c.origin();
            ax_z = c.z().normalized();
            ax_r = c.x().normalized();
            found_axis = true;
        }
    }
    require(found_axis, "No coaxial circle ring");
    const auto height = [&](const Point& p) { return (p - ax_o).dot(ax_z); };
    const auto mer_pt = [&](const Point& p) -> Vec2 {
        const double z = height(p);
        return {((p - ax_o) - ax_z * z).magnitude(), z};
    };
    const auto to3d = [&](Vec2 m) { return ax_o + ax_r * m.x + ax_z * m.y; };
    struct End { int ring = -1; Vec2 pt{}; bool operator==(const End& o) const { return ring == o.ring && (ring >= 0 || pt.dist(o.pt) <= 1e-7); } };
    std::vector<std::vector<End>> ends(s.face_count());
    for (int f = 0; f < s.face_count(); ++f) {
        const Surface sf = recognized_face_surface(s, f);
        std::vector<int> rings;
        std::vector<Vec2> poles;
        for (const BRepRef& w : s.m_faces[f].wires)
            for (const BRepRef& u : s.m_wires[w.index].edges) {
                const int e = u.index;
                if (s.m_edges[e].degenerated) {
                    const Vec2 mp = mer_pt(s.m_vertices[s.m_edges[e].start_vertex].point);
                    if (std::none_of(poles.begin(), poles.end(), [&](const Vec2& q) { return q.dist(mp) <= 10.0 * tolerance; }))
                        poles.push_back(mp);
                    continue;
                }
                const std::vector<BRepRef> ef = s.edge_faces(e);
                require(ef.size() == 2, "Non-manifold edge");
                if (ef[0].index == f && ef[1].index == f)
                    continue;
                const Curve c = recognized_edge_curve(s, e);
                require(c.kind() == Curve::Kind::Circle && s.m_edges[e].start_vertex == s.m_edges[e].end_vertex
                    && c.z().cross(ax_z).magnitude() <= 1e-6 && (c.origin() - ax_o).cross(ax_z).magnitude() <= 10.0 * tolerance,
                    "Non-coaxial edge");
                if (std::find(rings.begin(), rings.end(), e) == rings.end())
                    rings.push_back(e);
            }
        if (rings.size() == 2 && poles.empty())
            ends[f] = {{rings[0], {}}, {rings[1], {}}};
        else if (rings.size() == 1 && poles.empty() && sf.kind() == Surface::Kind::Plane && sf.z().cross(ax_z).magnitude() <= 1e-6)
            ends[f] = {{rings[0], {}}, {-1, {0.0, height(sf.origin())}}};
        else if (rings.size() == 1 && poles.size() == 1 && (sf.kind() == Surface::Kind::Cone || sf.kind() == Surface::Kind::Sphere) && poles[0].x <= 10.0 * tolerance)
            ends[f] = {{rings[0], {}}, {-1, {0.0, poles[0].y}}};
        else
            throw std::runtime_error("Face is not a turned band or cap");
    }
    std::vector<int> caps;
    for (int f = 0; f < s.face_count(); ++f)
        if (ends[f].size() == 2 && ends[f][1].ring < 0)
            caps.push_back(f);
    require(caps.size() == 2 || caps.empty(), "Unexpected turned axis cap count");
    const auto ring_pt = [&](int e) -> Vec2 { const Curve c = recognized_edge_curve(s, e); return {c.radius(), height(c.origin())}; };
    const auto end_pt = [&](const End& e) -> Vec2 { return e.ring >= 0 ? ring_pt(e.ring) : e.pt; };

    struct Seg2 {
        bool arc = false;
        Vec2 a{}, b{}, c{};
        double r = 0.0, a0 = 0.0, sw = 0.0;
        Vec2 eval(double t) const {
            if (!arc)
                return a + (b - a) * t;
            const double ang = a0 + sw * t;
            return {c.x + r * std::cos(ang), c.y + r * std::sin(ang)};
        }
        Vec2 right_normal(double t) const {
            if (!arc) {
                const Vec2 d = b - a;
                const double L = std::max(d.norm(), 1e-30);
                return {d.y / L, -d.x / L};
            }
            const double ang = a0 + sw * t;
            const Vec2 rad{std::cos(ang), std::sin(ang)};
            return sw > 0.0 ? rad : rad * -1.0;
        }
        Seg2 sub(double t0, double t1) const {
            if (!arc)
                return {false, eval(t0), eval(t1), {}, 0.0, 0.0, 0.0};
            return {true, eval(t0), eval(t1), c, r, a0 + sw * t0, sw * (t1 - t0)};
        }
        double len() const { return arc ? r * std::abs(sw) : a.dist(b); }
    };

    const auto build_face_seg = [&](int f, Vec2 a, Vec2 b, int& orient_sign) -> Seg2 {
        const Surface sf = recognized_face_surface(s, f);
        const bool on_ax = (sf.origin() - ax_o).cross(ax_z).magnitude() <= 10.0 * tolerance;
        Point p_in;
        Vector out3;
        require(face_interior_sample(s, f, p_in, out3), "Turned face has no sample");
        const Vector q_in = (p_in - ax_o) - ax_z * height(p_in);
        const Vector r_dir = q_in.magnitude() > 1e-12 ? q_in.normalized() : ax_r;
        const Vec2 n_out{out3.dot(r_dir), out3.dot(ax_z)};
        const Vec2 m_in{q_in.magnitude(), height(p_in)};
        if ((sf.kind() == Surface::Kind::Plane && sf.z().cross(ax_z).magnitude() <= 1e-6)
            || ((sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone) && sf.z().cross(ax_z).magnitude() <= 1e-6 && on_ax)) {
            require(a.dist(b) > tolerance, "Zero-length meridian line");
            Seg2 sg{false, a, b, {}, 0.0, 0.0, 0.0};
            const double dot_r = n_out.dot(sg.right_normal(0.5));
            require(std::abs(dot_r) >= 1.0 - 1e-4, "Meridian line normal misaligned");
            orient_sign = dot_r > 0.0 ? 1 : -1;
            return sg;
        }
        Vec2 c{};
        double r = 0.0;
        if (sf.kind() == Surface::Kind::Sphere && on_ax) { c = {0.0, height(sf.origin())}; r = sf.radius(); }
        else if (sf.kind() == Surface::Kind::Torus && sf.z().cross(ax_z).magnitude() <= 1e-6 && on_ax) { c = {sf.radius(), height(sf.origin())}; r = sf.minor(); }
        else throw std::runtime_error("Unsupported turned surface");
        require(std::abs(a.dist(c) - r) <= 20.0 * tolerance && std::abs(b.dist(c) - r) <= 20.0 * tolerance, "Arc ends off circle");
        const double ang_a = std::atan2(a.y - c.y, a.x - c.x), ang_b = std::atan2(b.y - c.y, b.x - c.x);
        const double ang_m = std::atan2(m_in.y - c.y, m_in.x - c.x);
        const double ccw_ab = rem_euclid(ang_b - ang_a, TAU);
        require(ccw_ab > 1e-6 && ccw_ab < TAU - 1e-6, "Degenerate meridian arc");
        const double ccw_am = rem_euclid(ang_m - ang_a, TAU);
        const double sw = ccw_am < ccw_ab ? ccw_ab : -(TAU - ccw_ab);
        Seg2 sg{true, a, b, c, r, ang_a, sw};
        const Vec2 rad_m{(m_in.x - c.x) / r, (m_in.y - c.y) / r};
        const Vec2 right_m = sw > 0.0 ? rad_m : rad_m * -1.0;
        const double dot_r = n_out.dot(right_m);
        require(std::abs(dot_r) >= 1.0 - 1e-4, "Meridian arc normal misaligned");
        orient_sign = dot_r > 0.0 ? 1 : -1;
        return sg;
    };

    const auto walk = [&](int start_f, End start_from) {
        std::vector<Seg2> out;
        int f = start_f;
        End from = start_from;
        int expected_sign = 0;
        while (true) {
            const End to = (ends[f][0] == from) ? ends[f][1] : ends[f][0];
            int sgn = 0;
            out.push_back(build_face_seg(f, end_pt(from), end_pt(to), sgn));
            if (expected_sign == 0)
                expected_sign = sgn;
            require(sgn == expected_sign, "Inconsistent meridian orientation");
            if (to.ring < 0 || (!caps.size() && int(out.size()) == s.face_count()))
                break;
            const std::vector<BRepRef> ef = s.edge_faces(to.ring);
            f = (ef[0].index == f) ? ef[1].index : ef[0].index;
            from = to;
            require(int(out.size()) <= s.face_count(), "Meridian cycle");
        }
        require(int(out.size()) == s.face_count() && expected_sign == 1, "Meridian walk wrong direction");
        return out;
    };

    std::vector<Seg2> mer;
    if (caps.size() == 2) {
        try { mer = walk(caps[0], ends[caps[0]][1]); } catch (const std::exception&) { mer = walk(caps[1], ends[caps[1]][1]); }
    } else {
        try { mer = walk(0, ends[0][0]); } catch (const std::exception&) { mer = walk(0, ends[0][1]); }
    }

    // Build symmetric 2D CCW cross-section M_full across x = 0:
    std::vector<Seg2> full;
    const auto push_split = [&](std::vector<Seg2>& dst, const Seg2& sg) {
        if (sg.arc && std::abs(sg.sw) > PI + 1e-9) {
            dst.push_back(sg.sub(0.0, 0.5));
            dst.push_back(sg.sub(0.5, 1.0));
        } else {
            dst.push_back(sg);
        }
    };
    for (const Seg2& sg : mer)
        push_split(full, sg);
    for (int i = int(mer.size()) - 1; i >= 0; --i) {
        const Seg2& sg = mer[i];
        const Vec2 ma{-sg.b.x, sg.b.y}, mb{-sg.a.x, sg.a.y};
        if (!sg.arc) {
            push_split(full, {false, ma, mb, {}, 0.0, 0.0, 0.0});
        } else {
            const Vec2 mc{-sg.c.x, sg.c.y};
            const double ma0 = std::atan2(ma.y - mc.y, ma.x - mc.x);
            push_split(full, {true, ma, mb, mc, sg.r, ma0, sg.sw});
        }
    }

    const auto dist_seg = [](const Seg2& sg, Vec2 q) {
        if (!sg.arc) {
            const Vec2 d = sg.b - sg.a;
            const double L2 = d.dot(d);
            if (L2 <= 1e-24)
                return q.dist(sg.a);
            const double t = std::clamp((q - sg.a).dot(d) / L2, 0.0, 1.0);
            return q.dist(sg.a + d * t);
        }
        const double ang = std::atan2(q.y - sg.c.y, q.x - sg.c.x);
        const double delta = sg.sw > 0.0 ? rem_euclid(ang - sg.a0, TAU) : rem_euclid(sg.a0 - ang, TAU);
        if (delta <= std::abs(sg.sw))
            return std::abs(q.dist(sg.c) - sg.r);
        return std::min(q.dist(sg.a), q.dist(sg.b));
    };
    const auto dist_full = [&](Vec2 q) {
        double best = 1e300;
        for (const Seg2& sg : full)
            best = std::min(best, dist_seg(sg, q));
        return best;
    };
    const auto inside_full = [&](Vec2 q) {
        double wind = 0.0;
        for (const Seg2& sg : full) {
            const int sub_n = sg.arc ? 16 : 1;
            for (int k = 0; k < sub_n; ++k) {
                const Vec2 u = sg.eval(double(k) / sub_n) - q, v = sg.eval(double(k + 1) / sub_n) - q;
                wind += std::atan2(u.cross(v), u.dot(v));
            }
        }
        return std::abs(wind) > PI;
    };

    const double d = std::abs(by);
    std::vector<Seg2> cands;
    std::vector<Vec2> verts;
    for (const Seg2& sg : full) {
        for (Vec2 v : {sg.a, sg.b})
            if (std::none_of(verts.begin(), verts.end(), [&](Vec2 w) { return w.dist(v) <= 10.0 * tolerance; }))
                verts.push_back(v);
        if (!sg.arc) {
            const Vec2 rn = sg.right_normal(0.5);
            cands.push_back({false, sg.a + rn * by, sg.b + rn * by, {}, 0.0, 0.0, 0.0});
        } else {
            const double r_new = sg.sw > 0.0 ? sg.r + by : sg.r - by;
            if (r_new > 10.0 * tolerance)
                push_split(cands, {true, sg.c + Vec2{std::cos(sg.a0), std::sin(sg.a0)} * r_new,
                    sg.c + Vec2{std::cos(sg.a0 + sg.sw), std::sin(sg.a0 + sg.sw)} * r_new, sg.c, r_new, sg.a0, sg.sw});
        }
    }
    for (Vec2 v : verts) {
        const double sw = by > 0.0 ? PI : -PI;
        cands.push_back({true, {v.x + d, v.y}, {v.x - d, v.y}, v, d, 0.0, sw});
        cands.push_back({true, {v.x - d, v.y}, {v.x + d, v.y}, v, d, PI, sw});
    }

    const auto param_on = [&](const Seg2& sg, Vec2 p, double eps, double& t_out) {
        if (!sg.arc) {
            const Vec2 dv = sg.b - sg.a;
            const double L2 = dv.dot(dv);
            if (L2 <= 1e-24)
                return false;
            const double L = std::sqrt(L2);
            const double t = (p - sg.a).dot(dv) / L2;
            if (t < -eps / L || t > 1.0 + eps / L)
                return false;
            t_out = std::clamp(t, 0.0, 1.0);
            return sg.eval(t_out).dist(p) <= eps;
        }
        if (std::abs(p.dist(sg.c) - sg.r) > eps)
            return false;
        const double ang = std::atan2(p.y - sg.c.y, p.x - sg.c.x);
        double delta = sg.sw > 0.0 ? rem_euclid(ang - sg.a0, TAU) : rem_euclid(sg.a0 - ang, TAU);
        const double span = std::abs(sg.sw), aeps = eps / std::max(sg.r, 1e-12);
        if (delta > span + aeps) {
            if (TAU - delta <= aeps)
                delta = 0.0;
            else
                return false;
        }
        t_out = std::clamp(delta / span, 0.0, 1.0);
        return sg.eval(t_out).dist(p) <= eps;
    };

    const auto raw_hits = [](const Seg2& s1, const Seg2& s2, std::vector<Vec2>& pts) {
        pts.push_back(s1.a); pts.push_back(s1.b); pts.push_back(s2.a); pts.push_back(s2.b);
        if (!s1.arc && !s2.arc) {
            const Vec2 d1 = s1.b - s1.a, d2 = s2.b - s2.a;
            const double den = d1.cross(d2);
            if (std::abs(den) > 1e-13 * d1.norm() * d2.norm())
                pts.push_back(s1.a + d1 * ((s2.a - s1.a).cross(d2) / den));
            return;
        }
        if (!s1.arc || !s2.arc) {
            const Seg2 &ln = !s1.arc ? s1 : s2, &cr = !s1.arc ? s2 : s1;
            const Vec2 dv = ln.b - ln.a;
            const double L = dv.norm();
            if (L <= 1e-15)
                return;
            const Vec2 dir = dv * (1.0 / L);
            const Vec2 foot = ln.a + dir * (cr.c - ln.a).dot(dir);
            const double h2 = (foot - cr.c).dot(foot - cr.c);
            if (h2 <= cr.r * cr.r + 1e-8 * (1.0 + cr.r)) {
                const double s_off = std::sqrt(std::max(0.0, cr.r * cr.r - h2));
                pts.push_back(foot - dir * s_off);
                pts.push_back(foot + dir * s_off);
            }
            return;
        }
        const Vec2 dc = s2.c - s1.c;
        const double dist = dc.norm();
        if (dist > 1e-12 && dist <= s1.r + s2.r + 1e-8 && dist + std::min(s1.r, s2.r) >= std::max(s1.r, s2.r) - 1e-8) {
            const double x = (dist * dist + s1.r * s1.r - s2.r * s2.r) / (2.0 * dist);
            const double h = std::sqrt(std::max(0.0, s1.r * s1.r - x * x));
            const Vec2 ex = dc * (1.0 / dist), ey{-ex.y, ex.x};
            pts.push_back(s1.c + ex * x + ey * h);
            pts.push_back(s1.c + ex * x - ey * h);
        }
    };

    double zlo = 1e300, zhi = -1e300;
    for (const Seg2& sg : full) {
        zlo = std::min({zlo, sg.a.y, sg.b.y, sg.arc ? sg.c.y - sg.r : sg.a.y});
        zhi = std::max({zhi, sg.a.y, sg.b.y, sg.arc ? sg.c.y + sg.r : sg.a.y});
    }
    const Seg2 axis_line{false, {0.0, zhi + 2.0 * d + 10.0}, {0.0, zlo - 2.0 * d - 10.0}, {}, 0.0, 0.0, 0.0};

    std::vector<std::vector<double>> splits(cands.size(), {0.0, 1.0});
    const double hit_eps = std::max(5.0 * tolerance, 1e-7 * (1.0 + d));
    std::vector<double> axis_zs = {zlo - 2.0 * d - 1.0, zhi + 2.0 * d + 1.0};
    for (size_t i = 0; i < cands.size(); ++i) {
        std::vector<Vec2> ax_pts;
        raw_hits(cands[i], axis_line, ax_pts);
        for (Vec2 p : ax_pts) {
            double ti = 0.0;
            if (std::abs(p.x) <= hit_eps && param_on(cands[i], p, hit_eps, ti)) {
                splits[i].push_back(ti);
                axis_zs.push_back(p.y);
            }
        }
        for (size_t j = i + 1; j < cands.size(); ++j) {
            std::vector<Vec2> pts;
            raw_hits(cands[i], cands[j], pts);
            for (Vec2 p : pts) {
                double ti = 0.0, tj = 0.0;
                if (param_on(cands[i], p, hit_eps, ti) && param_on(cands[j], p, hit_eps, tj)) {
                    splits[i].push_back(ti);
                    splits[j].push_back(tj);
                }
            }
        }
    }

    std::vector<Seg2> kept;
    for (size_t i = 0; i < cands.size(); ++i) {
        auto& ts = splits[i];
        std::sort(ts.begin(), ts.end());
        for (size_t k = 0; k + 1 < ts.size(); ++k) {
            if (ts[k + 1] - ts[k] <= 1e-9)
                continue;
            Seg2 sub = cands[i].sub(ts[k], ts[k + 1]);
            if (sub.len() <= 2.0 * tolerance)
                continue;
            const Vec2 mid = sub.eval(0.5);
            if (mid.x <= 5.0 * tolerance)
                continue;
            const double df = dist_full(mid);
            if (df < d - 5.0 * hit_eps)
                continue;
            const bool in_orig = inside_full(mid);
            if (by > 0.0 ? in_orig : !in_orig)
                continue;
            if (std::abs(sub.a.x) <= 5.0 * tolerance) { sub.a.x = 0.0; axis_zs.push_back(sub.a.y); }
            if (std::abs(sub.b.x) <= 5.0 * tolerance) { sub.b.x = 0.0; axis_zs.push_back(sub.b.y); }
            const bool dup = std::any_of(kept.begin(), kept.end(), [&](const Seg2& o) {
                return o.a.dist(sub.a) <= 10.0 * tolerance && o.b.dist(sub.b) <= 10.0 * tolerance && o.eval(0.5).dist(mid) <= 10.0 * tolerance;
            });
            if (!dup)
                kept.push_back(sub);
        }
    }

    std::sort(axis_zs.begin(), axis_zs.end(), std::greater<double>());
    std::vector<double> uzs;
    for (double z : axis_zs)
        if (uzs.empty() || uzs.back() - z > 5.0 * tolerance)
            uzs.push_back(z);
    for (size_t k = 0; k + 1 < uzs.size(); ++k) {
        const Vec2 mid{0.0, 0.5 * (uzs[k] + uzs[k + 1])};
        const double df = dist_full(mid);
        const bool in_orig = df > 5.0 * tolerance ? inside_full(mid) : true;
        const bool in_off = by > 0.0 ? (in_orig || df < d - 5.0 * tolerance) : (df > d + 5.0 * tolerance && inside_full(mid));
        if (in_off)
            kept.push_back({false, {0.0, uzs[k]}, {0.0, uzs[k + 1]}, {}, 0.0, 0.0, 0.0});
    }

    require(!kept.empty(), "Turned solid offset eroded completely");
    std::vector<bool> used(kept.size(), false);
    std::vector<BRep> parts;
    const double join_tol = std::max(20.0 * tolerance, 5.0 * hit_eps);
    for (size_t start = 0; start < kept.size(); ++start) {
        if (used[start])
            continue;
        std::vector<Seg2> cyc = {kept[start]};
        used[start] = true;
        while (cyc.back().b.dist(cyc.front().a) > join_tol) {
            size_t best = kept.size();
            double best_d = join_tol;
            for (size_t j = 0; j < kept.size(); ++j)
                if (!used[j] && cyc.back().b.dist(kept[j].a) <= best_d) {
                    best_d = cyc.back().b.dist(kept[j].a);
                    best = j;
                }
            require(best < kept.size(), "Turned offset meridian loop did not close");
            used[best] = true;
            cyc.push_back(kept[best]);
        }
        // Snap exact vertex chain endpoints and convert to 3D curves:
        for (size_t k = 0; k < cyc.size(); ++k) {
            Vec2 shared = (cyc[k].b + cyc[(k + 1) % cyc.size()].a) * 0.5;
            if (std::abs(shared.x) <= 10.0 * tolerance)
                shared.x = 0.0;
            cyc[k].b = shared;
            cyc[(k + 1) % cyc.size()].a = shared;
        }
        // Check non-pinched on axis (at most 1 contiguous axis stretch or no isolated touch point on axis):
        int axis_touches = 0;
        for (size_t k = 0; k < cyc.size(); ++k) {
            const bool cur_ax = cyc[k].a.x == 0.0 && cyc[k].b.x == 0.0 && !cyc[k].arc;
            const bool next_ax = cyc[(k + 1) % cyc.size()].a.x == 0.0 && cyc[(k + 1) % cyc.size()].b.x == 0.0 && !cyc[(k + 1) % cyc.size()].arc;
            if (cyc[k].b.x == 0.0 && !cur_ax && !next_ax)
                axis_touches++;
        }
        require(axis_touches == 0, "Horn-torus axis pinch requires general path");
        std::vector<Curve> loop3;
        for (const Seg2& sg : cyc) {
            if (!sg.arc)
                loop3.push_back(Curve::line(to3d(sg.a), to3d(sg.b)));
            else
                loop3.push_back(brep_sweep::arc(to3d(sg.a), to3d(sg.eval(0.5)), to3d(sg.b)));
        }
        BRep rev = brep_sweep::revolve(brep_sweep::face(loop3, {}, tolerance), ax_o, ax_z, TAU, tolerance);
        require(rev.is_solid(), "Revolved turned offset component is not solid");
        parts.push_back(std::move(rev));
    }
    return union_all(std::move(parts));
}

BRep grown_polytope_or_drilled(const BRep& s, double d, double tolerance) {
    require(d > 10.0 * tolerance && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1, "Not single-shell solid");
    std::vector<int> block;
    std::set<int> blind_floors;
    struct HoleEnd { int cap = -1, rim = -1; Point centre; double height = 0.0; Vector up; bool blind_floor = false; };
    struct Hole { int wall = -1; Surface cyl; HoleEnd ends[2]; bool blind = false; };
    std::vector<Hole> holes;
    std::map<int, std::pair<Point, Vector>> planes;
    for (int f = 0; f < s.face_count(); ++f) {
        const Surface sf = recognized_face_surface(s, f);
        if (sf.kind() == Surface::Kind::Plane) {
            Point p_in;
            Vector n_out;
            require(face_interior_sample(s, f, p_in, n_out), "Plane face has no sample");
            planes[f] = {p_in, n_out};
            if (s.m_faces[f].wires.size() == 1 && s.m_wires[s.m_faces[f].wires[0].index].edges.size() == 1) {
                const int only_e = s.m_wires[s.m_faces[f].wires[0].index].edges[0].index;
                if (!s.m_edges[only_e].degenerated && recognized_edge_curve(s, only_e).kind() == Curve::Kind::Circle) {
                    blind_floors.insert(f);
                    continue;
                }
            }
            block.push_back(f);
        } else if (sf.kind() == Surface::Kind::Cylinder) {
            holes.push_back({f, sf, {}, false});
        } else {
            throw std::runtime_error("Face is neither plane nor cylinder");
        }
    }
    require(block.size() >= 4, "Too few planar faces");

    std::set<int> rim_edges, seam_edges;
    for (Hole& h : holes) {
        Point cp;
        Vector n_wall;
        require(face_interior_sample(s, h.wall, cp, n_wall), "Hole wall has no sample");
        const Vector zh = h.cyl.z().normalized();
        const Vector rad = (cp - h.cyl.origin()) - zh * (cp - h.cyl.origin()).dot(zh);
        require(n_wall.dot(rad) < 0.0, "Cylinder is not an inward bore");
        std::vector<int> rims, seams;
        for (const BRepRef& w : s.m_faces[h.wall].wires)
            for (const BRepRef& u : s.m_wires[w.index].edges) {
                const int e = u.index;
                require(!s.m_edges[e].degenerated, "Degenerate edge on hole wall");
                const Curve c = recognized_edge_curve(s, e);
                if (c.kind() == Curve::Kind::Circle) {
                    if (std::find(rims.begin(), rims.end(), e) == rims.end())
                        rims.push_back(e);
                } else if (c.kind() == Curve::Kind::Line) {
                    seams.push_back(e);
                } else {
                    throw std::runtime_error("Unexpected curve on hole wall");
                }
            }
        require(rims.size() == 2 && seams.size() == 2 && seams[0] == seams[1], "Hole wall must have 2 circle rims and 1 seam");
        seam_edges.insert(seams[0]);
        for (int k = 0; k < 2; ++k) {
            const int re = rims[k];
            rim_edges.insert(re);
            require(s.m_edges[re].start_vertex == s.m_edges[re].end_vertex, "Open hole rim");
            const std::vector<BRepRef> ef = s.edge_faces(re);
            require(ef.size() == 2, "Non-manifold hole rim");
            const int cap = ef[0].index == h.wall ? ef[1].index : ef[0].index;
            require(planes.count(cap) > 0, "Hole does not open in a planar cap");
            const auto [p_cap, n_cap] = planes[cap];
            require(n_cap.cross(zh).magnitude() <= 1e-6, "Hole cap not square to axis");
            const double hgt = (p_cap - h.cyl.origin()).dot(n_cap) / zh.dot(n_cap);
            const Point ctr = h.cyl.origin() + zh * hgt;
            const Curve rc = recognized_edge_curve(s, re);
            require(rc.origin().distance(ctr) <= 10.0 * tolerance && std::abs(rc.radius() - h.cyl.radius()) <= 10.0 * tolerance,
                "Hole rim misaligned with bore");
            h.ends[k] = {cap, re, ctr, hgt, n_cap.dot(zh) > 0.0 ? zh : zh * -1.0, blind_floors.count(cap) > 0};
        }
        if (h.ends[0].blind_floor || (!h.ends[1].blind_floor && h.ends[0].up.dot(zh) < 0.0))
            std::swap(h.ends[0], h.ends[1]);
        if (h.ends[1].blind_floor) {
            require(!h.ends[0].blind_floor && h.ends[0].up.dot(h.ends[1].up) > 0.0, "Invalid blind bore");
            h.blind = true;
            const double depth = (h.ends[0].centre - h.ends[1].centre).dot(h.ends[0].up);
            require(depth > 10.0 * tolerance, "Zero-depth blind bore");
        } else {
            require(std::abs(h.cyl.radius() - d) > 10.0 * tolerance, "Hole closes right at distance");
            require(h.ends[0].up.dot(zh) > 0.0 && h.ends[1].up.dot(zh) < 0.0 && h.ends[0].height - h.ends[1].height > 10.0 * tolerance,
                "Hole does not run between opposite caps");
        }
    }
    require(int(blind_floors.size()) == int(std::count_if(holes.begin(), holes.end(), [](const Hole& h) { return h.blind; })),
        "Unmatched blind floor");

    // Extract outer planar polyhedron edges and loops:
    std::map<int, std::pair<int, int>> sides; // edge -> (fa forward, fb reversed)
    std::map<int, std::vector<std::pair<int, bool>>> face_outer; // face -> [(edge, forward_on_face)]
    std::map<int, std::vector<int>> corner_faces;
    for (int f : block) {
        int line_wires = 0;
        for (const BRepRef& w : s.m_faces[f].wires) {
            const auto& raw_wes = s.m_wires[w.index].edges;
            if (raw_wes.size() == 1 && rim_edges.count(raw_wes[0].index))
                continue;
            line_wires++;
            require(line_wires == 1 && raw_wes.size() >= 3, "Planar face has non- rim inner loop");
            const bool rev_loop = brep_compose(s.face_orientation(f), w.orientation) == R;
            for (size_t idx = 0; idx < raw_wes.size(); ++idx) {
                const BRepRef& u = raw_wes[rev_loop ? (raw_wes.size() - 1 - idx) : idx];
                const int e = u.index;
                require(!rim_edges.count(e) && !seam_edges.count(e) && !s.m_edges[e].degenerated, "Unexpected edge in outer wire");
                const Curve c = recognized_edge_curve(s, e);
                require(c.kind() == Curve::Kind::Line, "Outer face edge is not a line");
                const bool fwd = rev_loop ? (u.orientation != F) : (u.orientation == F);
                face_outer[f].push_back({e, fwd});
                if (!sides.count(e))
                    sides[e] = {-1, -1};
                auto& sd = sides[e];
                if (fwd) {
                    require(sd.first < 0, "Edge traversed forward twice");
                    sd.first = f;
                } else {
                    require(sd.second < 0, "Edge traversed reversed twice");
                    sd.second = f;
                }
                const int v_start = fwd ? s.m_edges[e].start_vertex : s.m_edges[e].end_vertex;
                corner_faces[v_start].push_back(f);
            }
        }
        require(line_wires == 1, "Planar face has no outer polygon");
    }
    require(int(sides.size() + rim_edges.size() + seam_edges.size()) == s.edge_count(), "Unaccounted edges in solid");
    for (const auto& [v, fs] : corner_faces) {
        require(fs.size() >= 3, "Vertex with fewer than 3 block faces");
        const Point pv = s.m_vertices[v].point;
        for (const auto& [f, pl] : planes)
            if (!blind_floors.count(f))
                require((pv - pl.first).dot(pl.second) <= 10.0 * tolerance, "Block is not convex");
    }
    for (const auto& [e, sd] : sides) {
        require(sd.first >= 0 && sd.second >= 0 && sd.first != sd.second, "Non-manifold block edge");
        const Point pa = s.m_vertices[s.m_edges[e].start_vertex].point, pb = s.m_vertices[s.m_edges[e].end_vertex].point;
        const Vector dir = (pb - pa).normalized();
        require(planes[sd.first].second.cross(planes[sd.second].second).dot(dir) > 1e-6, "Non-convex block edge");
    }
    for (size_t i = 0; i < holes.size(); ++i) {
        const Hole& h = holes[i];
        for (const HoleEnd& end : h.ends) {
            if (end.blind_floor)
                continue;
            for (const auto& [e, fwd] : face_outer[end.cap]) {
                const Point pa = s.m_vertices[fwd ? s.m_edges[e].start_vertex : s.m_edges[e].end_vertex].point;
                const Point pb = s.m_vertices[fwd ? s.m_edges[e].end_vertex : s.m_edges[e].start_vertex].point;
                const Vector along = (pb - pa).normalized();
                require((end.centre - pa).dot(end.up.cross(along)) > h.cyl.radius() + 10.0 * tolerance, "Hole too close to cap outline");
            }
        }
        for (size_t j = i + 1; j < holes.size(); ++j) {
            const Vector zh = h.cyl.z().normalized(), zg = holes[j].cyl.z().normalized();
            if (zh.cross(zg).magnitude() <= 1e-6) {
                const double gap = ((holes[j].ends[0].centre - h.ends[0].centre) - zh * (holes[j].ends[0].centre - h.ends[0].centre).dot(zh)).magnitude();
                require(gap > h.cyl.radius() + holes[j].cyl.radius() + 10.0 * tolerance, "Parallel holes overlap");
            } else {
                throw std::runtime_error("Non-parallel holes fall back to general offset");
            }
        }
    }

    BRep out;
    std::map<std::pair<int, int>, std::pair<int, Point>> at;
    for (const auto& [v, fs] : corner_faces)
        for (int f : fs) {
            const Point x = s.m_vertices[v].point + planes[f].second * d;
            at[{v, f}] = {out.add_vertex(x), x};
        }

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

    std::map<std::pair<int, int>, int> moved_lines;
    for (const auto& [e, sd] : sides) {
        const int va = s.m_edges[e].start_vertex, vb = s.m_edges[e].end_vertex;
        const auto [vaa, paa] = at[{va, sd.first}];
        const auto [vba, pba] = at[{vb, sd.first}];
        moved_lines[{e, sd.first}] = add_edge_3d(Curve::line(paa, pba), 0.0, paa.distance(pba), vaa, vba);
        const auto [vbb, pbb] = at[{vb, sd.second}];
        const auto [vab, pab] = at[{va, sd.second}];
        moved_lines[{e, sd.second}] = add_edge_3d(Curve::line(pbb, pab), 0.0, pbb.distance(pab), vbb, vab);
    }

    std::map<int, std::vector<std::vector<brep_make::Use>>> cap_loops;
    for (int f : block) {
        std::vector<brep_make::Use> outer;
        for (const auto& [e, fwd] : face_outer[f]) {
            (void)fwd;
            outer.push_back({moved_lines[{e, f}], F, {}, {}, false});
        }
        cap_loops[f].push_back(std::move(outer));
    }

    struct CornerArc { int edge; BRepOrientation ori; int from_v, to_v; Point from_p, to_p; };
    std::map<int, std::vector<CornerArc>> corner_arcs;
    std::vector<BRepRef> built_faces;

    for (const auto& [e, sd] : sides) {
        const int va = s.m_edges[e].start_vertex, vb = s.m_edges[e].end_vertex;
        const Point pa = s.m_vertices[va].point, pb = s.m_vertices[vb].point;
        const double len = pa.distance(pb);
        const Vector dir = (pb - pa) * (1.0 / len);
        const Vector na = planes[sd.first].second, nb = planes[sd.second].second;
        const double turn = std::atan2(na.cross(nb).dot(dir), na.dot(nb));
        require(turn > 1e-6 && turn < PI, "Invalid convex edge turn");
        const auto [vaa, paa] = at[{va, sd.first}];
        const auto [vab, pab] = at[{va, sd.second}];
        const auto [vba, pba] = at[{vb, sd.first}];
        const auto [vbb, pbb] = at[{vb, sd.second}];
        const Vector ay = dir.cross(na);
        const int arc_a = add_edge_3d(Curve::circle(pa, na, ay, d, 0.0, turn), 0.0, turn, vaa, vab);
        const int arc_b = add_edge_3d(Curve::circle(pb, na, ay, d, 0.0, turn), 0.0, turn, vba, vbb);
        const int surf = out.add_surface(Surface::cylinder(pa, dir, na, d, {0.0, turn, 0.0, len}));
        built_faces.push_back(brep_make::face(out, surf, {{
            {arc_a, F, Point(0.0, 0.0, 0.0), Point(turn, 0.0, 0.0), true},
            {moved_lines[{e, sd.second}], R, Point(turn, 0.0, 0.0), Point(turn, len, 0.0), true},
            {arc_b, R, Point(turn, len, 0.0), Point(0.0, len, 0.0), true},
            {moved_lines[{e, sd.first}], R, Point(0.0, len, 0.0), Point(0.0, 0.0, 0.0), true}
        }}, tolerance));
        corner_arcs[va].push_back({arc_a, R, vab, vaa, pab, paa});
        corner_arcs[vb].push_back({arc_b, F, vba, vbb, pba, pbb});
    }

    for (const auto& [v, fs] : corner_faces) {
        auto arcs = corner_arcs[v];
        require(arcs.size() >= 3, "Too few corner arcs");
        std::vector<CornerArc> ordered = {arcs[0]};
        arcs.erase(arcs.begin());
        while (!arcs.empty()) {
            const int cur_to = ordered.back().to_v;
            auto it = std::find_if(arcs.begin(), arcs.end(), [&](const CornerArc& a) { return a.from_v == cur_to; });
            require(it != arcs.end(), "Corner arcs do not chain");
            ordered.push_back(*it);
            arcs.erase(it);
        }
        require(ordered.back().to_v == ordered.front().from_v, "Corner arc loop not closed");
        Vector sum_n(0, 0, 0);
        for (int f : fs)
            sum_n += planes[f].second;
        require(sum_n.magnitude() > 1e-6, "Degenerate corner normal cone");
        const Vector mid_dir = sum_n.normalized();
        const Vector ref = std::abs(mid_dir[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
        const Vector sz = (ref - mid_dir * ref.dot(mid_dir)).normalized();
        const Vector sx = mid_dir * -1.0;
        const int surf = out.add_surface(Surface::sphere(s.m_vertices[v].point, sz, sx, d));
        const Surface& sph = out.m_surfaces[surf];
        std::vector<brep_make::Use> uses;
        for (const CornerArc& ca : ordered) {
            const auto [u0, v0] = sph.closest_parameters(ca.from_p);
            const auto [u1, v1] = sph.closest_parameters(ca.to_p);
            uses.push_back({ca.edge, ca.ori, Point(u0, v0, 0.0), Point(u1, v1, 0.0), false});
        }
        built_faces.push_back(brep_make::face(out, surf, {std::move(uses)}, tolerance));
    }

    for (const Hole& h : holes) {
        const double r = h.cyl.radius();
        const Vector xh = h.cyl.x().normalized();
        if (h.blind) {
            const HoleEnd& end = h.ends[0];
            const Vector up = end.up, yh = up.cross(xh);
            const double depth = (end.centre - h.ends[1].centre).dot(up);
            const Point c_cap = end.centre + up * d;
            const int v_cap = out.add_vertex(c_cap + xh * r);
            const int e_cap = add_edge_3d(Curve::circle(c_cap, xh, yh, r, 0.0, TAU), 0.0, TAU, v_cap, v_cap);
            cap_loops[end.cap].push_back({{e_cap, R, {}, {}, false}});
            if (r > d + 10.0 * tolerance) {
                throw std::runtime_error("Narrowed blind bore falls back to general offset");
            }
            const double h_floor = d - depth;
            const double dimple_h = d > r ? std::sqrt(d * d - r * r) : 0.0;
            if (d > r + 10.0 * tolerance && h_floor > dimple_h + 10.0 * tolerance) {
                const double v_fl = PI - std::asin(std::clamp(h_floor / d, 0.0, 1.0));
                const double r_fl = r + d * std::cos(v_fl);
                require(r_fl > 10.0 * tolerance, "Blind floor radius near zero");
                const Point c_fl = end.centre + up * h_floor;
                const int v_fl_v = out.add_vertex(c_fl + xh * r_fl);
                const int e_fl = add_edge_3d(Curve::circle(c_fl, xh, yh, r_fl, 0.0, TAU), 0.0, TAU, v_fl_v, v_fl_v);
                const int e_mer = add_edge_3d(Curve::circle(end.centre + xh * r, xh, up, d, 0.5 * PI, v_fl), 0.5 * PI, v_fl, v_cap, v_fl_v);
                const int t_surf = out.add_surface(Surface::torus(end.centre, up, xh, r, d, {0.0, TAU, 0.5 * PI, v_fl}));
                built_faces.push_back(brep_make::face(out, t_surf, {{
                    {e_cap, F, Point(0.0, 0.5 * PI, 0.0), Point(TAU, 0.5 * PI, 0.0), true},
                    {e_mer, F, Point(TAU, 0.5 * PI, 0.0), Point(TAU, v_fl, 0.0), true},
                    {e_fl, R, Point(TAU, v_fl, 0.0), Point(0.0, v_fl, 0.0), true},
                    {e_mer, R, Point(0.0, v_fl, 0.0), Point(0.0, 0.5 * PI, 0.0), true}
                }}, tolerance));
                const int fl_surf = out.add_surface(Surface::plane(c_fl, up, xh));
                built_faces.push_back(brep_make::face(out, fl_surf, {{{e_fl, F, {}, {}, false}}}, tolerance));
            } else if (d > r + 10.0 * tolerance && h_floor < dimple_h - 10.0 * tolerance) {
                const double reach = std::acos(-r / d);
                const int t_surf = out.add_surface(Surface::torus(end.centre, up, xh, r, d, {0.0, TAU, 0.5 * PI, reach}));
                const int v_ap = out.add_vertex(end.centre + up * (d * std::sin(reach)));
                BRepEdge pole;
                pole.degenerated = true;
                pole.start_vertex = v_ap;
                pole.end_vertex = v_ap;
                pole.range = {0.0, TAU};
                pole.tolerance = tolerance;
                out.m_edges.push_back(pole);
                const int e_pole = int(out.m_edges.size()) - 1;
                const int e_mer = add_edge_3d(Curve::circle(end.centre + xh * r, xh, up, d, 0.5 * PI, reach), 0.5 * PI, reach, v_cap, v_ap);
                built_faces.push_back(brep_make::face(out, t_surf, {{
                    {e_cap, F, Point(0.0, 0.5 * PI, 0.0), Point(TAU, 0.5 * PI, 0.0), true},
                    {e_mer, F, Point(TAU, 0.5 * PI, 0.0), Point(TAU, reach, 0.0), true},
                    {e_pole, R, Point(TAU, reach, 0.0), Point(0.0, reach, 0.0), true},
                    {e_mer, R, Point(0.0, reach, 0.0), Point(0.0, 0.5 * PI, 0.0), true}
                }}, tolerance));
            } else {
                throw std::runtime_error("Borderline blind bore falls back to general offset");
            }
            continue;
        }
        const bool narrowed = r > d;
        int wall_rim[2] = {-1, -1}, wall_v[2] = {-1, -1};
        for (int k = 0; k < 2; ++k) {
            const HoleEnd& end = h.ends[k];
            const Vector up = end.up, yh = up.cross(xh);
            const Point c_cap = end.centre + up * d;
            const int v_cap = out.add_vertex(c_cap + xh * r);
            const int e_cap = add_edge_3d(Curve::circle(c_cap, xh, yh, r, 0.0, TAU), 0.0, TAU, v_cap, v_cap);
            cap_loops[end.cap].push_back({{e_cap, R, {}, {}, false}});
            const double reach = narrowed ? PI : std::acos(-r / d);
            const int t_surf = out.add_surface(Surface::torus(end.centre, up, xh, r, d, {0.0, TAU, 0.5 * PI, reach}));
            if (narrowed) {
                const int v_w = out.add_vertex(end.centre + xh * (r - d));
                const int e_w = add_edge_3d(Curve::circle(end.centre, xh, yh, r - d, 0.0, TAU), 0.0, TAU, v_w, v_w);
                const int e_mer = add_edge_3d(Curve::circle(end.centre + xh * r, xh, up, d, 0.5 * PI, PI), 0.5 * PI, PI, v_cap, v_w);
                built_faces.push_back(brep_make::face(out, t_surf, {{
                    {e_cap, F, Point(0.0, 0.5 * PI, 0.0), Point(TAU, 0.5 * PI, 0.0), true},
                    {e_mer, F, Point(TAU, 0.5 * PI, 0.0), Point(TAU, PI, 0.0), true},
                    {e_w, R, Point(TAU, PI, 0.0), Point(0.0, PI, 0.0), true},
                    {e_mer, R, Point(0.0, PI, 0.0), Point(0.0, 0.5 * PI, 0.0), true}
                }}, tolerance));
                wall_rim[k] = e_w;
                wall_v[k] = v_w;
            } else {
                const int v_ap = out.add_vertex(end.centre + up * (d * std::sin(reach)));
                BRepEdge pole;
                pole.degenerated = true;
                pole.start_vertex = v_ap;
                pole.end_vertex = v_ap;
                pole.range = {0.0, TAU};
                pole.tolerance = tolerance;
                out.m_edges.push_back(pole);
                const int e_pole = int(out.m_edges.size()) - 1;
                const int e_mer = add_edge_3d(Curve::circle(end.centre + xh * r, xh, up, d, 0.5 * PI, reach), 0.5 * PI, reach, v_cap, v_ap);
                built_faces.push_back(brep_make::face(out, t_surf, {{
                    {e_cap, F, Point(0.0, 0.5 * PI, 0.0), Point(TAU, 0.5 * PI, 0.0), true},
                    {e_mer, F, Point(TAU, 0.5 * PI, 0.0), Point(TAU, reach, 0.0), true},
                    {e_pole, R, Point(TAU, reach, 0.0), Point(0.0, reach, 0.0), true},
                    {e_mer, R, Point(0.0, reach, 0.0), Point(0.0, 0.5 * PI, 0.0), true}
                }}, tolerance));
            }
        }
        if (narrowed) {
            const Point c_bot = h.ends[1].centre;
            const Vector zh = h.cyl.z().normalized();
            const double H = h.ends[0].height - h.ends[1].height;
            const Point p_bot = c_bot + xh * (r - d), p_top = h.ends[0].centre + xh * (r - d);
            const int e_seam = add_edge_3d(Curve::line(p_bot, p_top), 0.0, H, wall_v[1], wall_v[0]);
            const int c_surf = out.add_surface(Surface::cylinder(c_bot, zh, xh, r - d, {0.0, TAU, 0.0, H}));
            built_faces.push_back(brep_make::face(out, c_surf, {{
                {wall_rim[0], F, Point(0.0, H, 0.0), Point(TAU, H, 0.0), true},
                {e_seam, R, Point(TAU, H, 0.0), Point(TAU, 0.0, 0.0), true},
                {wall_rim[1], F, Point(TAU, 0.0, 0.0), Point(0.0, 0.0, 0.0), true},
                {e_seam, F, Point(0.0, 0.0, 0.0), Point(0.0, H, 0.0), true}
            }}, tolerance));
        }
    }

    for (int f : block) {
        const auto [p_in, n_out] = planes[f];
        const Vector ref = std::abs(n_out[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
        const Vector px = (ref - n_out * ref.dot(n_out)).normalized();
        const int p_surf = out.add_surface(Surface::plane(p_in + n_out * d, n_out, px));
        built_faces.push_back(brep_make::face(out, p_surf, std::move(cap_loops[f]), tolerance));
    }

    brep_make::solid(out, built_faces, "Grown convex or drilled polyhedron");
    return out;
}

BRep grown_polygonal_prism(const BRep& s, double d, double tolerance) {
    require(d > 10.0 * tolerance && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1 && s.face_count() >= 5,
        "Not a polygonal prism");
    std::vector<std::pair<Point, Vector>> samples(s.face_count());
    for (int f = 0; f < s.face_count(); ++f) {
        require(recognized_face_surface(s, f).kind() == Surface::Kind::Plane, "Non-planar prism face");
        require(face_interior_sample(s, f, samples[f].first, samples[f].second), "Missing prism face sample");
    }
    int f_top = -1, f_bot = -1;
    Vector up(0, 0, 0);
    for (int f = 0; f < s.face_count() && f_top < 0; ++f)
        for (int g = f + 1; g < s.face_count(); ++g)
            if (samples[f].second.dot(samples[g].second) <= -1.0 + 1e-6) {
                bool ok = true;
                for (int w = 0; w < s.face_count(); ++w)
                    if (w != f && w != g && std::abs(samples[w].second.dot(samples[f].second)) > 1e-6)
                        ok = false;
                if (ok) {
                    if ((samples[f].first - samples[g].first).dot(samples[f].second) > 0.0) {
                        f_top = f; f_bot = g; up = samples[f].second.normalized();
                    } else {
                        f_top = g; f_bot = f; up = samples[g].second.normalized();
                    }
                    break;
                }
            }
    require(f_top >= 0 && f_bot >= 0, "No opposite prism caps");
    const double H = (samples[f_top].first - samples[f_bot].first).dot(up);
    require(H > 10.0 * tolerance, "Zero prism height");
    std::set<int> top_e, bot_e;
    for (const BRepRef& w : s.m_faces[f_top].wires)
        for (const BRepRef& u : s.m_wires[w.index].edges)
            top_e.insert(u.index);
    for (const BRepRef& w : s.m_faces[f_bot].wires)
        for (const BRepRef& u : s.m_wires[w.index].edges)
            bot_e.insert(u.index);
    for (int e = 0; e < s.edge_count(); ++e) {
        require(!s.m_edges[e].degenerated, "Degenerate prism edge");
        const Curve cv = recognized_edge_curve(s, e);
        require(cv.kind() == Curve::Kind::Line, "Non-linear prism edge");
        if (!top_e.count(e) && !bot_e.count(e)) {
            const auto [t0, t1] = cv.domain();
            require((cv.point_at(t1) - cv.point_at(t0)).normalized().cross(up).magnitude() <= 1e-6, "Tilted vertical edge");
        }
    }
    // Verify via brep_tweak::move that moving walls outward by d causes no self-intersection or wall collision:
    std::map<int, double> dists;
    for (int f = 0; f < s.face_count(); ++f)
        dists[f] = d;
    const BRep moved_sharp = brep_tweak::move(s, dists, tolerance);
    require(moved_sharp.face_count() == s.face_count() && moved_sharp.edge_count() == s.edge_count(), "Prism topology changed under move");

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

    std::vector<BRepRef> built_faces;
    std::vector<std::vector<brep_make::Use>> top_cap_loops, bot_cap_loops;
    for (const BRepRef& w : s.m_faces[f_top].wires) {
        const auto& raw_wes = s.m_wires[w.index].edges;
        const size_t m = raw_wes.size();
        require(m >= 3, "Prism loop has fewer than 3 edges");
        const bool rev_loop = brep_compose(s.face_orientation(f_top), w.orientation) == R;
        std::vector<Point> pt_top(m), pt_bot(m);
        for (size_t k = 0; k < m; ++k) {
            const BRepRef& u = raw_wes[rev_loop ? (m - 1 - k) : k];
            const int e = u.index;
            const bool fwd = rev_loop ? (u.orientation != F) : (u.orientation == F);
            const int vs = fwd ? s.m_edges[e].start_vertex : s.m_edges[e].end_vertex;
            pt_top[k] = s.m_vertices[vs].point;
            pt_bot[k] = pt_top[k] - up * H;
        }
        std::vector<Vector> tk(m), nk(m);
        std::vector<double> lenk(m), turnk(m);
        for (size_t k = 0; k < m; ++k) {
            const Vector dv = pt_top[(k + 1) % m] - pt_top[k];
            lenk[k] = dv.magnitude();
            require(lenk[k] > 10.0 * tolerance, "Zero-length prism top edge");
            tk[k] = dv * (1.0 / lenk[k]);
            nk[k] = tk[k].cross(up).normalized();
        }
        std::vector<int> c_top(m), c_bot(m), w_top_in(m), w_top_out(m), w_bot_in(m), w_bot_out(m);
        std::vector<Point> pw_top_in(m), pw_top_out(m), pw_bot_in(m), pw_bot_out(m);
        std::vector<int> e_vert_in(m), e_vert_out(m), q_top_in(m), q_top_out(m), q_bot_in(m), q_bot_out(m);
        std::vector<bool> is_convex(m, false);
        for (size_t k = 0; k < m; ++k) {
            const size_t prev = (k + m - 1) % m;
            turnk[k] = std::atan2(nk[prev].cross(nk[k]).dot(up), nk[prev].dot(nk[k]));
            require(std::abs(turnk[k]) > 1e-5 && std::abs(std::abs(turnk[k]) - PI) > 1e-5, "Collinear or cusp prism corner");
            c_top[k] = out.add_vertex(pt_top[k] + up * d);
            c_bot[k] = out.add_vertex(pt_bot[k] - up * d);
            if (turnk[k] > 0.0) {
                is_convex[k] = true;
                pw_top_in[k] = pt_top[k] + nk[prev] * d;
                pw_top_out[k] = pt_top[k] + nk[k] * d;
                pw_bot_in[k] = pt_bot[k] + nk[prev] * d;
                pw_bot_out[k] = pt_bot[k] + nk[k] * d;
                w_top_in[k] = out.add_vertex(pw_top_in[k]);
                w_top_out[k] = out.add_vertex(pw_top_out[k]);
                w_bot_in[k] = out.add_vertex(pw_bot_in[k]);
                w_bot_out[k] = out.add_vertex(pw_bot_out[k]);
                e_vert_in[k] = add_edge_3d(Curve::line(pw_bot_in[k], pw_top_in[k]), 0.0, H, w_bot_in[k], w_top_in[k]);
                e_vert_out[k] = add_edge_3d(Curve::line(pw_bot_out[k], pw_top_out[k]), 0.0, H, w_bot_out[k], w_top_out[k]);
                const int arc_vt = add_edge_3d(Curve::circle(pt_top[k], nk[prev], up.cross(nk[prev]), d, 0.0, turnk[k]), 0.0, turnk[k], w_top_in[k], w_top_out[k]);
                const int arc_vb = add_edge_3d(Curve::circle(pt_bot[k], nk[prev], up.cross(nk[prev]), d, 0.0, turnk[k]), 0.0, turnk[k], w_bot_in[k], w_bot_out[k]);
                const int vc_surf = out.add_surface(Surface::cylinder(pt_bot[k], up, nk[prev], d, {0.0, turnk[k], 0.0, H}));
                built_faces.push_back(brep_make::face(out, vc_surf, {{
                    {arc_vb, F, Point(0.0, 0.0, 0.0), Point(turnk[k], 0.0, 0.0), true},
                    {e_vert_out[k], F, Point(turnk[k], 0.0, 0.0), Point(turnk[k], H, 0.0), true},
                    {arc_vt, R, Point(turnk[k], H, 0.0), Point(0.0, H, 0.0), true},
                    {e_vert_in[k], R, Point(0.0, H, 0.0), Point(0.0, 0.0, 0.0), true}
                }}, tolerance));
                q_top_in[k] = add_edge_3d(Curve::circle(pt_top[k], up, nk[prev], d, 0.0, 0.5 * PI), 0.0, 0.5 * PI, c_top[k], w_top_in[k]);
                q_top_out[k] = add_edge_3d(Curve::circle(pt_top[k], up, nk[k], d, 0.0, 0.5 * PI), 0.0, 0.5 * PI, c_top[k], w_top_out[k]);
                q_bot_in[k] = add_edge_3d(Curve::circle(pt_bot[k], up * -1.0, nk[prev], d, 0.0, 0.5 * PI), 0.0, 0.5 * PI, c_bot[k], w_bot_in[k]);
                q_bot_out[k] = add_edge_3d(Curve::circle(pt_bot[k], up * -1.0, nk[k], d, 0.0, 0.5 * PI), 0.0, 0.5 * PI, c_bot[k], w_bot_out[k]);
                // Top corner sphere patch:
                {
                    const Vector mid_t = (up + nk[prev] + nk[k]).normalized();
                    const Vector ref_t = std::abs(mid_t[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
                    const Vector sz_t = (ref_t - mid_t * ref_t.dot(mid_t)).normalized();
                    const int sp_t = out.add_surface(Surface::sphere(pt_top[k], sz_t, mid_t * -1.0, d));
                    const Surface& srf = out.m_surfaces[sp_t];
                    const auto [uc, vc] = srf.closest_parameters(pt_top[k] + up * d);
                    const auto [ui, vi] = srf.closest_parameters(pw_top_in[k]);
                    const auto [uo, vo] = srf.closest_parameters(pw_top_out[k]);
                    built_faces.push_back(brep_make::face(out, sp_t, {{
                        {q_top_in[k], F, Point(uc, vc, 0.0), Point(ui, vi, 0.0), false},
                        {arc_vt, F, Point(ui, vi, 0.0), Point(uo, vo, 0.0), false},
                        {q_top_out[k], R, Point(uo, vo, 0.0), Point(uc, vc, 0.0), false}
                    }}, tolerance));
                }
                // Bottom corner sphere patch:
                {
                    const Vector mid_b = (up * -1.0 + nk[prev] + nk[k]).normalized();
                    const Vector ref_b = std::abs(mid_b[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
                    const Vector sz_b = (ref_b - mid_b * ref_b.dot(mid_b)).normalized();
                    const int sp_b = out.add_surface(Surface::sphere(pt_bot[k], sz_b, mid_b * -1.0, d));
                    const Surface& srf = out.m_surfaces[sp_b];
                    const auto [uc, vc] = srf.closest_parameters(pt_bot[k] - up * d);
                    const auto [ui, vi] = srf.closest_parameters(pw_bot_in[k]);
                    const auto [uo, vo] = srf.closest_parameters(pw_bot_out[k]);
                    built_faces.push_back(brep_make::face(out, sp_b, {{
                        {q_bot_out[k], F, Point(uc, vc, 0.0), Point(uo, vo, 0.0), false},
                        {arc_vb, R, Point(uo, vo, 0.0), Point(ui, vi, 0.0), false},
                        {q_bot_in[k], R, Point(ui, vi, 0.0), Point(uc, vc, 0.0), false}
                    }}, tolerance));
                }
            } else {
                const double denom = 1.0 + nk[prev].dot(nk[k]);
                require(denom > 1e-6, "Hairpin reflex corner");
                const Vector delta = (nk[prev] + nk[k]) * (d / denom);
                pw_top_in[k] = pw_top_out[k] = pt_top[k] + delta;
                pw_bot_in[k] = pw_bot_out[k] = pt_bot[k] + delta;
                w_top_in[k] = w_top_out[k] = out.add_vertex(pw_top_in[k]);
                w_bot_in[k] = w_bot_out[k] = out.add_vertex(pw_bot_in[k]);
                e_vert_in[k] = e_vert_out[k] = add_edge_3d(Curve::line(pw_bot_in[k], pw_top_in[k]), 0.0, H, w_bot_in[k], w_top_in[k]);
                const double r_maj = delta.magnitude();
                const Vector dx = delta * (1.0 / r_maj);
                q_top_in[k] = q_top_out[k] = add_edge_3d(Curve::ellipse(pt_top[k], dx, up * -1.0, r_maj, d, -0.5 * PI, 0.0), -0.5 * PI, 0.0, c_top[k], w_top_in[k]);
                q_bot_in[k] = q_bot_out[k] = add_edge_3d(Curve::ellipse(pt_bot[k], dx, up, r_maj, d, -0.5 * PI, 0.0), -0.5 * PI, 0.0, c_bot[k], w_bot_in[k]);
            }
        }

        std::vector<brep_make::Use> t_loop, b_loop(m);
        for (size_t k = 0; k < m; ++k) {
            const size_t next = (k + 1) % m;
            const Point ct0 = pt_top[k] + up * d, ct1 = pt_top[next] + up * d;
            const Point cb0 = pt_bot[k] - up * d, cb1 = pt_bot[next] - up * d;
            const int e_cap_t = add_edge_3d(Curve::line(ct0, ct1), 0.0, lenk[k], c_top[k], c_top[next]);
            const int e_cap_b = add_edge_3d(Curve::line(cb0, cb1), 0.0, lenk[k], c_bot[k], c_bot[next]);
            t_loop.push_back({e_cap_t, F, {}, {}, false});
            b_loop[m - 1 - k] = {e_cap_b, R, {}, {}, false};

            const double w_len = pw_top_out[k].distance(pw_top_in[next]);
            require(w_len > 10.0 * tolerance && (pw_top_in[next] - pw_top_out[k]).dot(tk[k]) > 0.0, "Shifted wall reversed");
            const int e_wt = add_edge_3d(Curve::line(pw_top_out[k], pw_top_in[next]), 0.0, w_len, w_top_out[k], w_top_in[next]);
            const int e_wb = add_edge_3d(Curve::line(pw_bot_out[k], pw_bot_in[next]), 0.0, w_len, w_bot_out[k], w_bot_in[next]);

            const int w_surf = out.add_surface(Surface::plane(pw_bot_out[k], nk[k], tk[k]));
            built_faces.push_back(brep_make::face(out, w_surf, {{
                {e_wb, F, {}, {}, false},
                {e_vert_in[next], F, {}, {}, false},
                {e_wt, R, {}, {}, false},
                {e_vert_out[k], R, {}, {}, false}
            }}, tolerance));

            const double v_s = (pw_top_out[k] - pt_top[k]).dot(tk[k]);
            const double v_e = lenk[k] + (pw_top_in[next] - pt_top[next]).dot(tk[k]);
            const double vlo = std::min(0.0, v_s), vhi = std::max(lenk[k], v_e);
            const int tc_surf = out.add_surface(Surface::cylinder(pt_top[k], tk[k], up, d, {0.0, 0.5 * PI, vlo, vhi}));
            built_faces.push_back(brep_make::face(out, tc_surf, {{
                {q_top_out[k], F, Point(0.0, 0.0, 0.0), Point(0.5 * PI, v_s, 0.0), is_convex[k]},
                {e_wt, F, Point(0.5 * PI, v_s, 0.0), Point(0.5 * PI, v_e, 0.0), true},
                {q_top_in[next], R, Point(0.5 * PI, v_e, 0.0), Point(0.0, lenk[k], 0.0), is_convex[next]},
                {e_cap_t, R, Point(0.0, lenk[k], 0.0), Point(0.0, 0.0, 0.0), true}
            }}, tolerance));

            const int bc_surf = out.add_surface(Surface::cylinder(pt_bot[k], tk[k], nk[k], d, {0.0, 0.5 * PI, vlo, vhi}));
            built_faces.push_back(brep_make::face(out, bc_surf, {{
                {q_bot_out[k], R, Point(0.0, v_s, 0.0), Point(0.5 * PI, 0.0, 0.0), is_convex[k]},
                {e_cap_b, F, Point(0.5 * PI, 0.0, 0.0), Point(0.5 * PI, lenk[k], 0.0), true},
                {q_bot_in[next], F, Point(0.5 * PI, lenk[k], 0.0), Point(0.0, v_e, 0.0), is_convex[next]},
                {e_wb, R, Point(0.0, v_e, 0.0), Point(0.0, v_s, 0.0), true}
            }}, tolerance));
        }
        top_cap_loops.push_back(std::move(t_loop));
        bot_cap_loops.push_back(std::move(b_loop));
    }
    const Vector ref_u = std::abs(up[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
    const Vector px_u = (ref_u - up * ref_u.dot(up)).normalized();
    built_faces.push_back(brep_make::face(out, out.add_surface(Surface::plane(samples[f_top].first + up * d, up, px_u)), std::move(top_cap_loops), tolerance));
    built_faces.push_back(brep_make::face(out, out.add_surface(Surface::plane(samples[f_bot].first - up * d, up * -1.0, px_u)), std::move(bot_cap_loops), tolerance));
    brep_make::solid(out, built_faces, "Grown polygonal prism");
    return out;
}

BRep moved_and_rounded(const BRep& s, const std::set<int>& open, double by, bool round_edges, double tolerance) {
    if (open.empty() && round_edges) {
        if (s.face_count() == 1) {
            try { return closed_revolution_solid_offset(s, by, tolerance); } catch (const std::exception&) {}
        }
        if (by > 0.0) {
            try { return grown_polytope_or_drilled(s, by, tolerance); } catch (const std::exception&) {}
            try { return grown_polygonal_prism(s, by, tolerance); } catch (const std::exception&) {}
            try { return convex_turned_grown(s, by, tolerance); } catch (const std::exception&) {}
            if (s.face_count() == 3) {
                try { return oblique_cylinder_grown_direct(s, by, tolerance); } catch (const std::exception&) {}
                try { return extruded_prism_grown(s, by, tolerance); } catch (const std::exception&) {}
            }
        } else if (s.face_count() == 3) {
            try { return extruded_prism_shrunk(s, -by, tolerance); } catch (const std::exception&) {}
        }
        try { return coaxial_turned_offset(s, by, tolerance); } catch (const std::exception&) {}
    }
    for (int f = 0; f < s.face_count(); ++f) {
        if (open.count(f))
            continue;
        const bool apex_turn = by > 0.0 ? cone_convex_apex(s, f) : cone_concave_apex(s, f);
        if (!apex_turn)
            continue;
        for (const BRepRef& w : s.m_faces[f].wires)
            for (const BRepRef& u : s.m_wires[w.index].edges)
                require(!s.m_edges[u.index].degenerated, "Cone apex requires Minkowski ball");
    }
    std::vector<int> convex, concave;
    classify_edges(s, convex, concave);
    const std::vector<int>& turned = by > 0.0 ? convex : concave;
    std::vector<int> to_round;
    if (round_edges) {
        for (int e : turned) {
            const std::vector<BRepRef> ef = s.edge_faces(e);
            if (ef.size() != 2)
                continue;
            const bool o0 = open.count(ef[0].index) > 0, o1 = open.count(ef[1].index) > 0;
            if (!o0 && !o1)
                to_round.push_back(e);
            else if (o0 != o1 && by < 0.0)
                throw std::runtime_error("Concave edge beside opening cannot be rounded by face move");
        }
    }
    std::map<int, double> dists;
    for (int f = 0; f < s.face_count(); ++f)
        if (!open.count(f))
            dists[f] = by;
    BRep moved = brep_tweak::move(s, dists, tolerance);
    if (!round_edges || to_round.empty())
        return moved;
    static thread_local bool in_fillet_round = false;
    require(!in_fillet_round, "Nested moved_and_rounded fillet fallback");
    struct FilletRoundGuard {
        FilletRoundGuard() { in_fillet_round = true; }
        ~FilletRoundGuard() { in_fillet_round = false; }
    } fillet_round_guard;
    std::vector<brep_fillet::Edge> fillets;
    for (int e : to_round)
        fillets.push_back({e, std::abs(by)});
    try {
        return brep_fillet::fillet(moved, fillets, tolerance);
    } catch (const std::exception&) {
        if (!(by > 0.0 && open.empty()))
            throw;
        // Fallback for closed convex Plane-Cylinder oblique ellipse edges past ellipse curvature radius:
        // parameterize the canal wedge directly along the unmoved cylinder-plane intersection spine.
        std::vector<brep_fillet::Edge> regular;
        std::vector<BRep> canal_wedges;
        for (int e : to_round) {
            const BRepEdge& edge = s.m_edges[e];
            const std::vector<BRepRef> ef = s.edge_faces(e);
            if (edge.start_vertex == edge.end_vertex && ef.size() == 2) {
                const Surface sf0 = recognized_face_surface(s, ef[0].index);
                const Surface sf1 = recognized_face_surface(s, ef[1].index);
                const bool p0 = sf0.kind() == Surface::Kind::Plane && sf1.kind() == Surface::Kind::Cylinder;
                const bool p1 = sf1.kind() == Surface::Kind::Plane && sf0.kind() == Surface::Kind::Cylinder;
                if (p0 || p1) {
                    const int pf = p0 ? ef[0].index : ef[1].index, cf = p0 ? ef[1].index : ef[0].index;
                    const Surface cyl = p0 ? sf1 : sf0;
                    Point pp, cp;
                    Vector n_plane, n_cyl_in;
                    require(face_interior_sample(s, pf, pp, n_plane) && face_interior_sample(s, cf, cp, n_cyl_in), "Missing face sample");
                    const Vector axis = cyl.z().normalized();
                    const double lean = axis.dot(n_plane);
                    if (std::abs(lean) > 1e-6 && std::abs(std::abs(lean) - 1.0) > 1e-6) {
                        const Vector ex = cyl.x().normalized(), ey = axis.cross(ex).normalized();
                        const double R_cyl = cyl.radius();
                        const Point c_o = cyl.origin();
                        const Vector rad_in = (cp - c_o) - axis * (cp - c_o).dot(axis);
                        require(n_cyl_in.dot(rad_in) > 0.0, "Not an outer cylinder");
                        canal_wedges.push_back(build_canal_wedge_ring([=](double th) -> std::pair<Point, std::pair<Vector, Vector>> {
                            const Vector er = ex * std::cos(th) + ey * std::sin(th);
                            const double h = (pp - c_o - er * R_cyl).dot(n_plane) / lean;
                            return {c_o + er * R_cyl + axis * h, {n_plane, er}};
                        }, 0.0, TAU, by, tolerance));
                        continue;
                    }
                }
            }
            regular.push_back({e, by});
        }
        require(!canal_wedges.empty(), "Fillet failed with no oblique cylinder-plane edges");
        BRep res = regular.empty() ? moved : brep_fillet::fillet(moved, regular, tolerance);
        for (const BRep& w : canal_wedges)
            res = bop_op(res, w, bop::Operation::Difference);
        return res;
    }
}

BRep halfspace_box(const Point& on, const Vector& keep_dir, double reach) {
    const Vector z = keep_dir.normalized();
    const Point centre = on + z * reach;
    BRep b = BRep::create_box(2.0 * reach, 2.0 * reach, 2.0 * reach);
    if (z[2] < 1.0 - 1e-15) {
        if (z[2] < -1.0 + 1e-15)
            b.transform(Xform::rotation_x(PI));
        else
            b.transform(Xform::rotation(Vector(-z[1], z[0], 0.0).normalized(), std::acos(std::clamp(z[2], -1.0, 1.0))));
    }
    b.transform(Xform::translation(centre[0], centre[1], centre[2]));
    return b;
}

bool is_full_turn_face(const BRep& b, int face, const Vector& axis) {
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& u : b.m_wires[w.index].edges) {
            if (b.m_edges[u.index].degenerated)
                continue;
            const Curve c = recognized_edge_curve(b, u.index);
            if (c.kind() == Curve::Kind::Circle && c.is_closed() && c.z().cross(axis).magnitude() <= 1e-6)
                return true;
        }
    return false;
}

bool build_analytic_erosion_cavity(const BRep& s, const std::set<int>& open, double t, double tolerance, BRep& cavity) {
    // Valid when every concave edge of s lies on an inner full-turn cylindrical/spherical/conical void wall
    // (no non-convex planar/outer steps that infinite half-spaces would cut across).
    std::vector<int> convex, concave;
    classify_edges(s, convex, concave);
    const auto is_inner_bore_wall = [&](int f) {
        const Surface sf = recognized_face_surface(s, f);
        Point p_in;
        Vector out;
        if (!face_interior_sample(s, f, p_in, out))
            return false;
        if (sf.kind() == Surface::Kind::Cylinder && is_full_turn_face(s, f, sf.z())) {
            const Vector rad = (p_in - sf.origin()) - sf.z() * (p_in - sf.origin()).dot(sf.z());
            return out.dot(rad) < 0.0;
        }
        if (sf.kind() == Surface::Kind::Sphere && is_full_turn_face(s, f, sf.z()))
            return out.dot(p_in - sf.origin()) < 0.0;
        return false;
    };
    for (int e : concave) {
        const std::vector<BRepRef> ef = s.edge_faces(e);
        if (ef.size() != 2 || (!is_inner_bore_wall(ef[0].index) && !is_inner_bore_wall(ef[1].index)))
            return false;
    }
    for (int f = 0; f < s.face_count(); ++f) {
        if (open.count(f))
            continue;
        const Surface sf = recognized_face_surface(s, f);
        if (sf.kind() != Surface::Kind::Plane && sf.kind() != Surface::Kind::Cylinder
            && sf.kind() != Surface::Kind::Cone && sf.kind() != Surface::Kind::Sphere
            && sf.kind() != Surface::Kind::Torus)
            return false;
    }

    std::vector<Point> sample_pts;
    sample_pts.reserve(s.vertex_count() + s.face_count());
    for (const BRepVertex& v : s.m_vertices)
        sample_pts.push_back(v.point);
    for (int f = 0; f < s.face_count(); ++f) {
        Point fp;
        Vector fn;
        if (face_interior_sample(s, f, fp, fn))
            sample_pts.push_back(fp);
    }
    const double contain_eps = 100.0 * tolerance;

    const Box3 box = brep_box(s);
    const Point bmin = box.lo, bmax = box.hi;
    const Point bc = bmin + (bmax - bmin) * 0.5;
    const double diag = bmin.distance(bmax) + 4.0 * t + 10.0;
    cavity = s;
    std::vector<BRep> subtractions;

    for (int f = 0; f < s.face_count(); ++f) {
        if (open.count(f))
            continue;
        const Surface sf = recognized_face_surface(s, f);
        Point p_in;
        Vector out;
        if (!face_interior_sample(s, f, p_in, out))
            return false;
        if (sf.kind() == Surface::Kind::Plane) {
            for (const Point& q : sample_pts)
                if ((q - p_in).dot(out) > contain_eps)
                    return false;
            const Point shifted = p_in - out * t;
            cavity = bop_op(cavity, halfspace_box(shifted, out * -1.0, 2.0 * diag), bop::Operation::Intersection);
        } else if (sf.kind() == Surface::Kind::Cylinder) {
            const Vector axis = sf.z().normalized();
            const Vector rad = (p_in - sf.origin()) - axis * (p_in - sf.origin()).dot(axis);
            const bool full = is_full_turn_face(s, f, axis);
            if (out.dot(rad) > 0.0) {
                if (sf.radius() <= t + tolerance) {
                    if (full) {
                        cavity = BRep();
                        return true;
                    }
                    // Partial convex blend round of radius <= t: drops under erosion by Matheron opening identity.
                    continue;
                }
                if (!full)
                    return false;
                for (const Point& q : sample_pts)
                    if (((q - sf.origin()) - axis * (q - sf.origin()).dot(axis)).magnitude() > sf.radius() + contain_eps)
                        return false;
                const Point p0 = sf.origin() + axis * ((bc - sf.origin()).dot(axis) - diag);
                cavity = bop_op(cavity, make_cylinder_along(p0, axis, 2.0 * diag, sf.radius() - t), bop::Operation::Intersection);
            } else {
                if (!full)
                    return false;
                const Point p0 = sf.origin() + axis * ((bc - sf.origin()).dot(axis) - diag);
                subtractions.push_back(make_cylinder_along(p0, axis, 2.0 * diag, sf.radius() + t));
            }
        } else if (sf.kind() == Surface::Kind::Sphere) {
            const bool full_solid = (s.face_count() == 1);
            if (out.dot(p_in - sf.origin()) > 0.0) {
                if (sf.radius() <= t + tolerance) {
                    if (full_solid) {
                        cavity = BRep();
                        return true;
                    }
                    // Partial convex spherical tip cap of radius <= t tangent to supporting cone/planes drops.
                    continue;
                }
                for (const Point& q : sample_pts)
                    if (q.distance(sf.origin()) > sf.radius() + contain_eps)
                        return false;
                BRep sp = BRep::create_sphere(sf.radius() - t);
                sp.transform(Xform::translation(sf.origin()[0], sf.origin()[1], sf.origin()[2]));
                cavity = bop_op(cavity, sp, bop::Operation::Intersection);
            } else {
                BRep sp = BRep::create_sphere(sf.radius() + t);
                sp.transform(Xform::translation(sf.origin()[0], sf.origin()[1], sf.origin()[2]));
                subtractions.push_back(std::move(sp));
            }
        } else if (sf.kind() == Surface::Kind::Cone) {
            const Vector axis = sf.z().normalized();
            const double alpha = sf.minor(), abs_alpha = std::abs(alpha);
            if (abs_alpha < 1e-7)
                return false;
            const Point apex = sf.origin() - axis * (sf.radius() / std::tan(alpha));
            const double dz = (p_in - apex).dot(axis);
            const Vector rad = (p_in - apex) - axis * dz;
            if (!is_full_turn_face(s, f, axis) || out.dot(rad) <= 0.0)
                return false;
            const Vector open_dir = axis * (dz >= 0.0 ? 1.0 : -1.0);
            const double tan_a = std::tan(abs_alpha);
            for (const Point& q : sample_pts) {
                const double qz = (q - apex).dot(open_dir);
                const double qrho = ((q - apex) - open_dir * qz).magnitude();
                if (qz < -contain_eps || qrho > std::max(0.0, qz) * tan_a + contain_eps)
                    return false;
            }
            const Point new_apex = apex + open_dir * (t / std::sin(abs_alpha));
            const double h_cone = 2.0 * diag;
            const double r_base = h_cone * tan_a;
            const Point base_c = new_apex + open_dir * h_cone;
            BRep cone = BRep::create_cone(r_base, h_cone);
            const Vector cone_z = (new_apex - base_c).normalized();
            if (cone_z[2] < 1.0 - 1e-15) {
                if (cone_z[2] < -1.0 + 1e-15)
                    cone.transform(Xform::rotation_x(PI));
                else
                    cone.transform(Xform::rotation(Vector(-cone_z[1], cone_z[0], 0.0).normalized(), std::acos(std::clamp(cone_z[2], -1.0, 1.0))));
            }
            cone.transform(Xform::translation(base_c[0], base_c[1], base_c[2]));
            cavity = bop_op(cavity, cone, bop::Operation::Intersection);
        } else if (sf.kind() == Surface::Kind::Torus) {
            const Vector axis = sf.z().normalized();
            const Vector rad = (p_in - sf.origin()) - axis * (p_in - sf.origin()).dot(axis);
            const Point tube_c = sf.origin() + rad.normalized() * sf.radius();
            if (out.dot(p_in - tube_c) > 0.0) {
                if (sf.minor() <= t + tolerance) {
                    if (s.face_count() == 1) {
                        cavity = BRep();
                        return true;
                    }
                    // Partial convex torus fillet round of tube radius <= t drops.
                    continue;
                }
                for (const Point& q : sample_pts) {
                    const Vector qr = (q - sf.origin()) - axis * (q - sf.origin()).dot(axis);
                    if (qr.magnitude() <= 1e-12)
                        return false;
                    const Point q_ring = sf.origin() + qr.normalized() * sf.radius();
                    if (q.distance(q_ring) > sf.minor() + contain_eps)
                        return false;
                }
                BRep tr = BRep::create_torus(sf.radius(), sf.minor() - t);
                if (axis[2] < 1.0 - 1e-15) {
                    if (axis[2] < -1.0 + 1e-15)
                        tr.transform(Xform::rotation_x(PI));
                    else
                        tr.transform(Xform::rotation(Vector(-axis[1], axis[0], 0.0).normalized(), std::acos(std::clamp(axis[2], -1.0, 1.0))));
                }
                tr.transform(Xform::translation(sf.origin()[0], sf.origin()[1], sf.origin()[2]));
                cavity = bop_op(cavity, tr, bop::Operation::Intersection);
            } else {
                return false;
            }
        }
        if (cavity.face_count() == 0)
            return true;
    }
    for (const BRep& sub : subtractions) {
        if (cavity.face_count() == 0)
            break;
        cavity = bop_op(cavity, sub, bop::Operation::Difference);
    }
    return true;
}

bool square_openings(const BRep& s, const std::set<int>& open) {
    std::vector<int> convex, concave;
    classify_edges(s, convex, concave);
    const std::set<int> convex_set(convex.begin(), convex.end());
    for (int e = 0; e < s.edge_count(); ++e) {
        if (s.m_edges[e].degenerated || s.m_edges[e].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> ef = s.edge_faces(e);
        if (ef.size() != 2 || (open.count(ef[0].index) > 0) == (open.count(ef[1].index) > 0))
            continue;
        if (!convex_set.count(e))
            return false;
        const Curve c = s.edge_curve(e);
        const auto [t0, t1] = c.domain();
        const Point p = c.point_at(0.5 * (t0 + t1));
        if (face_outward_at(s, ef[0].index, p).dot(face_outward_at(s, ef[1].index, p)) > 1e-5)
            return false;
    }
    return true;
}

BRep near_inside_cavity(const BRep& s, const std::set<int>& open, double t, double tolerance) {
    std::vector<int> convex, concave;
    classify_edges(s, convex, concave);
    std::vector<int> kept_concave;
    for (int e : concave) {
        const std::vector<BRepRef> ef = s.edge_faces(e);
        if (ef.size() == 2 && (!open.count(ef[0].index) || !open.count(ef[1].index)))
            kept_concave.push_back(e);
    }
    std::vector<BRep> parts;
    for (int f = 0; f < s.face_count(); ++f)
        if (!open.count(f))
            parts.push_back(slab(s, f, -t, tolerance));
    for (int e : kept_concave)
        parts.push_back(tube(s, e, t, tolerance));
    for (int v : corner_vertices(s, kept_concave, [&](int f) { return !open.count(f) && cone_concave_apex(s, f); }))
        parts.push_back(ball_at(s.m_vertices[v].point, t));
    try {
        BRep cur = s;
        for (const BRep& p : parts) {
            if (cur.face_count() == 0)
                break;
            if (!boxes_overlap(brep_box(cur), brep_box(p)))
                continue;
            cur = bop_op(cur, p, bop::Operation::Difference);
        }
        return cur;
    } catch (const std::exception&) {
    }
    const BRep near = union_all(std::move(parts));
    return bop_op(s, near, bop::Operation::Difference);
}

std::vector<BRep> decompose_solid_shells(const BRep& source, std::vector<bool>& is_void) {
    require(source.solid_count() == 1 && !source.m_solids[0].shells.empty(), "Expected single solid");
    std::vector<BRep> bodies;
    is_void.clear();
    for (const BRepRef& sh_ref : source.m_solids[0].shells) {
        std::vector<int> face_indices;
        for (const BRepRef& fr : source.m_shells[sh_ref.index].faces)
            face_indices.push_back(fr.index);
        BRep sub = brep_sew::faces(source, face_indices);
        sub.m_solids.clear();
        sub.add_solid({{0, F}});
        const double vol = sub.volume_exact();
        const bool void_shell = (vol < 0.0);
        if (void_shell) {
            for (BRepRef& fr : sub.m_shells[0].faces)
                fr.orientation = brep_reverse(fr.orientation);
        }
        bodies.push_back(std::move(sub));
        is_void.push_back(void_shell);
    }
    return bodies;
}

BRep flipped_sheet(const BRep& sheet) {
    BRep out = sheet;
    if (out.m_shells.empty()) {
        std::vector<BRepRef> refs;
        for (int f = 0; f < out.face_count(); ++f)
            refs.push_back({f, R});
        out.add_shell(refs);
    } else {
        for (BRepShell& sh : out.m_shells)
            for (BRepRef& fr : sh.faces)
                fr.orientation = brep_reverse(fr.orientation);
    }
    return out;
}

bool plane_fixed_along_line(const BRep& sheet, int face, const Point& p0, const Point& p1, Vector& n_out) {
    const Surface sf = recognized_face_surface(sheet, face);
    n_out = face_outward_at(sheet, face, p0 + (p1 - p0) * 0.5);
    if (sf.kind() == Surface::Kind::Plane || sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone || sf.kind() == Surface::Kind::Extrusion) {
        const Vector n0 = face_outward_at(sheet, face, p0), n1 = face_outward_at(sheet, face, p1);
        return n0.cross(n1).magnitude() <= 1e-6 && n0.dot(n1) > 0.0;
    }
    return false;
}

BRep mitre_sheet_slab(const BRep& sheet, int face, BRep face_slab, const std::vector<int>& concave, double d) {
    for (int e : concave) {
        const std::vector<BRepRef> ef = sheet.edge_faces(e);
        if (ef.size() != 2)
            continue;
        const int other = ef[0].index == face ? ef[1].index : (ef[1].index == face ? ef[0].index : -1);
        if (other < 0)
            continue;
        const Curve c = recognized_edge_curve(sheet, e);
        require(c.kind() == Curve::Kind::Line, "Sheet creased to acute wedge along curved edge");
        const auto [t0, t1] = c.domain();
        const Point p0 = c.point_at(t0), p1 = c.point_at(t1);
        Vector nf, ng;
        require(plane_fixed_along_line(sheet, face, p0, p1, nf) && plane_fixed_along_line(sheet, other, p0, p1, ng),
            "Sheet acute crease normals turn along edge");
        if (nf.dot(ng) >= -1e-6)
            continue;
        const Vector sum = nf + ng;
        require(sum.magnitude() > 1e-9, "Sheet folded flat on itself");
        const Vector bis = sum.normalized();
        const Vector ldir = (p1 - p0).normalized();
        const Vector cut_normal = ldir.cross(bis).normalized();
        const Vector away_dir = cut_normal.dot(nf) > 0.0 ? cut_normal : cut_normal * -1.0;
        const double reach = 4.0 * (d / std::max(nf.dot(bis), 1e-6) + p0.distance(p1) + 1.0);
        face_slab = bop_op(face_slab, halfspace_box(p0, away_dir, reach), bop::Operation::Difference);
    }
    return face_slab;
}

BRep sheet_crease_sector(const BRep& sheet, int edge, double d, double tolerance) {
    const std::vector<BRepRef> ef = sheet.edge_faces(edge);
    require(ef.size() == 2, "Sheet crease must join two faces");
    const int f = ef[0].index, g = ef[1].index;
    const Curve c = recognized_edge_curve(sheet, edge);
    const auto [t0, t1] = c.domain();
    if (c.kind() == Curve::Kind::Line) {
        const Point p0 = c.point_at(t0), p1 = c.point_at(t1);
        Vector nf, ng;
        require(plane_fixed_along_line(sheet, f, p0, p1, nf) && plane_fixed_along_line(sheet, g, p0, p1, ng),
            "Rounded straight crease normals turn along edge");
        const Vector ldir = (p1 - p0).normalized();
        const Vector fx = nf.normalized(), fy = ldir.cross(fx).normalized();
        const double ang_g = std::atan2(ng.dot(fy), ng.dot(fx));
        const double start = ang_g >= 0.0 ? 0.0 : ang_g;
        const double sweep = std::abs(ang_g);
        const auto polar = [&](double a) { return p0 + (fx * std::cos(a) + fy * std::sin(a)) * d; };
        const std::vector<Curve> loop = {
            Curve::line(p0, polar(start)),
            brep_sweep::arc(polar(start), polar(start + 0.5 * sweep), polar(start + sweep)),
            Curve::line(polar(start + sweep), p0)
        };
        return brep_sweep::extrude(brep_sweep::face(loop, {}, tolerance), p1 - p0, tolerance);
    }
    if (c.kind() == Curve::Kind::Circle) {
        const Point o = c.origin();
        const Vector axis = c.z().normalized();
        const double r = c.radius();
        const Point p0 = c.point_at(t0);
        const Vector rad0 = ((p0 - o) - axis * (p0 - o).dot(axis)).normalized();
        const Vector nf3 = face_outward_at(sheet, f, p0), ng3 = face_outward_at(sheet, g, p0);
        const Vec2 nf{nf3.dot(rad0), nf3.dot(axis)}, ng{ng3.dot(rad0), ng3.dot(axis)};
        const double af = std::atan2(nf.y, nf.x), ag = std::atan2(ng.y, ng.x);
        double sweep = rem_euclid(ag - af + PI, TAU) - PI;
        const double start = sweep >= 0.0 ? af : af + sweep;
        sweep = std::abs(sweep);
        const auto polar = [&](double a) {
            const double rho = r + d * std::cos(a), z = d * std::sin(a);
            require(rho > tolerance, "Rounded circular crease reaches axis");
            return o + rad0 * rho + axis * z;
        };
        const Point ctr = o + rad0 * r;
        const std::vector<Curve> loop = {
            Curve::line(ctr, polar(start)),
            brep_sweep::arc(polar(start), polar(start + 0.5 * sweep), polar(start + sweep)),
            Curve::line(polar(start + sweep), ctr)
        };
        return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), o, axis, std::min(t1 - t0, TAU), tolerance);
    }
    throw std::runtime_error("Rounded sheet crease must be a line or circle");
}

BRep sheet_corner_ball_sector(const BRep& sheet, int vertex, double d) {
    const Point p = sheet.m_vertices[vertex].point;
    std::vector<Vector> normals;
    for (int f = 0; f < sheet.face_count(); ++f) {
        bool touches = false;
        for (const BRepRef& w : sheet.m_faces[f].wires)
            for (const BRepRef& u : sheet.m_wires[w.index].edges)
                if (sheet.m_edges[u.index].start_vertex == vertex || sheet.m_edges[u.index].end_vertex == vertex)
                    touches = true;
        if (!touches)
            continue;
        const Vector n = face_outward_at(sheet, f, p);
        bool dup = false;
        for (const Vector& m : normals)
            if (m.cross(n).magnitude() <= 1e-6 && m.dot(n) > 0.0)
                dup = true;
        if (!dup)
            normals.push_back(n);
    }
    BRep piece = ball_at(p, d);
    const double reach = 4.0 * (d + 1.0);
    for (size_t i = 0; i < normals.size(); ++i)
        for (size_t j = i + 1; j < normals.size(); ++j) {
            Vector cross = normals[i].cross(normals[j]);
            if (cross.magnitude() <= 1e-6)
                continue;
            cross = cross.normalized();
            bool pos = false, neg = false;
            for (size_t k = 0; k < normals.size(); ++k) {
                if (k == i || k == j)
                    continue;
                const double side = normals[k].dot(cross);
                if (side > 1e-6)
                    pos = true;
                else if (side < -1e-6)
                    neg = true;
            }
            if (pos && neg)
                continue;
            const Vector inward = neg ? cross * -1.0 : cross;
            piece = bop_op(piece, halfspace_box(p, inward, reach), bop::Operation::Intersection);
        }
    return piece;
}

BRep sheet_front_rounded(const BRep& sheet, double d, double tolerance) {
    std::vector<int> convex, concave;
    classify_edges(sheet, convex, concave);
    std::vector<BRep> parts;
    for (int f = 0; f < sheet.face_count(); ++f)
        parts.push_back(mitre_sheet_slab(sheet, f, slab(sheet, f, d, tolerance), concave, d));
    for (int e : convex)
        parts.push_back(sheet_crease_sector(sheet, e, d, tolerance));
    const std::set<int> concave_set(concave.begin(), concave.end());
    std::map<int, std::vector<Vector>> leaving;
    for (int e : convex) {
        const BRepEdge& edge = sheet.m_edges[e];
        const Curve c = sheet.edge_curve(e);
        const auto [t0, t1] = c.domain();
        leaving[edge.start_vertex].push_back(c.evaluate(t0, 1)[1].normalized());
        leaving[edge.end_vertex].push_back(c.evaluate(t1, 1)[1].normalized() * -1.0);
    }
    for (const auto& [v, dirs] : leaving) {
        const bool smooth = dirs.size() == 2 && dirs[0].dot(dirs[1]) <= -1.0 + 1e-5;
        if (dirs.size() < 2 || smooth)
            continue;
        for (int e = 0; e < sheet.edge_count(); ++e)
            if (sheet.m_edges[e].start_vertex == v || sheet.m_edges[e].end_vertex == v)
                require(sheet.edge_faces(e).size() == 2 && !concave_set.count(e),
                    "Rounded sheet corner lies on boundary or mixed crease");
        parts.push_back(sheet_corner_ball_sector(sheet, v, d));
    }
    return union_all(std::move(parts));
}

BRep sheet_one_side(const BRep& sheet, double d, bool sharp, double tolerance) {
    std::vector<int> convex, concave;
    classify_edges(sheet, convex, concave);
    if (!sharp || convex.empty())
        return sheet_front_rounded(sheet, d, tolerance);
    // Sharp convex creases: build the rounded solid of thickness d behind the sheet, move the faces
    // coinciding with the sheet forward by d (extending them to meet sharply), and subtract `behind`.
    const BRep behind = sheet_front_rounded(flipped_sheet(sheet), d, tolerance);
    std::map<int, double> moves;
    for (int g = 0; g < behind.face_count(); ++g) {
        Point pg;
        Vector ng;
        if (!face_interior_sample(behind, g, pg, ng))
            continue;
        const Surface sg = recognized_face_surface(behind, g);
        for (int f = 0; f < sheet.face_count(); ++f) {
            const Surface sf = recognized_face_surface(sheet, f);
            if (sg.kind() != Surface::Kind::Nurbs && sf.kind() != Surface::Kind::Nurbs) {
                if (sg.coincident(sf, 10.0 * tolerance) != 0) {
                    const Vector nf = face_outward_at(sheet, f, pg);
                    if (ng.dot(nf) > 1.0 - 1e-5 && sf.distance(pg) <= 10.0 * tolerance) {
                        moves[g] = d;
                        break;
                    }
                }
            }
        }
    }
    require(!moves.empty(), "Sharp sheet thickening lost sheet faces on backing solid");
    const BRep grown = brep_tweak::move(behind, moves, tolerance);
    return bop_op(grown, behind, bop::Operation::Difference);
}

void copy_meta(const BRep& src, BRep& dst) {
    dst.name = src.name;
    dst.surfacecolor = src.surfacecolor;
    dst.is_visible = src.is_visible;
    dst.is_locked = src.is_locked;
    dst.width = src.width;
}

}

BRep slab(const BRep& brep, int face, double by, double tolerance) {
    require(face >= 0 && face < brep.face_count() && std::isfinite(by) && std::abs(by) > tolerance,
        "Invalid face or slab thickness");
    const Surface& raw = brep.m_surfaces[brep.m_faces[face].surface_index];
    const Surface sf = recognized_face_surface(brep, face);
    if (sf.kind() == Surface::Kind::Plane) {
        Point p_in;
        Vector out;
        require(face_interior_sample(brep, face, p_in, out), "Planar face has no interior");
        return brep_sweep::extrude(brep_sew::faces(brep, {face}), out * by, tolerance);
    }
    if (sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone
        || sf.kind() == Surface::Kind::Sphere || sf.kind() == Surface::Kind::Torus) {
        try {
            return turned_slab(brep, face, sf, by, tolerance);
        } catch (const std::exception&) {
            return brep_thicken::face(brep_sew::faces(brep, {face}), by, tolerance);
        }
    }
    Curve ext_curve;
    Vector ext_up;
    bool u_prof = true;
    if (detect_extrusion(raw, ext_curve, ext_up, u_prof)) {
        try {
            return extruded_slab(brep, face, ext_curve, ext_up, by, tolerance);
        } catch (const std::exception&) {
        }
    }
    Point rev_o;
    Vector rev_z;
    Curve rev_mer;
    if (detect_revolution(raw, rev_o, rev_z, rev_mer)) {
        try {
            return revolved_slab(brep, face, rev_o, rev_z, rev_mer, by, tolerance);
        } catch (const std::exception&) {
        }
    }
    return brep_thicken::face(brep_sew::faces(brep, {face}), by, tolerance);
}

BRep tube(const BRep& brep, int edge, double radius, double tolerance) {
    require(edge >= 0 && edge < brep.edge_count() && !brep.m_edges[edge].degenerated && brep.m_edges[edge].curve_3d_index >= 0,
        "Tube requires non-degenerate edge");
    require(radius > tolerance, "Tube radius must exceed tolerance");
    const Curve c = recognized_edge_curve(brep, edge);
    const auto [t0, t1] = c.domain();
    if (c.kind() == Curve::Kind::Line) {
        const Point p0 = c.point_at(t0), p1 = c.point_at(t1);
        return make_cylinder_along(p0, p1 - p0, p0.distance(p1), radius);
    }
    if (c.kind() == Curve::Kind::Circle) {
        const Point o = c.origin();
        const Vector z = c.z().normalized();
        const double R_maj = c.radius();
        const double angle = std::min(t1 - t0, TAU);
        const Point p0 = c.point_at(t0);
        const Vector x0 = ((p0 - o) - z * (p0 - o).dot(z)).normalized();
        const auto at = [&](double rho, double h) { return o + x0 * rho + z * h; };
        if (R_maj > radius + 10.0 * tolerance) {
            const Curve ring = Curve::circle(o + x0 * R_maj, x0, z, radius);
            return brep_sweep::revolve(brep_sweep::face({ring}, {}, tolerance), o, z, angle, tolerance);
        }
        if (std::abs(R_maj - radius) <= 10.0 * tolerance) {
            const std::vector<Curve> loop = {
                brep_sweep::arc(at(0.0, 0.0), at(R_maj, -R_maj), at(2.0 * R_maj, 0.0)),
                brep_sweep::arc(at(2.0 * R_maj, 0.0), at(R_maj, R_maj), at(0.0, 0.0))
            };
            return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), o, z, angle, tolerance);
        }
        const double h = std::sqrt(radius * radius - R_maj * R_maj);
        const std::vector<Curve> loop = {
            brep_sweep::arc(at(0.0, -h), at(R_maj + radius, 0.0), at(0.0, h)),
            Curve::line(at(0.0, h), at(0.0, -h))
        };
        return brep_sweep::revolve(brep_sweep::face(loop, {}, tolerance), o, z, angle, tolerance);
    }
    double max_kappa = 0.0;
    for (int k = 0; k <= 64; ++k) {
        const std::vector<Vector> dv = c.evaluate(t0 + (t1 - t0) * k / 64.0, 2);
        const double sp = dv[1].magnitude();
        if (sp > 1e-12)
            max_kappa = std::max(max_kappa, dv[1].cross(dv[2]).magnitude() / (sp * sp * sp));
    }
    require(radius * max_kappa < 1.0 - 1e-4, "Tube pipe folds past spine radius of curvature");
    const Point p0 = c.point_at(t0);
    const Vector tan0 = c.evaluate(t0, 1)[1].normalized();
    const Vector ref = std::abs(tan0[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
    const Vector ux = (ref - tan0 * ref.dot(tan0)).normalized(), uy = tan0.cross(ux);
    const BRep disk = brep_sweep::face({Curve::circle(p0, ux, uy, radius)}, {}, tolerance);
    return brep_sweep::along(disk, {c}, tolerance, false);
}

BRep offset_solid(const BRep& source, double distance, double tolerance, bool sharp) {
    if (!std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0.0 || !source.is_valid() || !source.is_solid())
        throw std::invalid_argument("Solid offset requires valid solid, finite distance and positive tolerance");
    if (distance == 0.0)
        return source;
    if (source.solid_count() == 1 && source.m_solids[0].shells.size() > 1) {
        std::vector<bool> is_void;
        std::vector<BRep> shells = decompose_solid_shells(source, is_void);
        int outer_idx = -1;
        for (size_t i = 0; i < shells.size(); ++i)
            if (!is_void[i]) {
                require(outer_idx < 0, "Multiple outer shells in solid");
                outer_idx = int(i);
            }
        require(outer_idx >= 0, "Solid has no outer shell");
        BRep res = offset_solid(shells[outer_idx], distance, tolerance, sharp);
        for (size_t i = 0; i < shells.size(); ++i) {
            if (int(i) == outer_idx)
                continue;
            if (distance > 0.0) {
                BRep shrunk_void;
                try {
                    shrunk_void = offset_solid(shells[i], -distance, tolerance, sharp);
                } catch (const std::exception&) {
                    continue;
                }
                if (shrunk_void.face_count() > 0)
                    res = bop_op(res, shrunk_void, bop::Operation::Difference);
            } else {
                const BRep grown_void = offset_solid(shells[i], -distance, tolerance, sharp);
                res = bop_op(res, grown_void, bop::Operation::Difference);
            }
        }
        require(res.face_count() > 0 && res.is_solid(), "Offset eroded hollow solid completely");
        copy_meta(source, res);
        return res;
    }

    if (sharp) {
        BRep res = moved_and_rounded(source, {}, distance, false, tolerance);
        require(res.face_count() > 0 && res.is_solid(), "Sharp offset produced invalid solid");
        copy_meta(source, res);
        return res;
    }

    if (distance > 0.0 && source.face_count() == 1) {
        const Surface sf = recognized_face_surface(source, 0);
        if (sf.kind() == Surface::Kind::Torus && sf.minor() + distance >= sf.radius() - 10.0 * tolerance) {
            BRep res = torus_parallel_solid(sf, distance, tolerance);
            require(res.is_solid(), "Horn/spindle torus offset is not a valid solid");
            copy_meta(source, res);
            return res;
        }
    }

    try {
        BRep res = moved_and_rounded(source, {}, distance, true, tolerance);
        if (res.face_count() > 0 && res.is_solid()) {
            copy_meta(source, res);
            return res;
        }
    } catch (const std::exception&) {
    }

    if (distance < 0.0) {
        const double t = -distance;
        BRep cav;
        if (build_analytic_erosion_cavity(source, {}, t, tolerance, cav)) {
            require(cav.face_count() > 0 && cav.is_solid(), "BRep offset erodes the solid to an empty result");
            copy_meta(source, cav);
            return cav;
        }
        BRep res = near_inside_cavity(source, {}, t, tolerance);
        require(res.face_count() > 0 && res.is_solid(), "BRep offset erodes the solid to an empty result");
        copy_meta(source, res);
        return res;
    }

    std::vector<int> convex, concave;
    classify_edges(source, convex, concave);
    // Fast right-prism Minkowski decomposition: 2D offset core extrusion + Z-mirrored top cap assembly.
    if (source.solid_count() == 1 && source.m_solids[0].shells.size() == 1 && source.face_count() >= 4) {
        try {
            int f_top = -1, f_bot = -1;
            Vector up(0, 0, 0);
            Point p_top, p_bot;
            std::vector<std::pair<Point, Vector>> samples(source.face_count());
            for (int f = 0; f < source.face_count(); ++f)
                require(face_interior_sample(source, f, samples[f].first, samples[f].second), "Missing prism sample");
            for (int f = 0; f < source.face_count() && f_top < 0; ++f) {
                if (recognized_face_surface(source, f).kind() != Surface::Kind::Plane)
                    continue;
                for (int g = f + 1; g < source.face_count(); ++g) {
                    if (recognized_face_surface(source, g).kind() != Surface::Kind::Plane)
                        continue;
                    if (samples[f].second.dot(samples[g].second) <= -1.0 + 1e-6) {
                        bool all_perp = true;
                        for (int w = 0; w < source.face_count(); ++w) {
                            if (w == f || w == g)
                                continue;
                            const Surface sw = recognized_face_surface(source, w);
                            if (sw.kind() == Surface::Kind::Plane) {
                                // A face in the plane of a cap is a piece of that cap: a blend of an upright edge leaves its ends beside it.
                                const double along = samples[w].second.dot(samples[f].second);
                                const Point& level = samples[along > 0.0 ? f : g].first;
                                all_perp = all_perp && (std::abs(along) <= 1e-6 || (std::abs(along) >= 1.0 - 1e-6 && std::abs((samples[w].first - level).dot(samples[f].second)) <= tolerance));
                            } else if (sw.kind() == Surface::Kind::Cylinder)
                                all_perp = all_perp && sw.z().cross(samples[f].second).magnitude() <= 1e-6;
                            else
                                all_perp = false;
                        }
                        if (all_perp) {
                            if ((samples[f].first - samples[g].first).dot(samples[f].second) > 0.0) {
                                f_top = f; f_bot = g; up = samples[f].second.normalized(); p_top = samples[f].first; p_bot = samples[g].first;
                            } else {
                                f_top = g; f_bot = f; up = samples[g].second.normalized(); p_top = samples[g].first; p_bot = samples[f].first;
                            }
                            break;
                        }
                    }
                }
            }
            require(f_top >= 0 && f_bot >= 0, "Not a right prism");
            const double H = (p_top - p_bot).dot(up);
            require(H > 2.0 * tolerance, "Degenerate prism height");
            std::vector<int> tops;
            std::set<int> top_edges, bot_edges, top_verts, inner;
            for (int f = 0; f < source.face_count(); ++f) {
                if (recognized_face_surface(source, f).kind() != Surface::Kind::Plane || std::abs(samples[f].second.dot(up)) < 0.5)
                    continue;
                const bool top = samples[f].second.dot(up) > 0.0;
                if (top)
                    tops.push_back(f);
                for (const BRepRef& w : source.m_faces[f].wires)
                    for (const BRepRef& u : source.m_wires[w.index].edges) {
                        // An edge between two pieces of the top is not on its outline.
                        if (!(top ? top_edges : bot_edges).insert(u.index).second && top)
                            inner.insert(u.index);
                        if (top) {
                            top_verts.insert(source.m_edges[u.index].start_vertex);
                            top_verts.insert(source.m_edges[u.index].end_vertex);
                        }
                    }
            }
            for (int e = 0; e < source.edge_count(); ++e) {
                if (source.m_edges[e].degenerated || top_edges.count(e) || bot_edges.count(e))
                    continue;
                const Curve c = recognized_edge_curve(source, e);
                require(c.kind() == Curve::Kind::Line, "Non-vertical wall edge");
                const auto [t0, t1] = c.domain();
                require((c.point_at(t1) - c.point_at(t0)).normalized().cross(up).magnitude() <= 1e-6, "Tilted prism wall edge");
            }
            // Build 2D offset core extrusion [p_bot .. p_top] from the top's 2D line/arc outline:
            const Vector ref = std::abs(up[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
            const Vector fx = (ref - up * ref.dot(up)).normalized(), fy = up.cross(fx);
            const Point base_o = p_top - up * H;
            const auto to2 = [&](const Point& p) -> Vec2 { const Vector q = p - base_o; return {q.dot(fx), q.dot(fy)}; };
            const auto to3 = [&](Vec2 q) -> Point { return base_o + fx * q.x + fy * q.y; };
            struct Seg2 {
                bool arc = false;
                Vec2 a{}, b{}, c{};
                double r = 0.0, a0 = 0.0, sw = 0.0;
                Vec2 eval(double t) const {
                    if (!arc) return a + (b - a) * t;
                    const double ang = a0 + sw * t;
                    return {c.x + r * std::cos(ang), c.y + r * std::sin(ang)};
                }
                Vec2 right_normal() const {
                    const Vec2 d = b - a;
                    const double L = std::max(d.norm(), 1e-30);
                    return {d.y / L, -d.x / L};
                }
                Seg2 sub(double t0, double t1) const {
                    if (!arc) return {false, eval(t0), eval(t1), {}, 0.0, 0.0, 0.0};
                    return {true, eval(t0), eval(t1), c, r, a0 + sw * t0, sw * (t1 - t0)};
                }
                double len() const { return arc ? r * std::abs(sw) : a.dist(b); }
            };
            std::vector<Seg2> orig;
            for (int top : tops)
                for (const BRepRef& w : source.m_faces[top].wires)
                    for (const BRepRef& u : source.m_wires[w.index].edges) {
                        const int e = u.index;
                        if (inner.count(e))
                            continue;
                        require(!source.m_edges[e].degenerated, "Degenerate top prism edge");
                        const Curve cv = recognized_edge_curve(source, e);
                        const auto [t0, t1] = cv.domain();
                        const bool fwd = brep_compose(source.face_orientation(top), u.orientation) == F;
                        const Vec2 pa = to2(cv.point_at(fwd ? t0 : t1)), pb = to2(cv.point_at(fwd ? t1 : t0));
                        if (cv.kind() == Curve::Kind::Line) {
                            orig.push_back({false, pa, pb, {}, 0.0, 0.0, 0.0});
                        } else if (cv.kind() == Curve::Kind::Circle) {
                            const Vec2 cc = to2(cv.origin()), pm = to2(cv.point_at(0.5 * (t0 + t1)));
                            const double r = cv.radius();
                            if (pa.dist(pb) <= 10.0 * tolerance && (t1 - t0) >= TAU - 1e-4) {
                                const double sgn = cv.z().dot(up) * (fwd ? 1.0 : -1.0) >= 0.0 ? 1.0 : -1.0;
                                orig.push_back({true, {cc.x + r, cc.y}, {cc.x - r, cc.y}, cc, r, 0.0, sgn * PI});
                                orig.push_back({true, {cc.x - r, cc.y}, {cc.x + r, cc.y}, cc, r, PI, sgn * PI});
                            } else {
                                const double aa = std::atan2(pa.y - cc.y, pa.x - cc.x), ab = std::atan2(pb.y - cc.y, pb.x - cc.x);
                                const double am = std::atan2(pm.y - cc.y, pm.x - cc.x);
                                const double ccw_ab = rem_euclid(ab - aa, TAU), ccw_am = rem_euclid(am - aa, TAU);
                                const double sw = ccw_am < ccw_ab ? ccw_ab : -(TAU - ccw_ab);
                                if (std::abs(sw) > PI + 1e-9) {
                                    Seg2 full_arc{true, pa, pb, cc, r, aa, sw};
                                    orig.push_back(full_arc.sub(0.0, 0.5));
                                    orig.push_back(full_arc.sub(0.5, 1.0));
                                } else {
                                    orig.push_back({true, pa, pb, cc, r, aa, sw});
                                }
                            }
                        } else {
                            throw std::runtime_error("Non-line/circle prism cap edge");
                        }
                    }
            const auto dist_seg = [](const Seg2& sg, Vec2 q) {
                if (!sg.arc) {
                    const Vec2 dv = sg.b - sg.a;
                    const double L2 = dv.dot(dv);
                    return L2 <= 1e-24 ? q.dist(sg.a) : q.dist(sg.a + dv * std::clamp((q - sg.a).dot(dv) / L2, 0.0, 1.0));
                }
                const double ang = std::atan2(q.y - sg.c.y, q.x - sg.c.x);
                const double delta = sg.sw > 0.0 ? rem_euclid(ang - sg.a0, TAU) : rem_euclid(sg.a0 - ang, TAU);
                return delta <= std::abs(sg.sw) ? std::abs(q.dist(sg.c) - sg.r) : std::min(q.dist(sg.a), q.dist(sg.b));
            };
            const auto dist_orig = [&](Vec2 q) {
                double best = 1e300;
                for (const Seg2& sg : orig) best = std::min(best, dist_seg(sg, q));
                return best;
            };
            const auto inside_orig = [&](Vec2 q) {
                double wind = 0.0;
                for (const Seg2& sg : orig) {
                    const int sn = sg.arc ? 16 : 1;
                    for (int k = 0; k < sn; ++k) {
                        const Vec2 u = sg.eval(double(k) / sn) - q, v = sg.eval(double(k + 1) / sn) - q;
                        wind += std::atan2(u.cross(v), u.dot(v));
                    }
                }
                return wind > PI;
            };
            const double d = distance;
            std::vector<Seg2> cands;
            std::vector<Vec2> verts;
            for (const Seg2& sg : orig) {
                for (Vec2 v : {sg.a, sg.b})
                    if (std::none_of(verts.begin(), verts.end(), [&](Vec2 w) { return w.dist(v) <= 10.0 * tolerance; }))
                        verts.push_back(v);
                if (!sg.arc) {
                    const Vec2 rn = sg.right_normal();
                    cands.push_back({false, sg.a + rn * d, sg.b + rn * d, {}, 0.0, 0.0, 0.0});
                } else {
                    const double rn = sg.sw > 0.0 ? sg.r + d : sg.r - d;
                    if (rn > 10.0 * tolerance)
                        cands.push_back({true, sg.c + Vec2{std::cos(sg.a0), std::sin(sg.a0)} * rn,
                            sg.c + Vec2{std::cos(sg.a0 + sg.sw), std::sin(sg.a0 + sg.sw)} * rn, sg.c, rn, sg.a0, sg.sw});
                }
            }
            for (Vec2 v : verts) {
                cands.push_back({true, {v.x + d, v.y}, {v.x - d, v.y}, v, d, 0.0, PI});
                cands.push_back({true, {v.x - d, v.y}, {v.x + d, v.y}, v, d, PI, PI});
            }
            const double hit_eps = std::max(5.0 * tolerance, 1e-7 * (1.0 + d));
            const auto param_on = [&](const Seg2& sg, Vec2 p, double& t_out) {
                if (!sg.arc) {
                    const Vec2 dv = sg.b - sg.a;
                    const double L2 = dv.dot(dv);
                    if (L2 <= 1e-24) return false;
                    const double L = std::sqrt(L2), t = (p - sg.a).dot(dv) / L2;
                    if (t < -hit_eps / L || t > 1.0 + hit_eps / L) return false;
                    t_out = std::clamp(t, 0.0, 1.0);
                    return sg.eval(t_out).dist(p) <= hit_eps;
                }
                if (std::abs(p.dist(sg.c) - sg.r) > hit_eps) return false;
                const double ang = std::atan2(p.y - sg.c.y, p.x - sg.c.x);
                double delta = sg.sw > 0.0 ? rem_euclid(ang - sg.a0, TAU) : rem_euclid(sg.a0 - ang, TAU);
                const double span = std::abs(sg.sw), aeps = hit_eps / std::max(sg.r, 1e-12);
                if (delta > span + aeps) { if (TAU - delta <= aeps) delta = 0.0; else return false; }
                t_out = std::clamp(delta / span, 0.0, 1.0);
                return sg.eval(t_out).dist(p) <= hit_eps;
            };
            std::vector<std::vector<double>> splits(cands.size(), {0.0, 1.0});
            for (size_t i = 0; i < cands.size(); ++i)
                for (size_t j = i + 1; j < cands.size(); ++j) {
                    std::vector<Vec2> pts = {cands[i].a, cands[i].b, cands[j].a, cands[j].b};
                    const Seg2 &s1 = cands[i], &s2 = cands[j];
                    if (!s1.arc && !s2.arc) {
                        const Vec2 d1 = s1.b - s1.a, d2 = s2.b - s2.a;
                        const double den = d1.cross(d2);
                        if (std::abs(den) > 1e-13 * d1.norm() * d2.norm())
                            pts.push_back(s1.a + d1 * ((s2.a - s1.a).cross(d2) / den));
                    } else if (!s1.arc || !s2.arc) {
                        const Seg2 &ln = !s1.arc ? s1 : s2, &cr = !s1.arc ? s2 : s1;
                        const Vec2 dv = ln.b - ln.a;
                        const double L = dv.norm();
                        if (L > 1e-15) {
                            const Vec2 dir = dv * (1.0 / L), foot = ln.a + dir * (cr.c - ln.a).dot(dir);
                            const double h2 = (foot - cr.c).dot(foot - cr.c);
                            if (h2 <= cr.r * cr.r + 1e-8 * (1.0 + cr.r)) {
                                const double so = std::sqrt(std::max(0.0, cr.r * cr.r - h2));
                                pts.push_back(foot - dir * so); pts.push_back(foot + dir * so);
                            }
                        }
                    } else {
                        const Vec2 dc = s2.c - s1.c;
                        const double dist = dc.norm();
                        if (dist > 1e-12 && dist <= s1.r + s2.r + 1e-8 && dist + std::min(s1.r, s2.r) >= std::max(s1.r, s2.r) - 1e-8) {
                            const double x = (dist * dist + s1.r * s1.r - s2.r * s2.r) / (2.0 * dist);
                            const double h = std::sqrt(std::max(0.0, s1.r * s1.r - x * x));
                            const Vec2 ex = dc * (1.0 / dist), ey{-ex.y, ex.x};
                            pts.push_back(s1.c + ex * x + ey * h); pts.push_back(s1.c + ex * x - ey * h);
                        }
                    }
                    for (Vec2 p : pts) {
                        double ti = 0.0, tj = 0.0;
                        if (param_on(s1, p, ti) && param_on(s2, p, tj)) {
                            splits[i].push_back(ti); splits[j].push_back(tj);
                        }
                    }
                }
            std::vector<Seg2> kept;
            for (size_t i = 0; i < cands.size(); ++i) {
                auto& ts = splits[i];
                std::sort(ts.begin(), ts.end());
                for (size_t k = 0; k + 1 < ts.size(); ++k) {
                    if (ts[k + 1] - ts[k] <= 1e-9) continue;
                    const Seg2 sub = cands[i].sub(ts[k], ts[k + 1]);
                    if (sub.len() <= 2.0 * tolerance) continue;
                    const Vec2 mid = sub.eval(0.5);
                    if (dist_orig(mid) < d - 5.0 * hit_eps || inside_orig(mid)) continue;
                    const bool dup = std::any_of(kept.begin(), kept.end(), [&](const Seg2& o) {
                        return o.a.dist(sub.a) <= 10.0 * tolerance && o.b.dist(sub.b) <= 10.0 * tolerance && o.eval(0.5).dist(mid) <= 10.0 * tolerance;
                    });
                    if (!dup) kept.push_back(sub);
                }
            }
            require(!kept.empty(), "Empty prism 2D offset");
            std::vector<bool> used(kept.size(), false);
            std::vector<std::pair<double, std::vector<Curve>>> loops3;
            const double join_tol = std::max(20.0 * tolerance, 5.0 * hit_eps);
            for (size_t start = 0; start < kept.size(); ++start) {
                if (used[start]) continue;
                std::vector<Seg2> cyc = {kept[start]};
                used[start] = true;
                while (cyc.back().b.dist(cyc.front().a) > join_tol) {
                    size_t best = kept.size();
                    double bd = join_tol;
                    for (size_t j = 0; j < kept.size(); ++j)
                        if (!used[j] && cyc.back().b.dist(kept[j].a) <= bd) { bd = cyc.back().b.dist(kept[j].a); best = j; }
                    require(best < kept.size(), "Prism 2D offset loop open");
                    used[best] = true;
                    cyc.push_back(kept[best]);
                }
                double area2 = 0.0;
                for (size_t k = 0; k < cyc.size(); ++k) {
                    const Vec2 sh = (cyc[k].b + cyc[(k + 1) % cyc.size()].a) * 0.5;
                    cyc[k].b = sh; cyc[(k + 1) % cyc.size()].a = sh;
                }
                std::vector<Curve> crvs;
                for (const Seg2& sg : cyc) {
                    const int sn = sg.arc ? 8 : 1;
                    for (int k = 0; k < sn; ++k)
                        area2 += sg.eval(double(k) / sn).cross(sg.eval(double(k + 1) / sn));
                    crvs.push_back(!sg.arc ? Curve::line(to3(sg.a), to3(sg.b)) : brep_sweep::arc(to3(sg.a), to3(sg.eval(0.5)), to3(sg.b)));
                }
                loops3.push_back({area2, std::move(crvs)});
            }
            int outer_i = -1;
            for (size_t i = 0; i < loops3.size(); ++i)
                if (loops3[i].first > 0.0) { require(outer_i < 0, "Multiple outer prism loops"); outer_i = int(i); }
            require(outer_i >= 0, "No outer prism loop");
            std::vector<std::vector<Curve>> holes3;
            for (size_t i = 0; i < loops3.size(); ++i)
                if (int(i) != outer_i) holes3.push_back(std::move(loops3[i].second));
            BRep core_mid = brep_sweep::extrude(brep_sweep::face(loops3[outer_i].second, holes3, tolerance), up * H, tolerance);
            require(core_mid.is_solid(), "Prism core extrusion invalid");

            std::vector<BRep> top_parts;
            for (int top : tops)
                top_parts.push_back(slab(source, top, d, tolerance));
            for (int e : convex)
                if (top_edges.count(e))
                    top_parts.push_back(tube(source, e, d, tolerance));
            for (int v : corner_vertices(source, convex, [&](int f) { return cone_convex_apex(source, f); }))
                if (top_verts.count(v))
                    top_parts.push_back(ball_at(source.m_vertices[v].point, d));
            BRep top_cap = union_all(std::move(top_parts));
            const Point mid_pt = base_o + up * (0.5 * H);
            const Xform mir = Xform::frame_to_world(mid_pt, fx, fy, up * -1.0) * Xform::world_to_frame(mid_pt, fx, fy, up);
            BRep bot_cap = top_cap;
            bot_cap.transform(mir);
            for (BRepShell& sh : bot_cap.m_shells)
                for (BRepRef& fr : sh.faces)
                    fr.orientation = brep_reverse(fr.orientation);
            require(bot_cap.is_solid(), "Mirrored bottom cap invalid");
            BRep res = union_all({std::move(core_mid), std::move(top_cap), std::move(bot_cap)});
            if (res.face_count() > 0 && res.is_solid()) {
                copy_meta(source, res);
                return res;
            }
        } catch (const std::exception&) {
        }
    }
    std::vector<BRep> parts = {source};
    for (int f = 0; f < source.face_count(); ++f)
        parts.push_back(slab(source, f, distance, tolerance));
    for (int e : convex)
        parts.push_back(tube(source, e, distance, tolerance));
    for (int v : corner_vertices(source, convex, [&](int f) { return cone_convex_apex(source, f); }))
        parts.push_back(ball_at(source.m_vertices[v].point, distance));
    BRep res = union_all(std::move(parts));
    require(res.face_count() > 0 && res.is_solid(), "Minkowski offset could not construct a valid solid");
    copy_meta(source, res);
    return res;
}

BRep hollow_solid(const BRep& source, const std::vector<int>& openings, double thickness, double tolerance, bool sharp) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || !std::isfinite(thickness) || thickness == 0.0
        || !source.is_valid() || !source.is_solid())
        throw std::invalid_argument("Hollowing requires a valid solid, finite nonzero thickness and positive tolerance");
    std::set<int> open;
    for (int f : openings) {
        if (f < 0 || f >= source.face_count())
            throw std::out_of_range("Hollowing face index is out of range");
        open.insert(f);
    }
    if (open.empty())
        return offset_solid(source, thickness, tolerance, sharp);

    const bool outward = thickness > 0.0;
    const double t = std::abs(thickness);
    if (outward) {
        const BRep outer = moved_and_rounded(source, open, t, !sharp, tolerance);
        BRep res = bop_op(outer, source, bop::Operation::Difference);
        require(res.face_count() > 0 && res.is_solid(), "Outward shell did not produce a valid solid");
        copy_meta(source, res);
        return res;
    }

    // Fast path for partial torus sector shelled open at both meridian end-planes (e.g. half-torus-open-ends):
    if (source.face_count() == 3 && open.size() == 2) {
        int f_keep = -1;
        for (int f = 0; f < 3; ++f)
            if (!open.count(f))
                f_keep = f;
        if (f_keep >= 0 && recognized_face_surface(source, f_keep).kind() == Surface::Kind::Torus && square_openings(source, open)) {
            try {
                BRep res = slab(source, f_keep, -t, tolerance);
                if (res.face_count() > 0 && res.is_solid()) {
                    copy_meta(source, res);
                    return res;
                }
            } catch (const std::exception&) {
            }
        }
    }

    // Inward shell (thickness < 0, wall thickness t):
    if (!sharp) {
        try {
            const BRep cav = moved_and_rounded(source, open, -t, true, tolerance);
            if (cav.face_count() == 0)
                return source;
            BRep res = bop_op(source, cav, bop::Operation::Difference);
            if (res.face_count() > 0 && res.is_solid()) {
                copy_meta(source, res);
                return res;
            }
        } catch (const std::exception&) {
        }
        require(square_openings(source, open), "Rounded inward shell opening meets wall at obtuse angle");
        std::vector<int> cvx, ccv;
        classify_edges(source, cvx, ccv);
        bool has_interior_concave = false;
        for (int e : ccv) {
            const std::vector<BRepRef> ef = source.edge_faces(e);
            if (ef.size() == 2 && !open.count(ef[0].index) && !open.count(ef[1].index)) {
                has_interior_concave = true;
                break;
            }
        }
        BRep an_cav;
        if (!has_interior_concave && build_analytic_erosion_cavity(source, open, t, tolerance, an_cav)) {
            if (an_cav.face_count() == 0)
                return source;
            BRep res = bop_op(source, an_cav, bop::Operation::Difference);
            if (res.face_count() > 0 && res.is_solid()) {
                copy_meta(source, res);
                return res;
            }
        }
        const BRep cav = near_inside_cavity(source, open, t, tolerance);
        if (cav.face_count() == 0)
            return source;
        BRep res = bop_op(source, cav, bop::Operation::Difference);
        require(res.face_count() > 0 && res.is_solid(), "Rounded inward shell produced invalid solid");
        copy_meta(source, res);
        return res;
    }

    // Sharp inward shell:
    try {
        const BRep cav = moved_and_rounded(source, open, -t, false, tolerance);
        if (cav.face_count() == 0)
            return source;
        BRep res = bop_op(source, cav, bop::Operation::Difference);
        if (res.face_count() > 0 && res.is_solid()) {
            copy_meta(source, res);
            return res;
        }
    } catch (const std::exception&) {
    }

    BRep cav;
    if (build_analytic_erosion_cavity(source, open, t, tolerance, cav)) {
        if (cav.face_count() == 0)
            return source;
        BRep res = bop_op(source, cav, bop::Operation::Difference);
        require(res.face_count() > 0 && res.is_solid(), "Analytic inward shell produced invalid solid");
        copy_meta(source, res);
        return res;
    }

    require(square_openings(source, open), "Inward shell opening meets wall at obtuse angle");
    cav = near_inside_cavity(source, open, t, tolerance);
    if (cav.face_count() == 0)
        return source;
    BRep res = bop_op(source, cav, bop::Operation::Difference);
    require(res.face_count() > 0 && res.is_solid(), "Inward shell produced invalid solid");
    copy_meta(source, res);
    return res;
}

BRep thicken_sheet(const BRep& sheet, double front, double back, bool sharp, double tolerance) {
    if (!sheet.is_valid() || sheet.face_count() == 0 || sheet.solid_count() != 0)
        throw std::invalid_argument("Sheet thickening requires a valid non-solid sheet");
    if (!std::isfinite(front) || !std::isfinite(back) || front < 0.0 || back < 0.0
        || !std::isfinite(tolerance) || tolerance <= 0.0 || front + back <= 2.0 * tolerance)
        throw std::invalid_argument("Sheet thickening requires non-negative thicknesses above tolerance");

    // Closed sheet (no free boundary edges, e.g. sphere-skin): promote to solid and take outer \ inner.
    bool closed_sheet = true;
    for (int e = 0; e < sheet.edge_count(); ++e) {
        if (sheet.m_edges[e].degenerated)
            continue;
        if (sheet.edge_faces(e).size() != 2) {
            closed_sheet = false;
            break;
        }
    }
    if (closed_sheet) {
        BRep base = sheet;
        if (base.m_shells.empty()) {
            std::vector<BRepRef> refs;
            for (int f = 0; f < base.face_count(); ++f)
                refs.push_back({f, F});
            base.add_shell(refs);
        }
        base.add_solid({{0, F}});
        double d_out = front, d_in = back;
        if (base.volume_exact() < 0.0) {
            for (BRepRef& fr : base.m_shells[0].faces)
                fr.orientation = brep_reverse(fr.orientation);
            std::swap(d_out, d_in);
        }
        require(base.is_solid(), "Closed sheet does not bound a valid solid");
        BRep outer = d_out > tolerance ? offset_solid(base, d_out, tolerance, sharp) : base;
        BRep inner;
        bool has_inner = true;
        if (d_in > tolerance) {
            try {
                inner = offset_solid(base, -d_in, tolerance, sharp);
                has_inner = inner.face_count() > 0;
            } catch (const std::exception&) {
                has_inner = false;
            }
        } else {
            inner = base;
        }
        BRep res = has_inner ? bop_op(outer, inner, bop::Operation::Difference) : outer;
        require(res.is_solid(), "Closed sheet thickening produced invalid solid");
        copy_meta(sheet, res);
        return res;
    }

    if (sheet.face_count() == 1) {
        if (front <= tolerance || back <= tolerance) {
            const double signed_t = front > tolerance ? front : -back;
            try {
                BRep res = slab(sheet, 0, signed_t, tolerance);
                if (res.is_solid()) {
                    copy_meta(sheet, res);
                    return res;
                }
            } catch (const std::exception&) {
            }
            try {
                BRep res = brep_thicken::face(sheet, signed_t, tolerance);
                if (res.is_solid())
                    return res;
            } catch (const std::exception&) {
            }
        } else {
            const Surface sf = recognized_face_surface(sheet, 0);
            try {
                if (sf.kind() == Surface::Kind::Plane) {
                    Point p_in;
                    Vector out;
                    if (face_interior_sample(sheet, 0, p_in, out)) {
                        BRep base = sheet;
                        base.transform(Xform::translation(-out[0] * back, -out[1] * back, -out[2] * back));
                        BRep res = brep_sweep::extrude(base, out * (front + back), tolerance);
                        if (res.is_solid()) {
                            copy_meta(sheet, res);
                            return res;
                        }
                    }
                } else if (sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone
                    || sf.kind() == Surface::Kind::Sphere || sf.kind() == Surface::Kind::Torus) {
                    BRep res = turned_slab(sheet, 0, sf, front, tolerance, back);
                    if (res.is_solid()) {
                        copy_meta(sheet, res);
                        return res;
                    }
                }
            } catch (const std::exception&) {
            }
        }
    }

    std::vector<BRep> sides;
    if (front > tolerance)
        sides.push_back(sheet_one_side(sheet, front, sharp, tolerance));
    if (back > tolerance)
        sides.push_back(sheet_one_side(flipped_sheet(sheet), back, sharp, tolerance));
    BRep res = sides.size() == 2 ? bop_op(sides[0], sides[1], bop::Operation::Union) : std::move(sides[0]);
    require(res.face_count() > 0 && res.is_solid(), "Sheet thickening did not construct a valid closed solid");
    copy_meta(sheet, res);
    return res;
}

BRep grown_convex_polyhedron(const BRep& source, double distance, double tolerance) {
    for (int f = 0; f < source.face_count(); ++f)
        require(recognized_face_surface(source, f).kind() == Surface::Kind::Plane, "Not an all-planar polyhedron");
    BRep res = grown_polytope_or_drilled(source, distance, tolerance);
    copy_meta(source, res);
    return res;
}

}
