#pragma once
#include <future>
#include <mutex>
#include "benchy_data.h"
#include "brep_make.h"

namespace benchy_case {

using namespace laika_cpp;

static std::mutex g_benchy_fail_mtx;
static BRep bop_op(const BRep& a, const BRep& b, bop::Operation o) {
    bop::Report report;
    BRep r = bop::apply(a, b, o, 0.0, &report);
    if (!report.failure.empty()) {
        std::lock_guard<std::mutex> lk(g_benchy_fail_mtx);
        if (g_failure.empty())
            g_failure = report.failure;
    }
    return r;
}
static BRep U(const BRep& a, const BRep& b) { return bop_op(a, b, bop::Operation::Union); }
static BRep I(const BRep& a, const BRep& b) { return bop_op(a, b, bop::Operation::Intersection); }
static BRep D(const BRep& a, const BRep& b) { return bop_op(a, b, bop::Operation::Difference); }

static Point P(const Vector& v) { return Point(v[0], v[1], v[2]); }
static Vector V(const Point& p) { return Vector(p[0], p[1], p[2]); }

static NurbsCurve make_nurbs_curve(int deg, const double* knots_on, int ncv, const double* cv4) {
    bool rat = false;
    for (int i = 0; i < ncv; ++i)
        if (std::abs(cv4[4 * i + 3] - 1.0) > 1e-15) rat = true;
    NurbsCurve c(3, rat, deg + 1, ncv);
    c.m_nurbsknot.assign(knots_on, knots_on + (deg + ncv - 1));
    for (int i = 0; i < ncv; ++i) {
        if (rat)
            c.set_cv_4d(i, cv4[4 * i], cv4[4 * i + 1], cv4[4 * i + 2], cv4[4 * i + 3]);
        else
            c.set_cv(i, Point(cv4[4 * i], cv4[4 * i + 1], cv4[4 * i + 2]));
    }
    return c;
}

static NurbsCurve unpack_curve(const benchy_data::PackedCurve& m, const double* K, const double* CV) {
    return make_nurbs_curve(m.deg, K + m.k_off, m.ncv, CV + m.cv_off);
}

static NurbsSurface make_nurbs_surface(int du, int dv, const double* ku_on, const double* kv_on, int nu, int nv, const double* cv4) {
    bool rat = false;
    for (int i = 0; i < nu * nv; ++i)
        if (std::abs(cv4[4 * i + 3] - 1.0) > 1e-15) rat = true;
    NurbsSurface s;
    s.create_raw(3, rat, du + 1, dv + 1, nu, nv);
    s.m_nurbsknot[0].assign(ku_on, ku_on + (du + nu - 1));
    s.m_nurbsknot[1].assign(kv_on, kv_on + (dv + nv - 1));
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            const double* q = cv4 + 4 * (i * nv + j);
            if (rat)
                s.set_cv_4d(i, j, q[0], q[1], q[2], q[3]);
            else
                s.set_cv(i, j, Point(q[0], q[1], q[2]));
        }
    return s;
}

static NurbsSurface unpack_surface(const benchy_data::PackedSurf& m, const double* KU, const double* KV, const double* CV) {
    return make_nurbs_surface(m.du, m.dv, KU + m.ku_off, KV + m.kv_off, m.nu, m.nv, CV + m.cv_off);
}

static NurbsCurve extend_curve(NurbsCurve c, bool at_start, double delta) {
    auto [d0, d1] = c.domain();
    if (!c.extend(at_start ? d0 - delta : d0, at_start ? d1 : d1 + delta))
        throw std::runtime_error("benchy: NurbsCurve::extend failed");
    return c;
}

static NurbsSurface extend_surface_dir(NurbsSurface s, int dir, double pad0, double pad1) {
    const auto [d0, d1] = s.domain(dir);
    const int other = 1 - dir, size = s.cv_size();
    NurbsCurve crv(size * s.m_cv_count[other], false, s.m_order[dir], s.m_cv_count[dir]);
    crv.m_nurbsknot = s.m_nurbsknot[dir];
    double* dst = crv.m_cv.data();
    for (int i = 0; i < s.m_cv_count[dir]; ++i)
        for (int j = 0; j < s.m_cv_count[other]; ++j, dst += size)
            std::copy_n(&s.m_cv[dir ? j * s.m_cv_stride[0] + i * s.m_cv_stride[1] : i * s.m_cv_stride[0] + j * s.m_cv_stride[1]], size, dst);
    if (!crv.extend(d0 - pad0, d1 + pad1))
        throw std::runtime_error("benchy: surface extend failed");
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
    return s;
}

static Curve arc_curve(const Point& c, Vector ux, Vector uy, double r, double a0, double a1, bool rev = false) {
    ux = ux.normalized();
    uy = uy.normalized();
    if (!rev) return Curve::circle(c, ux, uy, r, a0, a1);
    Vector rx = ux * std::cos(a1) + uy * std::sin(a1);
    Vector ry = ux * std::sin(a1) - uy * std::cos(a1);
    return Curve::circle(c, rx, ry, r, 0.0, a1 - a0);
}

static NurbsCurve quad_arc_nurbs(const Point& c, Vector ux, Vector uy, double r, double angle) {
    ux = ux.normalized();
    uy = uy.normalized();
    Vector e0 = ux;
    Vector e1 = ux * std::cos(angle) + uy * std::sin(angle);
    Vector eh = (e0 + e1).normalized();
    double w1 = eh.dot(e0);
    Point p0 = c + e0 * r, p1 = c + eh * (r / w1), p2 = c + e1 * r;
    NurbsCurve crv(3, true, 3, 3);
    crv.m_nurbsknot = {0.0, 0.0, angle, angle};
    crv.set_cv_4d(0, p0[0], p0[1], p0[2], 1.0);
    crv.set_cv_4d(1, p1[0] * w1, p1[1] * w1, p1[2] * w1, w1);
    crv.set_cv_4d(2, p2[0], p2[1], p2[2], 1.0);
    return crv;
}

static NurbsCurve rev_nurbs(NurbsCurve c) {
    c.reverse();
    return c;
}

static Curve rev_curve(const Curve& c) {
    if (c.kind() == Curve::Kind::Line) {
        auto [t0, t1] = c.domain();
        return Curve::line(c.point_at(t1), c.point_at(t0));
    }
    if (c.kind() == Curve::Kind::Circle) {
        auto [t0, t1] = c.domain();
        return arc_curve(c.origin(), c.x(), c.y(), c.radius(), t0, t1, true);
    }
    NurbsCurve n = c.nurbs();
    n.reverse();
    return Curve(n);
}

static Point c_start(const Curve& c) { return c.point_at(c.domain().first); }
static Point c_end(const Curve& c) { return c.point_at(c.domain().second); }
static Point c_mid(const Curve& c) {
    auto [a, b] = c.domain();
    return c.point_at(0.5 * (a + b));
}

static NurbsSurface ruled_between(const NurbsCurve& c0, const NurbsCurve& c1) {
    const int nu = c0.cv_count();
    const bool rat = c0.is_rational() || c1.is_rational();
    NurbsSurface s;
    s.create_raw(3, rat, c0.order(), 2, nu, 2);
    s.m_nurbsknot[0] = c0.m_nurbsknot;
    s.m_nurbsknot[1] = {0.0, 1.0};
    for (int i = 0; i < nu; ++i) {
        double x0, y0, z0, w0, x1, y1, z1, w1;
        c0.get_cv_4d(i, x0, y0, z0, w0);
        c1.get_cv_4d(i, x1, y1, z1, w1);
        if (rat) {
            s.set_cv_4d(i, 0, x0, y0, z0, w0);
            s.set_cv_4d(i, 1, x1, y1, z1, w1);
        } else {
            s.set_cv(i, 0, Point(x0, y0, z0));
            s.set_cv(i, 1, Point(x1, y1, z1));
        }
    }
    return s;
}

static BRep trimmed_nurbs_face(const NurbsSurface& surface, const std::vector<Curve>& raw_loop, double tol = 1e-5) {
    std::vector<Curve> loop = raw_loop;
    if (loop.size() == 1) {
        NurbsCurve n = loop[0].nurbs();
        auto [t0, t1] = n.domain();
        auto [a, b] = n.split(0.5 * (t0 + t1));
        loop = {Curve(a), Curve(b)};
    }
    BRep b;
    b.name = "trimmed_face";
    int si = b.add_surface(Surface(surface));
    int m = static_cast<int>(loop.size());
    std::vector<int> verts(m);
    std::vector<Point> uvs(m);
    for (int i = 0; i < m; ++i) {
        Point p = c_start(loop[i]);
        verts[i] = b.add_vertex(p, tol);
        auto [u, v] = surface.closest_parameters(p);
        uvs[i] = Point(u, v, 0.0);
    }
    std::vector<brep_make::Use> uses;
    for (int i = 0; i < m; ++i) {
        int ni = (i + 1) % m;
        int ei = b.add_edge(b.add_curve_3d(loop[i]), verts[i], verts[ni], tol);
        uses.push_back({ei, BRepOrientation::Forward, uvs[i], uvs[ni], false});
    }
    b.add_shell({brep_make::face(b, si, {uses}, tol)});
    return b;
}

static NurbsSurface hull_surface(double sign) {
    std::vector<double> cv4(12 * 6 * 4);
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 6; ++j) {
            const double* p = &benchy_data::HULL[3 * (i * 6 + j)];
            double* q = &cv4[4 * (i * 6 + j)];
            q[0] = p[0];
            q[1] = sign * p[1];
            q[2] = p[2];
            q[3] = 1.0;
        }
    return make_nurbs_surface(3, 3, benchy_data::HULL_KU, benchy_data::HULL_KV, 12, 6, cv4.data());
}

static NurbsSurface well_surface(double sign) {
    std::vector<double> cv4(16 * 8 * 4);
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j < 8; ++j) {
            const double* p = &benchy_data::WELL[3 * (i * 8 + j)];
            double* q = &cv4[4 * (i * 8 + j)];
            q[0] = p[0];
            q[1] = sign * p[1];
            q[2] = p[2];
            q[3] = 1.0;
        }
    NurbsSurface s = make_nurbs_surface(3, 3, benchy_data::WELL_KU, benchy_data::WELL_KV, 16, 8, cv4.data());
    s = extend_surface_dir(s, 0, 0.025, 0.1);
    s = extend_surface_dir(s, 1, 0.05, 0.1);
    return s;
}

struct HalfPlane {
    std::array<double, 3> n;
    double d;
};

static BRep cell(const std::vector<HalfPlane>& planes, const Point& inside) {
    struct UnitP {
        Vector n;
        double d;
    };
    std::vector<UnitP> unit_p;
    const Vector vin = V(inside);
    for (const auto& hp : planes) {
        Vector v(hp.n[0], hp.n[1], hp.n[2]);
        double l = v.magnitude();
        v = v * (1.0 / l);
        double d = hp.d / l;
        if (v.dot(vin) - d > 0.0) {
            v = v * -1.0;
            d = -d;
        }
        unit_p.push_back({v, d});
    }
    std::vector<Point> points;
    std::vector<std::vector<int>> on(unit_p.size());
    for (size_t a = 0; a < unit_p.size(); ++a)
        for (size_t b = a + 1; b < unit_p.size(); ++b)
            for (size_t c = b + 1; c < unit_p.size(); ++c) {
                const Vector &na = unit_p[a].n, &nb = unit_p[b].n, &nc = unit_p[c].n;
                double det = na.dot(nb.cross(nc));
                if (std::abs(det) < 1e-9) continue;
                Vector pv = (nb.cross(nc) * unit_p[a].d + nc.cross(na) * unit_p[b].d + na.cross(nb) * unit_p[c].d) * (1.0 / det);
                bool ok = true;
                for (const auto& up : unit_p)
                    if (up.n.dot(pv) - up.d > 1e-9) {
                        ok = false;
                        break;
                    }
                if (!ok) continue;
                Point pt = P(pv);
                int k = -1;
                for (size_t i = 0; i < points.size(); ++i)
                    if (points[i].distance(pt) < 1e-9) {
                        k = static_cast<int>(i);
                        break;
                    }
                if (k < 0) {
                    points.push_back(pt);
                    k = static_cast<int>(points.size()) - 1;
                }
                for (size_t f : {a, b, c})
                    if (std::find(on[f].begin(), on[f].end(), k) == on[f].end())
                        on[f].push_back(k);
            }
    std::vector<BRep> sheets;
    for (size_t f = 0; f < unit_p.size(); ++f) {
        const auto& ids = on[f];
        if (ids.size() < 3) continue;
        Vector c(0, 0, 0);
        for (int id : ids) c += V(points[id]);
        c = c * (1.0 / static_cast<double>(ids.size()));
        Vector u = (V(points[ids[0]]) - c).normalized();
        Vector w = unit_p[f].n.cross(u);
        std::vector<int> ord = ids;
        std::sort(ord.begin(), ord.end(), [&](int ia, int ib) {
            Vector pa = V(points[ia]) - c, pb = V(points[ib]) - c;
            return std::atan2(pa.dot(w), pa.dot(u)) < std::atan2(pb.dot(w), pb.dot(u));
        });
        std::vector<Point> poly;
        for (int id : ord) poly.push_back(points[id]);
        sheets.push_back(brep_sweep::face(brep_sweep::polygon(poly), {}, 1e-6));
    }
    return brep_sew::solid(sheets, 1e-5);
}

static BRep extrude_curves(const std::vector<Curve>& profile, const Vector& dir, double len, double tol = 1e-5, const std::vector<std::vector<Curve>>& holes = {}) {
    return brep_sweep::extrude(brep_sweep::face(profile, holes, tol), dir.normalized() * len, tol);
}

static BRep fillet_points(const BRep& body, const std::vector<Point>& picks, double radius, double pick_tol = 2e-3) {
    std::vector<int> eids;
    for (const Point& p : picks) {
        int eid = brep_edge_frame::edge_at(body, p, pick_tol);
        if (std::find(eids.begin(), eids.end(), eid) == eids.end())
            eids.push_back(eid);
    }
    std::vector<brep_fillet::Edge> req;
    for (int e : eids) req.push_back({e, radius});
    return brep_fillet::fillet(body, req);
}

static std::array<double, 6> solid_box(const BRep& b) {
    std::array<double, 6> box = {1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
    auto add = [&](const Point& p) {
        for (int d = 0; d < 3; ++d) {
            box[d] = std::min(box[d], p[d]);
            box[3 + d] = std::max(box[3 + d], p[d]);
        }
    };
    for (const auto& v : b.m_vertices) add(v.point);
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated || b.m_edges[e].curve_3d_index < 0) continue;
        Curve c = b.edge_curve(e);
        auto [t0, t1] = c.domain();
        for (int k = 1; k < 8; ++k) add(c.point_at(t0 + (t1 - t0) * k / 8.0));
    }
    return box;
}

static bool boxes_overlap(const std::array<double, 6>& a, const std::array<double, 6>& b, double pad = 1e-3) {
    for (int d = 0; d < 3; ++d)
        if (a[d] - pad > b[3 + d] || b[d] - pad > a[3 + d]) return false;
    return true;
}

static void append_disjoint_solid(BRep& dst, const BRep& src) {
    const int s_off = static_cast<int>(dst.m_surfaces.size());
    const int c3_off = static_cast<int>(dst.m_curves_3d.size());
    const int c2_off = static_cast<int>(dst.m_curves_2d.size());
    const int v_off = static_cast<int>(dst.m_vertices.size());
    const int e_off = static_cast<int>(dst.m_edges.size());
    const int w_off = static_cast<int>(dst.m_wires.size());
    const int f_off = static_cast<int>(dst.m_faces.size());
    const int sh_off = static_cast<int>(dst.m_shells.size());

    dst.m_surfaces.insert(dst.m_surfaces.end(), src.m_surfaces.begin(), src.m_surfaces.end());
    dst.m_curves_3d.insert(dst.m_curves_3d.end(), src.m_curves_3d.begin(), src.m_curves_3d.end());
    dst.m_curves_2d.insert(dst.m_curves_2d.end(), src.m_curves_2d.begin(), src.m_curves_2d.end());
    dst.m_vertices.insert(dst.m_vertices.end(), src.m_vertices.begin(), src.m_vertices.end());

    for (BRepEdge e : src.m_edges) {
        if (e.curve_3d_index >= 0) e.curve_3d_index += c3_off;
        e.start_vertex += v_off;
        e.end_vertex += v_off;
        for (auto& pc : e.pcurves) {
            pc.surface_index += s_off;
            if (pc.curve_2d_index >= 0) pc.curve_2d_index += c2_off;
            if (pc.curve_2d_index_2 >= 0) pc.curve_2d_index_2 += c2_off;
        }
        dst.m_edges.push_back(std::move(e));
    }
    for (BRepWire w : src.m_wires) {
        for (auto& r : w.edges) r.index += e_off;
        dst.m_wires.push_back(std::move(w));
    }
    for (BRepFace f : src.m_faces) {
        f.surface_index += s_off;
        for (auto& r : f.wires) r.index += w_off;
        dst.m_faces.push_back(std::move(f));
    }
    for (BRepShell sh : src.m_shells) {
        for (auto& r : sh.faces) r.index += f_off;
        dst.m_shells.push_back(std::move(sh));
    }
    for (BRepSolid sol : src.m_solids) {
        for (auto& r : sol.shells) r.index += sh_off;
        dst.m_solids.push_back(std::move(sol));
    }
}

static std::vector<BRep> pack_disjoint_batches(const std::vector<BRep>& parts) {
    std::vector<std::array<double, 6>> boxes;
    boxes.reserve(parts.size());
    for (const auto& p : parts) boxes.push_back(solid_box(p));
    std::vector<std::vector<size_t>> groups;
    for (size_t i = 0; i < parts.size(); ++i) {
        bool placed = false;
        for (auto& g : groups) {
            bool clash = false;
            for (size_t j : g)
                if (boxes_overlap(boxes[i], boxes[j], 2e-3)) {
                    clash = true;
                    break;
                }
            if (!clash) {
                g.push_back(i);
                placed = true;
                break;
            }
        }
        if (!placed) groups.push_back({i});
    }
    std::vector<BRep> out;
    for (const auto& g : groups) {
        BRep batch = parts[g[0]];
        for (size_t k = 1; k < g.size(); ++k) append_disjoint_solid(batch, parts[g[k]]);
        out.push_back(std::move(batch));
    }
    return out;
}

static BRep subtract_all(BRep target, const std::vector<BRep>& cutters) {
    for (const BRep& batch : pack_disjoint_batches(cutters))
        target = D(target, batch);
    return target;
}

static BRep union_all(std::vector<BRep> parts) {
    parts = pack_disjoint_batches(parts);
    while (parts.size() > 1) {
        std::vector<BRep> next;
        for (size_t i = 0; i + 1 < parts.size(); i += 2)
            next.push_back(U(parts[i], parts[i + 1]));
        if (parts.size() % 2 == 1) next.push_back(std::move(parts.back()));
        parts = std::move(next);
    }
    return parts[0];
}

// ─────────────────────────────── glyphs ───────────────────────────────

static std::vector<BRep> build_glyph_cutters(
    int glyph_count,
    const int* glyph_off,
    const int* loop_off,
    const benchy_data::PackedCurve* meta,
    const double* K,
    const double* CV,
    const Vector& dir,
    double len) {
    std::vector<BRep> out;
    out.reserve(glyph_count);
    for (int g = 0; g < glyph_count; ++g) {
        int l0 = glyph_off[g], l1 = glyph_off[g + 1];
        std::vector<std::vector<Curve>> loops;
        for (int l = l0; l < l1; ++l) {
            int c0 = loop_off[l], c1 = loop_off[l + 1];
            std::vector<NurbsCurve> raw;
            for (int c = c0; c < c1; ++c) raw.push_back(unpack_curve(meta[c], K, CV));
            // Snap consecutive endpoints so loop closes cleanly
            int m = static_cast<int>(raw.size());
            std::vector<Curve> crvs;
            crvs.reserve(m);
            for (int i = 0; i < m; ++i) {
                Point next_start = raw[(i + 1) % m].point_at_start();
                NurbsCurve& cur = raw[i];
                if (cur.degree() == 1 && !cur.is_rational() && cur.cv_count() == 2) {
                    crvs.push_back(Curve::line(cur.get_cv(0), next_start));
                } else {
                    double x, y, z, w;
                    cur.get_cv_4d(cur.cv_count() - 1, x, y, z, w);
                    cur.set_cv_4d(cur.cv_count() - 1, next_start[0] * w, next_start[1] * w, next_start[2] * w, w);
                    Curve rec = Curve::recognized(cur, 1e-8);
                    crvs.push_back(rec);
                }
            }
            loops.push_back(std::move(crvs));
        }
        std::vector<std::vector<Curve>> holes(loops.begin() + 1, loops.end());
        out.push_back(extrude_curves(loops[0], dir, len, 1e-4, holes));
    }
    return out;
}

// ─────────────────────────────── deck well & hawse ───────────────────────────────

static BRep inner_stern_limit() {
    static const double k_on[8] = {
        0.292540530324, 0.292540530324, 0.292540530324,
        0.33885526461,  0.33885526461,
        0.342134843652, 0.342134843652, 0.342134843652
    };
    static const double cv4[6 * 4] = {
        -26.70258992952, -20.0, 9.206513678876, 1.0,
        -26.83408351714, -20.0, 9.63482338652,  1.0,
        -26.95363770071, -20.0, 10.0611412883,  1.0,
        -27.06733654718, -20.0, 10.515530330814, 1.0,
        -27.07479441425, -20.0, 10.545592715886, 1.0,
        -27.08219182292, -20.0, 10.575669545068, 1.0
    };
    NurbsCurve profile = extend_curve(make_nurbs_curve(3, k_on, 6, cv4), false, 0.05);
    Point low = profile.point_at_start(), top = profile.point_at_end();
    Point centre(-25.746626656513858, -20.0, 9.500000000012);
    Point deck(centre[0], -20.0, 8.5), right(40.0, -20.0, 8.5), right_top(40.0, -20.0, 60.0), clearance(top[0], -20.0, 60.0);
    double a0 = std::atan2(low[2] - centre[2], low[0] - centre[0]);
    double a1 = -PI / 2.0;
    Curve arc = arc_curve(centre, Vector(1, 0, 0), Vector(0, 0, 1), 1.0, a0, a1, true);
    return extrude_curves({
        Curve::line(right, deck),
        arc,
        Curve(profile),
        Curve::line(top, clearance),
        Curve::line(clearance, right_top),
        Curve::line(right_top, right)
    }, Vector(0, 1, 0), 40.0, 1e-5);
}

static BRep build_well() {
    auto half = [](double sign) {
        NurbsSurface side = well_surface(sign);
        NurbsSurface back = side;
        for (int i = 0; i < back.cv_count(0); ++i)
            for (int j = 0; j < back.cv_count(1); ++j) {
                Point p = back.get_cv(i, j);
                back.set_cv(i, j, Point(p[0], -20.0 * sign, p[2]));
            }
        auto bridge = [&](const NurbsCurve& c) {
            NurbsCurve q = c;
            for (int i = 0; i < q.cv_count(); ++i) {
                Point p = q.get_cv(i);
                q.set_cv(i, Point(p[0], -20.0 * sign, p[2]));
            }
            return brep_sew::face(ruled_between(c, q), 1e-6);
        };
        auto [u0, u1] = side.domain(0);
        auto [v0, v1] = side.domain(1);
        return brep_sew::solid({
            brep_sew::face(side, 1e-6),
            brep_sew::face(back, 1e-6),
            bridge(side.iso_curve(1, u0)), // u = u0 (iso along v: dir=1, c=u0! Wait: check iso_curve convention!)
            bridge(side.iso_curve(1, u1)),
            bridge(side.iso_curve(0, v0)),
            bridge(side.iso_curve(0, v1))
        }, 1e-5);
    };
    return I(I(half(1.0), half(-1.0)), inner_stern_limit());
}

static NurbsCurve iso_u(const NurbsSurface& s, double u) { return s.iso_curve(1, u); }
static NurbsCurve iso_v(const NurbsSurface& s, double v) { return s.iso_curve(0, v); }

static Vector outward_normal_at(const BRep& body, int f_idx, const Point& p) {
    const Surface& s = body.m_surfaces[body.m_faces[f_idx].surface_index];
    auto [u, v] = s.closest_parameters(p);
    double sign = body.face_orientation(f_idx) == BRepOrientation::Forward ? 1.0 : -1.0;
    return s.normal_at(u, v) * sign;
}

static std::vector<BRep> hawse_bridge_tools() {
    std::vector<BRep> result;
    const Vector direction = Vector(-0.2872068857610172, 0.0, 0.9578685738510571) * 3.0;
    const Xform shift = Xform::translation(direction[0], direction[1], direction[2]);
    for (int b_idx = 0; b_idx < benchy_data::HAWSE_BRIDGE_COUNT; ++b_idx) {
        NurbsSurface surface = unpack_surface(
            benchy_data::HAWSE_BRIDGE_META[b_idx],
            benchy_data::HAWSE_BRIDGE_KU,
            benchy_data::HAWSE_BRIDGE_KV,
            benchy_data::HAWSE_BRIDGE_CV);
        NurbsSurface top = surface.transformed(shift);
        auto [u0, u1] = surface.domain(0);
        auto [v0, v1] = surface.domain(1);
        NurbsCurve contact = iso_v(surface, v0);
        Vector inward(0.0, contact.point_at(u0)[1] < 0.0 ? 1.0 : -1.0, 0.0);
        NurbsCurve contact_in = contact;
        contact_in.transform(Xform::translation(inward[0], inward[1], inward[2]));
        NurbsSurface floor = ruled_between(contact, contact_in);
        NurbsSurface floor_top = floor.transformed(shift);
        std::vector<BRep> faces = {
            brep_sew::face(surface, 1e-6),
            brep_sew::face(top, 1e-6),
            brep_sew::face(floor, 1e-6),
            brep_sew::face(floor_top, 1e-6)
        };
        for (const NurbsCurve& c : {
                 iso_u(surface, u0),
                 iso_u(surface, u1),
                 iso_v(surface, v1),
                 iso_u(floor, u0),
                 iso_u(floor, u1),
                 iso_v(floor, 1.0)
             }) {
            NurbsCurve cs = c;
            cs.transform(shift);
            faces.push_back(brep_sew::face(ruled_between(c, cs), 1e-6));
        }
        result.push_back(brep_sew::solid(faces, 1e-5));
    }
    return result;
}

static BRep bow_extended_support() {
    auto mk_bow_curve = [](const double* knots_on, int ncv, const double* up3, const double* down3, double t) {
        NurbsCurve c(3, false, 4, ncv);
        c.m_nurbsknot.assign(knots_on, knots_on + (ncv + 2));
        for (int i = 0; i < ncv; ++i)
            c.set_cv(i, Point(
                up3[3 * i + 0] + t * (down3[3 * i + 0] - up3[3 * i + 0]),
                up3[3 * i + 1] + t * (down3[3 * i + 1] - up3[3 * i + 1]),
                up3[3 * i + 2] + t * (down3[3 * i + 2] - up3[3 * i + 2])));
        return c;
    };
    std::vector<std::vector<Curve>> sections;
    for (double t : {-4.0, 5.0}) {
        NurbsCurve side = extend_curve(
            mk_bow_curve(benchy_data::BOW_SIDE_KNOTS, benchy_data::BOW_SIDE_UPPER_N, benchy_data::BOW_SIDE_UPPER, benchy_data::BOW_SIDE_LOWER, t),
            false, 0.01);
        NurbsCurve mirror = extend_curve(
            mk_bow_curve(benchy_data::BOW_PORT_KNOTS, benchy_data::BOW_PORT_UPPER_N, benchy_data::BOW_PORT_UPPER, benchy_data::BOW_PORT_LOWER, t),
            false, 0.01);
        NurbsCurve nose = mk_bow_curve(benchy_data::BOW_NOSE_KNOTS, benchy_data::BOW_NOSE_UPPER_N, benchy_data::BOW_NOSE_UPPER, benchy_data::BOW_NOSE_LOWER, t);
        Curve cap = Curve::line(side.point_at_end(), mirror.point_at_end());
        sections.push_back({Curve(side), cap, Curve(rev_nurbs(mirror)), Curve(rev_nurbs(nose))});
    }
    return brep_sweep::loft(sections[0], sections[1], 1e-4);
}

static std::pair<BRep, BRep> continuous_rails() {
    const double xmin = -29.17649931161, xmax = 34.0;
    const Vector big(-57.94942370201, -330.6868313859, 0.0);
    const Vector mid(6.268561066884, 25.512539121029, 0.0);
    const Vector stern(-27.05649931161, -9.120436814916, 0.0);
    const double rb = 320.92692986437, rm = 41.01497309429, rs = 2.12;
    auto tangent = [](const Vector& a, double r, const Vector& b) { return a + (b - a).normalized() * r; };
    const Vector join = tangent(big, rb, mid);
    const Vector rear = tangent(big, rb, stern);
    const Vector front_pt(xmax, mid[1] - std::sqrt(rm * rm - (xmax - mid[0]) * (xmax - mid[0])), 0.0);
    const Vector start(xmin, stern[1], 0.0);
    auto xy_arc = [](const Vector& c, double r, const Vector& a, const Vector& b) {
        double aa = std::atan2(a[1] - c[1], a[0] - c[0]);
        double bb = std::atan2(b[1] - c[1], b[0] - c[0]);
        if (bb - aa > PI) aa += 2.0 * PI;
        if (aa - bb > PI) bb += 2.0 * PI;
        Point cp(c[0], c[1], 8.0);
        if (bb > aa) return arc_curve(cp, Vector(1, 0, 0), Vector(0, 1, 0), r, aa, bb, false);
        return arc_curve(cp, Vector(1, 0, 0), Vector(0, 1, 0), r, bb, aa, true);
    };
    std::vector<Curve> side = {
        xy_arc(stern, rs, start, rear),
        xy_arc(big, rb, rear, join),
        xy_arc(mid, rm, join, front_pt)
    };
    auto mirror_y = [](const Curve& c) {
        if (c.kind() == Curve::Kind::Circle) {
            Point o = c.origin();
            Vector x = c.x(), y = c.y();
            auto [t0, t1] = c.domain();
            return arc_curve(Point(o[0], -o[1], o[2]), Vector(x[0], -x[1], x[2]), Vector(y[0], -y[1], y[2]), c.radius(), t0, t1, true);
        }
        NurbsCurve n = c.nurbs();
        n.transform(Xform::scale_xyz(1.0, -1.0, 1.0));
        n.reverse();
        return Curve(n);
    };
    std::vector<Curve> profile = side;
    profile.push_back(Curve::line(Point(front_pt[0], front_pt[1], 8.0), Point(front_pt[0], -front_pt[1], 8.0)));
    for (int i = static_cast<int>(side.size()) - 1; i >= 0; --i)
        profile.push_back(mirror_y(side[i]));
    profile.push_back(Curve::line(Point(start[0], -start[1], 8.0), Point(start[0], start[1], 8.0)));
    BRep outside = extrude_curves(profile, Vector(0, 0, 1), 24.0, 1e-5);

    const double cx = -23.0812226811, cz = 113.72480466156, radius = 103.08213815102;
    const Vector n(-0.8167244002192078, 0.0, 0.5770279491381468);
    auto p = [](double x, double z) { return Vector(x, -20.0, z); };
    auto xz_circle = [](const Vector& c, double r, const Vector& a, const Vector& b) {
        double aa = std::atan2(a[2] - c[2], a[0] - c[0]);
        double bb = std::atan2(b[2] - c[2], b[0] - c[0]);
        if (bb > aa) return arc_curve(P(c), Vector(1, 0, 0), Vector(0, 0, 1), r, aa, bb, false);
        return arc_curve(P(c), Vector(1, 0, 0), Vector(0, 0, 1), r, bb, aa, true);
    };
    auto contour = [&](double d, double r, double round, const Vector& centre) {
        Vector foot = centre - n * (n.dot(centre) - (d + round));
        double offset = std::sqrt((r - round) * (r - round) - (n.dot(centre) - (d + round)) * (n.dot(centre) - (d + round)));
        Vector fillet = foot + Vector(-n[2], 0.0, n[0]) * offset;
        Vector jn = centre + (fillet - centre).normalized() * r;
        Vector end = fillet - n * round;
        Vector left = p(xmin, cz - std::sqrt(r * r - (xmin - cx) * (xmin - cx)));
        Vector right = p(xmax, (d - n[0] * xmax) / n[2]);
        return std::vector<Curve>{
            xz_circle(centre, r, left, jn),
            xz_circle(fillet, round, jn, end),
            Curve::line(P(end), P(right))
        };
    };
    std::vector<Curve> top = contour(4.4026905107586485, radius, 2.0, p(cx, cz));
    std::vector<Curve> bottom = contour(2.7026905107585595, radius + 1.7, 3.0, p(cx, cz));
    const Vector front(-0.28720688576101716, 0.0, 0.9578685738510573);
    auto extend_front = [&](std::vector<Curve>& curves, const Vector& c, double r, double d) {
        Curve last = curves.back();
        curves.pop_back();
        Point st = c_start(last);
        curves.push_back(Curve::line(st, P(c + n * r)));
        curves.push_back(xz_circle(c, r, c + n * r, c + front * r));
        curves.push_back(Curve::line(P(c + front * r), P(p(xmax, (d - front[0] * xmax) / front[2]))));
    };
    extend_front(top, p(10.797214604128387, 19.446266249520868), 2.0, 17.52593293781024);
    extend_front(bottom, p(11.538404141692, 18.415722719741), 1.5, 15.8259329378074);

    std::vector<Curve> band_crvs = top;
    band_crvs.push_back(Curve::line(c_end(top.back()), c_end(bottom.back())));
    for (int i = static_cast<int>(bottom.size()) - 1; i >= 0; --i)
        band_crvs.push_back(rev_curve(bottom[i]));
    band_crvs.push_back(Curve::line(c_start(bottom[0]), c_start(top[0])));
    BRep band = I(outside, extrude_curves(band_crvs, Vector(0, 1, 0), 40.0, 1e-5));

    BRep aft_space = cell({
        {{1, 0, 0}, -40.0}, {{1, 0, 0}, 6.0},
        {{0, 1, 0}, -40.0}, {{0, 1, 0}, 40.0},
        {{0, 0, 1}, 0.0},   {{0, 0, 1}, 40.0}
    }, Point(0, 0, 20));

    auto make_carrier = [&](const Vector& centre) {
        Vector orig = centre - front * 50.0;
        Vector dir = front.normalized() * 100.0;
        return cyl(79.2, {orig[0], orig[1], orig[2]}, {dir[0], dir[1], dir[2]});
    };
    BRep stbd_support = U(aft_space, make_carrier(Vector(0.5250219254374002, 63.32482544083301, 18.245162074951487)));
    BRep port_support = U(aft_space, make_carrier(Vector(-1.604318518721385, -63.00761345551, 17.662476605839352)));
    band = I(band, stbd_support);
    band = I(band, U(aft_space, bow_extended_support()));

    auto rim_picks = [&](const BRep& body, bool is_top) {
        std::vector<Point> picks;
        for (int e = 0; e < body.edge_count(); ++e) {
            if (body.m_edges[e].degenerated || body.m_edges[e].curve_3d_index < 0) continue;
            Curve crv = body.edge_curve(e);
            Point a = c_start(crv), b = c_end(crv);
            if (std::abs(a[0] - xmax) < 1e-7 && std::abs(b[0] - xmax) < 1e-7) continue;
            if (std::abs(a[0] - b[0]) < 1e-7 && std::abs(a[1] - b[1]) < 1e-7) continue;
            auto sides = body.edge_faces(e);
            if (sides.size() != 2 || sides[0].index == sides[1].index) continue;
            Point m = c_mid(crv);
            Vector n0 = outward_normal_at(body, sides[0].index, m);
            Vector n1 = outward_normal_at(body, sides[1].index, m);
            if (n0.cross(n1).magnitude() < 1e-6) continue;
            bool has_dir = is_top ? (n0[2] > 0.4 || n1[2] > 0.4) : (n0[2] < -0.4 || n1[2] < -0.4);
            if (!has_dir) continue;
            if (std::abs(n0[2]) > 0.4 && std::abs(n1[2]) > 0.4) continue;
            picks.push_back(m);
        }
        return picks;
    };

    BRep top_rounded = fillet_points(band, rim_picks(band, true), 0.2);
    BRep clipped = I(top_rounded, port_support);
    BRep rounded = fillet_points(clipped, rim_picks(clipped, false), 0.2);
    BRep raw = I(band, port_support);
    return {rounded, raw};
}

static BRep thicken_single_nurbs_patch(const NurbsSurface& base, const std::vector<NurbsCurve>& loop_halves, double d0, double d1) {
    NurbsSurface s0 = std::abs(d0) < 1e-12 ? base : base.offset(d0, 1e-5);
    NurbsSurface s1 = std::abs(d1) < 1e-12 ? base : base.offset(d1, 1e-5);
    const int N = 16;
    std::vector<NurbsCurve> c0s, c1s;
    std::vector<Curve> l0, l1;
    for (const NurbsCurve& h : loop_halves) {
        auto [t0, t1] = h.domain();
        std::vector<Point> p0, p1;
        std::vector<double> params;
        for (int k = 0; k <= N; ++k) {
            double t = t0 + (t1 - t0) * k / N;
            Point p = h.point_at(t);
            auto [u, v] = base.closest_parameters(p);
            Point bp = base.point_at(u, v);
            Vector bn = base.normal_at(u, v);
            p0.push_back(s0.closest_point(bp + bn * d0));
            p1.push_back(s1.closest_point(bp + bn * d1));
            params.push_back(double(k) / N);
        }
        c0s.push_back(NurbsCurve::create_interpolated(p0, params));
        c1s.push_back(NurbsCurve::create_interpolated(p1, params));
    }
    int m = static_cast<int>(loop_halves.size());
    for (int i = 0; i < m; ++i) {
        int ni = (i + 1) % m;
        c0s[i].set_cv(c0s[i].cv_count() - 1, c0s[ni].get_cv(0));
        c1s[i].set_cv(c1s[i].cv_count() - 1, c1s[ni].get_cv(0));
        l0.push_back(Curve(c0s[i]));
        l1.push_back(Curve(c1s[i]));
    }
    std::vector<BRep> sheets = {
        trimmed_nurbs_face(s0, l0, 5e-5),
        trimmed_nurbs_face(s1, l1, 5e-5)
    };
    for (int i = 0; i < m; ++i)
        sheets.push_back(brep_sew::face(ruled_between(c0s[i], c1s[i]), 5e-5));
    return brep_sew::solid(sheets, 5e-5);
}

static std::vector<BRep> hawse_bosses() {
    std::vector<BRep> out;
    for (int i = 0; i < benchy_data::HAWSE_OUTLINE_COUNT; ++i) {
        double sign = i == 0 ? -1.0 : 1.0;
        NurbsSurface hull = hull_surface(sign);
        NurbsCurve outline = unpack_curve(benchy_data::HAWSE_OUTLINE_META[i], benchy_data::HAWSE_OUTLINE_K, benchy_data::HAWSE_OUTLINE_CV);
        auto [ot0, ot1] = outline.domain();
        double ulo = 1e300, uhi = -1e300, vlo = 1e300, vhi = -1e300;
        for (int k = 0; k <= 32; ++k) {
            auto [u, v] = hull.closest_parameters(outline.point_at(ot0 + (ot1 - ot0) * k / 32.0));
            ulo = std::min(ulo, u); uhi = std::max(uhi, u);
            vlo = std::min(vlo, v); vhi = std::max(vhi, v);
        }
        auto [du0, du1] = hull.domain(0);
        auto [dv0, dv1] = hull.domain(1);
        hull.trim(0, {std::max(du0, ulo - 0.005), std::min(du1, uhi + 0.005)});
        hull.trim(1, {std::max(dv0, vlo - 0.01), std::min(dv1, vhi + 0.01)});
        Point centre(24.198656672801327, sign * 4.574626653109219, 20.86803163687767);
        auto [cu, cv] = hull.closest_parameters(centre);
        Vector normal = hull.normal_at(cu, cv);
        Vector axis(0.7071067811866493, sign * 0.6984011233336535, -0.11061587104094556);
        double dir = normal.dot(axis) > 0.0 ? 1.0 : -1.0;
        auto [h0, h1] = outline.split(0.5 * (ot0 + ot1));
        out.push_back(thicken_single_nurbs_patch(hull, {h0, h1}, -0.2 * dir, 0.3 * dir));
    }
    return out;
}

// ─────────────────────────────── native roof ───────────────────────────────

namespace roof_impl {

struct ProfileDef {
    std::array<double, 3> axis;
    std::array<std::array<double, 3>, 2> centres;
    std::array<std::array<double, 3>, 3> points;
    std::array<double, 2> range;
};

static const ProfileDef PROFILES[4] = {
    {{6e-17, -1.0, 1e-17},
     {{{-8.428416358939, -3.6e-16, 34.397857471972003}, {-8.333550022989, -3.4284721542837e-16, 35.543937913435002}}},
     {{{-7.678673365208, 0.0, 34.417490183203}, {-8.366547009406, 0.0, 35.145301238144}, {-8.731708502336, 0.0, 35.505599612427}}},
     {-7.169184668183, 7.169184668183}},
    {{-0.993736852162, -0.05771709207863, -0.09568597565356},
     {{{-3.028409684358, 8.664899580118, 34.917818974928}, {-3.1301416402483437, 8.53052219589798, 36.055401203938963}}},
     {{{-2.9868214257854229, 7.9163109257827573, 34.937451686159271}, {-3.0947566121066235, 8.5772621556266539, 35.659720428630401}, {-3.1531221898566777, 8.9298553875626503, 36.053188428688394}}},
     {-15.756595768258833, 4.2493314116828218}},
    {{0.993736852162, -0.05771709207863, 0.09568597565356},
     {{{-3.028409684358, -8.664899580118, 34.917818974928}, {-3.1301416402483437, -8.53052219589798, 36.055401203938963}}},
     {{{-2.9868214257778281, -7.916310925782641, 34.937451686158376}, {-3.0947566121142041, -8.5772621556267126, 35.659720428631189}, {-3.1531221898642707, -8.9298553875627675, 36.053188428689282}}},
     {-4.2493314116828218, 15.756595768258833}},
    {{6e-17, 1.0, 1e-17},
     {{{13.960188096986, -1.02e-15, 36.553634885505}, {13.761384992045, -1.0193986726038e-15, 37.686320775531}}},
     {{{13.212500096686, -1.7763568394002505e-15, 36.6124792073}, {13.830533898112, -1.7763568394002505e-15, 37.292343074652003}, {14.159543471392, -1.7763568394002505e-15, 37.724659076539}}},
     {-8.3325970349609975, 8.332597034961001}}
};

static Vector vec3(const std::array<double, 3>& a) { return Vector(a[0], a[1], a[2]); }
static Vector roof_normal() { return Vector(-0.09584575252026, 0.0, 0.995396198367).normalized(); }
static constexpr double ROOF_H = 38.797324468046355;

static NurbsCurve project_curve_to_roof(NurbsCurve c) {
    const Vector n = roof_normal();
    for (int i = 0; i < c.cv_count(); ++i) {
        double x, y, z, w;
        c.get_cv_4d(i, x, y, z, w);
        double shift = ROOF_H * w - (n[0] * x + n[1] * y + n[2] * z);
        if (c.is_rational())
            c.set_cv_4d(i, x + n[0] * shift, y + n[1] * shift, z + n[2] * shift, w);
        else
            c.set_cv(i, Point(x + n[0] * shift, y + n[1] * shift, z + n[2] * shift));
    }
    return c;
}

static NurbsSurface project_surface_to_roof(NurbsSurface s) {
    const Vector n = roof_normal();
    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j) {
            double x, y, z, w;
            s.get_cv_4d(i, j, x, y, z, w);
            double shift = ROOF_H * w - (n[0] * x + n[1] * y + n[2] * z);
            if (s.is_rational())
                s.set_cv_4d(i, j, x + n[0] * shift, y + n[1] * shift, z + n[2] * shift, w);
            else
                s.set_cv(i, j, Point(x + n[0] * shift, y + n[1] * shift, z + n[2] * shift));
        }
    return s;
}

static std::vector<NurbsSurface> straight_surfaces() {
    std::vector<NurbsSurface> out;
    const double radii[2] = {0.75, 0.4};
    for (const auto& p : PROFILES) {
        Vector d = vec3(p.axis).normalized();
        for (int i = 0; i < 2; ++i) {
            Vector c = vec3(p.centres[i]), a = vec3(p.points[i]), b = vec3(p.points[i + 1]);
            Vector x = (a - c).normalized();
            Vector y = d.cross(x).normalized();
            Vector q = b - c;
            double angle = std::atan2(q.dot(y), q.dot(x));
            if (angle < 0.0) {
                y = y * -1.0;
                angle = -angle;
            }
            NurbsCurve arc = quad_arc_nurbs(P(c), x, y, radii[i], angle);
            NurbsCurve c0 = arc, c1 = arc;
            c0.transform(Xform::translation(d[0] * p.range[0], d[1] * p.range[0], d[2] * p.range[0]));
            c1.transform(Xform::translation(d[0] * p.range[1], d[1] * p.range[1], d[2] * p.range[1]));
            out.push_back(ruled_between(c0, c1));
        }
    }
    return out;
}

static BRep flat_top(const std::vector<NurbsCurve>& boundary) {
    std::vector<Curve> crvs;
    for (const auto& c : boundary) crvs.push_back(Curve(c));
    return brep_sweep::face(crvs, {}, 1e-5);
}

static BRep volume_to_top(const NurbsSurface& surface) {
    NurbsSurface top = project_surface_to_roof(surface);
    auto bridge = [](const NurbsCurve& c) {
        return brep_sew::face(ruled_between(c, project_curve_to_roof(c)), 1e-6);
    };
    auto [u0, u1] = surface.domain(0);
    auto [v0, v1] = surface.domain(1);
    std::vector<NurbsCurve> boundary = {
        iso_v(top, v0),
        iso_u(top, u1),
        rev_nurbs(iso_v(top, v1)),
        rev_nurbs(iso_u(top, u0))
    };
    return brep_sew::solid({
        brep_sew::face(surface, 1e-6),
        flat_top(boundary),
        bridge(iso_u(surface, u0)),
        bridge(iso_u(surface, u1)),
        bridge(iso_v(surface, v0)),
        bridge(iso_v(surface, v1))
    }, 2e-6);
}

static BRep trimmed_volume_to_top(const NurbsSurface& surface, const std::vector<NurbsCurve>& curves) {
    std::vector<Curve> bot_crvs;
    std::vector<NurbsCurve> top_crvs;
    for (const auto& c : curves) {
        bot_crvs.push_back(Curve(c));
        top_crvs.push_back(project_curve_to_roof(c));
    }
    std::vector<BRep> sheets = {
        trimmed_nurbs_face(surface, bot_crvs, 2e-6),
        flat_top(top_crvs)
    };
    for (size_t i = 0; i < curves.size(); ++i)
        sheets.push_back(brep_sew::face(ruled_between(curves[i], top_crvs[i]), 1e-6));
    return brep_sew::solid(sheets, 2e-6);
}

static void fit_corner_ends(NurbsSurface& surface) {
    for (int index : {0, surface.cv_count(0) - 1}) {
        Point inner = surface.get_cv(index, 2);
        double best_gap = 1e300;
        Vector best_centre, best_axis, best_wall;
        for (const auto& p : PROFILES) {
            Vector axis = vec3(p.axis).normalized();
            for (double t : p.range) {
                Vector wall = vec3(p.points[0]) + axis * t;
                double gap = (wall - V(inner)).magnitude();
                if (gap < best_gap) {
                    best_gap = gap;
                    best_centre = vec3(p.centres[0]) + axis * t;
                    best_axis = axis;
                    best_wall = wall;
                }
            }
        }
        Vector r0 = V(surface.get_cv(index, 0)) - best_centre;
        Vector a = (r0 - best_axis * r0.dot(best_axis)).normalized();
        Vector b = (best_wall - best_centre).normalized();
        Vector half = (a + b).normalized();
        double cosine = half.dot(a);
        double w0 = surface.weight(index, 0), w2 = surface.weight(index, 2);
        double weights[3] = {w0, std::sqrt(w0 * w2) * cosine, w2};
        Vector pts[3] = {best_centre + a * 0.75, best_centre + half * (0.75 / cosine), best_wall};
        for (int j = 0; j < 3; ++j)
            surface.set_cv_4d(index, j, pts[j][0] * weights[j], pts[j][1] * weights[j], pts[j][2] * weights[j], weights[j]);
    }
}

static NurbsSurface fit_short_lip(const NurbsSurface& a, const NurbsCurve& target) {
    std::vector<NurbsCurve> cols;
    for (int j = 0; j < 3; ++j) {
        NurbsCurve c(3, true, a.order(0), a.cv_count(0));
        c.m_nurbsknot = a.m_nurbsknot[0];
        for (int i = 0; i < a.cv_count(0); ++i) {
            double x, y, z, w;
            a.get_cv_4d(i, j, x, y, z, w);
            c.set_cv_4d(i, x, y, z, w);
        }
        double foot_u = c.closest_parameter(target.get_cv(j));
        c = c.split(foot_u).first;
        c.set_domain(0.0, 1.0);
        cols.push_back(std::move(c));
    }
    std::vector<double> knots;
    for (const auto& c : cols)
        for (double t : c.m_nurbsknot)
            if (t > 1e-12 && t < 1.0 - 1e-12) knots.push_back(t);
    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end(), [](double x, double y) { return std::abs(x - y) < 1e-12; }), knots.end());
    for (double t : knots) {
        int max_cnt = 0;
        for (const auto& c : cols) {
            int cnt = 0;
            for (double k : c.m_nurbsknot) if (std::abs(k - t) < 1e-12) ++cnt;
            max_cnt = std::max(max_cnt, cnt);
        }
        for (auto& c : cols) {
            int have = 0;
            for (double k : c.m_nurbsknot) if (std::abs(k - t) < 1e-12) ++have;
            if (have < max_cnt) c.insert_nurbsknot(t, max_cnt - have);
        }
    }
    int nu = cols[0].cv_count();
    NurbsSurface fitted;
    fitted.create_raw(3, true, a.order(0), 3, nu, 3);
    fitted.m_nurbsknot[0] = cols[0].m_nurbsknot;
    fitted.m_nurbsknot[1] = a.m_nurbsknot[1];
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < 3; ++j) {
            double x, y, z, w;
            cols[j].get_cv_4d(i, x, y, z, w);
            fitted.set_cv_4d(i, j, x, y, z, w);
        }
    double old_w0 = fitted.weight(nu - 1, 0), old_w2 = fitted.weight(nu - 1, 2);
    double end_w0 = target.weight(0), end_w2 = target.weight(2);
    double lambda = std::sqrt((old_w2 / old_w0) / (end_w2 / end_w0));
    double scale = old_w0 / end_w0;
    for (int j = 0; j < 3; ++j) {
        double x, y, z, w;
        target.get_cv_4d(j, x, y, z, w);
        double f = scale * std::pow(lambda, j);
        fitted.set_cv_4d(nu - 1, j, x * f, y * f, z * f, w * f);
    }
    return fitted;
}

static std::vector<Point> face_corners(const BRep& body, int f_idx) {
    std::vector<int> vids;
    for (const auto& w : body.m_faces[f_idx].wires)
        for (const auto& e : body.m_wires[w.index].edges) {
            for (int v : {body.m_edges[e.index].start_vertex, body.m_edges[e.index].end_vertex})
                if (std::find(vids.begin(), vids.end(), v) == vids.end())
                    vids.push_back(v);
        }
    std::vector<Point> pts;
    for (int v : vids) pts.push_back(body.m_vertices[v].point);
    return pts;
}

static bool faces_match(const BRep& ba, int fa, const BRep& bb, int fb, double tol) {
    const Surface& sa = ba.m_surfaces[ba.m_faces[fa].surface_index];
    const Surface& sb = bb.m_surfaces[bb.m_faces[fb].surface_index];
    auto [ua0, ua1] = sa.domain(0);
    auto [va0, va1] = sa.domain(1);
    Point pa = sa.point_at(0.5 * (ua0 + ua1), 0.5 * (va0 + va1));
    Vector na = outward_normal_at(ba, fa, pa);
    Vector nb = outward_normal_at(bb, fb, pa);
    if (na.dot(nb) > -0.99) return false;
    auto is_plane_face = [&](const Surface& s) {
        if (s.kind() == Surface::Kind::Plane) return true;
        const NurbsSurface& ns = s.nurbs();
        for (int i = 0; i < ns.cv_count(0); ++i)
            for (int j = 0; j < ns.cv_count(1); ++j)
                if (std::abs((ns.get_cv(i, j) - pa).dot(na)) > 1e-8) return false;
        return true;
    };
    if (is_plane_face(sa) && is_plane_face(sb)) {
        auto edges_of = [](const BRep& b, int f) {
            std::vector<Curve> cs;
            for (const auto& w : b.m_faces[f].wires)
                for (const auto& e : b.m_wires[w.index].edges)
                    if (!b.m_edges[e.index].degenerated && b.m_edges[e.index].curve_3d_index >= 0)
                        cs.push_back(b.edge_curve(e.index));
            return cs;
        };
        auto ca = edges_of(ba, fa), cb = edges_of(bb, fb);
        auto check_one = [&](const std::vector<Curve>& first, const std::vector<Curve>& second) {
            for (const Curve& c : first) {
                auto [t0, t1] = c.domain();
                for (int i = 0; i <= 16; ++i) {
                    Point q = c.point_at(t0 + (t1 - t0) * i / 16.0);
                    double best = 1e300;
                    for (const Curve& o : second) {
                        auto [o0, o1] = o.domain();
                        double ot = std::clamp(o.closest_parameter(q), o0, o1);
                        best = std::min(best, q.distance(o.point_at(ot)));
                    }
                    if (best > tol) return false;
                }
            }
            return true;
        };
        return check_one(ca, cb) && check_one(cb, ca);
    }
    auto [sa_u0, sa_u1] = sa.domain(0);
    auto [sa_v0, sa_v1] = sa.domain(1);
    auto [sb_u0, sb_u1] = sb.domain(0);
    auto [sb_v0, sb_v1] = sb.domain(1);
    for (bool rev_u : {false, true})
        for (bool rev_v : {false, true}) {
            bool ok = true;
            for (int i = 0; i <= 4 && ok; ++i)
                for (int j = 0; j <= 2 && ok; ++j) {
                    double fu = i / 4.0, fv = j / 2.0;
                    Point p1 = sa.point_at(sa_u0 + (sa_u1 - sa_u0) * fu, sa_v0 + (sa_v1 - sa_v0) * fv);
                    Point p2 = sb.point_at(sb_u0 + (sb_u1 - sb_u0) * (rev_u ? 1.0 - fu : fu), sb_v0 + (sb_v1 - sb_v0) * (rev_v ? 1.0 - fv : fv));
                    if (p1.distance(p2) > tol) ok = false;
                }
            if (ok) return true;
        }
    auto check_surf = [&](const Surface& s1, const Surface& s2) {
        auto [u0, u1] = s1.domain(0);
        auto [v0, v1] = s1.domain(1);
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j) {
                Point p = s1.point_at(u0 + (u1 - u0) * i / 4.0, v0 + (v1 - v0) * j / 4.0);
                if (s2.distance(p) > tol) return false;
            }
        return true;
    };
    return check_surf(sa, sb) && check_surf(sb, sa);
}

static BRep sew_band(const std::vector<BRep>& parts) {
    const Vector n = roof_normal();
    struct Cand {
        size_t p;
        int f;
        std::vector<Point> pts;
    };
    std::vector<Cand> cands;
    for (size_t p = 0; p < parts.size(); ++p)
        for (int f = 0; f < parts[p].face_count(); ++f) {
            auto pts = face_corners(parts[p], f);
            int above = 0;
            for (const Point& q : pts)
                if (std::abs(n.dot(V(q)) - ROOF_H) < 1e-6) ++above;
            if (pts.size() == 4 && above == 2) cands.push_back({p, f, pts});
        }
    std::vector<std::vector<bool>> drop(parts.size());
    for (size_t p = 0; p < parts.size(); ++p) drop[p].assign(parts[p].face_count(), false);
    for (size_t i = 0; i < cands.size(); ++i) {
        if (drop[cands[i].p][cands[i].f]) continue;
        for (size_t j = i + 1; j < cands.size(); ++j) {
            if (cands[i].p == cands[j].p || drop[cands[j].p][cands[j].f]) continue;
            bool same_pts = true;
            for (const Point& pa : cands[i].pts) {
                bool found = false;
                for (const Point& pb : cands[j].pts)
                    if (pa.distance(pb) < 1e-5) { found = true; break; }
                if (!found) { same_pts = false; break; }
            }
            if (!same_pts || !faces_match(parts[cands[i].p], cands[i].f, parts[cands[j].p], cands[j].f, 1e-5))
                continue;
            drop[cands[i].p][cands[i].f] = true;
            drop[cands[j].p][cands[j].f] = true;
            break;
        }
    }
    std::vector<BRep> sheets;
    for (size_t p = 0; p < parts.size(); ++p) {
        std::vector<int> keep;
        for (int f = 0; f < parts[p].face_count(); ++f)
            if (!drop[p][f]) keep.push_back(f);
        sheets.push_back(brep_sew::faces(parts[p], keep));
    }
    return brep_sew::solid(sheets, 2e-6);
}

static std::vector<NurbsCurve> chain_curves(std::vector<NurbsCurve> rem) {
    std::vector<NurbsCurve> ordered = {rem[0]};
    rem.erase(rem.begin());
    while (!rem.empty()) {
        Point end = ordered.back().point_at_end();
        double best_d = 1e300;
        size_t best_i = 0;
        bool best_rev = false;
        for (size_t i = 0; i < rem.size(); ++i) {
            double d0 = rem[i].point_at_start().distance(end);
            double d1 = rem[i].point_at_end().distance(end);
            if (d0 < best_d) { best_d = d0; best_i = i; best_rev = false; }
            if (d1 < best_d) { best_d = d1; best_i = i; best_rev = true; }
        }
        if (best_d > 1e-5) throw std::runtime_error("benchy: curve chain gap");
        NurbsCurve c = rem[best_i];
        rem.erase(rem.begin() + best_i);
        if (best_rev) c.reverse();
        ordered.push_back(std::move(c));
    }
    for (size_t i = 0; i < ordered.size(); ++i) {
        Point target = ordered[(i + 1) % ordered.size()].point_at_start();
        NurbsCurve& c = ordered[i];
        int last = c.cv_count() - 1;
        if (c.is_rational()) {
            double w = c.weight(last);
            c.set_cv_4d(last, target[0] * w, target[1] * w, target[2] * w, w);
        } else {
            c.set_cv(last, target);
        }
    }
    return ordered;
}

static BRep fill_roof(const BRep& band, std::vector<NurbsCurve> rem, const BRep& cabin) {
    std::vector<NurbsCurve> curves = chain_curves(std::move(rem));
    const Vector normal = roof_normal();
    std::vector<bool> drop(band.face_count(), false);
    int dropped_cnt = 0;
    for (int f = 0; f < band.face_count(); ++f) {
        auto pts = face_corners(band, f);
        int above = 0;
        for (const Point& p : pts)
            if (std::abs(normal.dot(V(p)) - ROOF_H) < 1e-6) ++above;
        if (pts.size() != 4 || above != 2) continue;
        for (const auto& w : band.m_faces[f].wires)
            for (const auto& er : band.m_wires[w.index].edges) {
                Curve ec = band.edge_curve(er.index);
                Point a = c_start(ec), b = c_end(ec);
                if (std::abs(normal.dot(V(a)) - ROOF_H) < 1e-6 || std::abs(normal.dot(V(b)) - ROOF_H) < 1e-6) continue;
                for (const auto& c : curves) {
                    Point x = c.point_at_start(), y = c.point_at_end();
                    if (!((a.distance(x) < 1e-5 && b.distance(y) < 1e-5) || (a.distance(y) < 1e-5 && b.distance(x) < 1e-5)))
                        continue;
                    auto [t0, t1] = c.domain();
                    auto [e0, e1] = ec.domain();
                    bool same = true;
                    for (int k = 0; k <= 16; ++k) {
                        Point p = c.point_at(t0 + (t1 - t0) * k / 16.0);
                        double et = std::clamp(ec.closest_parameter(p), e0, e1);
                        if (p.distance(ec.point_at(et)) > 1e-5) { same = false; break; }
                    }
                    if (same && !drop[f]) {
                        drop[f] = true;
                        ++dropped_cnt;
                    }
                }
            }
    }
    if (dropped_cnt != static_cast<int>(curves.size()))
        throw std::runtime_error("benchy: roof inner closures not uniquely matched");
    std::vector<int> keep;
    for (int f = 0; f < band.face_count(); ++f)
        if (!drop[f]) keep.push_back(f);
    std::vector<BRep> sheets = {brep_sew::faces(band, keep)};

    std::vector<NurbsCurve> bottoms(curves.size());
    std::vector<bool> has_bot(curves.size(), false);
    for (size_t i = 0; i < curves.size(); ++i) {
        if (curves[i].degree() == 1) continue;
        auto [t0, t1] = curves[i].domain();
        Point mid = curves[i].point_at(0.5 * (t0 + t1));
        int best_f = -1;
        double best_d = 1e300;
        for (int f = 0; f < cabin.face_count(); ++f) {
            double d = cabin.m_surfaces[cabin.m_faces[f].surface_index].distance(mid);
            if (d < best_d) { best_d = d; best_f = f; }
        }
        std::vector<int> f_edges;
        for (const auto& w : cabin.m_faces[best_f].wires)
            for (const auto& er : cabin.m_wires[w.index].edges)
                f_edges.push_back(er.index);
        std::vector<Vector> normals;
        for (int of = 0; of < cabin.face_count(); ++of) {
            if (of == best_f) continue;
            bool shares = false;
            for (const auto& w : cabin.m_faces[of].wires)
                for (const auto& er : cabin.m_wires[w.index].edges)
                    if (std::find(f_edges.begin(), f_edges.end(), er.index) != f_edges.end()) shares = true;
            if (!shares) continue;
            const Surface& os = cabin.m_surfaces[cabin.m_faces[of].surface_index];
            if (os.kind() != Surface::Kind::Plane) continue;
            Vector on = os.z();
            if (std::abs(on[2]) > 0.9) continue;
            normals.push_back(on);
        }
        if (normals.size() != 2) throw std::runtime_error("benchy: corner wall planar neighbours != 2");
        Vector axis = normals[0].cross(normals[1]).normalized();
        NurbsCurve bot = curves[i];
        for (int k = 0; k < bot.cv_count(); ++k) {
            double x, y, z, w;
            bot.get_cv_4d(k, x, y, z, w);
            double along = (8.5 * w - z) / axis[2];
            if (bot.is_rational())
                bot.set_cv_4d(k, x + along * axis[0], y + along * axis[1], 8.5 * w, w);
            else
                bot.set_cv(k, Point(x + along * axis[0], y + along * axis[1], 8.5));
        }
        bottoms[i] = std::move(bot);
        has_bot[i] = true;
    }
    for (size_t i = 0; i < curves.size(); ++i) {
        if (has_bot[i]) continue;
        const NurbsCurve& prev = bottoms[(i + curves.size() - 1) % curves.size()];
        const NurbsCurve& next = bottoms[(i + 1) % curves.size()];
        bottoms[i] = Curve::line(prev.point_at_end(), next.point_at_start()).nurbs();
    }
    std::vector<Curve> top_loop, bot_loop;
    for (size_t i = 0; i < curves.size(); ++i) {
        sheets.push_back(brep_sew::face(ruled_between(curves[i], bottoms[i]), 1e-6));
        top_loop.push_back(Curve(project_curve_to_roof(curves[i])));
        bot_loop.push_back(Curve(bottoms[i]));
    }
    sheets.push_back(brep_sweep::face(top_loop, {}, 2e-6));
    sheets.push_back(brep_sweep::face(bot_loop, {}, 2e-6));
    return brep_sew::solid(sheets, 2e-6);
}

static BRep build_exact_outline() {
    const Vector n = roof_normal();
    const Vector u(n[2], 0.0, -n[0]), v(0.0, 1.0, 0.0);
    auto atop = [&](const Vector& p) { return p + n * (ROOF_H - n.dot(p)); };
    const Vector ca = atop(Vector(-7.589105648637917, 7.284389614462, 38.246018006350134));
    const Vector cf = atop(Vector(12.5547951376, 8.455606804568, 39.783805002183));
    const Vector pa = atop(Vector(-7.631199271279877, 8.682055785289, 37.84011481363101));
    const Vector pf = atop(Vector(12.572355564855679, 9.855495647416, 39.78549587900906));
    const double aa = std::atan2((pa - ca).dot(v), (pa - ca).dot(u));
    const double af = std::atan2((pf - cf).dot(v), (pf - cf).dot(u));
    auto mir = [](const Vector& p) { return Vector(p[0], -p[1], p[2]); };
    auto r_arc = [&](const Vector& c, double a0, double a1) { return arc_curve(P(c), u, v, 1.4, a0, a1, true); };
    const Vector back = ca - u * 1.4, front = cf + u * 1.4;
    std::vector<Curve> crvs = {
        r_arc(ca, aa, PI),
        Curve::line(P(pa), P(pf)),
        r_arc(cf, 0.0, af),
        Curve::line(P(front), P(mir(front))),
        r_arc(mir(cf), -af, 0.0),
        Curve::line(P(mir(pf)), P(mir(pa))),
        r_arc(mir(ca), -PI, -aa),
        Curve::line(P(mir(back)), P(back))
    };
    BRep raw = extrude_curves(crvs, n * -1.0, 3.0, 1e-5);
    std::vector<Point> picks;
    for (int e = 0; e < raw.edge_count(); ++e) {
        Curve c = raw.edge_curve(e);
        if (std::abs(n.dot(V(c_start(c))) - ROOF_H) < 1e-6 && std::abs(n.dot(V(c_end(c))) - ROOF_H) < 1e-6)
            picks.push_back(c_mid(c));
    }
    return fillet_points(raw, picks, 0.4);
}

static BRep build_roof() {
    BRep outer = cell({
        {{0, 0, 1}, 8.5},
        {{0.999657324976, 0.0, 0.02617694830785}, -6.775097214215275},
        {{-0.996917333733, 0.0, 0.07845909572786}, -10.29918835737619},
        {{0.05545101143225, 0.998118205779, 0.02617694830789}, -7.1524804598613025},
        {{0.05545101143225, -0.998118205779, 0.02617694830789}, -7.1524804598613025},
        {{-0.09584575252026, 0.0, 0.995396198367}, ROOF_H}
    }, Point(3, 0, 20));
    std::vector<Point> corners;
    for (int e = 0; e < outer.edge_count(); ++e) {
        Curve c = outer.edge_curve(e);
        if (std::abs(c_start(c)[2] - c_end(c)[2]) > 20.0) corners.push_back(c_mid(c));
    }
    outer = fillet_points(outer, corners, 0.5);

    std::vector<NurbsSurface> str_surfs = straight_surfaces();
    std::vector<BRep> tile_parts;
    for (const auto& s : str_surfs) tile_parts.push_back(volume_to_top(s));

    std::vector<NurbsSurface> nets;
    for (int i = 0; i < benchy_data::ROOF_NET_COUNT; ++i)
        nets.push_back(unpack_surface(benchy_data::ROOF_NET_META[i], benchy_data::ROOF_NET_KU, benchy_data::ROOF_NET_KV, benchy_data::ROOF_NET_CV));
    for (int i = 0; i < 4; ++i) fit_corner_ends(nets[i]);
    for (auto [sh, lg, sv, lv] : {std::tuple{12, 11, 1, 0}, std::tuple{13, 14, 0, 1}}) {
        NurbsCurve crv = iso_u(nets[lg], nets[lg].domain(0).second);
        if (sv != lv) crv.reverse();
        nets[sh] = fit_short_lip(nets[sh], crv);
    }
    for (size_t idx = 0; idx < nets.size(); ++idx) {
        const NurbsSurface& s = nets[idx];
        if (idx < 4) {
            auto [u0, u1] = s.domain(0);
            auto [v0, v1] = s.domain(1);
            (void)v0;
            std::vector<NurbsCurve> boundary;
            Surface s_wrap(s);
            for (size_t k = 4 + idx * 3; k < 7 + idx * 3; ++k) {
                auto [a, b] = nets[k].domain(1);
                NurbsCurve ca = iso_v(nets[k], a), cb = iso_v(nets[k], b);
                double da = s_wrap.distance(ca.point_at_middle());
                double db = s_wrap.distance(cb.point_at_middle());
                boundary.push_back(da <= db ? ca : cb);
            }
            std::vector<Point> endpts;
            for (const auto& c : boundary) {
                endpts.push_back(c.point_at_start());
                endpts.push_back(c.point_at_end());
            }
            for (const NurbsCurve& edge : {iso_u(s, u0), iso_u(s, u1)}) {
                double best_d = 1e300, best_t = 0.0;
                for (const Point& p : endpts) {
                    double t = edge.closest_parameter(p);
                    double d = edge.point_at(t).distance(p);
                    if (d < best_d) { best_d = d; best_t = t; }
                }
                boundary.push_back(edge.split(best_t).second);
            }
            boundary.push_back(iso_v(s, v1));
            tile_parts.push_back(trimmed_volume_to_top(s, chain_curves(std::move(boundary))));
        } else {
            tile_parts.push_back(volume_to_top(s));
        }
    }
    BRep band = sew_band(tile_parts);
    std::vector<NurbsCurve> inner_crvs;
    for (size_t i = 0; i < str_surfs.size(); i += 2)
        inner_crvs.push_back(iso_u(str_surfs[i], str_surfs[i].domain(0).first));
    for (int i = 0; i < 4; ++i)
        inner_crvs.push_back(iso_v(nets[i], nets[i].domain(1).second));
    BRep roof = fill_roof(band, std::move(inner_crvs), outer);

    const Vector n = roof_normal();
    const Vector u(n[2], 0.0, -n[0]);
    BRep clip = cell({
        {{n[0], n[1], n[2]}, ROOF_H - 0.4},
        {{n[0], n[1], n[2]}, ROOF_H + 10.0},
        {{u[0], u[1], u[2]}, -50.0},
        {{u[0], u[1], u[2]}, 50.0},
        {{0, 1, 0}, -50.0},
        {{0, 1, 0}, 50.0}
    }, P(n * (ROOF_H + 1.0)));
    BRep lower = D(roof, clip);
    BRep upper = I(build_exact_outline(), clip);
    return U(lower, upper);
}

} // namespace roof_impl

// ─────────────────────────────── cabin, fittings, plaque ───────────────────────────────

static BRep cabin_room() {
    return cell({
        {{0, 0, 1}, 8.5},
        {{0, 0, 1}, 36.6136507064},
        {{-0.999657324976, 0.0, -0.02617694830785}, 4.775097214215193},
        {{-0.996917333733, 0.0, 0.07845909572786}, -8.299188357376673},
        {{0.05545101143225, -0.998118205779, 0.02617694830789}, -5.152480459862143},
        {{0.05545101143225, 0.998118205779, 0.02617694830789}, -5.152480459862143}
    }, Point(3, 0, 20));
}

static std::pair<BRep, BRep> build_chimney() {
    auto at_rz = [](double r, double z) { return Point(-4.0 + r, 0.0, z); };
    const Vector radial(1, 0, 0), vertical(0, 0, 1);
    const double r0 = 3.31949250452, z0 = 44.71201909779, r1 = 3.2, z1 = 45.3;
    const double join_r = 3.25974625226, join_z = 45.006009548895;
    Curve lower = arc_curve(at_rz(r0, z0), radial, vertical, 0.3, std::atan2(join_z - z0, join_r - r0), PI - 2.0 * PI / 180.0, true);
    Curve upper = arc_curve(at_rz(r1, z1), radial, vertical, 0.3, std::atan2(join_z - z1, join_r - r1), 0.0, false);
    Curve lip = arc_curve(at_rz(3.2, 47.7), radial, vertical, 0.3, 0.0, PI / 2.0, false);
    Point bottom = at_rz(2.75 + std::tan(2.0 * PI / 180.0), 38.0);
    std::vector<Curve> profile = {
        Curve::line(at_rz(0.0, 38.0), bottom),
        Curve::line(bottom, c_start(lower)),
        lower,
        upper,
        Curve::line(at_rz(3.5, 45.3), at_rz(3.5, 47.7)),
        lip,
        Curve::line(at_rz(3.2, 48.0), at_rz(0.0, 48.0)),
        Curve::line(at_rz(0.0, 48.0), at_rz(0.0, 38.0))
    };
    BRep stack = brep_sweep::revolve(brep_sweep::face(profile, {}, 1e-6), Point(-4.0, 0.0, 0.0), vertical, 2.0 * PI, 1e-6);
    BRep bore = cyl(1.5, {-4.0, 0.0, 37.0}, {0.0, 0.0, 12.0});
    return {stack, bore};
}

static std::pair<BRep, BRep> build_hold() {
    const double r = 1.285, back = -17.99837560406, front = -6.0, half = 5.998375604067, z = 8.5;
    auto p = [z](double x, double y) { return Point(x, y, z); };
    std::vector<Curve> outline = {
        Curve::line(p(front, -half), p(front, half)),
        Curve::line(p(front, half), p(back + r, half)),
        arc_curve(p(back + r, half - r), Vector(0, 1, 0), Vector(-1, 0, 0), r, 0.0, PI / 2.0, false),
        Curve::line(p(back, half - r), p(back, -half + r)),
        arc_curve(p(back + r, -half + r), Vector(-1, 0, 0), Vector(0, -1, 0), r, 0.0, PI / 2.0, false),
        Curve::line(p(back + r, -half), p(front, -half))
    };
    BRep upright_box = extrude_curves(outline, Vector(0, 0, 1), 15.5 - z, 1e-6);
    const double angle = 5.0 * PI / 180.0, sn = std::sin(angle), cs = std::cos(angle);
    const double side_d = 4.775149677103197, back_d = 16.729486054195185;
    BRep drafted = cell({
        {{0, 0, 1}, z},
        {{0, 0, 1}, 15.5},
        {{1, 0, 0}, front},
        {{-cs, 0, -sn}, back_d},
        {{0, cs, -sn}, side_d},
        {{0, -cs, -sn}, side_d}
    }, Point(-12, 0, 10));
    const double zm = 12.0, xm = -(back_d + sn * zm) / cs, ym = (side_d + sn * zm) / cs;
    drafted = fillet_points(drafted, {Point(xm, ym, zm), Point(xm, -ym, zm)}, r);
    BRep coaming = I(upright_box, drafted);
    BRep hold = cell({
        {{0, 0, 1}, 6.5},
        {{0, 0, 1}, 16.0},
        {{1, 0, 0}, -15.99783683962},
        {{1, 0, 0}, -8.994837046651},
        {{0, 1, 0}, 3.997836839629},
        {{0, 1, 0}, -3.997836839629}
    }, Point(-12, 0, 10));
    return {coaming, hold};
}

static BRep tilted_arch(const Vector& centre, Vector inward, double radius, double depth) {
    inward = inward.normalized();
    Vector up = (Vector(0, 0, 1) - inward * inward[2]).normalized();
    Vector along = up.cross(inward).normalized();
    auto pt = [&](double x, double z) { return P(centre + along * x + up * z); };
    return extrude_curves({
        Curve::line(pt(-radius, -35.0), pt(radius, -35.0)),
        Curve::line(pt(radius, -35.0), pt(radius, 0.0)),
        arc_curve(P(centre), along, up, radius, 0.0, PI, false),
        Curve::line(pt(-radius, 0.0), pt(-radius, -35.0))
    }, inward, depth, 1e-6);
}

static BRep leaning_frame_arch(const Vector& centre, Vector inward, double side, double radius, double depth) {
    inward = inward.normalized();
    Vector up = (Vector(0, 0, 1) - inward * inward[2]).normalized();
    Vector along = up.cross(inward).normalized();
    Vector aft = Vector(0.998118416142, 0.05610004451364 * side, 0.02474696677265).normalized();
    Vector fore = Vector(-0.995376852441, -0.05320150821483 * side, 0.07996574984009).normalized();
    Vector a = centre - aft * radius, b = centre - fore * radius;
    auto down = [&](const Vector& normal) {
        Vector d = inward.cross(normal).normalized();
        return d[2] > 0.0 ? d * -1.0 : d;
    };
    Vector low_a = a + down(aft) * 50.0, low_b = b + down(fore) * 50.0;
    auto ang = [&](const Vector& p) {
        Vector q = p - centre;
        return std::atan2(q.dot(up), q.dot(along));
    };
    double aa = ang(a), bb = ang(b);
    double delta = std::fmod(aa - bb, 2.0 * PI);
    if (delta < 0.0) delta += 2.0 * PI;
    Curve head = std::sin(bb + 0.5 * delta) > 0.0
        ? arc_curve(P(centre), along, up, radius, bb, bb + delta, false)
        : arc_curve(P(centre), along, up, radius, aa, aa + 2.0 * PI - delta, true);
    return extrude_curves({
        Curve::line(P(low_a), P(low_b)),
        Curve::line(P(low_b), P(b)),
        head,
        Curve::line(P(a), P(low_a))
    }, inward, depth, 1e-6);
}

static std::pair<std::vector<BRep>, std::vector<BRep>> build_openings() {
    std::vector<BRep> added, cut;
    for (double side : {1.0, -1.0}) {
        Vector outward = Vector(-0.05545101143225, 0.998118205779 * side, -0.02617694830789).normalized();
        Vector centre(2.042772170971, 8.29949186583 * side, 27.433285144133);
        BRep frame = leaning_frame_arch(centre, outward * -1.0, side, 6.0, 5.0);
        BRep skin = cell({
            {{-0.05545101143225, 0.998118205779 * side, -0.02617694830789}, 7.452480459860072},
            {{0.0, 1.0 * side, 0.0}, 6.0},
            {{1, 0, 0}, -10.0},
            {{1, 0, 0}, 14.0},
            {{0, 0, 1}, 8.5},
            {{0, 0, 1}, 40.0}
        }, Point(2.0, 7.0 * side, 20.0));
        added.push_back(I(frame, skin));
        double d0 = side > 0.0 ? 4.0 : -10.0, d1 = side > 0.0 ? 10.0 : -4.0;
        BRep jambs = cell({
            {{0.998118416142, 0.05610004451364 * side, 0.02474696677265}, -1.3165790171329144},
            {{-0.995376852441, -0.05320150821483 * side, 0.07996574984009}, -4.781150401344379},
            {{0, 1, 0}, d0},
            {{0, 1, 0}, d1},
            {{0, 0, 1}, 8.5},
            {{0, 0, 1}, 40.0}
        }, Point(2.0, 0.5 * (d0 + d1), 20.0));
        cut.push_back(I(tilted_arch(centre + outward * 0.5, outward * -1.0, 4.5, 6.0), jambs));
    }
    Vector axis = Vector(0.999657324976, 0.0, 0.02617694830785).normalized();
    Vector centre(-7.790651624672, 0.0, 27.233302382696);
    added.push_back(cyl(6.0, {centre[0], centre[1], centre[2]}, {axis[0] * 0.6, axis[1] * 0.6, axis[2] * 0.6}));
    Vector co = centre - axis * 0.5;
    cut.push_back(cyl(4.5, {co[0], co[1], co[2]}, {axis[0] * 3.5, axis[1] * 3.5, axis[2] * 3.5}));

    Vector normal(0.996917333733126, 0.0, -0.07845909572787);
    Vector vertical(0.07845909572787, 0.0, 0.996917333733126);
    Vector horizontal(0.0, 1.0, 0.0);
    Vector bottom(12.490533486586259, 0.0, 23.61410063150852);
    Vector top(13.395159604432356, 0.0, 35.10846529454841);
    double height = (top - bottom).dot(vertical);
    auto at_yt = [&](double y, double t) { return P(bottom + horizontal * y + vertical * t); };
    double q = PI / 2.0;
    added.push_back(extrude_curves({
        Curve::line(at_yt(-6.25, -0.5), at_yt(6.25, -0.5)),
        arc_curve(at_yt(6.25, 0.0), horizontal, vertical, 0.5, -q, 0.0, false),
        Curve::line(at_yt(6.75, 0.0), at_yt(6.75, height)),
        arc_curve(at_yt(6.25, height), horizontal, vertical, 0.5, 0.0, q, false),
        Curve::line(at_yt(6.25, height + 0.5), at_yt(-6.25, height + 0.5)),
        arc_curve(at_yt(-6.25, height), horizontal, vertical, 0.5, q, 2.0 * q, false),
        Curve::line(at_yt(-6.75, height), at_yt(-6.75, 0.0)),
        arc_curve(at_yt(-6.25, 0.0), horizontal, vertical, 0.5, 2.0 * q, 3.0 * q, false)
    }, normal * -1.0, 0.35, 1e-6));

    auto yz = [](double y, double z) { return Point(8.5, y, z); };
    double low = 24.610933473784, high = 34.111648144249;
    Vector uy(0, 1, 0), uz(0, 0, 1);
    cut.push_back(extrude_curves({
        Curve::line(yz(-4.75, low), yz(4.75, low)),
        arc_curve(yz(4.75, low + 0.5), uy, uz, 0.5, -q, 0.0, false),
        Curve::line(yz(5.25, low + 0.5), yz(5.25, high - 0.5)),
        arc_curve(yz(4.75, high - 0.5), uy, uz, 0.5, 0.0, q, false),
        Curve::line(yz(4.75, high), yz(-4.75, high)),
        arc_curve(yz(-4.75, high - 0.5), uy, uz, 0.5, q, 2.0 * q, false),
        Curve::line(yz(-5.25, high - 0.5), yz(-5.25, low + 0.5)),
        arc_curve(yz(-4.75, low + 0.5), uy, uz, 0.5, 2.0 * q, 3.0 * q, false)
    }, Vector(1, 0, 0), 8.0, 1e-6));
    return {added, cut};
}

static std::vector<BRep> build_console() {
    Vector n(-0.9969173337331253, 0.0, 0.07845909572787993);
    BRep lower = cell({
        {{0, 0, 1}, 8.5},
        {{0, 0, 1}, 20.5},
        {{n[0], n[1], n[2]}, -5.80689502304432},
        {{n[0], n[1], n[2]}, -8.299188357376673},
        {{0.05545101143225, 0.998118205779, 0.02617694830789}, -5.152480459862143},
        {{0.05545101143225, -0.998118205779, 0.02617694830789}, -5.152480459862143}
    }, Point(8.5, 0.0, 14.0));
    Vector axis = n.normalized() * -1.0;
    Vector measured(6.621934062350597, 0.0, 19.688932343923852);
    Vector front = measured + n * (-5.056895023043873 - n.dot(measured));
    BRep wheel = cyl(5.0, {front[0], front[1], front[2]}, {axis[0] * 1.5, axis[1] * 1.5, axis[2] * 1.5});
    Vector co = front - axis * 0.1;
    Vector co2 = co - axis * 0.1;
    BRep recess = D(
        cyl(3.5, {co[0], co[1], co[2]}, {axis[0] * 0.6, axis[1] * 0.6, axis[2] * 0.6}),
        cyl(1.25, {co2[0], co2[1], co2[2]}, {axis[0] * 0.8, axis[1] * 0.8, axis[2] * 0.8}));
    return {lower, D(wheel, recess)};
}

static BRep build_stern_plaque() {
    static const double k_on[8] = {0.0, 0.0, 0.0, 0.33885526461, 0.669860758304, 1.0, 1.0, 1.0};
    static const double cv4[6 * 4] = {
        -25.0,          -8.0, 0.0,            1.0,
        -26.57777641107,-8.0, 3.312625466187, 1.0,
        -29.69677916398,-8.0, 9.861137584807, 1.0,
        -30.07483415706,-8.0, 19.999488379495,1.0,
        -30.02492292061,-8.0, 26.66940917105, 1.0,
        -30.0,          -8.0, 30.0,           1.0
    };
    NurbsCurve curve = make_nurbs_curve(3, k_on, 6, cv4);
    Point a = curve.point_at(0.0), b = curve.point_at(1.0);
    Point upper(-20.0, -8.0, 30.0), lower(-20.0, -8.0, 0.0);
    Point witness = curve.point_at(0.22);
    witness[1] = 0.0;
    BRep body = extrude_curves({
        Curve(curve),
        Curve::line(b, upper),
        Curve::line(upper, lower),
        Curve::line(lower, a)
    }, Vector(0, 1, 0), 16.0, 1e-5);
    Vector direction(0.923685292969278, 0.0, 0.38315203190411556);
    Vector across(0, 1, 0), up(-direction[2], 0.0, direction[0]);
    double bot = 15.280047115062693, top = bot + 3.0, r = 0.5;
    auto p = [&](double y, double t) { return P(direction * -25.0 + across * y + up * t); };
    BRep domain = extrude_curves({
        Curve::line(p(-6.5, bot), p(6.5, bot)),
        arc_curve(p(6.5, bot + r), across, up, r, -PI / 2.0, 0.0, false),
        Curve::line(p(7.0, bot + r), p(7.0, top - r)),
        arc_curve(p(6.5, top - r), across, up, r, 0.0, PI / 2.0, false),
        Curve::line(p(6.5, top), p(-6.5, top)),
        arc_curve(p(-6.5, top - r), across, up, r, PI / 2.0, PI, false),
        Curve::line(p(-7.0, top - r), p(-7.0, bot + r)),
        arc_curve(p(-6.5, bot + r), across, up, r, PI, 1.5 * PI, false)
    }, direction, 4.0, 1e-5);
    BRep trimmed = I(body, domain);
    int best_f = -1;
    double best_d = 1e300;
    for (int f = 0; f < trimmed.face_count(); ++f) {
        double d = trimmed.m_surfaces[trimmed.m_faces[f].surface_index].distance(witness);
        if (d < best_d) { best_d = d; best_f = f; }
    }
    NurbsSurface aft_base = trimmed.m_surfaces[trimmed.m_faces[best_f].surface_index].nurbs();
    std::vector<NurbsCurve> aft_edges;
    double ulo = 1e300, uhi = -1e300, vlo = 1e300, vhi = -1e300;
    for (const BRepRef& er : trimmed.wire_edges(trimmed.m_faces[best_f].wires[0]))
        if (!trimmed.m_edges[er.index].degenerated && trimmed.m_edges[er.index].curve_3d_index >= 0) {
            NurbsCurve ec = trimmed.edge_curve(er.index).nurbs();
            if (er.orientation == BRepOrientation::Reversed) ec.reverse();
            auto [t0, t1] = ec.domain();
            for (int k = 0; k <= 8; ++k) {
                auto [eu, ev] = aft_base.closest_parameters(ec.point_at(t0 + (t1 - t0) * k / 8.0));
                ulo = std::min(ulo, eu); uhi = std::max(uhi, eu);
                vlo = std::min(vlo, ev); vhi = std::max(vhi, ev);
            }
            aft_edges.push_back(std::move(ec));
        }
    auto [du0, du1] = aft_base.domain(0);
    auto [dv0, dv1] = aft_base.domain(1);
    aft_base.trim(0, {std::max(du0, ulo - 0.02 * (du1 - du0)), std::min(du1, uhi + 0.02 * (du1 - du0))});
    aft_base.trim(1, {std::max(dv0, vlo - 0.02 * (dv1 - dv0)), std::min(dv1, vhi + 0.02 * (dv1 - dv0))});
    auto [au, av] = aft_base.closest_parameters(witness);
    double aft_dir = aft_base.normal_at(au, av).dot(direction) < 0.0 ? 1.0 : -1.0;
    BRep panel = thicken_single_nurbs_patch(aft_base, aft_edges, -0.1 * aft_dir, 0.1 * aft_dir);

    auto cutters = build_glyph_cutters(
        benchy_data::STERN_GLYPH_COUNT,
        benchy_data::STERN_GLYPH_OFF,
        benchy_data::STERN_LOOP_OFF,
        benchy_data::STERN_CRV_META,
        benchy_data::STERN_CRV_K,
        benchy_data::STERN_CRV_CV,
        direction, 4.0);
    return subtract_all(panel, cutters);
}

static BRep vertical_corners_after_rim(const BRep& body) {
    std::vector<brep_fillet::Edge> stern, bow;
    for (int e = 0; e < body.edge_count(); ++e) {
        if (body.m_edges[e].degenerated || body.m_edges[e].curve_3d_index < 0) continue;
        Curve c = body.edge_curve(e);
        Point a = c_start(c), b = c_end(c), mid = c_mid(c);
        bool at_stern = mid[0] >= -27.6 && mid[0] <= -25.5
            && std::abs(mid[1]) >= 7.5 && std::abs(mid[1]) <= 9.8
            && mid[2] >= 8.49 && mid[2] <= 11.5 && std::abs(a[2] - b[2]) > 1e-5;
        bool at_bow = mid[0] > 20.0 && std::abs(a[1]) < 1e-5 && std::abs(b[1]) < 1e-5
            && std::abs(mid[1]) < 1e-5 && std::abs(a[2] - b[2]) > 1e-5;
        if (!at_stern && !at_bow) continue;
        auto faces = body.edge_faces(e);
        if (faces.size() != 2 || faces[0].index == faces[1].index) continue;
        const Surface& s0 = body.m_surfaces[body.m_faces[faces[0].index].surface_index];
        const Surface& s1 = body.m_surfaces[body.m_faces[faces[1].index].surface_index];
        auto [u0, v0] = s0.closest_parameters(mid);
        auto [u1, v1] = s1.closest_parameters(mid);
        if (std::abs(s0.normal_at(u0, v0).dot(s1.normal_at(u1, v1))) > 0.999999) continue;
        if (at_stern) stern.push_back({e, 0.6});
        else bow.push_back({e, 0.6});
    }
    stern.insert(stern.end(), bow.begin(), bow.end());
    return brep_fillet::fillet(body, stern);
}

static BRep stern_base_round(const BRep& body) {
    Vector up(-0.2804565499669897, 0.0, 0.9598667217799633);
    Vector top(-27.13424104042, 0.000000000891735, 12.474835774703);
    std::vector<brep_fillet::Edge> picks;
    for (int e = 0; e < body.edge_count(); ++e) {
        if (body.m_edges[e].degenerated || body.m_edges[e].curve_3d_index < 0) continue;
        Curve c = body.edge_curve(e);
        Point mid = c_mid(c);
        Vector q = V(mid) - top;
        double h = q.dot(up);
        if (std::abs((q - up * h).magnitude() - 1.75) > 1e-6 || h >= -0.2 || h <= -5.1) continue;
        auto sides = body.edge_faces(e);
        if (sides.size() != 2 || sides[0].index == sides[1].index) continue;
        const Surface& s0 = body.m_surfaces[body.m_faces[sides[0].index].surface_index];
        const Surface& s1 = body.m_surfaces[body.m_faces[sides[1].index].surface_index];
        auto [u0, v0] = s0.closest_parameters(mid);
        auto [u1, v1] = s1.closest_parameters(mid);
        if (std::abs(s0.normal_at(u0, v0).dot(s1.normal_at(u1, v1))) > 0.999999) continue;
        picks.push_back({e, 0.2});
    }
    return brep_fillet::fillet(body, picks);
}

static bool same_nurbs_surface(const Surface& f_surf, const NurbsSurface& ref) {
    const NurbsSurface& ns = f_surf.nurbs();
    if (ns.degree(0) != ref.degree(0) || ns.degree(1) != ref.degree(1)) return false;
    if (ns.cv_count(0) != ref.cv_count(0) || ns.cv_count(1) != ref.cv_count(1)) return false;
    if (ns.m_nurbsknot[0] != ref.m_nurbsknot[0] || ns.m_nurbsknot[1] != ref.m_nurbsknot[1]) return false;
    for (int i = 0; i < ns.cv_count(0); ++i)
        for (int j = 0; j < ns.cv_count(1); ++j)
            if (ns.get_cv(i, j).distance(ref.get_cv(i, j)) > 1e-9 || std::abs(ns.weight(i, j) - ref.weight(i, j)) > 1e-9)
                return false;
    return true;
}

static BRep build() {
    auto fut_rails = std::async(std::launch::async, [] { return continuous_rails(); });
    struct AuxParts {
        BRep superstructure;
        std::vector<BRep> main_cuts;
        BRep fit_union;
        BRep plaque;
        std::vector<BRep> final_cuts;
    };
    auto fut_aux = std::async(std::launch::async, []() -> AuxParts {
        BRep room = cabin_room();
        BRep cab = roof_impl::build_roof();
        auto [stack, ch_bore] = build_chimney();
        auto [coaming, hold] = build_hold();
        auto [added, cut] = build_openings();
        std::vector<BRep> add_parts = {cab, stack, coaming};
        add_parts.insert(add_parts.end(), added.begin(), added.end());
        BRep superstructure = union_all(std::move(add_parts));

        std::vector<BRep> main_cuts = {room, ch_bore, hold};
        main_cuts.insert(main_cuts.end(), cut.begin(), cut.end());

        std::vector<BRep> fit_parts = build_console();
        Vector rod_up(-0.2804565499669897, 0.0, 0.9598667217799633);
        Vector rod_top(-27.13424104042, 0.000000000891735, 12.474835774703);
        BRep boss = cyl(1.75, {rod_top[0], rod_top[1], rod_top[2]}, {-rod_up[0] * 5.0, -rod_up[1] * 5.0, -rod_up[2] * 5.0});
        boss = fillet_points(boss, {Point(rod_top[0], rod_top[1] + 1.75, rod_top[2])}, 0.1);
        fit_parts.push_back(boss);
        BRep fit_union = union_all(std::move(fit_parts));

        BRep plaque = build_stern_plaque();

        BRep rod_bore = cyl(1.0, {-24.89058864068, 0.000000000891746, 4.795902000464}, {rod_up[0] * 10.0, rod_up[1] * 10.0, rod_up[2] * 10.0});
        BRep shaft = cyl(1.0, {-20.0, 0.0, 1.6}, {-9.0, 0.0, 0.0});
        std::vector<BRep> final_cuts = {rod_bore, shaft};
        auto keel_cuts = build_glyph_cutters(
            benchy_data::KEEL_GLYPH_COUNT, benchy_data::KEEL_GLYPH_OFF, benchy_data::KEEL_LOOP_OFF,
            benchy_data::KEEL_CRV_META, benchy_data::KEEL_CRV_K, benchy_data::KEEL_CRV_CV,
            Vector(0, 0, -1), 0.5);
        auto wall_cuts = build_glyph_cutters(
            benchy_data::WALL_GLYPH_COUNT, benchy_data::WALL_GLYPH_OFF, benchy_data::WALL_LOOP_OFF,
            benchy_data::WALL_CRV_META, benchy_data::WALL_CRV_K, benchy_data::WALL_CRV_CV,
            Vector(0.999657324976, 0.0, 0.02617694830785), 0.1);
        final_cuts.insert(final_cuts.end(), keel_cuts.begin(), keel_cuts.end());
        final_cuts.insert(final_cuts.end(), wall_cuts.begin(), wall_cuts.end());
        return {std::move(superstructure), std::move(main_cuts), std::move(fit_union), std::move(plaque), std::move(final_cuts)};
    });

    NurbsSurface starboard = hull_surface(1.0);
    NurbsSurface port = hull_surface(-1.0);
    NurbsCurve s_keel = iso_v(starboard, 0.0), s_top = iso_v(starboard, 1.0), s_stern = iso_u(starboard, 0.0);
    NurbsCurve p_keel = iso_v(port, 0.0), p_top = iso_v(port, 1.0), p_stern = iso_u(port, 0.0);
    auto hull_pt = [](int i, int j, double side) {
        const double* p = &benchy_data::HULL[3 * (i * 6 + j)];
        return Point(p[0], side * p[1], p[2]);
    };
    BRep transom = brep_sew::face(ruled_between(p_stern, s_stern), 1e-6);
    BRep keel = brep_sweep::face({Curve(s_keel), Curve(rev_nurbs(p_keel)), Curve::line(hull_pt(0, 0, -1.0), hull_pt(0, 0, 1.0))}, {}, 1e-5);
    BRep top = brep_sweep::face({Curve(s_top), Curve(rev_nurbs(p_top)), Curve::line(hull_pt(0, 5, -1.0), hull_pt(0, 5, 1.0))}, {}, 1e-5);
    BRep hull = brep_sew::solid({brep_sew::face(starboard, 1e-6), brep_sew::face(port, 1e-6), transom, keel, top}, 1e-5);

    std::vector<Point> hull_corners;
    for (int e = 0; e < hull.edge_count(); ++e) {
        Curve c = hull.edge_curve(e);
        if (std::abs(c_start(c)[2] - c_end(c)[2]) > 25.0) hull_corners.push_back(c_mid(c));
    }
    hull = fillet_points(hull, hull_corners, 2.0);

    auto dp = [](double x, double z) { return Vector(x, -20.0, z); };
    Vector ramp_normal(-0.8167244002192078, 0.0, 0.5770279491381468);
    Vector forward_normal(-0.2872068857610172, 0.0, 0.9578685738510571);
    Vector low = dp(5.482111651436, 9.5), high = dp(10.856747283248, 13.641213725189);
    Vector ramp_start = low - ramp_normal, ramp_end = high + ramp_normal, forward_start = high + forward_normal;
    double forward_d = forward_normal.dot(Vector(27.921970854318023, 0.0, 19.802027304172213));
    auto fwd_z = [&](double x) { return (forward_d - forward_normal[0] * x) / forward_normal[2]; };
    Vector radial(1, 0, 0), vertical(0, 0, 1);
    BRep above = extrude_curves({
        Curve::line(P(dp(-40.0, 8.5)), P(dp(low[0], 8.5))),
        arc_curve(P(low), radial, vertical, 1.0, -PI / 2.0, std::atan2(-ramp_normal[2], -ramp_normal[0]), false),
        Curve::line(P(ramp_start), P(ramp_end)),
        arc_curve(P(high), radial, vertical, 1.0, std::atan2(forward_normal[2], forward_normal[0]), std::atan2(ramp_normal[2], ramp_normal[0]), true),
        Curve::line(P(forward_start), P(dp(40.0, fwd_z(40.0)))),
        Curve::line(P(dp(40.0, fwd_z(40.0))), P(dp(40.0, 60.0))),
        Curve::line(P(dp(40.0, 60.0)), P(dp(-40.0, 60.0))),
        Curve::line(P(dp(-40.0, 60.0)), P(dp(-40.0, 8.5)))
    }, Vector(0, 1, 0), 40.0, 1e-5);
    BRep open = I(build_well(), above);

    std::vector<Point> deck_edges;
    for (int e = 0; e < open.edge_count(); ++e) {
        if (open.m_edges[e].degenerated || open.m_edges[e].curve_3d_index < 0) continue;
        Point mid = c_mid(open.edge_curve(e));
        auto sides = open.edge_faces(e);
        int walls = 0;
        for (const auto& r : sides) {
            const Surface& s = open.m_surfaces[open.m_faces[r.index].surface_index];
            if (s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 3 && s.nurbs().degree(1) >= 2)
                ++walls;
        }
        if (walls == 1 && mid[2] > 8.4 && mid[2] < 18.0 && mid[0] < 27.0 && mid[0] > -20.0)
            deck_edges.push_back(mid);
    }
    open = fillet_points(open, deck_edges, 1.0);

    BRep tool_cap = cell({
        {{-0.35, 0.0, 1.0}, 21.0},
        {{1, 0, 0}, -50.0}, {{1, 0, 0}, 50.0},
        {{0, 1, 0}, -30.0}, {{0, 1, 0}, 30.0},
        {{0, 0, 1}, -10.0}
    }, Point(0, 0, 10));
    open = I(open, tool_cap);
    auto bridges = hawse_bridge_tools();
    std::vector<BRep> bridge_tools;
    for (size_t i = 0; i < bridges.size(); ++i) {
        double side = i == 0 ? -1.0 : 1.0;
        Vector axis(0.7071067811866493, 0.6984011233336535 * side, -0.11061587104094556);
        Vector centre(24.198656672801327, 4.574626653109219 * side, 20.86803163687767);
        Vector orig = centre - axis * 3.0;
        BRep c0 = BRep::create_cylinder(2.0, 6.0);
        if (side < 0.0) c0.transform(Xform::rotation_z(PI));
        BRep bore = at(moved(std::move(c0), z_to({axis[0] * 6.0, axis[1] * 6.0, axis[2] * 6.0})), {orig[0], orig[1], orig[2]});
        bridge_tools.push_back(U(bridges[i], bore));
    }
    open = U(open, union_all(std::move(bridge_tools)));

    auto bow_z = [](double x) { return (17.52593293781024 + 0.28720688576101716 * x) / 0.9578685738510573; };
    auto p20 = [](double x, double z) { return Point(x, -20.0, z); };
    Vector ux(1, 0, 0), uz(0, 0, 1);
    auto xz_circ = [&](double cx, double cz, double r, std::pair<double, double> a, std::pair<double, double> b) {
        double aa = std::atan2(a.second - cz, a.first - cx);
        double bb = std::atan2(b.second - cz, b.first - cx);
        if (bb > aa) return arc_curve(p20(cx, cz), ux, uz, r, aa, bb, false);
        return arc_curve(p20(cx, cz), ux, uz, r, bb, aa, true);
    };
    double aft_z = 113.72480466156 - std::sqrt(103.08213815102 * 103.08213815102 - (-31.0 + 23.0812226811) * (-31.0 + 23.0812226811));
    Curve aft = xz_circ(-23.0812226811, 113.72480466156, 103.08213815102, {-31.0, aft_z}, {4.160209751603, 14.307343595602});
    Curve low_c = xz_circ(3.631671385571, 16.236241518156, 2.0, {4.160209751603, 14.307343595602}, {5.265120186009, 15.082185619879});
    Curve up_c = xz_circ(10.797214604128387, 19.446266249520868, 2.0, {9.163765803691, 20.600322147795}, {10.222800832607, 21.362003397221});
    std::vector<Curve> sheer_prof = {
        aft, low_c, Curve::line(c_end(low_c), c_start(up_c)), up_c,
        Curve::line(c_end(up_c), p20(32.0, bow_z(32.0))),
        Curve::line(p20(32.0, bow_z(32.0)), p20(32.0, 60.0)),
        Curve::line(p20(32.0, 60.0), p20(-31.0, 60.0)),
        Curve::line(p20(-31.0, 60.0), p20(-31.0, aft_z))
    };

    Vector n(-0.8167244002192078, 0.0, 0.5770279491381468);
    Vector nb(-0.28720688576101716, 0.0, 0.9578685738510573);
    Vector centre(-23.0812226811, -20.0, 113.72480466156);
    double rad = 103.08213815102 + 1.7;
    double gap = n.dot(centre) - (2.7026905107585595 + 3.0);
    Vector foot = centre - n * gap;
    Vector fil = foot + Vector(-n[2], 0.0, n[0]) * std::sqrt((rad - 3.0) * (rad - 3.0) - gap * gap);
    Vector jn = centre + (fil - centre).normalized() * rad;
    Vector end = fil - n * 3.0;
    Vector up_bot(11.538404141692, -20.0, 18.415722719741);
    Vector up_st = up_bot + n * 1.5, up_en = up_bot + nb * 1.5;
    Vector left(-31.0, -20.0, 113.72480466156 - std::sqrt(rad * rad - (-31.0 + 23.0812226811) * (-31.0 + 23.0812226811)));
    Vector right(32.0, -20.0, (15.8259329378074 - nb[0] * 32.0) / nb[2]);
    std::vector<Curve> underside = {
        xz_circ(centre[0], centre[2], rad, {left[0], left[2]}, {jn[0], jn[2]}),
        xz_circ(fil[0], fil[2], 3.0, {jn[0], jn[2]}, {end[0], end[2]}),
        Curve::line(P(end), P(up_st)),
        xz_circ(up_bot[0], up_bot[2], 1.5, {up_st[0], up_st[2]}, {up_en[0], up_en[2]}),
        Curve::line(P(up_en), P(right)),
        Curve::line(P(right), p20(32.0, 60.0)),
        Curve::line(p20(32.0, 60.0), p20(-31.0, 60.0)),
        Curve::line(p20(-31.0, 60.0), P(left))
    };

    std::vector<NurbsSurface> outer_surfs;
    for (int f = 0; f < hull.face_count(); ++f)
        outer_surfs.push_back(hull.m_surfaces[hull.m_faces[f].surface_index].nurbs());
    hull = D(hull, extrude_curves(underside, Vector(0, 1, 0), 40.0, 1e-5));

    BRep bosses_union = union_all(hawse_bosses());
    auto [rail, raw_rail] = fut_rails.get();

    const BRep hull_for_shoulder = hull;
    const BRep raw_for_shoulder = raw_rail;
    auto fut_shoulder = std::async(std::launch::async, [hull_for_shoulder, raw_for_shoulder, &underside, &outer_surfs]() -> BRep {
        BRep h_raw = U(hull_for_shoulder, raw_for_shoulder);
        std::vector<Point> shoulders;
        for (int e = 0; e < h_raw.edge_count(); ++e) {
            if (h_raw.m_edges[e].degenerated || h_raw.m_edges[e].curve_3d_index < 0) continue;
            Point mid = c_mid(h_raw.edge_curve(e));
            Point proj(mid[0], -20.0, mid[2]);
            bool on_under = false;
            for (int k = 0; k < 5; ++k) {
                auto [t0, t1] = underside[k].domain();
                double t = std::clamp(underside[k].closest_parameter(proj), t0, t1);
                if (underside[k].point_at(t).distance(proj) < 1e-5) { on_under = true; break; }
            }
            if (!on_under) continue;
            auto sides = h_raw.edge_faces(e);
            if (sides.size() != 2 || sides[0].index == sides[1].index) continue;
            bool from_outer = false;
            for (const auto& r : sides)
                for (const auto& os : outer_surfs)
                    if (same_nurbs_surface(h_raw.m_surfaces[h_raw.m_faces[r.index].surface_index], os))
                        from_outer = true;
            if (from_outer) shoulders.push_back(mid);
        }
        BRep rounded = fillet_points(h_raw, shoulders, 0.2);
        return rounded.face_count() == h_raw.face_count() ? BRep() : D(rounded, h_raw);
    });

    hull = U(hull, rail);
    hull = U(hull, bosses_union);

    std::vector<NurbsSurface> well_surfs;
    for (int f = 0; f < open.face_count(); ++f)
        well_surfs.push_back(open.m_surfaces[open.m_faces[f].surface_index].nurbs());
    hull = D(hull, open);

    std::vector<Point> inner_rims;
    for (int e = 0; e < hull.edge_count(); ++e) {
        if (hull.m_edges[e].degenerated || hull.m_edges[e].curve_3d_index < 0) continue;
        Point mid = c_mid(hull.edge_curve(e));
        Point proj(mid[0], -20.0, mid[2]);
        bool on_prof = false;
        for (int k = 0; k < 5; ++k) {
            auto [t0, t1] = sheer_prof[k].domain();
            double t = std::clamp(sheer_prof[k].closest_parameter(proj), t0, t1);
            if (sheer_prof[k].point_at(t).distance(proj) < 1e-5) { on_prof = true; break; }
        }
        if (!on_prof) continue;
        auto sides = hull.edge_faces(e);
        if (sides.size() != 2 || sides[0].index == sides[1].index) continue;
        bool from_well = false;
        for (const auto& r : sides)
            for (const auto& ws : well_surfs)
                if (same_nurbs_surface(hull.m_surfaces[hull.m_faces[r.index].surface_index], ws))
                    from_well = true;
        if (!from_well) continue;
        const Surface& s0 = hull.m_surfaces[hull.m_faces[sides[0].index].surface_index];
        const Surface& s1 = hull.m_surfaces[hull.m_faces[sides[1].index].surface_index];
        auto [u0, v0] = s0.closest_parameters(mid);
        auto [u1, v1] = s1.closest_parameters(mid);
        if (std::abs(s0.normal_at(u0, v0).dot(s1.normal_at(u1, v1))) > 0.999999) continue;
        inner_rims.push_back(mid);
    }
    hull = fillet_points(hull, inner_rims, 0.2);
    hull = vertical_corners_after_rim(hull);
    BRep shoulder_fill = fut_shoulder.get();
    hull = U(hull, shoulder_fill);
    AuxParts aux = fut_aux.get();
    BRep built = U(hull, aux.superstructure);
    BRep shell = subtract_all(built, aux.main_cuts);
    BRep fitted = U(shell, aux.fit_union);
    fitted = U(fitted, aux.plaque);
    BRep body = subtract_all(fitted, aux.final_cuts);
    body = stern_base_round(body);
    return body;
}

} // namespace benchy_case
