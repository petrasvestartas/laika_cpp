#include "brep.h"
#include "brep.pb.h"
#include "brep_boolean.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "brep_near.h"
#include "brep_offset.h"
#include "closest.h"
#include "fmt/core.h"
#include "mesh_parametric_metadata.h"
#include "nurbssurface_trimmed.h"
#include "primitives.h"
#include "remesh_cdt.h"
#include "remesh_nurbssurface_grid.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_cpp {

// ═══════════════════════════════════════════════════════════════════════════
// Orientation
// ═══════════════════════════════════════════════════════════════════════════

/// Reverses `Forward` and `Reversed` while leaving `Internal` and `External` unchanged.
BRepOrientation brep_reverse(BRepOrientation o) {
    if (o == BRepOrientation::Forward)
        return BRepOrientation::Reversed;
    if (o == BRepOrientation::Reversed)
        return BRepOrientation::Forward;
    return o;
}

/// Composes child orientation `b` through parent orientation `a`.
BRepOrientation brep_compose(BRepOrientation a, BRepOrientation b) {
    if (a == BRepOrientation::Internal || a == BRepOrientation::External)
        return a;
    if (a == BRepOrientation::Forward)
        return b;
    return brep_reverse(b);
}

namespace {

const BRepOrientation F = BRepOrientation::Forward;
const BRepOrientation R = BRepOrientation::Reversed;

/// Converts `BRepOrientation` `o` to its lowercase JSON string name.
std::string orientation_to_str(BRepOrientation o) {
    if (o == BRepOrientation::Reversed)
        return "reversed";
    if (o == BRepOrientation::Internal)
        return "internal";
    if (o == BRepOrientation::External)
        return "external";
    return "forward";
}

/// Parses a lowercase JSON orientation string, defaulting to `Forward`.
BRepOrientation orientation_from_str(const std::string& s) {
    if (s == "reversed")
        return BRepOrientation::Reversed;
    if (s == "internal")
        return BRepOrientation::Internal;
    if (s == "external")
        return BRepOrientation::External;
    return BRepOrientation::Forward;
}

/// Returns true when `index` lies within `[0, count)`.
bool in_range(int index, size_t count) {
    return index >= 0 && index < static_cast<int>(count);
}

// ═══════════════════════════════════════════════════════════════════════════
// Geometry helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Builds a degree-1x1 bilinear NURBS surface patch from four corners.
NurbsSurface bilinear_patch(
    const Point& p00,
    const Point& p10,
    const Point& p01,
    const Point& p11
) {
    NurbsSurface srf(
        3,
        false,
        2,
        2,
        2,
        2
    );
    if (!srf.set_cv(0, 0, p00) || !srf.set_cv(1, 0, p10)
        || !srf.set_cv(0, 1, p01) || !srf.set_cv(1, 1, p11))
        return NurbsSurface();
    return srf;
}

/// Projects 3D curve `crv` onto rectangular bilinear planar patch `srf` as an exact 2D pcurve.
NurbsCurve project_to_patch(const NurbsCurve& crv, const NurbsSurface& srf) {
    const Point p00 = srf.get_cv(0, 0);
    const Vector eu = srf.get_cv(1, 0) - p00;
    const Vector ev = srf.get_cv(0, 1) - p00;
    const double eu2 = eu.dot(eu);
    const double ev2 = ev.dot(ev);
    NurbsCurve c2(
        3,
        crv.is_rational(),
        crv.order(),
        crv.cv_count()
    );
    for (int i = 0; i < crv.nurbsknot_count(); ++i) {
        if (!c2.set_nurbsknot(i, crv.nurbsknot(i)))
            return NurbsCurve();
    }

    for (int i = 0; i < crv.cv_count(); ++i) {
        double wx = 0.0;
        double wy = 0.0;
        double wz = 0.0;
        double w = 0.0;
        std::tie(
            wx,
            wy,
            wz,
            w
        ) = crv.get_cv_4d(i);
        const Vector d = Point(wx / w, wy / w, wz / w) - p00;
        const double u = d.dot(eu) / eu2;
        const double v = d.dot(ev) / ev2;
        bool written = false;
        if (crv.is_rational())
            written = c2.set_cv_4d(
                i,
                u * w,
                v * w,
                0.0,
                w
            );
        else
            written = c2.set_cv(i, Point(u, v, 0.0));
        if (!written)
            return NurbsCurve();
    }
    return c2;
}

/// Computes the signed UV area of closed 2D curve `c2d` (positive when counter-clockwise).
double uv_signed_area(const NurbsCurve& c2d) {
    const int count = std::max(c2d.cv_count() * 4, 16);
    const std::pair<double, double> domain = c2d.domain();
    std::vector<Point> pts;
    for (int i = 0; i <= count; ++i)
        pts.push_back(c2d.point_at(domain.first + (domain.second - domain.first) * i / count));

    double area = 0.0;
    for (size_t i = 0; i + 1 < pts.size(); ++i)
        area += pts[i][0] * pts[i + 1][1] - pts[i + 1][0] * pts[i][1];
    return 0.5 * area;
}

/// Computes the signed area of closed 2D polygon `pts` (positive when counter-clockwise).
double polygon_signed_area(const std::vector<Point>& pts) {
    const size_t n = pts.size();
    double area = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Point& p = pts[i];
        const Point& q = pts[(i + 1) % n];
        area += p[0] * q[1] - q[0] * p[1];
    }
    return 0.5 * area;
}

/// Expands `(lo, hi)` by every control point of `srf`.
void expand_surface_cv_bounds(const NurbsSurface& srf, Point& lo, Point& hi) {
    for (int i = 0; i < srf.cv_count(0); ++i) {
        for (int j = 0; j < srf.cv_count(1); ++j) {
            const Point p = srf.get_cv(i, j);
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        }
    }
}

/// Returns the control-point bounding-box diagonal of `srf`.
double bbox_diagonal(const NurbsSurface& srf) {
    Point lo(1e30, 1e30, 1e30);
    Point hi(-1e30, -1e30, -1e30);
    expand_surface_cv_bounds(srf, lo, hi);
    return hi.distance(lo);
}

/// Returns the overall control-point bounding-box diagonal across all surfaces of `b`.
double brep_diagonal(const BRep& b) {
    if (b.m_surfaces.empty())
        return 0.0;
    Point lo(1e30, 1e30, 1e30);
    Point hi(-1e30, -1e30, -1e30);
    for (const NurbsSurface& srf : nurbs(b.m_surfaces))
        expand_surface_cv_bounds(srf, lo, hi);
    return hi.distance(lo);
}

// ═══════════════════════════════════════════════════════════════════════════
// Factory helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Recognizes a rectangular bilinear `patch` as an exact `Surface::plane`, or keeps `patch`.
Surface plane_of(const NurbsSurface& patch) {
    if (patch.order(0) != 2 || patch.order(1) != 2
        || patch.cv_count(0) != 2 || patch.cv_count(1) != 2)
        return patch;

    const Point o = patch.get_cv(0, 0);
    const Vector x = patch.get_cv(1, 0) - o;
    const Vector y = patch.get_cv(0, 1) - o;
    const double xm = x.magnitude();
    const double ym = y.magnitude();
    const double max_c = std::max({std::abs(o[0]), std::abs(o[1]), std::abs(o[2])});
    const double rounding = 16.0 * std::numeric_limits<double>::epsilon() * (max_c + xm + ym);
    if (!(xm > 0.0) || !(ym > 0.0)
        || std::abs(x.dot(y)) > 1e-12 * xm * ym + rounding * (xm + ym)
        || patch.get_cv(1, 1).distance(o + x + y) > 1e-12 * (xm + ym) + rounding)
        return patch;

    return Surface::plane(
        o,
        x.cross(y),
        x,
        {0.0, xm, 0.0, ym}
    );
}

/// Builds a linear 2D pcurve from `(u0, v0)` to `(u1, v1)` parameterized from `edge`'s start `t0`.
Curve2d edge_uv(
    const BRep& b,
    int edge,
    double u0,
    double v0,
    double u1,
    double v1
) {
    const int curve = b.m_edges[edge].curve_3d_index;
    double t0 = 0.0;
    if (curve >= 0)
        t0 = b.m_curves_3d[curve].domain().first;
    const double length = std::hypot(u1 - u0, v1 - v0);
    const Vector d((u1 - u0) / length, (v1 - v0) / length, 0.0);
    return Curve::line(
        Point(u0, v0, 0.0) - d * t0,
        d,
        t0,
        t0 + length
    );
}

/// Creates a horizontal circle of `radius` centered on `(0, 0, z)` around `+Z`.
Curve z_circle(double z, double radius) {
    return Curve::circle(
        Point(0.0, 0.0, z),
        Vector(1.0, 0.0, 0.0),
        Vector(0.0, 1.0, 0.0),
        radius
    );
}

/// Helper assembling shared-edge planar polygon faces into a `BRep`.
struct PolyFaceBuilder {
    BRep& b;                                     // Target BRep being populated
    std::map<std::pair<int, int>, int> edge_map; // Shared edge index per `(lo, hi)` vertex pair

    /// Finds or creates the shared straight edge between vertices `v0` and `v1`.
    int edge(int v0, int v1) {
        const int lo = std::min(v0, v1);
        const int hi = std::max(v0, v1);
        const std::map<std::pair<int, int>, int>::const_iterator it = edge_map.find({lo, hi});
        if (it != edge_map.end())
            return it->second;

        const int ci = b.add_curve_3d(Curve::line(b.m_vertices[lo].point, b.m_vertices[hi].point));
        const int ei = b.add_edge(ci, lo, hi);
        edge_map[{lo, hi}] = ei;
        return ei;
    }

    /// Builds oriented edge uses and planar pcurves on surface `si` for vertex cycle `vi`.
    std::vector<BRepRef> wire_refs(int si, const std::vector<int>& vi) {
        std::vector<BRepRef> refs;
        const int n = static_cast<int>(vi.size());
        for (int i = 0; i < n; ++i) {
            const int va = vi[i];
            const int vb = vi[(i + 1) % n];
            const int ei = edge(va, vb);
            const Curve& c3d = b.m_curves_3d[b.m_edges[ei].curve_3d_index];
            b.add_pcurve(ei, si, b.add_curve_2d(plane_pcurve(b.m_surfaces[si], c3d)));
            BRepOrientation ori = R;
            if (b.m_edges[ei].start_vertex == va)
                ori = F;
            refs.push_back({ei, ori});
        }
        return refs;
    }

    /// Adds a planar face on `srf` bounded by outer cycle `vi` and optional `holes`.
    int face(
        const NurbsSurface& srf,
        const std::vector<int>& vi,
        const std::vector<std::vector<int>>& holes = {}
    ) {
        const int si = b.add_surface(plane_of(srf));
        std::vector<BRepRef> wires{{b.add_wire(wire_refs(si, vi)), F}};
        for (const std::vector<int>& hole : holes)
            wires.push_back({b.add_wire(wire_refs(si, hole)), F});
        return b.add_face(si, wires);
    }
};

const std::vector<int> BOX_FACES[6] = {
    {0, 3, 2, 1},
    {4, 5, 6, 7},
    {0, 1, 5, 4},
    {1, 2, 6, 5},
    {2, 3, 7, 6},
    {3, 0, 4, 7},
};

/// Builds a bilinear quad patch from four vertex indices `fv` in face winding order.
NurbsSurface quad_patch(const BRep& b, const std::vector<int>& fv) {
    return bilinear_patch(
        b.m_vertices[fv[0]].point,
        b.m_vertices[fv[1]].point,
        b.m_vertices[fv[3]].point,
        b.m_vertices[fv[2]].point
    );
}

/// Appends the eight vertices of an origin-centered `(sx, sy, sz)` box to `b`.
void box_corners(
    BRep& b,
    double sx,
    double sy,
    double sz
) {
    const double hx = sx * 0.5;
    const double hy = sy * 0.5;
    const double hz = sz * 0.5;
    b.add_vertex(Point(-hx, -hy, -hz));
    b.add_vertex(Point(hx, -hy, -hz));
    b.add_vertex(Point(hx, hy, -hz));
    b.add_vertex(Point(-hx, hy, -hz));
    b.add_vertex(Point(-hx, -hy, hz));
    b.add_vertex(Point(hx, -hy, hz));
    b.add_vertex(Point(hx, hy, hz));
    b.add_vertex(Point(-hx, hy, hz));
}

/// Builds a horizontal planar cap patch of half-extent `r` at height `z` oriented `+Z` or `-Z`.
NurbsSurface cap_patch(double r, double z, bool up) {
    if (up)
        return bilinear_patch(
            Point(-r, -r, z),
            Point(r, -r, z),
            Point(-r, r, z),
            Point(r, r, z)
        );
    return bilinear_patch(
        Point(-r, -r, z),
        Point(-r, r, z),
        Point(r, -r, z),
        Point(r, r, z)
    );
}

/// Adds a planar cap face on `cap` bounded by single closed `edge`.
int cap_face(BRep& b, const NurbsSurface& cap, int edge) {
    const int si = b.add_surface(plane_of(cap));
    const Curve& c3d = b.m_curves_3d[b.m_edges[edge].curve_3d_index];
    const Curve2d c2d = plane_pcurve(b.m_surfaces[si], c3d);
    BRepOrientation o = R;
    if (uv_signed_area(c2d.nurbs()) > 0.0)
        o = F;
    b.add_pcurve(edge, si, b.add_curve_2d(c2d));
    return b.add_face(si, {{b.add_wire({{edge, o}}), F}});
}

/// Adds a periodic lateral body face on `si` bounded by `e_bot`, `e_seam`, and `e_top`.
int body_face(
    BRep& b,
    int si,
    int e_bot,
    int e_seam,
    int e_top
) {
    const std::pair<double, double> du = b.m_surfaces[si].domain(0);
    const std::pair<double, double> dv = b.m_surfaces[si].domain(1);
    const double u0 = du.first;
    const double u1 = du.second;
    const double v0 = dv.first;
    const double v1 = dv.second;
    b.add_pcurve(e_bot, si, b.add_curve_2d(edge_uv(
        b,
        e_bot,
        u0,
        v0,
        u1,
        v0
    )));
    b.add_pcurve(e_top, si, b.add_curve_2d(edge_uv(
        b,
        e_top,
        u0,
        v1,
        u1,
        v1
    )));
    b.add_pcurve(
        e_seam,
        si,
        b.add_curve_2d(edge_uv(
            b,
            e_seam,
            u1,
            v0,
            u1,
            v1
        )),
        b.add_curve_2d(edge_uv(
            b,
            e_seam,
            u0,
            v0,
            u0,
            v1
        ))
    );
    return b.add_face(si, {{b.add_wire({{e_bot, F}, {e_seam, F}, {e_top, R}, {e_seam, R}}), F}});
}

/// Evaluates `org + xa * u + ya * v`.
Point plane_point(
    const Point& org,
    const Vector& xa,
    const Vector& ya,
    double u,
    double v
) {
    return org + xa * u + ya * v;
}

/// Builds a slightly padded bilinear patch covering `pts` in frame `(org, xa, ya)`.
NurbsSurface planar_patch_through(
    const std::vector<Point>& pts,
    const Point& org,
    const Vector& xa,
    const Vector& ya
) {
    double umin = 1e30;
    double umax = -1e30;
    double vmin = 1e30;
    double vmax = -1e30;
    for (const Point& p : pts) {
        const Vector d = p - org;
        const double u = d.dot(xa);
        const double v = d.dot(ya);
        umin = std::min(umin, u);
        umax = std::max(umax, u);
        vmin = std::min(vmin, v);
        vmax = std::max(vmax, v);
    }

    const double pad = std::max(umax - umin, vmax - vmin) * 0.01;
    umin -= pad;
    umax += pad;
    vmin -= pad;
    vmax += pad;
    return bilinear_patch(
        plane_point(
            org,
            xa,
            ya,
            umin,
            vmin
        ),
        plane_point(
            org,
            xa,
            ya,
            umax,
            vmin
        ),
        plane_point(
            org,
            xa,
            ya,
            umin,
            vmax
        ),
        plane_point(
            org,
            xa,
            ya,
            umax,
            vmax
        )
    );
}

/// Computes the signed area of closed 3D loop `pts` projected onto `(org, xa, ya)`.
double signed_area_in_plane(
    const std::vector<Point>& pts,
    const Point& org,
    const Vector& xa,
    const Vector& ya
) {
    double area = 0.0;
    const size_t n = pts.size();
    for (size_t i = 0; i < n; ++i) {
        const Vector a = pts[i] - org;
        const Vector b = pts[(i + 1) % n] - org;
        area += a.dot(xa) * b.dot(ya) - b.dot(xa) * a.dot(ya);
    }
    return area * 0.5;
}

/// Returns the points of `pl` without its closing duplicate point when closed.
std::vector<Point> open_points(const Polyline& pl) {
    std::vector<Point> pts = pl.get_points();
    size_t n = pts.size();
    if (pl.is_closed()) {
        if (pts.empty())
            n = 0;
        else
            n = pts.size() - 1;
    }
    pts.resize(n);
    return pts;
}

/// Finds an existing vertex within `tol` of `p`, or appends a new vertex.
int find_or_add_vertex(BRep& b, const Point& p, double tol) {
    for (int i = 0; i < static_cast<int>(b.m_vertices.size()); ++i) {
        if (b.m_vertices[i].point.distance(p) < tol)
            return i;
    }
    return b.add_vertex(p);
}

/// Extracts Euclidean control points of `c`, skipping any zero-weight homogeneous points.
std::vector<Point> cv_points(const NurbsCurve& c) {
    std::vector<Point> pts;
    for (int k = 0; k < c.cv_count(); ++k) {
        double wx = 0.0;
        double wy = 0.0;
        double wz = 0.0;
        double w = 0.0;
        std::tie(
            wx,
            wy,
            wz,
            w
        ) = c.get_cv_4d(k);
        if (w != 0.0)
            pts.push_back(Point(wx / w, wy / w, wz / w));
    }
    return pts;
}

/// Adds a single-edge wire for `crv` on planar surface `si`, welding endpoints within `tol`.
int curve_wire(
    BRep& b,
    const NurbsCurve& crv,
    int si,
    double tol
) {
    const Point sp = crv.point_at(crv.domain().first);
    const Point ep = crv.point_at(crv.domain().second);
    const int vs = find_or_add_vertex(b, sp, tol);
    int ve = vs;
    if (!crv.is_closed())
        ve = find_or_add_vertex(b, ep, tol);
    const int ei = b.add_edge(b.add_curve_3d(crv), vs, ve);
    b.add_pcurve(ei, si, b.add_curve_2d(project_to_patch(crv, b.m_surfaces[si].nurbs())));
    return b.add_wire({{ei, F}});
}

// ═══════════════════════════════════════════════════════════════════════════
// Sewing helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Computes signed enclosed volume of `meshes` via origin tetrahedra fans.
double signed_volume(const std::vector<Mesh>& meshes) {
    double total = 0.0;
    for (const Mesh& fm : meshes) {
        for (const std::pair<const size_t, std::vector<size_t>>& entry : fm.face) {
            for (size_t k = 1; k + 1 < entry.second.size(); ++k) {
                const Point a = fm.vertex.at(entry.second[0]).position();
                const Point b = fm.vertex.at(entry.second[k]).position();
                const Point c = fm.vertex.at(entry.second[k + 1]).position();
                total += a[0] * (b[1] * c[2] - b[2] * c[1])
                    - a[1] * (b[0] * c[2] - b[2] * c[0])
                    + a[2] * (b[0] * c[1] - b[1] * c[0]);
            }
        }
    }
    return total / 6.0;
}

/// Collects `(face, orientation)` uses per edge, returning empty unless every active edge has 2.
std::vector<std::vector<std::pair<int, BRepOrientation>>> edge_uses(const BRep& b) {
    std::vector<std::vector<std::pair<int, BRepOrientation>>> uses(b.m_edges.size());
    bool any = false;
    for (int fi = 0; fi < b.face_count(); ++fi) {
        for (const BRepRef& wr : b.m_faces[fi].wires) {
            for (const BRepRef& er : b.wire_edges(wr)) {
                if (er.orientation == BRepOrientation::Forward
                    || er.orientation == BRepOrientation::Reversed) {
                    uses[er.index].push_back({fi, er.orientation});
                    any = true;
                }
            }
        }
    }
    if (!any)
        return {};

    for (const std::vector<std::pair<int, BRepOrientation>>& use : uses) {
        if (!use.empty() && use.size() != 2)
            return {};
    }
    return uses;
}

/// Propagates consistent face orientation across shared manifold edges from `fi`.
void propagate_face_component_neighbors(
    const BRep& b,
    int fi,
    const std::vector<std::vector<std::pair<int, BRepOrientation>>>& uses,
    std::vector<bool>& seen,
    std::vector<BRepOrientation>& fo,
    std::vector<int>& stack
) {
    for (const BRepRef& wr : b.m_faces[fi].wires) {
        for (const BRepRef& er : b.wire_edges(wr)) {
            if (er.orientation != BRepOrientation::Forward
                && er.orientation != BRepOrientation::Reversed)
                continue;
            for (const std::pair<int, BRepOrientation>& use : uses[er.index]) {
                if (use.first == fi || seen[use.first])
                    continue;
                if (use.second == er.orientation)
                    fo[use.first] = brep_reverse(fo[fi]);
                else
                    fo[use.first] = fo[fi];
                seen[use.first] = true;
                stack.push_back(use.first);
            }
        }
    }
}

/// Groups faces into connected components with consistent relative orientations in `fo`.
std::vector<std::vector<int>> face_components(
    const BRep& b,
    const std::vector<std::vector<std::pair<int, BRepOrientation>>>& uses,
    std::vector<BRepOrientation>& fo
) {
    const int nf = b.face_count();
    std::vector<bool> seen(nf, false);
    std::vector<std::vector<int>> components;
    for (int seed = 0; seed < nf; ++seed) {
        if (seen[seed])
            continue;
        std::vector<int> comp;
        std::vector<int> stack = {seed};
        seen[seed] = true;
        while (!stack.empty()) {
            const int fi = stack.back();
            stack.pop_back();
            comp.push_back(fi);
            propagate_face_component_neighbors(
                b,
                fi,
                uses,
                seen,
                fo,
                stack
            );
        }
        components.push_back(comp);
    }
    return components;
}

/// Promotes manifold 2-use free face components of `b` into outward-oriented shells and solids.
void close_free_faces(BRep& b) {
    const int nf = b.face_count();
    if (nf == 0)
        return;

    const std::vector<std::vector<std::pair<int, BRepOrientation>>> uses = edge_uses(b);
    if (uses.empty())
        return;

    std::vector<BRepOrientation> fo(nf, F);
    std::vector<BRepRef> shells;
    for (const std::vector<int>& comp : face_components(b, uses, fo)) {
        std::vector<BRepRef> refs;
        for (const int fi : comp)
            refs.push_back({fi, fo[fi]});
        shells.push_back({b.add_shell(refs), F});
    }

    const std::vector<Mesh> fm = b.face_meshes();
    for (const BRepRef& sr : shells) {
        std::vector<Mesh> part;
        for (const BRepRef& fr : b.m_shells[sr.index].faces)
            part.push_back(fm[fr.index]);
        if (signed_volume(part) < 0.0) {
            for (BRepRef& fr : b.m_shells[sr.index].faces)
                fr.orientation = brep_reverse(fr.orientation);
        }
        b.add_solid({sr});
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Planar face helpers
// ═══════════════════════════════════════════════════════════════════════════

const int CURVED_EDGE_SAMPLES = 16;

/// Samples the open outer-wire outline of face `fi` in wire traversal order.
std::vector<Point> face_outline(const BRep& b, int fi) {
    std::vector<Point> points;
    for (const BRepRef& er : b.wire_edges(b.m_faces[fi].wires[0])) {
        if (er.index < 0 || er.index >= static_cast<int>(b.m_edges.size()))
            continue;
        const BRepEdge& edge = b.m_edges[er.index];
        if (edge.degenerated)
            continue;

        const bool reversed = er.orientation == BRepOrientation::Reversed;
        const bool curved =
            edge.curve_3d_index >= 0 && b.m_curves_3d[edge.curve_3d_index].nurbs().degree() > 1;
        if (curved) {
            const NurbsCurve& c = b.m_curves_3d[edge.curve_3d_index].nurbs();
            const double d0 = c.domain().first;
            const double d1 = c.domain().second;
            for (int s = 0; s < CURVED_EDGE_SAMPLES; ++s) {
                const double u = static_cast<double>(s) / static_cast<double>(CURVED_EDGE_SAMPLES);
                double t = d0 + (d1 - d0) * u;
                if (reversed)
                    t = d1 + (d0 - d1) * u;
                points.push_back(c.point_at(t));
            }
        } else {
            int start = edge.start_vertex;
            if (reversed)
                start = edge.end_vertex;
            if (start >= 0 && start < static_cast<int>(b.m_vertices.size()))
                points.push_back(b.m_vertices[start].point);
        }
    }
    return points;
}

/// Computes signed enclosed volume of closed planar outlines `polylines`.
double outline_volume(const std::vector<Polyline>& polylines) {
    double total = 0.0;
    for (const Polyline& pl : polylines) {
        const std::vector<Point> pts = pl.get_points();
        if (pts.size() < 3)
            continue;
        const Point& p0 = pts[0];
        for (size_t k = 1; k + 1 < pts.size(); ++k) {
            const Point& p1 = pts[k];
            const Point& p2 = pts[k + 1];
            total += p0[0] * (p1[1] * p2[2] - p1[2] * p2[1])
                + p0[1] * (p1[2] * p2[0] - p1[0] * p2[2])
                + p0[2] * (p1[0] * p2[1] - p1[1] * p2[0]);
        }
    }
    return total / 6.0;
}

/// Builds index-aligned outer polylines and outward planes for all planar faces of `b`.
std::pair<std::vector<Polyline>, std::vector<Plane>> planar_faces(const BRep& b) {
    std::vector<Polyline> polylines;
    std::vector<Plane> planes;
    for (int fi = 0; fi < b.face_count(); ++fi) {
        const BRepFace& face = b.m_faces[fi];
        if (face.surface_index < 0 || face.wires.empty())
            continue;
        if (!b.m_surfaces[face.surface_index].nurbs().is_planar())
            continue;

        std::vector<Point> points = face_outline(b, fi);
        if (points.size() < 3)
            continue;

        const Point origin = Point::centroid(points);
        Vector normal = Vector::average_normal(points);
        if (b.face_orientation(fi) == BRepOrientation::Reversed)
            normal.reverse();

        points.push_back(points.front());
        polylines.emplace_back(points);
        planes.push_back(Plane::from_point_normal(origin, normal));
    }

    if (b.is_solid() && outline_volume(polylines) < 0.0) {
        for (Plane& pl : planes) {
            Vector n = pl.z_axis();
            n.reverse();
            pl = Plane::from_point_normal(pl.origin(), n);
        }
    }
    return {polylines, planes};
}

// ═══════════════════════════════════════════════════════════════════════════
// Meshing helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Shared edge boundary samples, loose vertex seats, and degenerated bridges across faces.
struct EdgeBoundary {
    std::map<int, std::vector<Point>> points;                       // Model points per edge
    std::map<int, std::tuple<int, int, std::vector<double>>> basis; // `(face, pcurve, params)`
    std::map<int, std::vector<std::pair<double, Point>>> samples;   // Refined `(t, uv)` samples
    std::map<std::tuple<int, int, int, int>, std::vector<std::tuple<double, Point, Point>>>
        parametric_uses;                                            // Cached parametric uses
    double reach = std::numeric_limits<double>::infinity();         // Vertex snap reach
    std::map<int, std::pair<Point, Point>> loose;                   // Drawn loose edge ends
    std::map<int, std::vector<std::vector<Point>>> bridges;         // Degenerated edge bridges
    std::map<int, double> scale_cap;                                // Per-edge thin-face scale cap
};

/// Effective meshing scale for edge `ei`, tightened when `ei` bounds a thin curved face.
double edge_scale(const EdgeBoundary& boundary, int ei, double scale) {
    const std::map<int, double>::const_iterator it = boundary.scale_cap.find(ei);
    if (it != boundary.scale_cap.end())
        return std::min(scale, it->second);
    return scale;
}

/// Orders `(parameter, point)` pairs by ascending parameter.
bool parameter_less(const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first < b.first;
}

/// Tests parameter equality on two `(parameter, point)` pairs.
bool parameter_equal(const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first == b.first;
}

/// Orders `(t, uv, point)` boundary samples by ascending `t`.
bool sample_less(
    const std::tuple<double, Point, Point>& a,
    const std::tuple<double, Point, Point>& b
) {
    return std::get<0>(a) < std::get<0>(b);
}

/// Tests parameter `t` equality on two `(t, uv, point)` boundary samples.
bool sample_equal(
    const std::tuple<double, Point, Point>& a,
    const std::tuple<double, Point, Point>& b
) {
    return std::get<0>(a) == std::get<0>(b);
}

/// Orders UV points lexicographically by `u`, then `v`.
bool uv_less(const Point& a, const Point& b) {
    return a[0] < b[0] || (a[0] == b[0] && a[1] < b[1]);
}

/// Samples the UV polygon of `wire` on `face_index` in wire traversal order.
std::vector<Point> wire_uv_points(const BRep& b, int face_index, const BRepRef& wire) {
    std::vector<Point> pts;
    for (const BRepRef& er : b.wire_edges(wire)) {
        const int ci = b.pcurve_index(er.index, face_index, er.orientation);
        if (ci < 0)
            continue;

        const NurbsCurve& crv = b.m_curves_2d[ci].nurbs();
        std::vector<Point> seg;
        if (crv.degree() <= 1 && !crv.is_rational()) {
            for (int k = 0; k < crv.cv_count(); ++k)
                seg.push_back(crv.get_cv(k));
        } else {
            seg = crv.divide_by_count(std::max(crv.cv_count() * 4, 16), true).first;
        }

        if (er.orientation == BRepOrientation::Reversed)
            std::reverse(seg.begin(), seg.end());
        for (size_t k = 0; k + 1 < seg.size(); ++k)
            pts.push_back(seg[k]);
    }
    return pts;
}

/// Returns the 3D distance from `point` to `surface(curve(t))`.
double lifted_distance(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    const Point& point,
    double t
) {
    const Point uv = curve.point_at(t);
    return Point(surface.point(uv[0], uv[1])).distance(point);
}

/// Minimizes `lifted_distance` over `[left, right]` using 64 golden-section iterations.
std::pair<double, double> golden_parameter(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    const Point& point,
    double left,
    double right
) {
    const double ratio = (std::sqrt(5.0) - 1.0) * 0.5;
    double a = right - ratio * (right - left);
    double b = left + ratio * (right - left);
    double da = lifted_distance(
        surface,
        curve,
        point,
        a
    );
    double db = lifted_distance(
        surface,
        curve,
        point,
        b
    );
    for (int i = 0; i < 64; ++i) {
        if (da < db) {
            right = b;
            b = a;
            db = da;
            a = right - ratio * (right - left);
            da = lifted_distance(
                surface,
                curve,
                point,
                a
            );
        } else {
            left = a;
            a = b;
            da = db;
            b = left + ratio * (right - left);
            db = lifted_distance(
                surface,
                curve,
                point,
                b
            );
        }
    }
    if (da < db)
        return std::make_pair(a, da);
    return std::make_pair(b, db);
}

/// Finds the parameter `t in [start, end]` where `surface(curve(t))` is closest to `point`.
double boundary_parameter(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    const Point& point,
    double start,
    double end
) {
    const int count = std::clamp(curve.cv_count() * 4, 32, 4096);
    const double step = (end - start) / count;
    double best = start;
    double error = lifted_distance(
        surface,
        curve,
        point,
        start
    );
    for (int index = 1; index <= count; ++index) {
        double t = start + index * step;
        if (index == count)
            t = end;
        const double candidate = lifted_distance(
            surface,
            curve,
            point,
            t
        );
        if (candidate < error) {
            best = t;
            error = candidate;
        }
    }

    std::vector<std::pair<double, double>> cells = {
        {std::max(best - step, start), std::min(best + step, end)}
    };
    const bool closed = curve.point_at(start).distance(curve.point_at(end)) <= 1e-12;
    if (closed && best == start)
        cells.push_back({end - step, end});
    if (closed && best == end)
        cells.push_back({start, start + step});

    for (const std::pair<double, double>& cell : cells) {
        const std::pair<double, double> found = golden_parameter(
            surface,
            curve,
            point,
            cell.first,
            cell.second
        );
        if (found.second < error) {
            best = found.first;
            error = found.second;
        }
    }
    return best;
}

/// Evaluates the unit surface normal on `curve(t)`, stepping slightly toward `toward` at poles.
std::optional<Vector> boundary_normal(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    double t,
    double toward
) {
    for (const double at : {t, t + (toward - t) * 1e-6}) {
        const Point uv = curve.point_at(at);
        const std::vector<Vector> derivatives = surface.evaluate(uv[0], uv[1], 1);
        if (derivatives.size() < 3)
            continue;

        const double first = derivatives[1].magnitude();
        const double second = derivatives[2].magnitude();
        if (std::min(first, second) <= 1e-10 * std::max(first, second))
            continue;

        Vector n = derivatives[1].cross(derivatives[2]);
        const double scale = std::max({std::abs(n[0]), std::abs(n[1]), std::abs(n[2])});
        if (!std::isfinite(scale) || scale == 0.0)
            continue;

        n = n / scale;
        const double length = n.magnitude();
        if (std::isfinite(length) && length > 0.0)
            return n / length;
    }
    return std::nullopt;
}

/// Returns true when any pair of boundary normals at `(ta, t, tb)` turns past `cosine`.
bool boundary_turns(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    double ta,
    double t,
    double tb,
    double cosine
) {
    const std::optional<Vector> normals[3] = {
        boundary_normal(
            surface,
            curve,
            ta,
            tb
        ),
        boundary_normal(
            surface,
            curve,
            t,
            ta
        ),
        boundary_normal(
            surface,
            curve,
            tb,
            ta
        ),
    };
    for (int j = 0; j < 3; ++j) {
        for (int k = j + 1; k < 3; ++k) {
            if (!normals[j] || !normals[k])
                continue;
            if (normals[j]->dot(*normals[k]) < cosine)
                return true;
        }
    }
    return false;
}

/// Adaptively subdivides lifted pcurve `samples` on `surface` until chord and angle limits hold.
std::vector<std::tuple<double, Point, Point>> refine_surface_boundary(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    const std::vector<std::tuple<double, Point, Point>>& samples,
    double scale,
    double angle,
    double chord
) {
    if (samples.size() < 2)
        return samples;

    const double tolerance = scale * chord;
    const double cosine = std::cos(std::clamp(angle, 0.1, 179.0) * std::numbers::pi / 180.0);
    std::vector<std::tuple<double, Point, Point>> result;
    int added = 0;
    for (size_t i = 1; i < samples.size(); ++i) {
        std::vector<std::tuple<
            std::tuple<double, Point, Point>,
            std::tuple<double, Point, Point>,
            int>> stack = {{samples[i - 1], samples[i], 0}};
        while (!stack.empty()) {
            std::tuple<double, Point, Point> a;
            std::tuple<double, Point, Point> b;
            int depth = 0;
            std::tie(a, b, depth) = stack.back();
            stack.pop_back();
            const double t = (std::get<0>(a) + std::get<0>(b)) * 0.5;
            const Point uv = curve.point_at(t);
            const Point point = surface.point_at(uv[0], uv[1]);
            const Point& pa = std::get<2>(a);
            const Point& pb = std::get<2>(b);
            const Point center(
                (pa[0] + pb[0]) * 0.5,
                (pa[1] + pb[1]) * 0.5,
                (pa[2] + pb[2]) * 0.5
            );
            const bool turns = boundary_turns(
                surface,
                curve,
                std::get<0>(a),
                t,
                std::get<0>(b),
                cosine
            );
            const bool split = (point.distance(center) > tolerance || turns)
                && depth < 8 && added < 4096;
            if (!split) {
                result.push_back(a);
                continue;
            }

            ++added;
            const std::tuple<double, Point, Point> middle{t, uv, point};
            stack.push_back({middle, b, depth + 1});
            stack.push_back({a, middle, depth + 1});
        }
    }
    result.push_back(samples.back());
    return result;
}

/// Tests exact bitwise equality of two canonical boundary points.
bool same_boundary_point(const Point& a, const Point& b) {
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
}

/// Computes a scale-relative planarity tolerance (`max(1e-9 * diag, 1e-12)`) for `srf`.
double planar_patch_tolerance(const NurbsSurface& srf) {
    double lo[3] = {1e300, 1e300, 1e300};
    double hi[3] = {-1e300, -1e300, -1e300};
    for (int i = 0; i < srf.cv_count(0); ++i) {
        for (int j = 0; j < srf.cv_count(1); ++j) {
            const Point p = srf.get_cv(i, j);
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        }
    }
    const double dx = hi[0] - lo[0];
    const double dy = hi[1] - lo[1];
    const double dz = hi[2] - lo[2];
    const double diagonal = std::sqrt(dx * dx + dy * dy + dz * dz);
    return std::max(1e-9 * diagonal, 1e-12);
}

/// Returns true when `srf` is planar within `planar_patch_tolerance(srf)`.
bool is_planar_patch(const NurbsSurface& srf) {
    return srf.is_planar(nullptr, planar_patch_tolerance(srf));
}

/// Returns the `(start_vertex, end_vertex)` 3D positions of edge `ei`.
std::pair<Point, Point> edge_ends(const BRep& b, int ei) {
    const BRepEdge& edge = b.m_edges[ei];
    return {b.m_vertices[edge.start_vertex].point, b.m_vertices[edge.end_vertex].point};
}

/// Snaps the first and last 3D sample positions onto `ends`.
void snap_sample_ends(
    std::vector<std::tuple<double, Point, Point>>& samples,
    const std::pair<Point, Point>& ends
) {
    if (samples.empty())
        return;
    std::get<2>(samples.front()) = ends.first;
    std::get<2>(samples.back()) = ends.second;
}

/// Seats `end` onto an existing point near `vertex` within `reach`, or records `end`.
Point seat_loose_vertex_end(
    const BRep& b,
    double reach,
    std::map<int, std::vector<Point>>& drawn,
    int vertex,
    const Point& end
) {
    std::vector<Point>& known = drawn[vertex];
    if (known.empty())
        known.push_back(b.m_vertices[vertex].point);
    for (const Point& p : known) {
        if (p.distance(end) <= reach)
            return p;
    }
    known.push_back(end);
    return end;
}

/// Records open edges whose 3D curve endpoints stray farther than `boundary.reach` from vertices.
void loose_ends(const BRep& b, EdgeBoundary& boundary) {
    std::map<int, std::vector<Point>> drawn;
    for (int ei = 0; ei < b.edge_count(); ++ei) {
        const BRepEdge& edge = b.m_edges[ei];
        if (edge.degenerated || edge.curve_3d_index < 0 || edge.start_vertex == edge.end_vertex)
            continue;

        const NurbsCurve& curve = b.m_curves_3d[edge.curve_3d_index].nurbs();
        const std::pair<Point, Point> vertices = edge_ends(b, ei);
        const Point s0 = seat_loose_vertex_end(
            b,
            boundary.reach,
            drawn,
            edge.start_vertex,
            curve.point_at(curve.domain().first)
        );
        const Point s1 = seat_loose_vertex_end(
            b,
            boundary.reach,
            drawn,
            edge.end_vertex,
            curve.point_at(curve.domain().second)
        );
        if (!same_boundary_point(s0, vertices.first) || !same_boundary_point(s1, vertices.second))
            boundary.loose[ei] = {s0, s1};
    }
}

/// Returns true when face `fi` references any edge recorded in `boundary.loose`.
bool loose_face(const BRep& b, int fi, const EdgeBoundary& boundary) {
    for (const BRepRef& wire : b.m_faces[fi].wires) {
        for (const BRepRef& er : b.wire_edges(wire)) {
            if (boundary.loose.count(er.index) > 0)
                return true;
        }
    }
    return false;
}

/// Snaps corner vertices of a direct surface `grid` mesh onto the topological edge vertices.
void snap_grid_corners(const BRep& b, int fi, Mesh& grid) {
    const BRepFace& face = b.m_faces[fi];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double utol = (du.second - du.first) * 1e-4;
    const double vtol = (dv.second - dv.first) * 1e-4;
    std::vector<std::pair<Point, Point>> corners;
    for (const BRepRef& er : b.wire_edges(face.wires[0])) {
        const int ci = b.pcurve_index(er.index, fi, er.orientation);
        if (ci < 0)
            continue;
        const NurbsCurve& crv = b.m_curves_2d[ci].nurbs();
        const std::pair<Point, Point> ends = edge_ends(b, er.index);
        corners.push_back({crv.get_cv(0), ends.first});
        corners.push_back({crv.get_cv(crv.cv_count() - 1), ends.second});
    }

    for (std::pair<const size_t, VertexData>& entry : grid.vertex) {
        const std::map<std::string, double>::const_iterator u = entry.second.attributes.find("u");
        const std::map<std::string, double>::const_iterator v = entry.second.attributes.find("v");
        if (u == entry.second.attributes.end() || v == entry.second.attributes.end())
            continue;
        for (const std::pair<Point, Point>& corner : corners) {
            if (std::abs(corner.first[0] - u->second) <= utol
                && std::abs(corner.first[1] - v->second) <= vtol) {
                entry.second.set_position(corner.second);
                break;
            }
        }
    }
}

/// Returns true when `er` is a `Forward` or `Reversed` boundary edge use.
bool is_boundary_orientation(BRepOrientation o) {
    return o == BRepOrientation::Forward || o == BRepOrientation::Reversed;
}

/// Returns true when `face` has one boundary wire whose first wire holds only boundary uses.
bool single_boundary_wire(const BRep& b, const BRepFace& face) {
    int count = 0;
    for (const BRepRef& w : face.wires) {
        bool has_bnd = false;
        for (const BRepRef& er : b.wire_edges(w)) {
            if (is_boundary_orientation(er.orientation))
                has_bnd = true;
        }
        if (has_bnd)
            ++count;
    }
    if (count != 1 || face.wires.empty())
        return false;
    for (const BRepRef& er : b.wire_edges(face.wires[0])) {
        if (!is_boundary_orientation(er.orientation))
            return false;
    }
    return true;
}

/// Returns true when face `fi`'s outer wire encloses the full UV rectangle with linear pcurves.
bool direct_face(const BRep& b, int fi) {
    const BRepFace& face = b.m_faces[fi];
    if (!single_boundary_wire(b, face))
        return false;

    for (const BRepRef& er : b.wire_edges(face.wires[0])) {
        const int ci = b.pcurve_index(er.index, fi, er.orientation);
        if (ci < 0)
            continue;
        if (b.m_curves_2d[ci].nurbs().degree() > 1 || b.m_curves_2d[ci].nurbs().is_rational())
            return false;
    }

    const std::vector<Point> outer = wire_uv_points(b, fi, face.wires[0]);
    if (outer.size() < 3)
        return false;

    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    for (const BRepRef& er : b.wire_edges(face.wires[0])) {
        const int ci = b.pcurve_index(er.index, fi, er.orientation);
        if (ci < 0)
            continue;
        const NurbsCurve& curve = b.m_curves_2d[ci].nurbs();
        for (int k : {0, std::max(0, curve.cv_count() - 1)}) {
            const Point p = curve.get_cv(k);
            const bool corner_u =
                std::min(std::abs(p[0] - du.first), std::abs(p[0] - du.second))
                <= (du.second - du.first) * 1e-9;
            const bool corner_v =
                std::min(std::abs(p[1] - dv.first), std::abs(p[1] - dv.second))
                <= (dv.second - dv.first) * 1e-9;
            if (!corner_u || !corner_v)
                return false;
        }
    }

    const double domain_area = (du.second - du.first) * (dv.second - dv.first);
    return std::abs(std::abs(polygon_signed_area(outer)) - domain_area) < 1e-3 * domain_area;
}

/// Collects sorted unique `(side_param, position)` grid vertices on the requested domain side.
std::vector<std::pair<double, Point>> grid_side_points(
    const Mesh& grid,
    const NurbsSurface& srf,
    bool at_v0,
    bool at_v1,
    bool at_u0,
    bool at_u1
) {
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double utol = (du.second - du.first) * 0.001;
    const double vtol = (dv.second - dv.first) * 0.001;
    const bool closed_u = srf.is_closed(0);
    const bool closed_v = srf.is_closed(1);
    std::vector<std::pair<double, Point>> pts;
    for (const std::pair<const size_t, VertexData>& entry : grid.vertex) {
        const VertexData& vd = entry.second;
        const std::map<std::string, double>::const_iterator iu = vd.attributes.find("u");
        const std::map<std::string, double>::const_iterator iv = vd.attributes.find("v");
        if (iu == vd.attributes.end() || iv == vd.attributes.end())
            continue;

        const bool on_v1 = std::abs(iv->second - dv.second) < vtol * 0.1
            || (closed_v && std::abs(iv->second - dv.first) < vtol * 0.1);
        const bool on_u1 = std::abs(iu->second - du.second) < utol * 0.1
            || (closed_u && std::abs(iu->second - du.first) < utol * 0.1);
        if ((at_v0 && std::abs(iv->second - dv.first) < vtol * 0.1) || (at_v1 && on_v1))
            pts.push_back({iu->second, vd.position()});
        else if ((at_u0 && std::abs(iu->second - du.first) < utol * 0.1) || (at_u1 && on_u1))
            pts.push_back({iv->second, vd.position()});
    }

    std::sort(pts.begin(), pts.end(), parameter_less);
    pts.erase(std::unique(pts.begin(), pts.end(), parameter_equal), pts.end());
    if (!pts.empty() && (at_v0 || at_v1) && closed_u
        && std::abs(pts.front().first - du.first) < utol * 0.1
        && std::abs(pts.back().first - du.second) >= utol * 0.1)
        pts.push_back({du.second, pts.front().second});
    else if (!pts.empty() && (at_u0 || at_u1) && closed_v
             && std::abs(pts.front().first - dv.first) < vtol * 0.1
             && std::abs(pts.back().first - dv.second) >= vtol * 0.1)
        pts.push_back({dv.second, pts.front().second});
    return pts;
}

/// Extracts sorted `(pcurve_param, position)` grid samples along shared domain-side edge `er`.
std::vector<std::pair<double, Point>> grid_edge_samples(
    const BRep& b,
    int fi,
    const Mesh& grid,
    const BRepRef& er
) {
    std::vector<std::pair<double, Point>> samples;
    bool shared = false;
    for (const BRepRef& fr : b.edge_faces(er.index)) {
        if (fr.index != fi)
            shared = true;
    }
    if (!shared)
        return samples;

    const int ci = b.pcurve_index(er.index, fi, er.orientation);
    if (ci < 0)
        return samples;

    const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double utol = (du.second - du.first) * 0.001;
    const double vtol = (dv.second - dv.first) * 0.001;
    const NurbsCurve& c2d = b.m_curves_2d[ci].nurbs();
    const Point sp = c2d.get_cv(0);
    const Point ep = c2d.get_cv(c2d.cv_count() - 1);
    const bool at_v0 = std::abs(sp[1] - dv.first) < vtol && std::abs(ep[1] - dv.first) < vtol;
    const bool at_v1 = std::abs(sp[1] - dv.second) < vtol && std::abs(ep[1] - dv.second) < vtol;
    const bool at_u0 = std::abs(sp[0] - du.first) < utol && std::abs(ep[0] - du.first) < utol;
    const bool at_u1 = std::abs(sp[0] - du.second) < utol && std::abs(ep[0] - du.second) < utol;
    if (!at_v0 && !at_v1 && !at_u0 && !at_u1)
        return samples;

    const std::vector<std::pair<double, Point>> pts = grid_side_points(
        grid,
        srf,
        at_v0,
        at_v1,
        at_u0,
        at_u1
    );
    if (pts.size() < 2)
        return samples;

    int varying = 1;
    if (at_v0 || at_v1)
        varying = 0;
    const double t0 = c2d.domain().first;
    const double t1 = c2d.domain().second;
    for (const std::pair<double, Point>& pt : pts) {
        const double t = t0 + (pt.first - sp[varying]) / (ep[varying] - sp[varying]) * (t1 - t0);
        samples.push_back({t, pt.second});
    }
    std::sort(samples.begin(), samples.end(), parameter_less);
    return samples;
}

/// Registers canonical shared-edge polygons from `grid` and returns true if `fi` must rebuild.
bool grid_boundaries(
    const BRep& b,
    int fi,
    const Mesh& grid,
    EdgeBoundary& boundary
) {
    bool rebuild = false;
    for (const BRepRef& er : b.wire_edges(b.m_faces[fi].wires[0])) {
        const int eidx = er.index;
        const std::vector<std::pair<double, Point>> samples = grid_edge_samples(
            b,
            fi,
            grid,
            er
        );
        if (samples.empty())
            continue;

        std::vector<double> parameters;
        std::vector<Point> bnd;
        for (const std::pair<double, Point>& sample : samples) {
            parameters.push_back(sample.first);
            bnd.push_back(sample.second);
        }

        if (boundary.points.count(eidx) == 0) {
            boundary.points[eidx] = bnd;
            boundary.basis[eidx] = {fi, b.pcurve_index(eidx, fi, er.orientation), parameters};
            continue;
        }

        const std::vector<Point>& canonical = boundary.points.at(eidx);
        const bool matches = canonical.size() == bnd.size()
            && (std::equal(
                canonical.begin(),
                canonical.end(),
                bnd.begin(),
                same_boundary_point
            )
                || std::equal(
                    canonical.begin(),
                    canonical.end(),
                    bnd.rbegin(),
                    same_boundary_point
                ));
        rebuild = rebuild || !matches;
    }
    return rebuild;
}

/// Returns true when `edge` bounds a non-planar face that is (re)meshed by CDT.
bool edge_bounds_curved_cdt(
    const BRep& b,
    int edge,
    const std::vector<bool>& face_direct,
    const std::vector<bool>& rebuild_grid
) {
    for (const BRepRef& incident : b.edge_faces(edge)) {
        const int fi = incident.index;
        const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
        if ((!face_direct[fi] || rebuild_grid[fi]) && !is_planar_patch(srf))
            return true;
    }
    return false;
}

/// Refines shared grid edges incident to curved CDT faces and marks incident faces for rebuild.
void refine_shared_boundaries(
    const BRep& b,
    const std::vector<bool>& face_direct,
    std::vector<bool>& rebuild_grid,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    for (const std::pair<const int, std::tuple<int, int, std::vector<double>>>& entry :
         boundary.basis) {
        const int edge = entry.first;
        const std::vector<double>& parameters = std::get<2>(entry.second);
        if (!edge_bounds_curved_cdt(
            b,
            edge,
            face_direct,
            rebuild_grid
        )
            && boundary.scale_cap.count(edge) == 0)
            continue;

        const NurbsSurface& surface =
            b.m_surfaces[b.m_faces[std::get<0>(entry.second)].surface_index].nurbs();
        const NurbsCurve& curve = b.m_curves_2d[std::get<1>(entry.second)].nurbs();
        const std::vector<Point>& points = boundary.points.at(edge);
        std::vector<std::tuple<double, Point, Point>> samples;
        for (size_t i = 0; i < parameters.size(); ++i)
            samples.emplace_back(parameters[i], curve.point_at(parameters[i]), points[i]);

        std::sort(samples.begin(), samples.end(), sample_less);
        const double end = curve.domain().second;
        if (b.m_edges[edge].start_vertex == b.m_edges[edge].end_vertex
            && !samples.empty() && std::get<0>(samples.back()) < end)
            samples.emplace_back(end, curve.point_at(end), std::get<2>(samples.front()));

        const std::vector<std::tuple<double, Point, Point>> refined = refine_surface_boundary(
            surface,
            curve,
            samples,
            edge_scale(boundary, edge, scale),
            angle,
            chord
        );
        if (refined.size() <= samples.size())
            continue;

        std::vector<Point> refined_points;
        std::vector<std::pair<double, Point>> refined_samples;
        for (const std::tuple<double, Point, Point>& sample : refined) {
            refined_points.push_back(std::get<2>(sample));
            refined_samples.emplace_back(std::get<0>(sample), std::get<1>(sample));
        }
        boundary.points[edge] = refined_points;
        boundary.samples[edge] = refined_samples;
        for (const BRepRef& incident : b.edge_faces(edge))
            rebuild_grid[incident.index] = true;
    }
}

/// Returns true when `srf` collapses to a singular point along any of its 4 boundary sides.
bool surface_has_singular_pole(const NurbsSurface& srf) {
    for (int side = 0; side < 4; ++side) {
        if (srf.is_singular(side))
            return true;
    }
    return false;
}

/// Deduplicates sorted parameter `vals` within `tol`.
std::vector<double> unique_sorted_params(std::vector<double> vals, double tol) {
    std::sort(vals.begin(), vals.end());
    std::vector<double> out;
    for (double x : vals) {
        if (out.empty() || x - out.back() > tol)
            out.push_back(x);
    }
    return out;
}

/// Synthesizes isotropic interior UV seeds when `grid` only subdivided one curved direction.
void fill_ruled_grid_interior_uv(
    const NurbsSurface& srf,
    const std::vector<double>& us,
    const std::vector<double>& vs,
    std::vector<Point>& seeds
) {
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    if (us.size() > 2 && vs.size() <= 2) {
        const double vm = 0.5 * (dv.first + dv.second);
        double u_len = 0.0;
        for (size_t i = 1; i < us.size(); ++i)
            u_len += srf.point_at(us[i - 1], vm).distance(srf.point_at(us[i], vm));
        const double v_len =
            srf.point_at(us[0], dv.first).distance(srf.point_at(us[0], dv.second));
        const double step = std::max(u_len / static_cast<double>(us.size() - 1), 1e-12);
        const int nv = std::clamp(static_cast<int>(std::ceil(v_len / step)), 2, 128);
        for (size_t i = 1; i + 1 < us.size(); ++i) {
            for (int j = 1; j < nv; ++j) {
                const double v = dv.first + (dv.second - dv.first) * j / nv;
                seeds.push_back(Point(us[i], v, 0.0));
            }
        }
    } else if (vs.size() > 2 && us.size() <= 2) {
        const double um = 0.5 * (du.first + du.second);
        double v_len = 0.0;
        for (size_t j = 1; j < vs.size(); ++j)
            v_len += srf.point_at(um, vs[j - 1]).distance(srf.point_at(um, vs[j]));
        const double u_len =
            srf.point_at(du.first, vs[0]).distance(srf.point_at(du.second, vs[0]));
        const double step = std::max(v_len / static_cast<double>(vs.size() - 1), 1e-12);
        const int nu = std::clamp(static_cast<int>(std::ceil(u_len / step)), 2, 128);
        for (int i = 1; i < nu; ++i) {
            const double u = du.first + (du.second - du.first) * i / nu;
            for (size_t j = 1; j + 1 < vs.size(); ++j)
                seeds.push_back(Point(u, vs[j], 0.0));
        }
    }
}

/// Collects sorted UV coordinates of `grid` vertices strictly inside `srf`'s domain.
std::vector<Point> grid_interior_uv(const NurbsSurface& srf, const Mesh& grid) {
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    std::vector<Point> seeds;
    std::vector<double> raw_u;
    std::vector<double> raw_v;
    for (const std::pair<const size_t, VertexData>& entry : grid.vertex) {
        const std::map<std::string, double>::const_iterator u = entry.second.attributes.find("u");
        const std::map<std::string, double>::const_iterator v = entry.second.attributes.find("v");
        if (u == entry.second.attributes.end() || v == entry.second.attributes.end())
            continue;
        raw_u.push_back(u->second);
        raw_v.push_back(v->second);
        if (u->second > du.first && u->second < du.second
            && v->second > dv.first && v->second < dv.second)
            seeds.push_back(Point(u->second, v->second, 0.0));
    }
    if (seeds.empty() && !mesh_parametric_metadata::capture_depth
        && !is_planar_patch(srf) && !surface_has_singular_pole(srf)) {
        const std::vector<double> us = unique_sorted_params(raw_u, 1e-9 * (du.second - du.first));
        const std::vector<double> vs = unique_sorted_params(raw_v, 1e-9 * (dv.second - dv.first));
        fill_ruled_grid_interior_uv(
            srf,
            us,
            vs,
            seeds
        );
    }
    std::sort(seeds.begin(), seeds.end(), uv_less);
    return seeds;
}

/// Evaluates UV coordinates `(u, v)` of `p` on a degree-1x1 parallelogram patch by dot products.
bool planar_patch_uv(
    const NurbsSurface& srf,
    const Point& p,
    double& u,
    double& v
) {
    if (srf.degree(0) != 1 || srf.degree(1) != 1 || srf.cv_count(0) != 2 || srf.cv_count(1) != 2)
        return false;

    const Point p00 = srf.get_cv(0, 0);
    const Point p10 = srf.get_cv(1, 0);
    const Point p01 = srf.get_cv(0, 1);
    const Point p11 = srf.get_cv(1, 1);
    const Vector eu = p10 - p00;
    const Vector ev = p01 - p00;
    const Vector skew = (p11 - p10) - ev;
    if (skew.magnitude() > planar_patch_tolerance(srf))
        return false;

    const double eu2 = eu.dot(eu);
    const double ev2 = ev.dot(ev);
    if (eu2 <= 0.0 || ev2 <= 0.0)
        return false;

    const Vector d = p - p00;
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    u = du.first + d.dot(eu) / eu2 * (du.second - du.first);
    v = dv.first + d.dot(ev) / ev2 * (dv.second - dv.first);
    return true;
}

/// Projects `(u, v)` onto a 2-CV non-rational degree-1 pcurve `crv` and writes `t`.
bool linear_pcurve_parameter(
    const NurbsCurve& crv,
    double u,
    double v,
    double& t
) {
    if (crv.degree() != 1 || crv.is_rational() || crv.cv_count() != 2)
        return false;

    const Point c0 = crv.get_cv(0);
    const Point c1 = crv.get_cv(1);
    const double dx = c1[0] - c0[0];
    const double dy = c1[1] - c0[1];
    const double length_squared = dx * dx + dy * dy;
    if (length_squared <= 0.0)
        return false;

    const double dot_uv = (u - c0[0]) * dx + (v - c0[1]) * dy;
    const double fraction = std::clamp(dot_uv / length_squared, 0.0, 1.0);
    const std::pair<double, double> domain = crv.domain();
    t = domain.first + fraction * (domain.second - domain.first);
    return true;
}

/// Refines closest pcurve parameter to `uv` on `crv` from `seed` via clamped Newton steps.
double pcurve_newton(const NurbsCurve& crv, const Point& uv, double seed) {
    const std::pair<double, double> domain = crv.domain();
    double t = std::clamp(seed, domain.first, domain.second);
    for (int i = 0; i < 16; ++i) {
        const std::vector<Vector> d = crv.evaluate(t, 2);
        if (d.size() < 3)
            break;

        const double rx = d[0][0] - uv[0];
        const double ry = d[0][1] - uv[1];
        const double f = rx * d[1][0] + ry * d[1][1];
        const double df = d[1][0] * d[1][0] + d[1][1] * d[1][1] + rx * d[2][0] + ry * d[2][1];
        if (df == 0.0)
            break;

        const double next = std::clamp(t - f / df, domain.first, domain.second);
        const double moved = std::abs(next - t);
        t = next;
        if (moved <= (domain.second - domain.first) * 1e-14)
            break;
    }
    return t;
}

/// Computes an initial pcurve parameter estimate for canonical 3D point `p` on `(srf, crv)`.
double canonical_parameter(
    const NurbsSurface& srf,
    const NurbsCurve& crv,
    const Point& p,
    bool planar,
    bool seeded,
    double seed
) {
    double u = 0.0;
    double v = 0.0;
    double t = 0.0;
    const bool on_patch = planar && planar_patch_uv(
        srf,
        p,
        u,
        v
    );
    if (!on_patch)
        std::tie(u, v) = srf.closest_parameters(p);
    if (on_patch && linear_pcurve_parameter(
        crv,
        u,
        v,
        t
    ))
        return t;
    if (seeded)
        return pcurve_newton(crv, Point(u, v, 0.0), seed);
    return crv.closest_parameter(Point(u, v, 0.0));
}

/// Returns true when `t` fails to progress monotonically from `t.front()` to `t.back()`.
bool parameter_sequence_folded(const std::vector<double>& t) {
    for (size_t k = 1; k < t.size(); ++k) {
        if ((t[k] - t[k - 1]) * (t.back() - t.front()) <= 0.0)
            return true;
    }
    return false;
}

/// Repairs closed-edge seam endpoint ambiguity or folded open-edge parameters in `samples`.
void finalize_lifted_canonical_samples(
    const BRep& b,
    const BRepEdge& edge,
    const NurbsCurve& crv,
    const std::vector<Point>& points,
    bool closed,
    bool cached,
    const std::pair<double, double>& ends,
    const std::vector<double>& lifted,
    std::vector<std::tuple<double, Point, Point>>& samples
) {
    if (closed && samples.size() > 2 && !cached) {
        const double next = std::get<0>(samples[1]);
        double start = ends.second;
        if (next - ends.first <= ends.second - next)
            start = ends.first;
        samples.front() = {start, crv.point_at(start), points.front()};
        if (same_boundary_point(points.front(), points.back())
            || std::get<0>(samples.back()) == start) {
            double end = ends.first;
            if (start == ends.first)
                end = ends.second;
            samples.back() = {end, crv.point_at(end), points.back()};
        }
    }

    if (!closed && !cached && edge.curve_3d_index >= 0 && parameter_sequence_folded(lifted)) {
        const NurbsCurve& world = b.m_curves_3d[edge.curve_3d_index].nurbs();
        const std::pair<double, double> domain = world.domain();
        std::vector<double> along;
        for (const Point& p : points) {
            const double frac = (world.closest_parameter(p) - domain.first)
                / (domain.second - domain.first);
            along.push_back(ends.first + frac * (ends.second - ends.first));
        }
        if (!parameter_sequence_folded(along)) {
            for (size_t k = 0; k < samples.size(); ++k)
                samples[k] = {along[k], crv.point_at(along[k]), points[k]};
        }
    }

    size_t inner = 0;
    if (closed && samples.size() > 3)
        inner = 1;
    if (samples.size() > 1
        && std::get<0>(samples[inner]) > std::get<0>(samples[samples.size() - 1 - inner]))
        std::reverse(samples.begin(), samples.end());
}

/// Refines `(t, q)` on `(srf, crv)` via `boundary_parameter` when `srf(q)` exceeds tolerance.
void refine_lifted_point_if_off_surface(
    const NurbsSurface& srf,
    const NurbsCurve& crv,
    const Point& p,
    double edge_tol,
    double face_tol,
    bool closed,
    const std::pair<double, double>& ends,
    const std::vector<double>& lifted,
    double& t,
    Point& q
) {
    const double scale = std::max({std::abs(p[0]), std::abs(p[1]), std::abs(p[2]), 1.0});
    const double tolerance = std::max({
        edge_tol,
        face_tol,
        std::sqrt(std::numeric_limits<double>::epsilon()) * scale,
    });
    if (Point(srf.point(q[0], q[1])).distance(p) <= tolerance)
        return;

    const bool onward = lifted.size() >= 2 && !(closed && lifted.size() == 2);
    const bool rising = onward && lifted.back() > lifted[lifted.size() - 2];
    double b_lo = ends.first;
    if (onward && rising)
        b_lo = lifted.back();
    double b_hi = ends.second;
    if (onward && !rising)
        b_hi = lifted.back();
    t = boundary_parameter(
        srf,
        crv,
        p,
        b_lo,
        b_hi
    );
    q = crv.point_at(t);
}

/// Extrapolates a seeded parameter estimate from `lifted` and flags seam-end seeding.
double next_lifted_seed(
    const std::vector<double>& lifted,
    bool closed,
    const std::pair<double, double>& ends,
    bool& out_seam_seed,
    bool& out_seeded
) {
    const bool at_end0 =
        !lifted.empty() && (lifted[0] == ends.first || lifted[0] == ends.second);
    out_seam_seed = closed && lifted.size() == 1 && at_end0;
    out_seeded = !lifted.empty() && !out_seam_seed;
    if (lifted.size() < 2) {
        if (out_seeded)
            return lifted[0];
        return 0.0;
    }
    return 2.0 * lifted[lifted.size() - 1] - lifted[lifted.size() - 2];
}

/// Returns true when 2D UV segments `a0-a1` and `b0-b1` cross strictly in their interiors.
bool uv_segments_cross_strictly(
    const Point& a0,
    const Point& a1,
    const Point& b0,
    const Point& b1
) {
    const double dax = a1[0] - a0[0];
    const double day = a1[1] - a0[1];
    const double dbx = b1[0] - b0[0];
    const double dby = b1[1] - b0[1];
    const double det = dax * (-dby) - day * (-dbx);
    if (std::abs(det) <= 1e-28)
        return false;
    const double rx = b0[0] - a0[0];
    const double ry = b0[1] - a0[1];
    const double ta = (rx * (-dby) - ry * (-dbx)) / det;
    const double tb = (dax * ry - day * rx) / det;
    return ta > 1e-7 && ta < 1.0 - 1e-7 && tb > 1e-7 && tb < 1.0 - 1e-7;
}

/// Returns true when 2D UV step `prev -> last -> cur` reverses nearly `180` degrees or coincides.
bool is_uv_hairpin(const Point& prev, const Point& last, const Point& cur) {
    const double dx1 = last[0] - prev[0];
    const double dy1 = last[1] - prev[1];
    const double dx2 = cur[0] - last[0];
    const double dy2 = cur[1] - last[1];
    const double l1 = std::hypot(dx1, dy1);
    const double l2 = std::hypot(dx2, dy2);
    if (l2 <= 1e-13 * std::max(1.0, l1))
        return true;
    return l1 > 0.0 && (dx1 * dx2 + dy1 * dy2) <= 0.0
        && std::abs(dx1 * dy2 - dy1 * dx2) <= 1e-2 * l1 * l2;
}

/// Returns monotone, non-self-crossing sample indices from `samples` preserving both endpoints.
std::vector<size_t> collect_unfolded_uv_indices(
    const std::vector<std::tuple<double, Point, Point>>& samples
) {
    std::vector<size_t> keep;
    keep.reserve(samples.size());
    keep.push_back(0);
    for (size_t k = 1; k + 1 < samples.size(); ++k) {
        const Point& cur = std::get<1>(samples[k]);
        while (keep.size() >= 2 && is_uv_hairpin(
            std::get<1>(samples[keep[keep.size() - 2]]),
            std::get<1>(samples[keep.back()]),
            cur
        ))
            keep.pop_back();
        const Point& last = std::get<1>(samples[keep.back()]);
        size_t hit = keep.size();
        for (size_t m = 0; m + 2 < keep.size(); ++m) {
            if (uv_segments_cross_strictly(
                std::get<1>(samples[keep[m]]),
                std::get<1>(samples[keep[m + 1]]),
                last,
                cur
            )) {
                hit = m + 1;
                break;
            }
        }
        if (hit < keep.size())
            keep.resize(hit);
        keep.push_back(k);
    }
    const Point& end_uv = std::get<1>(samples.back());
    while (keep.size() >= 2 && is_uv_hairpin(
        std::get<1>(samples[keep[keep.size() - 2]]),
        std::get<1>(samples[keep.back()]),
        end_uv
    ))
        keep.pop_back();
    keep.push_back(samples.size() - 1);
    return keep;
}

/// Unfolds `180`-degree UV hairpins in `samples` in-place while keeping all 3D boundary nodes.
void unfold_lifted_uv_samples(std::vector<std::tuple<double, Point, Point>>& samples) {
    if (samples.size() <= 2 || mesh_parametric_metadata::capture_depth)
        return;
    const std::vector<size_t> keep = collect_unfolded_uv_indices(samples);
    if (keep.size() == samples.size())
        return;
    for (size_t j = 0; j + 1 < keep.size(); ++j) {
        const size_t a = keep[j];
        const size_t b = keep[j + 1];
        if (b <= a + 1)
            continue;
        std::vector<double> cum(b - a + 1, 0.0);
        for (size_t k = a + 1; k <= b; ++k)
            cum[k - a] = cum[k - a - 1]
                + std::get<2>(samples[k - 1]).distance(std::get<2>(samples[k]));
        const double total = cum.back();
        const Point& qa = std::get<1>(samples[a]);
        const Point& qb = std::get<1>(samples[b]);
        const double span = static_cast<double>(b - a);
        for (size_t k = a + 1; k < b; ++k) {
            double frac = static_cast<double>(k - a) / span;
            if (total > 1e-15) {
                const double lo = static_cast<double>(k - a) * 1e-4 / span;
                const double hi = 1.0 - static_cast<double>(b - k) * 1e-4 / span;
                frac = std::clamp(cum[k - a] / total, lo, hi);
            }
            std::get<1>(samples[k]) = Point(
                qa[0] + (qb[0] - qa[0]) * frac,
                qa[1] + (qb[1] - qa[1]) * frac,
                0.0
            );
        }
    }
}

/// Lifts canonical 3D boundary points of edge `ei` onto pcurve `ci` of face `fi`.
void lift_canonical(
    const BRep& b,
    int fi,
    int ei,
    int ci,
    EdgeBoundary& boundary,
    std::vector<std::tuple<double, Point, Point>>& samples
) {
    const BRepFace& face = b.m_faces[fi];
    const BRepEdge& edge = b.m_edges[ei];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const NurbsCurve& crv = b.m_curves_2d[ci].nurbs();
    const bool cached = boundary.basis.count(ei) > 0
        && std::get<0>(boundary.basis[ei]) == fi
        && std::get<1>(boundary.basis[ei]) == ci
        && boundary.samples.count(ei) > 0;
    const std::vector<Point>& points = boundary.points[ei];
    const bool planar = is_planar_patch(srf);
    const bool closed = edge.start_vertex == edge.end_vertex;
    const std::pair<double, double> ends = crv.domain();
    std::vector<double> lifted;

    for (size_t index = 0; index < points.size(); ++index) {
        const Point& p = points[index];
        bool seam_seed = false;
        bool seeded = false;
        const double seed = next_lifted_seed(
            lifted,
            closed,
            ends,
            seam_seed,
            seeded
        );
        double t = 0.0;
        Point q;
        if (cached) {
            t = boundary.samples[ei][index].first;
            q = boundary.samples[ei][index].second;
        } else {
            t = canonical_parameter(
                srf,
                crv,
                p,
                planar,
                seeded,
                seed
            );
            q = crv.point_at(t);
        }
        refine_lifted_point_if_off_surface(
            srf, crv, p, edge.tolerance, face.tolerance, closed, ends, lifted, t, q
        );
        if (seam_seed && !cached) {
            double side = ends.second;
            if (std::abs(t - ends.first) <= std::abs(t - ends.second))
                side = ends.first;
            lifted[0] = side;
            std::get<0>(samples[0]) = side;
            std::get<1>(samples[0]) = crv.point_at(side);
        }
        lifted.push_back(t);
        samples.push_back({t, q, p});
    }
    finalize_lifted_canonical_samples(
        b, edge, crv, points, closed, cached, ends, lifted, samples
    );
    if (!cached)
        unfold_lifted_uv_samples(samples);
}

/// Returns interior parametric crease knots of `surface` in `(u, v)`.
std::array<std::vector<double>, 2> parametric_crease_knots(const NurbsSurface& surface) {
    return NurbsSurfaceTrimmed::crease_knots(surface);
}

/// Snaps `uv` onto any crease knot of `surface` within `1e-9` of the domain span.
void pin_to_creases(
    const NurbsSurface& surface,
    const std::array<std::vector<double>, 2>& creases,
    Point& uv
) {
    for (int dir = 0; dir < 2; ++dir) {
        const double span = surface.domain(dir).second - surface.domain(dir).first;
        for (double knot : creases[dir]) {
            if (std::abs(uv[dir] - knot) <= 1e-9 * span)
                uv[dir] = knot;
        }
    }
}

/// Inserts bisected crease crossings of `crv` across `creases` into `(points, parameters)`.
void insert_own_crease_crossings(
    const NurbsCurve& crv,
    const std::array<std::vector<double>, 2>& creases,
    std::vector<Point>& points,
    std::vector<double>& parameters
) {
    for (int dir = 0; dir < 2; ++dir) {
        for (double knot : creases[dir]) {
            for (size_t k = 1; k < points.size(); ++k) {
                const bool crosses = (points[k - 1][dir] < knot && points[k][dir] > knot)
                    || (points[k - 1][dir] > knot && points[k][dir] < knot);
                if (!crosses)
                    continue;

                double low = parameters[k - 1];
                double high = parameters[k];
                for (int step = 0; step < 64; ++step) {
                    const double middle = 0.5 * (low + high);
                    if ((crv.point_at(middle)[dir] < knot) == (points[k - 1][dir] < knot))
                        low = middle;
                    else
                        high = middle;
                }

                Point crossing = crv.point_at(low);
                crossing[dir] = knot;
                points.insert(points.begin() + static_cast<ptrdiff_t>(k), crossing);
                parameters.insert(parameters.begin() + static_cast<ptrdiff_t>(k), low);
            }
        }
    }
}

/// Excises collinear `180`-degree UV hairpin reversals and self-crossing micro-folds in `samples`.
void prune_folded_uv_samples(std::vector<std::tuple<double, Point, Point>>& samples) {
    if (samples.size() <= 3 || mesh_parametric_metadata::capture_depth)
        return;
    const std::vector<size_t> keep = collect_unfolded_uv_indices(samples);
    if (keep.size() == samples.size() || keep.size() < 2)
        return;
    std::vector<std::tuple<double, Point, Point>> kept;
    kept.reserve(keep.size());
    for (size_t idx : keep)
        kept.push_back(samples[idx]);
    samples = std::move(kept);
}

/// Generates initial crease-pinned and adaptively refined samples for an unsampled pcurve `crv`.
std::vector<std::tuple<double, Point, Point>> fresh_samples(
    const NurbsSurface& srf,
    const NurbsCurve& crv,
    const NurbsCurve& world,
    const std::pair<Point, Point>& ends,
    double scale,
    double angle,
    double chord
) {
    std::vector<Point> points;
    std::vector<double> parameters;
    if (crv.degree() <= 1 && !crv.is_rational() && is_planar_patch(srf)) {
        for (int k = 0; k < crv.cv_count(); ++k) {
            points.push_back(crv.get_cv(k));
            parameters.push_back(crv.greville_abcissa(k));
        }
    } else {
        double turning = 0.0;
        for (int k = 2; k < world.cv_count(); ++k) {
            const Vector a = world.get_cv(k - 1) - world.get_cv(k - 2);
            const Vector b = world.get_cv(k) - world.get_cv(k - 1);
            if (a.magnitude() > 0.0 && b.magnitude() > 0.0) {
                const double raw_cos = a.dot(b) / (a.magnitude() * b.magnitude());
                turning += std::acos(std::clamp(raw_cos, -1.0, 1.0)) * 180.0 / std::numbers::pi;
            }
        }
        const int count = std::min(
            static_cast<int>(std::ceil(std::max(2.0 * turning, 360.0) / std::max(angle, 0.1))) + 1,
            4096
        );
        std::tie(points, parameters) = crv.divide_by_count(count, true);
    }

    const std::array<std::vector<double>, 2> creases = parametric_crease_knots(srf);
    for (Point& point : points)
        pin_to_creases(srf, creases, point);
    insert_own_crease_crossings(
        crv,
        creases,
        points,
        parameters
    );

    std::vector<std::tuple<double, Point, Point>> samples;
    for (size_t k = 0; k < points.size(); ++k) {
        const Point& q = points[k];
        samples.push_back({parameters[k], q, srf.point_at(q[0], q[1])});
    }
    snap_sample_ends(samples, ends);
    std::vector<std::tuple<double, Point, Point>> refined = refine_surface_boundary(
        srf,
        crv,
        samples,
        scale,
        angle,
        chord
    );
    prune_folded_uv_samples(refined);
    return refined;
}

/// Evaluates `other` at the affine domain fraction corresponding to `t` on `crv`.
Point map_pcurve_point(const NurbsCurve& crv, const NurbsCurve& other, double t) {
    const double share = (t - crv.domain().first) / (crv.domain().second - crv.domain().first);
    const std::pair<double, double> odom = other.domain();
    return other.point_at(odom.first + share * (odom.second - odom.first));
}

/// Inserts boundary samples where `edge` crosses parametric creases on neighboring surfaces.
void add_other_face_creases(
    const BRep& b,
    int fi,
    const BRepEdge& edge,
    const NurbsCurve& crv,
    std::vector<std::tuple<double, Point, Point>>& samples
) {
    const NurbsSurface& own = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    for (const BRepCurveOnSurface& use : edge.pcurves) {
        if (use.surface_index == b.m_faces[fi].surface_index)
            continue;

        const NurbsCurve& other = b.m_curves_2d[use.curve_2d_index].nurbs();
        const std::array<std::vector<double>, 2> creases =
            parametric_crease_knots(b.m_surfaces[use.surface_index].nurbs());
        for (int dir = 0; dir < 2; ++dir) {
            for (double knot : creases[dir]) {
                for (size_t k = 1; k < samples.size(); ++k) {
                    double low = std::get<0>(samples[k - 1]);
                    double high = std::get<0>(samples[k]);
                    const double start = map_pcurve_point(crv, other, low)[dir] - knot;
                    const double end_d = map_pcurve_point(crv, other, high)[dir] - knot;
                    if (start == 0.0 || start * end_d >= 0.0)
                        continue;

                    for (int step = 0; step < 64; ++step) {
                        const double middle = 0.5 * (low + high);
                        if ((map_pcurve_point(crv, other, middle)[dir] - knot) * start > 0.0)
                            low = middle;
                        else
                            high = middle;
                    }

                    const Point uv = crv.point_at(low);
                    samples.insert(
                        samples.begin() + static_cast<ptrdiff_t>(k),
                        {low, uv, own.point_at(uv[0], uv[1])}
                    );
                    break;
                }
            }
        }
    }
}

/// Samples fresh boundary positions for an unsampled or degenerated edge use `er` on face `fi`.
void sample_fresh_edge_use(
    const BRep& b,
    int fi,
    int ei,
    const NurbsCurve& crv,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord,
    std::vector<std::tuple<double, Point, Point>>& samples
) {
    const BRepEdge& edge = b.m_edges[ei];
    const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    const NurbsCurve* world_ptr = &crv;
    if (!edge.degenerated)
        world_ptr = &b.m_curves_3d[edge.curve_3d_index].nurbs();
    std::pair<Point, Point> ends = edge_ends(b, ei);
    if (boundary.loose.count(ei) > 0)
        ends = boundary.loose.at(ei);

    samples = fresh_samples(
        srf,
        crv,
        *world_ptr,
        ends,
        edge_scale(boundary, ei, scale),
        angle,
        chord
    );
    add_other_face_creases(
        b,
        fi,
        edge,
        crv,
        samples
    );

    const Point& vertex = b.m_vertices[edge.start_vertex].point;
    bool point_degen = edge.degenerated;
    if (point_degen) {
        for (const std::tuple<double, Point, Point>& sample : samples) {
            const Point& uv = std::get<1>(sample);
            if (Point(srf.point(uv[0], uv[1])).distance(vertex) > boundary.reach) {
                point_degen = false;
                break;
            }
        }
    }

    std::vector<Point> positions;
    for (std::tuple<double, Point, Point>& sample : samples) {
        if (point_degen)
            std::get<2>(sample) = vertex;
        else if (edge.degenerated)
            std::get<2>(sample) = srf.point_at(std::get<1>(sample)[0], std::get<1>(sample)[1]);
        positions.push_back(std::get<2>(sample));
    }
    boundary.points[ei] = positions;
}

/// Produces oriented `(t, uv, point)` samples for edge use `er` on CDT face `fi`.
bool edge_use_samples(
    const BRep& b,
    int fi,
    const BRepRef& er,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord,
    std::vector<std::tuple<double, Point, Point>>& samples
) {
    const int ei = er.index;
    const BRepEdge& edge = b.m_edges[ei];
    const int ci = b.pcurve_index(ei, fi, er.orientation);
    if (ci < 0)
        return false;

    const std::tuple<int, int, int, int> key{fi, ei, ci, static_cast<int>(er.orientation)};
    const std::map<
        std::tuple<int, int, int, int>,
        std::vector<std::tuple<double, Point, Point>>>::const_iterator cached =
        boundary.parametric_uses.find(key);
    if (mesh_parametric_metadata::capture_depth && cached != boundary.parametric_uses.end()) {
        samples = cached->second;
        return samples.size() >= 2;
    }

    const NurbsCurve& crv = b.m_curves_2d[ci].nurbs();
    if (boundary.points.count(ei) > 0 && !edge.degenerated)
        lift_canonical(
            b,
            fi,
            ei,
            ci,
            boundary,
            samples
        );
    else
        sample_fresh_edge_use(
            b,
            fi,
            ei,
            crv,
            boundary,
            scale,
            angle,
            chord,
            samples
        );

    if (!edge.degenerated && edge.start_vertex == edge.end_vertex && samples.size() > 1) {
        const std::tuple<double, Point, Point> first = samples.front();
        if (!same_boundary_point(std::get<2>(first), std::get<2>(samples.back()))) {
            const double t_end = crv.domain().second;
            samples.push_back({t_end, crv.point_at(t_end), std::get<2>(first)});
        }
    }
    if (er.orientation == BRepOrientation::Reversed)
        std::reverse(samples.begin(), samples.end());
    return samples.size() >= 2;
}

/// Shared boundary sample sequence for one oriented edge use during parametric crease sync.
struct ParametricBoundaryUse {
    int face = -1;                                         // Incident face index
    int edge = -1;                                         // Edge index
    int pcurve = -1;                                       // 2D pcurve pool index
    BRepOrientation orientation = BRepOrientation::Forward; // Edge use orientation
    std::vector<std::tuple<double, Point, Point>> samples; // Oriented boundary samples
    bool reversed = false;                                 // True when aligned opposite canonical
};

/// Tests exact coordinate equality of `first` and `second`.
bool parametric_same_point(const Point& first, const Point& second) {
    return first[0] == second[0] && first[1] == second[1] && first[2] == second[2];
}

/// Aligns `use.samples` to `canonical` sample order and records whether it was reversed.
bool align_parametric_use(
    const std::vector<std::tuple<double, Point, Point>>& canonical,
    ParametricBoundaryUse& use
) {
    if (canonical.size() != use.samples.size())
        return false;
    bool forward = true;
    bool reversed = true;
    for (size_t i = 0; i < canonical.size(); ++i) {
        const Point& point = std::get<2>(canonical[i]);
        forward = forward && parametric_same_point(point, std::get<2>(use.samples[i]));
        reversed = reversed
            && parametric_same_point(point, std::get<2>(use.samples[canonical.size() - 1 - i]));
    }
    if (forward == reversed)
        return false;
    use.reversed = reversed;
    if (reversed)
        std::reverse(use.samples.begin(), use.samples.end());
    return true;
}

/// Collects fractional crease crossings along `segment` across all `uses` of a shared edge.
std::map<double, std::vector<std::tuple<size_t, int, double>>> parametric_segment_cuts(
    const std::vector<ParametricBoundaryUse>& uses,
    const std::vector<std::array<std::vector<double>, 2>>& creases,
    size_t segment
) {
    std::map<double, std::vector<std::tuple<size_t, int, double>>> cuts = {{0.0, {}}, {1.0, {}}};
    for (size_t index = 0; index < uses.size(); ++index) {
        const ParametricBoundaryUse& use = uses[index];
        const std::array<std::vector<double>, 2>& knots = creases[index];
        const Point& first = std::get<1>(use.samples[segment]);
        const Point& last = std::get<1>(use.samples[segment + 1]);
        for (int direction = 0; direction < 2; ++direction) {
            for (double knot : knots[direction]) {
                if (!(knot > std::min(first[direction], last[direction])
                      && knot < std::max(first[direction], last[direction])))
                    continue;
                const double fraction =
                    (knot - first[direction]) / (last[direction] - first[direction]);
                if (!std::isfinite(fraction) || !(fraction > 0.0 && fraction < 1.0))
                    throw std::runtime_error(
                        "Native tessellation cannot represent a shared crease crossing"
                    );
                cuts[fraction].push_back({index, direction, knot});
            }
        }
    }
    return cuts;
}

/// Verifies that no segment of `use.samples` strictly crosses an interior crease in `knots`.
void verify_parametric_partition(
    const ParametricBoundaryUse& use,
    const std::array<std::vector<double>, 2>& knots
) {
    for (size_t i = 1; i < use.samples.size(); ++i) {
        const Point& first = std::get<1>(use.samples[i - 1]);
        const Point& last = std::get<1>(use.samples[i]);
        for (int direction = 0; direction < 2; ++direction) {
            for (double knot : knots[direction]) {
                if (knot > std::min(first[direction], last[direction])
                    && knot < std::max(first[direction], last[direction]))
                    throw std::runtime_error(
                        "Native tessellation shared crease partition is unresolved"
                    );
            }
        }
    }
}

/// Appends interpolated samples for one fractional `cut` across all `uses` into `expanded`.
void append_parametric_cut_samples(
    const std::vector<std::tuple<double, Point, Point>>& canonical,
    const std::vector<ParametricBoundaryUse>& uses,
    size_t segment,
    double cut_frac,
    const std::vector<std::tuple<size_t, int, double>>& pins,
    std::vector<std::vector<std::tuple<double, Point, Point>>>& expanded
) {
    const Point& a = std::get<2>(canonical[segment]);
    const Point& b = std::get<2>(canonical[segment + 1]);
    Point point = a + (b - a) * cut_frac;
    if (cut_frac == 0.0)
        point = a;
    else if (cut_frac == 1.0)
        point = b;

    for (size_t index = 0; index < uses.size(); ++index) {
        const std::tuple<double, Point, Point>& first = uses[index].samples[segment];
        const std::tuple<double, Point, Point>& last = uses[index].samples[segment + 1];
        Point uv = std::get<1>(first) + (std::get<1>(last) - std::get<1>(first)) * cut_frac;
        if (cut_frac == 0.0)
            uv = std::get<1>(first);
        else if (cut_frac == 1.0)
            uv = std::get<1>(last);
        for (const std::tuple<size_t, int, double>& pin : pins) {
            if (std::get<0>(pin) == index)
                uv[std::get<1>(pin)] = std::get<2>(pin);
        }

        double parameter = std::get<0>(first)
            + (std::get<0>(last) - std::get<0>(first)) * cut_frac;
        if (cut_frac == 0.0)
            parameter = std::get<0>(first);
        else if (cut_frac == 1.0)
            parameter = std::get<0>(last);
        expanded[index].push_back({parameter, uv, point});
    }
}

/// Splits all `uses` of a shared edge synchronously at every incident surface's crease knots.
bool split_parametric_edge(
    const BRep& brep,
    std::vector<ParametricBoundaryUse>& uses,
    size_t& added
) {
    const std::vector<std::tuple<double, Point, Point>> canonical = uses[0].samples;
    for (size_t i = 1; i < uses.size(); ++i) {
        if (!align_parametric_use(canonical, uses[i]))
            throw std::runtime_error(
                "Native tessellation has incompatible shared edge sample ancestry"
            );
    }

    std::vector<std::array<std::vector<double>, 2>> creases;
    for (ParametricBoundaryUse& use : uses) {
        const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[use.face].surface_index].nurbs();
        creases.push_back(parametric_crease_knots(surface));
        for (std::tuple<double, Point, Point>& sample : use.samples)
            pin_to_creases(surface, creases.back(), std::get<1>(sample));
    }

    std::vector<std::vector<std::tuple<double, Point, Point>>> expanded(uses.size());
    bool changed = false;
    for (size_t segment = 0; segment + 1 < canonical.size(); ++segment) {
        const std::map<double, std::vector<std::tuple<size_t, int, double>>> cuts =
            parametric_segment_cuts(uses, creases, segment);
        changed = changed || (cuts.size() > 2);
        for (const std::pair<const double, std::vector<std::tuple<size_t, int, double>>>& cut :
             cuts) {
            if (cut.first == 1.0 && segment + 2 < canonical.size())
                continue;
            if (cut.first != 0.0 && cut.first != 1.0 && ++added > 200000)
                throw std::runtime_error(
                    "Native tessellation exceeded its shared boundary node budget"
                );
            append_parametric_cut_samples(
                canonical,
                uses,
                segment,
                cut.first,
                cut.second,
                expanded
            );
        }
    }

    for (size_t i = 0; i < uses.size(); ++i) {
        uses[i].samples = std::move(expanded[i]);
        verify_parametric_partition(uses[i], creases[i]);
        if (uses[i].reversed)
            std::reverse(uses[i].samples.begin(), uses[i].samples.end());
    }
    return changed;
}

/// Groups non-degenerated boundary edge uses across all faces of `brep` by edge index.
std::map<int, std::vector<std::pair<int, BRepRef>>> collect_nondegenerated_edge_uses(
    const BRep& brep
) {
    std::map<int, std::vector<std::pair<int, BRepRef>>> uses;
    for (int face = 0; face < brep.face_count(); ++face) {
        for (const BRepRef& wire : brep.m_faces[face].wires) {
            for (const BRepRef& edge : brep.wire_edges(wire)) {
                if (!brep.m_edges[edge.index].degenerated
                    && is_boundary_orientation(edge.orientation))
                    uses[edge.index].push_back({face, edge});
            }
        }
    }
    return uses;
}

/// Refines canonical edge samples against every non-paced surface sharing each edge.
std::set<int> refine_parametric_boundaries(
    const BRep& brep,
    const std::vector<bool>& paced,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    const std::map<int, std::vector<std::pair<int, BRepRef>>> uses =
        collect_nondegenerated_edge_uses(brep);
    std::set<int> rebuild;
    for (const std::pair<const int, std::vector<std::pair<int, BRepRef>>>& group : uses) {
        bool has_paced = false;
        for (const std::pair<int, BRepRef>& use : group.second) {
            if (paced[use.first])
                has_paced = true;
        }
        if (has_paced)
            continue;

        for (const std::pair<int, BRepRef>& use : group.second) {
            std::vector<std::tuple<double, Point, Point>> samples;
            if (!edge_use_samples(
                brep,
                use.first,
                use.second,
                boundary,
                scale,
                angle,
                chord,
                samples
            ))
                continue;
            const NurbsSurface& surface =
                brep.m_surfaces[brep.m_faces[use.first].surface_index].nurbs();
            const int pcurve = brep.pcurve_index(group.first, use.first, use.second.orientation);
            const std::vector<std::tuple<double, Point, Point>> refined = refine_surface_boundary(
                surface,
                brep.m_curves_2d[pcurve].nurbs(),
                samples,
                scale,
                angle,
                chord
            );
            if (refined.size() <= samples.size())
                continue;

            std::vector<Point> points;
            for (const std::tuple<double, Point, Point>& sample : refined)
                points.push_back(std::get<2>(sample));
            if (use.second.orientation == BRepOrientation::Reversed)
                std::reverse(points.begin(), points.end());
            boundary.points[group.first] = points;
            boundary.samples.erase(group.first);
            boundary.basis.erase(group.first);
            for (const std::pair<int, BRepRef>& other : group.second)
                rebuild.insert(other.first);
        }
    }
    return rebuild;
}

/// Synchronizes shared boundary crease partitions across faces when parametric metadata is active.
std::set<int> synchronize_parametric_boundaries(
    const BRep& brep,
    const std::vector<bool>& paced,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    if (!mesh_parametric_metadata::capture_depth)
        return {};
    std::set<int> rebuild = refine_parametric_boundaries(
        brep,
        paced,
        boundary,
        scale,
        angle,
        chord
    );
    std::map<int, std::vector<ParametricBoundaryUse>> groups;
    for (int face = 0; face < brep.face_count(); ++face) {
        for (const BRepRef& wire : brep.m_faces[face].wires) {
            for (const BRepRef& edge : brep.wire_edges(wire)) {
                if (brep.m_edges[edge.index].degenerated
                    || !is_boundary_orientation(edge.orientation))
                    continue;
                const int pc = brep.pcurve_index(edge.index, face, edge.orientation);
                ParametricBoundaryUse use{face, edge.index, pc, edge.orientation, {}, false};
                if (!edge_use_samples(
                    brep,
                    face,
                    edge,
                    boundary,
                    scale,
                    angle,
                    chord,
                    use.samples
                ))
                    throw std::runtime_error(
                        "Native tessellation cannot collect a shared boundary use"
                    );
                groups[edge.index].push_back(std::move(use));
            }
        }
    }

    size_t added = 0;
    for (std::pair<const int, std::vector<ParametricBoundaryUse>>& group : groups) {
        const bool changed = split_parametric_edge(brep, group.second, added);
        for (ParametricBoundaryUse& use : group.second) {
            if (changed)
                rebuild.insert(use.face);
            const std::tuple<int, int, int, int> key{
                use.face,
                use.edge,
                use.pcurve,
                static_cast<int>(use.orientation),
            };
            boundary.parametric_uses[key] = std::move(use.samples);
        }
    }
    return rebuild;
}

/// Corner turn state of one wire edge use after local UV self-crossing clipping.
struct WireTurn {
    size_t from = 0;                            // First active sample index on the edge
    size_t last = 0;                            // Last active sample index on the edge
    bool turned = false;                        // True when clipped at its end
    bool skipped = false;                       // True when bypassed across a degenerated bridge
    std::optional<std::pair<Point, Point>> at;  // Optional interior `(uv, xyz)` crossing apex
};

/// Appends non-degenerate triangle `{x, y, z}` to `caps`.
void push_cap_triangle(
    std::vector<std::array<Point, 3>>& caps,
    const Point& x,
    const Point& y,
    const Point& z
) {
    if (!same_boundary_point(x, y) && !same_boundary_point(y, z) && !same_boundary_point(z, x))
        caps.push_back({x, y, z});
}

/// Tests one segment pair `(ka, kb)` for a local UV corner crossing and clips `turns` + `caps`.
bool try_clip_wire_corner_pair(
    const NurbsSurface& srf,
    const std::vector<BRepRef>& wire,
    const std::vector<std::vector<std::tuple<double, Point, Point>>>& edge_samples,
    size_t ei,
    size_t next,
    size_t ka,
    size_t kb,
    const Point& vp,
    double allowed,
    std::vector<WireTurn>& turns,
    std::vector<std::array<Point, 3>>& caps
) {
    const std::vector<std::tuple<double, Point, Point>>& sa = edge_samples[ei];
    const std::vector<std::tuple<double, Point, Point>>& sb = edge_samples[next];
    const Point& a0 = std::get<1>(sa[ka]);
    const Point& a1 = std::get<1>(sa[ka + 1]);
    const Point& b0 = std::get<1>(sb[kb]);
    const Point& b1 = std::get<1>(sb[kb + 1]);
    const double dax = a1[0] - a0[0];
    const double day = a1[1] - a0[1];
    const double dbx = b1[0] - b0[0];
    const double dby = b1[1] - b0[1];
    const double det = dax * (-dby) - day * (-dbx);
    if (std::abs(det) <= 1e-24)
        return false;

    const double rx = b0[0] - a0[0];
    const double ry = b0[1] - a0[1];
    const double ta = (rx * (-dby) - ry * (-dbx)) / det;
    const double tb = (dax * ry - day * rx) / det;
    if (ta < -1e-9 || ta > 1.0 + 1e-9 || tb < -1e-9 || tb > 1.0 + 1e-9)
        return false;
    if (ka + 2 == sa.size() && kb == 0 && ta > 1.0 - 1e-7 && tb < 1e-7)
        return false;

    const Point uv_hit(a0[0] + ta * dax, a0[1] + ta * day, 0.0);
    if (srf.point_at(uv_hit[0], uv_hit[1]).distance(vp) > allowed)
        return false;

    size_t i = ka;
    if (ta > 1.0 - 1e-6)
        i = ka + 1;
    size_t j = kb;
    if (tb > 1.0 - 1e-6)
        j = kb + 1;
    const bool on_a = ta < 1e-6 || i > ka;
    const bool on_b = tb < 1e-6 || j > kb;
    if (on_a && on_b && i == turns[ei].from)
        return false;

    turns[ei].turned = true;
    turns[ei].last = i;
    if (on_a && on_b)
        turns[ei].last = i - 1;
    turns[next].from = j + 1;
    if (on_b)
        turns[next].from = j;
    for (size_t m = (ei + 1) % wire.size(); m != next; m = (m + 1) % wire.size())
        turns[m].skipped = true;

    const Point& p0 = std::get<2>(sa[ka]);
    const Point& p1 = std::get<2>(sa[ka + 1]);
    if (!on_a && !on_b)
        turns[ei].at = {uv_hit, p0 + (p1 - p0) * ta};
    Point apex = std::get<2>(sa[i]);
    if (on_b)
        apex = std::get<2>(sb[j]);
    if (turns[ei].at)
        apex = turns[ei].at->second;

    std::vector<Point> past;
    for (size_t k = turns[ei].last; k < sa.size(); ++k)
        past.push_back(std::get<2>(sa[k]));
    for (size_t m = (ei + 1) % wire.size(); m != next; m = (m + 1) % wire.size()) {
        for (size_t k = 1; k + 1 < edge_samples[m].size(); ++k)
            past.push_back(std::get<2>(edge_samples[m][k]));
    }
    for (size_t k = 0; k <= turns[next].from; ++k)
        past.push_back(std::get<2>(sb[k]));
    for (size_t k = 0; k + 1 < past.size(); ++k)
        push_cap_triangle(
            caps,
            past[k],
            past[k + 1],
            apex
        );
    return true;
}

/// Returns the earliest arrival segment index on `sa` connected to `vp` within `2 * allowed`.
size_t corner_arrival_start(
    const std::vector<std::tuple<double, Point, Point>>& sa,
    size_t begin,
    const Point& vp,
    double allowed
) {
    if (sa.size() < 2 || sa.size() - 2 <= begin)
        return begin;
    size_t ka_min = sa.size() - 2;
    while (ka_min > begin && std::get<2>(sa[ka_min]).distance(vp) <= 2.0 * allowed)
        --ka_min;
    return ka_min;
}

/// Returns the latest departure segment index on `sb` connected to `vp` within `2 * allowed`.
size_t corner_departure_end(
    const std::vector<std::tuple<double, Point, Point>>& sb,
    size_t end,
    const Point& vp,
    double allowed
) {
    size_t kb_max = 0;
    while (kb_max + 1 < end && std::get<2>(sb[kb_max + 1]).distance(vp) <= 2.0 * allowed)
        ++kb_max;
    return kb_max;
}

/// Searches the connected neighborhood of shared vertex `vp` for an outermost UV crossing.
void clip_one_wire_corner(
    const NurbsSurface& srf,
    const std::vector<BRepRef>& wire,
    const std::vector<std::vector<std::tuple<double, Point, Point>>>& edge_samples,
    size_t ei,
    size_t next,
    const Point& vp,
    double allowed,
    std::vector<WireTurn>& turns,
    std::vector<std::array<Point, 3>>& caps
) {
    const size_t ka_min = corner_arrival_start(
        edge_samples[ei],
        turns[ei].from,
        vp,
        allowed
    );
    const size_t kb_max = corner_departure_end(
        edge_samples[next],
        turns[next].last,
        vp,
        allowed
    );
    bool found = false;
    for (size_t ka = ka_min; ka + 1 < edge_samples[ei].size() && !found; ++ka) {
        for (size_t kb = kb_max + 1; kb-- > 0 && !found;) {
            found = try_clip_wire_corner_pair(
                srf,
                wire,
                edge_samples,
                ei,
                next,
                ka,
                kb,
                vp,
                allowed,
                turns,
                caps
            );
        }
    }
}

/// Detects and clips UV corner self-crossings inside shared vertex tolerance balls along `wire`.
void clip_wire_corner_turns(
    const BRep& b,
    const BRepFace& face,
    const NurbsSurface& srf,
    const std::vector<BRepRef>& wire,
    const std::vector<std::vector<std::tuple<double, Point, Point>>>& edge_samples,
    std::vector<WireTurn>& turns,
    std::vector<std::array<Point, 3>>& caps
) {
    for (size_t ei = 0; ei < wire.size() && wire.size() >= 2; ++ei) {
        if (b.m_edges[wire[ei].index].degenerated)
            continue;
        size_t next = (ei + 1) % wire.size();
        while (next != ei && b.m_edges[wire[next].index].degenerated)
            next = (next + 1) % wire.size();
        if (next == ei || edge_samples[ei].size() < 2 || turns[next].last == 0)
            continue;

        const BRepEdge& ea = b.m_edges[wire[ei].index];
        int v_shared = ea.start_vertex;
        if (wire[ei].orientation == BRepOrientation::Forward)
            v_shared = ea.end_vertex;
        const Point& vp = b.m_vertices[v_shared].point;
        const double allowed = 2.0 * b.m_vertices[v_shared].tolerance + 2.0 * face.tolerance + 1e-6;
        clip_one_wire_corner(
            srf,
            wire,
            edge_samples,
            ei,
            next,
            vp,
            allowed,
            turns,
            caps
        );
    }
}

/// Appends any matching degenerated bridge connecting `p` to `q` at vertex `vid` into `out`.
bool append_vertex_bridge_span(
    const EdgeBoundary& boundary,
    int vid,
    const Point& p,
    const Point& q,
    std::vector<Point>& out
) {
    const std::map<int, std::vector<std::vector<Point>>>::const_iterator it =
        boundary.bridges.find(vid);
    if (it == boundary.bridges.end())
        return false;
    for (const std::vector<Point>& br : it->second) {
        if (same_boundary_point(br.front(), p) && same_boundary_point(br.back(), q)) {
            out.insert(out.end(), br.begin() + 1, br.end());
            return true;
        }
        if (same_boundary_point(br.back(), p) && same_boundary_point(br.front(), q)) {
            out.insert(out.end(), br.rbegin() + 1, br.rend());
            return true;
        }
    }
    return false;
}

/// Emits flat fan cap triangles bridging a loose gap `(end, vertex, after)` at vertex `vid`.
void emit_loose_corner_caps(
    const EdgeBoundary& boundary,
    int vid,
    const Point& vertex,
    const Point& end,
    const Point& after,
    std::vector<std::array<Point, 3>>& caps
) {
    std::vector<Point> chain = {end};
    if (!append_vertex_bridge_span(
        boundary,
        vid,
        end,
        after,
        chain
    )) {
        if (!append_vertex_bridge_span(
            boundary,
            vid,
            end,
            vertex,
            chain
        )
            && !same_boundary_point(end, vertex))
            chain.push_back(vertex);
        if (!append_vertex_bridge_span(
            boundary,
            vid,
            vertex,
            after,
            chain
        )
            && !same_boundary_point(chain.back(), after))
            chain.push_back(after);
    }
    for (size_t k = 1; k + 1 < chain.size(); ++k)
        push_cap_triangle(
            caps,
            chain[0],
            chain[k],
            chain[k + 1]
        );
}

/// Emits UV/3D loop points, edge-use spans, and corner caps for one `wire` of face `fi`.
void emit_trimmed_wire_loop(
    const BRep& b,
    const EdgeBoundary& boundary,
    const std::vector<BRepRef>& wire,
    const std::vector<std::vector<std::tuple<double, Point, Point>>>& edge_samples,
    const std::vector<WireTurn>& turns,
    TrimLoops& loops,
    std::vector<std::tuple<int, size_t, size_t, size_t>>& uses,
    std::vector<std::array<Point, 3>>& caps
) {
    std::vector<Point> uv;
    std::vector<Point> xyz;
    for (size_t ei = 0; ei < wire.size(); ++ei) {
        if (turns[ei].skipped) {
            uses.push_back({wire[ei].index, loops.uv.size(), uv.size(), 0});
            continue;
        }
        const std::vector<std::tuple<double, Point, Point>>& samples = edge_samples[ei];
        const BRepEdge& edge = b.m_edges[wire[ei].index];
        const size_t after_ei = (ei + 1) % wire.size();
        const Point after = std::get<2>(edge_samples[after_ei].front());
        int vid = edge.start_vertex;
        if (wire[ei].orientation == BRepOrientation::Forward)
            vid = edge.end_vertex;
        const Point& vertex = b.m_vertices[vid].point;
        const Point end = std::get<2>(samples.back());
        const bool whole = !turns[ei].turned;
        const size_t from = turns[ei].from;
        size_t count = 0;
        if (turns[ei].last >= from)
            count = turns[ei].last + 1 - from;
        uses.push_back({wire[ei].index, loops.uv.size(), uv.size(), count});

        size_t drop_last = 0;
        if (whole && same_boundary_point(end, after))
            drop_last = 1;
        for (size_t k = 0; k + drop_last < count; ++k) {
            uv.push_back(std::get<1>(samples[from + k]));
            xyz.push_back(std::get<2>(samples[from + k]));
        }
        if (turns[ei].at) {
            uv.push_back(turns[ei].at->first);
            xyz.push_back(turns[ei].at->second);
        }
        if (!edge.degenerated && !turns[after_ei].skipped && !same_boundary_point(end, after))
            emit_loose_corner_caps(
                boundary,
                vid,
                vertex,
                end,
                after,
                caps
            );
    }
    loops.uv.push_back(uv);
    loops.xyz.push_back(xyz);
}

/// Builds UV/3D trim loops, edge-use tagging spans, and loose/corner cap triangles for face `fi`.
bool trim_loops(
    const BRep& b,
    int fi,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord,
    TrimLoops& loops,
    std::vector<std::tuple<int, size_t, size_t, size_t>>& uses,
    std::vector<std::array<Point, 3>>& caps
) {
    const BRepFace& face = b.m_faces[fi];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    for (size_t wi = 0; wi < face.wires.size(); ++wi) {
        std::vector<BRepRef> wire;
        for (const BRepRef& er : b.wire_edges(face.wires[wi])) {
            if (is_boundary_orientation(er.orientation))
                wire.push_back(er);
        }
        if (wire.empty())
            continue;

        std::vector<std::vector<std::tuple<double, Point, Point>>> edge_samples(wire.size());
        for (size_t ei = 0; ei < wire.size(); ++ei) {
            if (!edge_use_samples(
                b,
                fi,
                wire[ei],
                boundary,
                scale,
                angle,
                chord,
                edge_samples[ei]
            ))
                return false;
        }
        for (size_t ei = 0; ei < wire.size() && wire.size() > 1; ++ei) {
            if (b.m_edges[wire[ei].index].degenerated) {
                const size_t prev_ei = (ei + wire.size() - 1) % wire.size();
                const size_t next_ei = (ei + 1) % wire.size();
                std::get<2>(edge_samples[ei].front()) = std::get<2>(edge_samples[prev_ei].back());
                std::get<2>(edge_samples[ei].back()) = std::get<2>(edge_samples[next_ei].front());
            }
        }

        std::vector<WireTurn> turns(wire.size());
        for (size_t ei = 0; ei < wire.size(); ++ei)
            turns[ei].last = edge_samples[ei].size() - 1;
        clip_wire_corner_turns(
            b,
            face,
            srf,
            wire,
            edge_samples,
            turns,
            caps
        );
        emit_trimmed_wire_loop(
            b,
            boundary,
            wire,
            edge_samples,
            turns,
            loops,
            uses,
            caps
        );
    }
    return true;
}

/// Converts 3D point `p` into an exact 3-double lookup key.
std::array<double, 3> point_key_3d(const Point& p) {
    return {p[0], p[1], p[2]};
}

/// Appends wound corner/loose `caps` triangles onto `mesh` consistent with `loops` orientation.
void add_caps(
    Mesh& mesh,
    const TrimLoops& loops,
    const std::vector<std::array<Point, 3>>& caps
) {
    if (caps.empty() || mesh.face.empty())
        return;

    std::map<std::array<double, 3>, size_t> at;
    std::set<std::pair<size_t, size_t>> sides;
    for (const std::pair<const size_t, VertexData>& entry : mesh.vertex)
        at.emplace(point_key_3d(entry.second.position()), entry.first);
    for (const std::pair<const size_t, std::vector<size_t>>& face : mesh.face) {
        for (size_t k = 0; k < face.second.size(); ++k)
            sides.insert({face.second[k], face.second[(k + 1) % face.second.size()]});
    }

    int along = 0;
    for (const std::vector<Point>& loop : loops.xyz) {
        for (size_t k = 0; k < loop.size(); ++k) {
            const std::map<std::array<double, 3>, size_t>::const_iterator a =
                at.find(point_key_3d(loop[k]));
            const std::map<std::array<double, 3>, size_t>::const_iterator c =
                at.find(point_key_3d(loop[(k + 1) % loop.size()]));
            if (a != at.end() && c != at.end()) {
                along += static_cast<int>(sides.count({a->second, c->second}))
                    - static_cast<int>(sides.count({c->second, a->second}));
            }
        }
    }

    const std::optional<std::array<double, 3>> normal = mesh.vertex.begin()->second.normal();
    for (const std::array<Point, 3>& cap : caps) {
        std::vector<size_t> corners;
        for (const Point& p : cap) {
            const std::pair<std::map<std::array<double, 3>, size_t>::iterator, bool> ins =
                at.emplace(point_key_3d(p), 0);
            if (ins.second) {
                ins.first->second = mesh.add_vertex(p);
                if (normal)
                    mesh.vertex[ins.first->second].set_normal(
                        (*normal)[0],
                        (*normal)[1],
                        (*normal)[2]
                    );
            }
            corners.push_back(ins.first->second);
        }
        if (along < 0)
            std::reverse(corners.begin(), corners.end());
        mesh.add_face(corners);
    }
}

/// Sampled UV chord along one pcurve segment of a CDT face.
struct BulgeChord {
    int edge = -1;                              // Owning BRep edge index
    int pcurve = -1;                            // 2D pcurve pool index
    std::tuple<double, Point, Point> first{};   // Start `(t, uv, xyz)` sample
    std::tuple<double, Point, Point> last{};    // End `(t, uv, xyz)` sample
    double bulge = 0.0;                         // Mid-parameter UV sag from straight chord
    double u_lo = 0.0;                          // Tight segment UV min U
    double u_hi = 0.0;                          // Tight segment UV max U
    double v_lo = 0.0;                          // Tight segment UV min V
    double v_hi = 0.0;                          // Tight segment UV max V
    double reach = 0.0;                         // Encroachment reach around segment
};

/// Computes 2D point-to-segment distance from `p` to `[a, c]` in UV coordinates.
double uv_chord_distance(const Point& p, const Point& a, const Point& c) {
    const double dx = c[0] - a[0];
    const double dy = c[1] - a[1];
    const double length = dx * dx + dy * dy;
    double s = 0.0;
    if (length > 0.0)
        s = std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length, 0.0, 1.0);
    return std::hypot(p[0] - a[0] - s * dx, p[1] - a[1] - s * dy);
}

/// Computes the 2D signed cross product `(a - o) x (c - o)` in UV coordinates.
double uv_cross_2d(const Point& o, const Point& a, const Point& c) {
    return (a[0] - o[0]) * (c[1] - o[1]) - (a[1] - o[1]) * (c[0] - o[0]);
}

/// Finds the index of `point` in `canonical` by exact coordinate match, or `canonical.size()`.
long find_canonical_point_index(const std::vector<Point>& canonical, const Point& point) {
    for (size_t idx = 0; idx < canonical.size(); ++idx) {
        if (same_boundary_point(point, canonical[idx]))
            return static_cast<long>(idx);
    }
    return static_cast<long>(canonical.size());
}

/// Finds the closest parameter on `crv` over `[from, to]` to 2D `target` by golden search.
double bisect_chord_closest_param(
    const NurbsCurve& crv,
    const Point& target,
    double from,
    double to
) {
    double low = from;
    double high = to;
    for (int step = 0; step < 60; ++step) {
        const double left = low + (high - low) * 0.382;
        const double right = high - (high - low) * 0.382;
        if (crv.point_at(left).distance(target) < crv.point_at(right).distance(target))
            high = right;
        else
            low = left;
    }
    return (low + high) * 0.5;
}

/// Returns true when `srf(target)` falls inside a vertex ball shared by `(ec, eo)`.
bool target_inside_shared_vertex(
    const BRep& b,
    int fi,
    const NurbsSurface& srf,
    const BRepEdge& ec,
    const BRepEdge& eo,
    const Point& target,
    bool tight_ball
) {
    double scale_allowed = 1.0;
    if (tight_ball)
        scale_allowed = 0.25;
    const Point lifted = srf.point_at(target[0], target[1]);
    for (int v : {ec.start_vertex, ec.end_vertex}) {
        const double allowed = scale_allowed * (
            2.0 * b.m_vertices[std::max(v, 0)].tolerance + 2.0 * b.m_faces[fi].tolerance + 1e-6
        );
        if (v >= 0 && (v == eo.start_vertex || v == eo.end_vertex)
            && lifted.distance(b.m_vertices[v].point) <= allowed)
            return true;
    }
    return false;
}

/// Finds the adjacent insertion slot between `p0` and `p1` in `canonical`, or `-1`.
long find_canonical_chord_slot(
    const std::vector<Point>& canonical,
    const Point& p0,
    const Point& p1
) {
    const long i = find_canonical_point_index(canonical, p0);
    const long j = find_canonical_point_index(canonical, p1);
    const long n = static_cast<long>(canonical.size());
    if (std::abs(i - j) == 1)
        return std::max(i, j);
    if (std::min(i, j) == 0 && std::max(i, j) == n - 1)
        return n;
    return -1;
}

/// Returns true when `c`'s reach-expanded UV box overlaps `other`'s tight UV box.
bool chords_overlap_reach(const BulgeChord& c, const BulgeChord& other) {
    return !(c.u_hi + c.reach < other.u_lo || other.u_hi < c.u_lo - c.reach
        || c.v_hi + c.reach < other.v_lo || other.v_hi < c.v_lo - c.reach);
}

/// Returns true when chords `c` and `other` cross strictly in UV on `(thin_pair, ignore_bulge)`.
bool chords_cross_uv(
    const BulgeChord& c,
    const BulgeChord& other,
    bool thin_pair,
    bool ignore_bulge_order,
    bool shares_any
) {
    if (other.edge == c.edge || (!ignore_bulge_order && other.bulge > c.bulge))
        return false;
    const Point& a = std::get<1>(c.first);
    const Point& z = std::get<1>(c.last);
    const Point& p = std::get<1>(other.first);
    const Point& q = std::get<1>(other.last);
    const double length = std::hypot(z[0] - a[0], z[1] - a[1]);
    if (thin_pair) {
        const double meet_tol = 1e-6 * std::min(length, p.distance(q));
        const bool meets_uv = p.distance(a) <= meet_tol || p.distance(z) <= meet_tol
            || q.distance(a) <= meet_tol || q.distance(z) <= meet_tol;
        return !shares_any && !meets_uv && uv_segments_cross_strictly(
            a, z,
            p, q
        );
    }
    const double meet_tol = 1e-3 * length;
    const bool meets_uv = p.distance(a) <= meet_tol || p.distance(z) <= meet_tol
        || q.distance(a) <= meet_tol || q.distance(z) <= meet_tol;
    return !meets_uv
        && uv_cross_2d(a, z, p) * uv_cross_2d(a, z, q) < -1e-6 * std::pow(length, 4)
        && uv_cross_2d(p, q, a) * uv_cross_2d(p, q, z) < -1e-6 * std::pow(p.distance(q), 4);
}

/// Places the split of chord `c` at its parametric middle (`crosses`) or nearest `target`.
bool chord_split_point(
    const BRep& b,
    const NurbsSurface& srf,
    const BulgeChord& c,
    const Point& target,
    bool crosses,
    const EdgeBoundary& boundary,
    long& out_slot,
    Point& out_pt
) {
    const Point& a = std::get<1>(c.first);
    const Point& z = std::get<1>(c.last);
    const NurbsCurve& crv = b.m_curves_2d[c.pcurve].nurbs();
    double t = (std::get<0>(c.first) + std::get<0>(c.last)) * 0.5;
    if (!crosses)
        t = bisect_chord_closest_param(
            crv, target,
            std::min(std::get<0>(c.first), std::get<0>(c.last)),
            std::max(std::get<0>(c.first), std::get<0>(c.last))
        );
    const std::map<int, std::vector<Point>>::const_iterator hit = boundary.points.find(c.edge);
    if (hit == boundary.points.end())
        return false;
    const long slot = find_canonical_chord_slot(
        hit->second, std::get<2>(c.first), std::get<2>(c.last)
    );
    const Point uv = crv.point_at(t);
    const double length = a.distance(z);
    const bool near_end = uv.distance(a) <= 0.05 * length || uv.distance(z) <= 0.05 * length;
    if (slot < 0 || (!crosses && near_end))
        return false;
    out_pt = srf.point_at(uv[0], uv[1]);
    if (same_boundary_point(out_pt, std::get<2>(c.first))
        || same_boundary_point(out_pt, std::get<2>(c.last)))
        return false;
    out_slot = slot;
    return true;
}

/// Plans a split `(slot, point_3d)` of chord `c` against encroaching or crossing chord `other`.
bool plan_chord_split_against_other(
    const BRep& b,
    int fi,
    const NurbsSurface& srf,
    const BulgeChord& c,
    const BulgeChord& other,
    bool crossing_only,
    bool ignore_bulge_order,
    const EdgeBoundary& boundary,
    long& out_slot,
    Point& out_pt
) {
    if (!chords_overlap_reach(c, other))
        return false;
    const Point& a = std::get<1>(c.first);
    const Point& z = std::get<1>(c.last);
    const Point& p = std::get<1>(other.first);
    const Point& q = std::get<1>(other.last);
    const bool shares = same_boundary_point(std::get<2>(other.first), std::get<2>(c.first))
        || same_boundary_point(std::get<2>(other.first), std::get<2>(c.last));
    const bool shares_any = shares
        || same_boundary_point(std::get<2>(other.last), std::get<2>(c.first))
        || same_boundary_point(std::get<2>(other.last), std::get<2>(c.last));
    const bool thin_pair =
        boundary.scale_cap.count(c.edge) > 0 && boundary.scale_cap.count(other.edge) > 0;
    const bool crosses = chords_cross_uv(
        c, other, thin_pair, ignore_bulge_order, shares_any
    );
    if (crossing_only && !crosses)
        return false;
    if (!crosses && (shares || uv_chord_distance(p, a, z) > c.reach))
        return false;
    Point target = p;
    if (crosses) {
        const double share =
            uv_cross_2d(p, q, a) / (uv_cross_2d(p, q, a) - uv_cross_2d(p, q, z));
        target = Point(a[0] + share * (z[0] - a[0]), a[1] + share * (z[1] - a[1]), 0.0);
    }
    if (other.edge != c.edge
        && target_inside_shared_vertex(
            b, fi, srf, b.m_edges[c.edge], b.m_edges[other.edge], target, thin_pair))
        return false;
    return chord_split_point(
        b, srf, c, target, crosses, boundary, out_slot, out_pt
    );
}

/// Collects all current CDT boundary chords and midpoint bulges for face `fi`.
bool collect_face_bulge_chords(
    const BRep& b,
    int fi,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord,
    std::vector<BulgeChord>& chords
) {
    for (const BRepRef& wire : b.m_faces[fi].wires) {
        for (const BRepRef& er : b.wire_edges(wire)) {
            if (!is_boundary_orientation(er.orientation))
                continue;
            std::vector<std::tuple<double, Point, Point>> samples;
            if (!edge_use_samples(
                b, fi, er, boundary, scale, angle, chord, samples
            ))
                return false;
            const int pci = b.pcurve_index(er.index, fi, er.orientation);
            for (size_t k = 0; k + 1 < samples.size(); ++k)
                chords.push_back({er.index, pci, samples[k], samples[k + 1], 0.0});
        }
    }
    for (BulgeChord& c : chords) {
        const Point& a = std::get<1>(c.first);
        const Point& z = std::get<1>(c.last);
        const double t_mid = (std::get<0>(c.first) + std::get<0>(c.last)) * 0.5;
        const Point mid_uv = b.m_curves_2d[c.pcurve].nurbs().point_at(t_mid);
        c.bulge = uv_chord_distance(mid_uv, a, z);
        c.u_lo = std::min(a[0], z[0]);
        c.u_hi = std::max(a[0], z[0]);
        c.v_lo = std::min(a[1], z[1]);
        c.v_hi = std::max(a[1], z[1]);
        c.reach = std::max(c.bulge, 1e-6 * std::hypot(z[0] - a[0], z[1] - a[1]));
    }
    return true;
}

/// Applies batched `(slot -> point_3d)` canonical splits in reverse slot order on `boundary`.
int apply_batched_chord_splits(
    const std::map<int, std::map<long, Point>>& pending,
    EdgeBoundary& boundary
) {
    int inserted = 0;
    for (const std::pair<const int, std::map<long, Point>>& entry : pending) {
        std::vector<Point>& canonical = boundary.points[entry.first];
        for (std::map<long, Point>::const_reverse_iterator it = entry.second.rbegin();
             it != entry.second.rend();
             ++it) {
            if (canonical.size() >= 4096)
                break;
            canonical.insert(canonical.begin() + it->first, it->second);
            ++inserted;
        }
        boundary.samples.erase(entry.first);
        boundary.basis.erase(entry.first);
    }
    return inserted;
}

/// Collects edges currently owned by non-CDT structured faces of `b`.
std::set<int> collect_held_edges(const BRep& b, const std::vector<bool>& cdt) {
    std::set<int> held;
    for (int other = 0; other < b.face_count(); ++other) {
        if (!cdt[other]) {
            for (const BRepRef& wire : b.m_faces[other].wires) {
                for (const BRepRef& er : b.wire_edges(wire))
                    held.insert(er.index);
            }
        }
    }
    return held;
}

/// Splits encroached (`added_so_far < 128`) or crossing (`< 2048`) CDT chords of face `fi`.
int split_bulging_chords(
    const BRep& b,
    int fi,
    const std::vector<bool>& cdt,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord,
    int added_so_far
) {
    std::vector<BulgeChord> chords;
    if (!collect_face_bulge_chords(
        b, fi, boundary, scale, angle, chord, chords
    ))
        return 0;
    const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    const std::set<int> held = collect_held_edges(b, cdt);
    std::map<int, std::map<long, Point>> pending;
    int queued = 0;
    const bool only_crossings = added_so_far >= 128;
    int cap = 1;
    if (only_crossings)
        cap = 2048 - added_so_far;
    for (const BulgeChord& c : chords) {
        if (queued >= cap || b.m_edges[c.edge].degenerated || held.count(c.edge) > 0)
            continue;
        long slot = -1;
        Point pt;
        for (const BulgeChord& other : chords) {
            if (plan_chord_split_against_other(
                b, fi, srf, c, other, only_crossings,
                held.count(other.edge) > 0, boundary, slot, pt
            )) {
                if (pending[c.edge].emplace(slot, pt).second)
                    ++queued;
                break;
            }
        }
    }
    if (pending.empty())
        return 0;
    return apply_batched_chord_splits(pending, boundary);
}

/// Projects 3D `pts` into 2D coordinates in frame `(origin, xaxis, yaxis)`.
std::vector<std::pair<double, double>> plane_coordinates(
    const std::vector<Point>& pts,
    const Point& origin,
    const Vector& xaxis,
    const Vector& yaxis
) {
    std::vector<std::pair<double, double>> out;
    out.reserve(pts.size());
    for (const Point& p : pts) {
        const Vector d = p - origin;
        out.emplace_back(d.dot(xaxis), d.dot(yaxis));
    }
    return out;
}

/// Computes the signed area of 2D polygon `pts` (positive when counter-clockwise).
double ring_signed_area(const std::vector<std::pair<double, double>>& pts) {
    double area = 0.0;
    const size_t n = pts.size();
    for (size_t i = 0; i < n; ++i) {
        const size_t j = (i + 1) % n;
        area += pts[i].first * pts[j].second - pts[j].first * pts[i].second;
    }
    return area * 0.5;
}

/// Assigns `normal` and `boundary/{loop}/{sample}` attributes to all vertices of `mesh`.
void tag_loop_vertices(Mesh& mesh, const TrimLoops& loops, const Vector& normal) {
    std::map<std::array<double, 3>, std::vector<std::pair<size_t, size_t>>> lookup;
    for (size_t li = 0; li < loops.xyz.size(); ++li) {
        for (size_t k = 0; k < loops.xyz[li].size(); ++k) {
            const Point& p = loops.xyz[li][k];
            lookup[point_key_3d(p)].emplace_back(li, k);
        }
    }

    for (std::pair<const size_t, VertexData>& entry : mesh.vertex) {
        VertexData& vd = entry.second;
        vd.set_normal(normal[0], normal[1], normal[2]);
        const Point position = vd.position();
        const std::map<
            std::array<double, 3>,
            std::vector<std::pair<size_t, size_t>>>::const_iterator hit =
            lookup.find(point_key_3d(position));
        if (hit != lookup.end()) {
            for (const std::pair<size_t, size_t>& item : hit->second) {
                const std::string key = fmt::format("boundary/{}/{}", item.first, item.second);
                vd.attributes[key] = 1.0;
            }
        }
    }
}

/// Populates `mesh` with border/hole vertices and CDT triangles from `(border_2d, holes_2d)`.
void add_ring_faces(
    Mesh& mesh,
    const std::vector<Point>& border,
    const std::vector<std::vector<Point>>& holes,
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d,
    const std::vector<Point>& border_uv,
    const std::vector<std::vector<Point>>& holes_uv
) {
    std::vector<size_t> vkeys;
    for (const Point& p : border)
        vkeys.push_back(mesh.add_vertex(p));
    for (const std::vector<Point>& hole : holes) {
        for (const Point& p : hole)
            vkeys.push_back(mesh.add_vertex(p));
    }

    std::vector<Point> parameters = border_uv;
    if (mesh_parametric_metadata::capture_depth) {
        for (const std::vector<Point>& hole : holes_uv)
            parameters.insert(parameters.end(), hole.begin(), hole.end());
    }
    for (const std::array<int, 3>& t : cdt_triangulate(border_2d, holes_2d)) {
        if (t[0] != t[1] && t[1] != t[2] && t[2] != t[0]) {
            const std::array<size_t, 3> keys = {vkeys[t[0]], vkeys[t[1]], vkeys[t[2]]};
            const std::optional<size_t> face = mesh.add_face({keys[0], keys[1], keys[2]});
            if (face && mesh_parametric_metadata::capture_depth) {
                std::array<mesh_parametric_metadata::UV, 3> uv;
                for (int i = 0; i < 3; ++i)
                    uv[i] = {parameters[t[i]][0], parameters[t[i]][1]};
                mesh_parametric_metadata::triangle(
                    mesh,
                    *face,
                    keys,
                    uv,
                    4
                );
            }
        }
    }
}

/// Flips `mesh` faces if its first triangle normal opposes `normal`.
void wind_to_normal(Mesh& mesh, const Vector& normal) {
    if (mesh.face.empty())
        return;
    const std::vector<size_t>& fverts = mesh.face.begin()->second;
    const Point a = mesh.vertex[fverts[0]].position();
    const Point b = mesh.vertex[fverts[1]].position();
    const Point c = mesh.vertex[fverts[2]].position();
    if ((b - a).cross(c - a).dot(normal) < 0.0)
        mesh.flip();
}

/// Triangulates curved-face `loops` on `srf` after isotropic arc-length UV parameter stretching.
Mesh stretched_loops_mesh(
    const NurbsSurface& srf,
    TrimLoops loops,
    double angle,
    double chord
) {
    NurbsSurfaceTrimmed ts;
    ts.m_surface = srf;
    double length[2] = {0.0, 0.0};
    for (const std::vector<Point>& loop : loops.uv) {
        for (size_t k = 0; k < loop.size(); k += 1 + loop.size() / 32) {
            const std::vector<Vector> d = srf.evaluate(loop[k][0], loop[k][1], 1);
            length[0] += d[2].magnitude();
            length[1] += d[1].magnitude();
        }
    }

    const TrimLoops orig_loops = loops;
    const double unit = std::min(length[0], length[1]);
    bool did_stretch = false;
    if (!mesh_parametric_metadata::capture_depth
        && unit > 0.0 && std::isfinite(length[0] + length[1])) {
        did_stretch = true;
        for (int d = 0; d < 2; ++d) {
            const double stretch = length[d] / unit;
            for (double& knot : ts.m_surface.m_nurbsknot[d])
                knot *= stretch;
            for (std::vector<Point>& loop : loops.uv) {
                for (Point& point : loop)
                    point[d] *= stretch;
            }
            for (Point& point : loops.interior_uv)
                point[d] *= stretch;
        }
    }
    try {
        Mesh res = ts.mesh_loops(loops, angle, chord);
        if (!res.face.empty() || !did_stretch)
            return res;
    } catch (const std::runtime_error&) {
        if (!did_stretch)
            throw;
    }
    NurbsSurfaceTrimmed unstretched;
    unstretched.m_surface = srf;
    return unstretched.mesh_loops(orig_loops, angle, chord);
}

/// Projects `xyz` (or `srf(uv)` when `use_uv_lift` is true) into 2D frame `(origin, xaxis, yaxis)`.
std::vector<std::pair<double, double>> project_planar_ring(
    const NurbsSurface& srf,
    const std::vector<Point>& xyz,
    const std::vector<Point>& uv,
    const Point& origin,
    const Vector& xaxis,
    const Vector& yaxis,
    bool use_uv_lift
) {
    if (!use_uv_lift)
        return plane_coordinates(
            xyz,
            origin,
            xaxis,
            yaxis
        );
    std::vector<Point> on_plane;
    on_plane.reserve(uv.size());
    for (const Point& q : uv)
        on_plane.push_back(srf.point_at(q[0], q[1]));
    return plane_coordinates(
        on_plane,
        origin,
        xaxis,
        yaxis
    );
}

/// Projects and orients one planar outer or hole ring for `build_planar_rings_attempt`.
void orient_planar_ring(
    const NurbsSurface& srf,
    const std::vector<Point>& in_xyz,
    const std::vector<Point>& in_uv,
    const Point& origin,
    const Vector& xaxis,
    const Vector& yaxis,
    bool use_uv_lift,
    bool want_ccw,
    std::vector<Point>& out_xyz,
    std::vector<Point>& out_uv,
    std::vector<std::pair<double, double>>& out_2d
) {
    out_xyz = in_xyz;
    out_uv.clear();
    if (mesh_parametric_metadata::capture_depth)
        out_uv = in_uv;
    out_2d = project_planar_ring(
        srf,
        out_xyz,
        in_uv,
        origin,
        xaxis,
        yaxis,
        use_uv_lift
    );
    const double area = ring_signed_area(out_2d);
    if ((want_ccw && area < 0.0) || (!want_ccw && area > 0.0)) {
        std::reverse(out_xyz.begin(), out_xyz.end());
        std::reverse(out_2d.begin(), out_2d.end());
        std::reverse(out_uv.begin(), out_uv.end());
    }
}

/// Builds a 2D CDT planar mesh from `loops` and returns its relative area discrepancy.
double build_planar_rings_attempt(
    const NurbsSurface& srf,
    const TrimLoops& loops,
    const Point& origin,
    const Vector& xaxis,
    const Vector& yaxis,
    bool use_uv_lift,
    Mesh& mesh
) {
    mesh = Mesh();
    std::vector<Point> border;
    std::vector<Point> border_uv;
    std::vector<std::pair<double, double>> border_2d;
    orient_planar_ring(
        srf, loops.xyz[0], loops.uv[0], origin, xaxis, yaxis,
        use_uv_lift, true, border, border_uv, border_2d
    );

    std::vector<std::vector<Point>> holes;
    std::vector<std::vector<Point>> holes_uv;
    std::vector<std::vector<std::pair<double, double>>> holes_2d;
    for (size_t li = 1; li < loops.xyz.size(); ++li) {
        if (loops.xyz[li].size() < 3)
            continue;
        std::vector<Point> hole;
        std::vector<Point> hole_uv;
        std::vector<std::pair<double, double>> hole_2d;
        orient_planar_ring(
            srf, loops.xyz[li], loops.uv[li], origin, xaxis, yaxis,
            use_uv_lift, false, hole, hole_uv, hole_2d
        );
        holes.push_back(std::move(hole));
        holes_uv.push_back(std::move(hole_uv));
        holes_2d.push_back(std::move(hole_2d));
    }

    add_ring_faces(
        mesh,
        border,
        holes,
        border_2d,
        holes_2d,
        border_uv,
        holes_uv
    );
    if (mesh.face.empty())
        return std::numeric_limits<double>::infinity();

    double enclosed = std::abs(ring_signed_area(border_2d));
    for (const std::vector<std::pair<double, double>>& hole : holes_2d)
        enclosed -= std::abs(ring_signed_area(hole));
    return std::abs(mesh.area() - enclosed) / std::max(enclosed, 1e-300);
}

/// Computes an orthonormal 2D projection frame `(origin, xaxis, yaxis)` for `planar_loops_mesh`.
void compute_planar_loops_frame(
    const NurbsSurface& srf,
    const TrimLoops& loops,
    const Vector& normal,
    Point& origin,
    Vector& xaxis,
    Vector& yaxis
) {
    std::vector<Point> all_pts;
    for (const std::vector<Point>& loop : loops.xyz)
        all_pts.insert(all_pts.end(), loop.begin(), loop.end());

    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    origin = all_pts.front();
    Vector zaxis = normal;
    if (zaxis.normalize_self()) {
        xaxis = srf.point_at(du.second, dv.first) - srf.point_at(du.first, dv.first);
        xaxis = xaxis - zaxis * xaxis.dot(zaxis);
        if (!xaxis.normalize_self()) {
            Vector seed(0.0, 1.0, 0.0);
            if (std::abs(zaxis[0]) < 0.9)
                seed = Vector(1.0, 0.0, 0.0);
            xaxis = seed.cross(zaxis).normalized();
        }
        yaxis = zaxis.cross(xaxis);
    } else {
        Polyline(all_pts).get_average_plane(
            origin,
            xaxis,
            yaxis,
            zaxis
        );
    }
}

/// Triangulates planar-face `loops` on `srf` via 2D CDT with UV-lifted fallback on self-overlap.
Mesh planar_loops_mesh(const NurbsSurface& srf, const TrimLoops& loops) {
    Mesh mesh;
    if (loops.xyz.empty() || loops.xyz[0].size() < 3)
        return mesh;

    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const Vector normal = srf.normal_at(0.5 * (du.first + du.second), 0.5 * (dv.first + dv.second));
    Point origin;
    Vector xaxis;
    Vector yaxis;
    compute_planar_loops_frame(
        srf,
        loops,
        normal,
        origin,
        xaxis,
        yaxis
    );

    const double missed = build_planar_rings_attempt(
        srf, loops, origin, xaxis, yaxis, false, mesh
    );
    if (missed > 1e-3) {
        const Mesh first = mesh;
        const double lifted_missed = build_planar_rings_attempt(
            srf, loops, origin, xaxis, yaxis, true, mesh
        );
        if (lifted_missed >= missed && !first.face.empty())
            mesh = first;
    }

    wind_to_normal(mesh, normal);
    tag_loop_vertices(mesh, loops, normal);
    return mesh;
}

/// Indexes mesh vertex keys by their `boundary*` attribute names.
std::map<std::string, std::vector<size_t>> boundary_lookup(const Mesh& mesh) {
    std::map<std::string, std::vector<size_t>> lookup;
    for (const std::pair<const size_t, VertexData>& entry : mesh.vertex) {
        for (const std::pair<const std::string, double>& attribute : entry.second.attributes) {
            if (attribute.first.rfind("boundary", 0) == 0)
                lookup[attribute.first].push_back(entry.first);
        }
    }
    return lookup;
}

/// Tags boundary vertices of `mesh` with `brep_edge` and `brep_edge_interval` attributes.
void tag_edge_uses(
    Mesh& mesh,
    const TrimLoops& loops,
    const std::vector<std::tuple<int, size_t, size_t, size_t>>& uses
) {
    const std::map<std::string, std::vector<size_t>> lookup = boundary_lookup(mesh);
    for (size_t use_id = 0; use_id < uses.size(); ++use_id) {
        int edge = 0;
        size_t li = 0;
        size_t start = 0;
        size_t count = 0;
        std::tie(
            edge,
            li,
            start,
            count
        ) = uses[use_id];
        const size_t length = loops.uv[li].size();
        if (length == 0)
            continue;

        for (size_t sample = 0; sample < count; ++sample) {
            const std::string key = fmt::format("boundary/{}/{}", li, (start + sample) % length);
            const std::string tag = fmt::format("brep_edge/{}/{}/{}", edge, use_id, sample);
            const std::map<std::string, std::vector<size_t>>::const_iterator tagged =
                lookup.find(key);
            if (tagged != lookup.end()) {
                for (const size_t vk : tagged->second)
                    mesh.vertex[vk].attributes[tag] = 1.0;
            }
            if (sample + 1 >= count)
                continue;

            const std::string interval =
                fmt::format("boundary_interval/{}/{}", li, (start + sample) % length);
            const std::string interval_tag =
                fmt::format("brep_edge_interval/{}/{}/{}", edge, use_id, sample);
            const std::map<std::string, std::vector<size_t>>::const_iterator crossed =
                lookup.find(interval);
            if (crossed != lookup.end()) {
                for (const size_t vk : crossed->second) {
                    if (mesh.vertex[vk].attributes.count(interval) > 0)
                        mesh.vertex[vk].attributes[interval_tag] =
                            mesh.vertex[vk].attributes[interval];
                }
            }
        }
    }
}

/// Evaluates 2D pcurve `crv` at normalized domain `fraction in [0, 1]`.
Point strip_uv(const NurbsCurve& crv, double fraction) {
    const std::pair<double, double> domain = crv.domain();
    return crv.point_at(domain.first + fraction * (domain.second - domain.first));
}

/// Returns true when face `fi` is a periodic ruled strip between two unsampled closed loops.
bool strip_face(const BRep& b, int fi, const EdgeBoundary& boundary) {
    const BRepFace& face = b.m_faces[fi];
    if (!single_boundary_wire(b, face))
        return false;

    const std::vector<BRepRef> edges = b.wire_edges(face.wires[0]);
    if (edges.size() != 4 || edges[1].index != edges[3].index
        || edges[1].orientation == edges[3].orientation || edges[0].index == edges[2].index)
        return false;

    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    if (srf.degree(1) != 1 || srf.cv_count(1) != 2 || srf.is_singular(0) || srf.is_singular(2))
        return false;

    std::vector<const NurbsCurve*> loops;
    for (const int k : {0, 2}) {
        const BRepEdge& edge = b.m_edges[edges[k].index];
        const int ci = b.pcurve_index(edges[k].index, fi, edges[k].orientation);
        if (edge.degenerated || edge.start_vertex != edge.end_vertex
            || ci < 0 || boundary.points.count(edges[k].index) > 0)
            return false;
        loops.push_back(&b.m_curves_2d[ci].nurbs());
    }

    const std::pair<double, double> du = srf.domain(0);
    const double tolerance = 1e-9 * (du.second - du.first);
    const double u0 = strip_uv(*loops[0], 0.0)[0];
    const double u1 = strip_uv(*loops[0], 1.0)[0];
    if (std::abs(std::min(u0, u1) - du.first) > tolerance
        || std::abs(std::max(u0, u1) - du.second) > tolerance)
        return false;

    for (int k = 0; k <= 8; ++k) {
        if (std::abs(strip_uv(*loops[0], k / 8.0)[0] - strip_uv(*loops[1], k / 8.0)[0]) > tolerance)
            return false;
    }
    return true;
}

/// Samples periodic strip loop `crv` on `srf` at `count` steps pinned to `u` crease knots.
std::vector<std::tuple<double, Point, Point>> strip_samples(
    const NurbsSurface& srf,
    const NurbsCurve& crv,
    int count
) {
    const std::pair<double, double> domain = crv.domain();
    const double span = domain.second - domain.first;
    std::vector<double> fractions;
    std::map<int, double> pins;
    for (int k = 0; k <= count; ++k)
        fractions.push_back(static_cast<double>(k) / count);

    const std::array<std::vector<double>, 2> crease_knots = parametric_crease_knots(srf);
    for (double knot : crease_knots[0]) {
        const bool rising = strip_uv(crv, 0.0)[0] < strip_uv(crv, 1.0)[0];
        double low = 0.0;
        double high = 1.0;
        for (int step = 0; step < 64; ++step) {
            const double middle = 0.5 * (low + high);
            if ((strip_uv(crv, middle)[0] < knot) == rising)
                low = middle;
            else
                high = middle;
        }
        const int nearest = std::clamp(static_cast<int>(std::lround(low * count)), 1, count - 1);
        if (pins.count(nearest) == 0) {
            fractions[nearest] = low;
            pins[nearest] = knot;
        }
    }

    std::vector<std::tuple<double, Point, Point>> samples;
    for (int k = 0; k <= count; ++k) {
        const double t = domain.first + span * fractions[k];
        Point uv = crv.point_at(t);
        if (pins.count(k) > 0)
            uv[0] = pins[k];
        Point pt;
        if (k < count)
            pt = srf.point_at(uv[0], uv[1]);
        else
            pt = std::get<2>(samples[0]);
        samples.push_back({t, uv, pt});
    }
    return samples;
}

/// Distance from p to the segment a-z.
double segment_distance(const Point& p, const Point& a, const Point& z) {
    const Vector d = z - a;
    const double len2 = d.magnitude_squared();
    if (len2 <= 0.0)
        return p.distance(a);
    const double s = std::clamp((p - a).dot(d) / len2, 0.0, 1.0);
    return p.distance(a + d * s);
}

/// Largest distance of a rail's midpoints and interior knots from the chords of count steps.
double strip_sag(const NurbsSurface& srf, const NurbsCurve& crv, int count) {
    const std::vector<std::tuple<double, Point, Point>> coarse = strip_samples(srf, crv, count);
    const std::vector<std::tuple<double, Point, Point>> fine = strip_samples(srf, crv, 2 * count);
    const std::vector<double>& knots = crv.m_nurbsknot;
    size_t next = 0;
    double sag = 0.0;
    for (int k = 0; k < count; ++k) {
        const Point& a = std::get<2>(coarse[k]);
        const Point& z = std::get<2>(coarse[k + 1]);
        sag = std::max(sag, std::get<2>(fine[2 * k + 1]).distance(a + (z - a) * 0.5));
        while (next < knots.size() && knots[next] <= std::get<0>(coarse[k]))
            ++next;
        for (; next < knots.size() && knots[next] < std::get<0>(coarse[k + 1]); ++next) {
            const Point uv = crv.point_at(knots[next]);
            sag = std::max(sag, segment_distance(srf.point_at(uv[0], uv[1]), a, z));
        }
    }
    return sag;
}

/// Returns the baseline control-point step count requested by `srf` along its first direction.
int strip_steps(const NurbsSurface& srf) {
    if (srf.degree(0) > 1)
        return srf.cv_count(0) * 4;
    return 0;
}

/// Chooses the circumferential step count for a ruled periodic strip bounded by `(a, c)`.
int strip_count(
    const NurbsSurface& srf,
    const NurbsCurve& a,
    const NurbsCurve& c,
    double scale,
    double angle,
    double chord
) {
    const double tolerance = scale * chord;
    const int asked = std::max(
        strip_steps(srf),
        static_cast<int>(std::ceil(360.0 / std::max(angle, 0.1)))
    );
    double share = 1.0;
    if (scale > 0.0)
        share = std::min(bbox_diagonal(srf) / scale, 1.0);
    int count = std::max(static_cast<int>(std::ceil(asked * share)), 32);
    while (count < 4096 && tolerance > 0.0
           && std::max(strip_sag(srf, a, count), strip_sag(srf, c, count)) > tolerance)
        count *= 2;
    return count;
}

/// Appends one tagged vertex with UV, normal, and `boundary/0/{index}` attributes to `mesh`.
size_t strip_vertex(
    const NurbsSurface& srf,
    Mesh& mesh,
    const std::tuple<double, Point, Point>& sample,
    size_t index
) {
    const Point& uv = std::get<1>(sample);
    const Vector normal = srf.normal_at(uv[0], uv[1]);
    const size_t key = mesh.add_vertex(std::get<2>(sample));
    mesh.vertex[key].attributes["u"] = uv[0];
    mesh.vertex[key].attributes["v"] = uv[1];
    mesh.vertex[key].attributes[fmt::format("boundary/0/{}", index)] = 1.0;
    mesh.vertex[key].set_normal(normal[0], normal[1], normal[2]);
    return key;
}

/// Populates paired strip vertices and keyhole loop coordinates on `mesh` and `loops`.
void populate_strip_vertices(
    const NurbsSurface& srf,
    const std::vector<std::tuple<double, Point, Point>>& first,
    const std::vector<std::tuple<double, Point, Point>>& second,
    int count,
    Mesh& mesh,
    TrimLoops& loops,
    std::vector<size_t>& bottom,
    std::vector<size_t>& top
) {
    loops.uv.resize(1, std::vector<Point>(2 * count + 2));
    loops.xyz.resize(1, std::vector<Point>(2 * count + 2));
    for (int k = 0; k <= count; ++k) {
        bottom.push_back(strip_vertex(
            srf,
            mesh,
            first[k],
            static_cast<size_t>(k)
        ));
        top.push_back(strip_vertex(
            srf,
            mesh,
            second[k],
            static_cast<size_t>(2 * count + 1 - k)
        ));
        loops.uv[0][k] = std::get<1>(first[k]);
        loops.xyz[0][k] = std::get<2>(first[k]);
        loops.uv[0][2 * count + 1 - k] = std::get<1>(second[k]);
        loops.xyz[0][2 * count + 1 - k] = std::get<2>(second[k]);
    }
}

/// Meshes periodic ruled strip face `fi` directly into paired quad triangles along its rulings.
Mesh strip_mesh(
    const BRep& b,
    int fi,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    const BRepFace& face = b.m_faces[fi];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const std::vector<BRepRef> edges = b.wire_edges(face.wires[0]);
    const NurbsCurve& a =
        b.m_curves_2d[b.pcurve_index(edges[0].index, fi, edges[0].orientation)].nurbs();
    const NurbsCurve& c =
        b.m_curves_2d[b.pcurve_index(edges[2].index, fi, edges[2].orientation)].nurbs();
    const double local_scale = std::min(
        edge_scale(boundary, edges[0].index, scale),
        edge_scale(boundary, edges[2].index, scale)
    );
    const int count = strip_count(
        srf,
        a,
        c,
        local_scale,
        angle,
        chord
    );
    std::vector<std::tuple<double, Point, Point>> first = strip_samples(srf, a, count);
    std::vector<std::tuple<double, Point, Point>> second = strip_samples(srf, c, count);
    snap_sample_ends(first, edge_ends(b, edges[0].index));
    snap_sample_ends(second, edge_ends(b, edges[2].index));

    Mesh mesh;
    TrimLoops loops;
    std::vector<size_t> bottom;
    std::vector<size_t> top;
    populate_strip_vertices(
        srf,
        first,
        second,
        count,
        mesh,
        loops,
        bottom,
        top
    );
    for (int k = 0; k <= count; ++k) {
        boundary.points[edges[0].index].push_back(std::get<2>(first[k]));
        boundary.points[edges[2].index].push_back(std::get<2>(second[k]));
    }
    for (int k = 0; k < count; ++k) {
        mesh.add_face({bottom[k], bottom[k + 1], top[k + 1]});
        mesh.add_face({bottom[k], top[k + 1], top[k]});
    }

    const Point& start = std::get<1>(first[0]);
    wind_to_normal(mesh, srf.normal_at(start[0], start[1]));
    const std::vector<std::tuple<int, size_t, size_t, size_t>> uses = {
        {edges[0].index, 0, 0, static_cast<size_t>(count) + 1},
        {edges[1].index, 0, static_cast<size_t>(count), 2},
        {edges[2].index, 0, static_cast<size_t>(count) + 1, static_cast<size_t>(count) + 1},
        {edges[3].index, 0, 2 * static_cast<size_t>(count) + 1, 2},
    };
    tag_edge_uses(mesh, loops, uses);
    return mesh;
}

/// Identifies which domain side (`0: v0`, `1: v1`, `2: u0`, `3: u1`, `-1: none`) `crv` spans.
int ruled_side(const NurbsSurface& srf, const NurbsCurve& crv) {
    if (crv.degree() != 1 || crv.is_rational() || crv.cv_count() != 2)
        return -1;

    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double tolerance_u = (du.second - du.first) * 1e-9;
    const double tolerance_v = (dv.second - dv.first) * 1e-9;
    const Point c0 = crv.get_cv(0);
    const Point c1 = crv.get_cv(1);
    for (const Point& p : {c0, c1}) {
        const bool corner_u =
            std::min(std::abs(p[0] - du.first), std::abs(p[0] - du.second)) <= tolerance_u;
        const bool corner_v =
            std::min(std::abs(p[1] - dv.first), std::abs(p[1] - dv.second)) <= tolerance_v;
        if (!corner_u || !corner_v)
            return -1;
    }

    if (std::abs(c0[1] - c1[1]) <= tolerance_v && std::abs(c0[0] - c1[0]) > tolerance_u) {
        if (std::abs(c0[1] - dv.first) <= tolerance_v)
            return 0;
        return 1;
    }
    if (std::abs(c0[0] - c1[0]) <= tolerance_u && std::abs(c0[1] - c1[1]) > tolerance_v) {
        if (std::abs(c0[0] - du.first) <= tolerance_u)
            return 2;
        return 3;
    }
    return -1;
}

/// Returns true when surface normals twist across rulings of `srf` by more than `angle` degrees.
bool ruled_twists(const NurbsSurface& srf, double angle) {
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double cosine = std::cos(std::clamp(angle, 0.1, 179.0) * std::numbers::pi / 180.0);
    for (int k = 0; k <= 16; ++k) {
        const double u = du.first + (du.second - du.first) * (0.0625 + k * 0.875 / 16.0);
        const Vector first = srf.normal_at(u, dv.first);
        const Vector last = srf.normal_at(u, dv.second);
        if (first.magnitude_squared() > 0.0 && last.magnitude_squared() > 0.0
            && first.dot(last) < cosine)
            return true;
    }
    return false;
}

/// Returns the wire rotation shift placing `v0` first on an open 4-edge ruled face, or `-1`.
int ruled_face(const BRep& b, int fi) {
    const BRepFace& face = b.m_faces[fi];
    if (!single_boundary_wire(b, face))
        return -1;

    const std::vector<BRepRef> edges = b.wire_edges(face.wires[0]);
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    if (edges.size() != 4 || srf.degree(1) != 1 || srf.cv_count(1) != 2 || is_planar_patch(srf))
        return -1;
    for (int side = 0; side < 4; ++side) {
        if (srf.is_singular(side))
            return -1;
    }

    std::array<int, 4> sides = {-1, -1, -1, -1};
    for (size_t k = 0; k < 4; ++k) {
        const BRepEdge& edge = b.m_edges[edges[k].index];
        const int ci = b.pcurve_index(edges[k].index, fi, edges[k].orientation);
        for (size_t j = 0; j < k; ++j) {
            if (edges[j].index == edges[k].index)
                return -1;
        }
        if (edge.degenerated || edge.start_vertex == edge.end_vertex || ci < 0)
            return -1;
        sides[k] = ruled_side(srf, b.m_curves_2d[ci].nurbs());
    }

    for (int side = 0; side < 4; ++side) {
        if (std::count(sides.begin(), sides.end(), side) != 1)
            return -1;
    }
    const int shift = static_cast<int>(std::find(sides.begin(), sides.end(), 0) - sides.begin());
    if (sides[(shift + 2) % 4] == 1)
        return shift;
    return -1;
}

/// Returns the 4 wire edges of ruled face `fi` rotated by `shift` so `v0` comes first.
std::vector<BRepRef> ruled_edges(const BRep& b, int fi, int shift) {
    std::vector<BRepRef> edges = b.wire_edges(b.m_faces[fi].wires[0]);
    std::rotate(edges.begin(), edges.begin() + shift, edges.end());
    return edges;
}

/// Returns distinct knot breakpoints across `u` partitioning `srf` into smooth spans.
std::vector<double> ruled_spans(const NurbsSurface& srf) {
    const std::pair<double, double> du = srf.domain(0);
    const double tolerance = (du.second - du.first) * 1e-9;
    std::vector<double> spans = {du.first};
    for (int k = 0; k < srf.nurbsknot_count(0); ++k) {
        const double knot = srf.nurbsknot(0, k);
        if (knot > spans.back() + tolerance && knot < du.second - tolerance)
            spans.push_back(knot);
    }
    spans.push_back(du.second);
    return spans;
}

/// Subdivides each interval of `spans` into `counts[span]` uniform `u` stations.
std::vector<double> ruled_steps(
    const std::vector<double>& spans,
    const std::vector<int>& counts
) {
    std::vector<double> steps;
    for (size_t span = 0; span + 1 < spans.size(); ++span) {
        for (int k = 0; k < counts[span]; ++k)
            steps.push_back(spans[span] + (spans[span + 1] - spans[span]) * k / counts[span]);
    }
    steps.push_back(spans.back());
    return steps;
}

/// Computes normalized chord/normal excess over `[u0, u1]` at `count` steps (`<= 0` means pass).
double ruled_excess(
    const NurbsSurface& srf,
    double u0,
    double u1,
    int count,
    double cosine,
    const std::array<double, 2>& tolerances
) {
    const std::pair<double, double> dv = srf.domain(1);
    const std::array<double, 2> ends = {dv.first, dv.second};
    double excess = -1.0;
    for (const int end : {0, 1}) {
        const double v = ends[end];
        const double tolerance = tolerances[end];
        for (int k = 0; k < count; ++k) {
            const double ua = u0 + (u1 - u0) * k / count;
            const double ub = u0 + (u1 - u0) * (k + 1) / count;
            const double inside = (ub - ua) * 1e-6;
            const Point a = srf.point_at(ua, v);
            const Point z = srf.point_at(ub, v);
            const Point middle = srf.point_at((ua + ub) * 0.5, v);
            const double sag = middle.distance(a + (z - a) * 0.5);
            const std::vector<Vector> da = srf.evaluate(ua + inside, v, 1);
            const std::vector<Vector> db = srf.evaluate(ub - inside, v, 1);
            const double dot = srf.normal_at(ua + inside, v).dot(srf.normal_at(ub - inside, v));
            double tan_excess = -1.0;
            if (da.size() >= 3 && db.size() >= 3) {
                Vector ta = da[2];
                Vector tb = db[2];
                if (ta.normalize_self() && tb.normalize_self())
                    tan_excess = (cosine - ta.dot(tb)) / (1.0 - cosine);
            }
            double sag_excess = -1.0;
            if (tolerance > 0.0)
                sag_excess = sag / tolerance - 1.0;
            excess = std::max({
                excess,
                sag_excess,
                (cosine - dot) / (1.0 - cosine),
                tan_excess
            });
        }
    }
    return excess;
}

/// Chooses power-of-two subdivision counts for each `u` span of ruled surface `srf`.
std::vector<int> ruled_counts(
    const NurbsSurface& srf,
    const std::vector<double>& spans,
    const std::array<double, 2>& scales,
    double angle,
    double chord
) {
    const std::array<double, 2> tolerance = {scales[0] * chord, scales[1] * chord};
    const double cosine = std::cos(std::clamp(angle, 0.1, 179.0) * std::numbers::pi / 180.0);
    std::vector<int> counts(spans.size() - 1, 1);
    int total = static_cast<int>(counts.size());
    for (size_t span = 0; span + 1 < spans.size(); ++span) {
        double excess = ruled_excess(
            srf,
            spans[span],
            spans[span + 1],
            counts[span],
            cosine,
            tolerance
        );
        while (excess > 0.0 && total + counts[span] <= 4096) {
            const double finer = ruled_excess(
                srf,
                spans[span],
                spans[span + 1],
                2 * counts[span],
                cosine,
                tolerance
            );
            if (finer > 0.75 * excess)
                break;
            total += counts[span];
            counts[span] *= 2;
            excess = finer;
        }
    }
    return counts;
}

/// Lifts canonical 3D boundary points of ruled-face loop edge `er` onto its `u` iso-curve.
std::vector<std::tuple<double, Point, Point>> ruled_lift(
    const BRep& b,
    int fi,
    const BRepRef& er,
    const EdgeBoundary& boundary
) {
    std::vector<std::tuple<double, Point, Point>> samples;
    if (boundary.points.count(er.index) == 0)
        return samples;

    const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    const NurbsCurve& crv = b.m_curves_2d[b.pcurve_index(er.index, fi, er.orientation)].nurbs();
    const Point c0 = crv.get_cv(0);
    const Point c1 = crv.get_cv(1);
    const NurbsCurve iso = srf.iso_curve(0, c0[1]);
    const std::pair<double, double> domain = crv.domain();
    const std::pair<double, double> du = srf.domain(0);
    const int count = std::max(50, iso.cv_count() * 10);
    std::vector<Point> table;
    for (int k = 0; k <= count; ++k)
        table.push_back(iso.point_at(du.first + (du.second - du.first) * k / count));

    for (const Point& p : boundary.points.at(er.index)) {
        int nearest = 0;
        for (int k = 1; k <= count; ++k) {
            if (table[k].distance(p) < table[nearest].distance(p))
                nearest = k;
        }
        const double lo = du.first + (du.second - du.first) * std::max(nearest - 1, 0) / count;
        const double hi = du.first + (du.second - du.first) * std::min(nearest + 1, count) / count;
        const double u = Closest::curve_point(
            iso,
            p,
            lo,
            hi
        ).first;
        const double frac = (u - c0[0]) / (c1[0] - c0[0]);
        const double t = domain.first + (domain.second - domain.first) * frac;
        samples.push_back({t, Point(u, c0[1], 0.0), p});
    }

    std::sort(samples.begin(), samples.end(), sample_less);
    samples.erase(std::unique(samples.begin(), samples.end(), sample_equal), samples.end());
    return samples;
}

/// Merges span stations and lifted canonical `u` coordinates within `tolerance`.
std::vector<double> ruled_stations(
    const std::vector<double>& spans,
    const std::vector<int>& counts,
    const std::vector<std::tuple<double, Point, Point>>& first,
    const std::vector<std::tuple<double, Point, Point>>& second,
    double tolerance
) {
    std::vector<double> stations = ruled_steps(spans, counts);
    for (const std::vector<std::tuple<double, Point, Point>>* lifted : {&first, &second}) {
        for (const std::tuple<double, Point, Point>& sample : *lifted)
            stations.push_back(std::get<1>(sample)[0]);
    }
    std::sort(stations.begin(), stations.end());
    std::vector<double> merged;
    for (const double u : stations) {
        if (merged.empty() || u - merged.back() > tolerance)
            merged.push_back(u);
    }
    return merged;
}

/// Appends missing canonical 3D points at `stations` along iso-parameter `v` of `srf`.
bool ruled_extend(
    const NurbsSurface& srf,
    double v,
    const std::vector<double>& stations,
    const std::vector<std::tuple<double, Point, Point>>& lifted,
    double tolerance,
    const std::pair<Point, Point>& ends,
    std::vector<Point>& points
) {
    const std::pair<double, double> du = srf.domain(0);
    bool added = false;
    for (const double u : stations) {
        bool present = false;
        for (const std::tuple<double, Point, Point>& sample : lifted)
            present = present || std::abs(std::get<1>(sample)[0] - u) <= tolerance;
        if (present || points.size() >= 4096)
            continue;

        Point p = srf.point_at(u, v);
        if (std::abs(u - du.first) <= tolerance || std::abs(u - du.second) <= tolerance) {
            if (p.distance(ends.first) <= p.distance(ends.second))
                p = ends.first;
            else
                p = ends.second;
        }
        points.push_back(p);
        added = true;
    }
    return added;
}

/// Extends both `u` loop boundaries of ruled face `f_idx` during one station-agreement pass.
bool extend_one_ruled_face_boundaries(
    const BRep& b,
    int f_idx,
    int shift,
    const std::vector<double>& face_spans,
    const std::vector<int>& face_counts,
    EdgeBoundary& boundary
) {
    const NurbsSurface& srf = b.m_surfaces[b.m_faces[f_idx].surface_index].nurbs();
    const std::vector<BRepRef> edges = ruled_edges(b, f_idx, shift);
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double tolerance = (du.second - du.first) * 1e-6;
    const std::vector<std::tuple<double, Point, Point>> first =
        ruled_lift(
            b,
            f_idx,
            edges[0],
            boundary
        );
    const std::vector<std::tuple<double, Point, Point>> second =
        ruled_lift(
            b,
            f_idx,
            edges[2],
            boundary
        );
    const std::vector<double> stations =
        ruled_stations(
            face_spans,
            face_counts,
            first,
            second,
            tolerance
        );
    const bool ext0 = ruled_extend(
        srf, dv.first, stations, first, tolerance,
        edge_ends(b, edges[0].index), boundary.points[edges[0].index]
    );
    const bool ext2 = ruled_extend(
        srf, dv.second, stations, second, tolerance,
        edge_ends(b, edges[2].index), boundary.points[edges[2].index]
    );
    return ext0 || ext2;
}

/// Chord scale at each v end of ruled surface `srf`, taken from the rail that lies along it.
std::array<double, 2> rail_scales(
    const BRep& b,
    const NurbsSurface& srf,
    const std::vector<BRepRef>& edges,
    const EdgeBoundary& boundary,
    double scale
) {
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    const double um = 0.5 * (du.first + du.second);
    std::array<double, 2> scales = {scale, scale};
    for (const int k : {0, 2}) {
        const Curve rail = b.edge_curve(edges[k].index);
        const std::pair<double, double> dom = rail.domain();
        const Point middle = rail.point_at(0.5 * (dom.first + dom.second));
        int end = 0;
        if (middle.distance(srf.point_at(um, dv.second))
            < middle.distance(srf.point_at(um, dv.first)))
            end = 1;
        scales[end] = std::min(scales[end], edge_scale(boundary, edges[k].index, scale));
    }
    return scales;
}

/// Propagates ruling `u` stations across adjacent ruled faces until shared boundaries agree.
void ruled_boundaries(
    const BRep& b,
    const std::vector<int>& face_ruled,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    std::vector<std::vector<double>> spans(face_ruled.size());
    std::vector<std::vector<int>> counts(face_ruled.size());
    for (size_t fi = 0; fi < face_ruled.size(); ++fi) {
        if (face_ruled[fi] >= 0) {
            const int f_idx = static_cast<int>(fi);
            const NurbsSurface& srf = b.m_surfaces[b.m_faces[f_idx].surface_index].nurbs();
            const std::vector<BRepRef> edges = ruled_edges(b, f_idx, face_ruled[fi]);
            spans[fi] = ruled_spans(srf);
            const std::array<double, 2> scales = rail_scales(
                b,
                srf,
                edges,
                boundary,
                scale
            );
            counts[fi] = ruled_counts(
                srf,
                spans[fi],
                scales,
                angle,
                chord
            );
        }
    }

    for (int pass = 0; pass < 16; ++pass) {
        bool changed = false;
        for (size_t fi = 0; fi < face_ruled.size(); ++fi) {
            if (face_ruled[fi] < 0)
                continue;
            const bool ext = extend_one_ruled_face_boundaries(
                b, static_cast<int>(fi), face_ruled[fi], spans[fi], counts[fi], boundary
            );
            changed = ext || changed;
        }
        if (!changed)
            break;
    }

    for (size_t fi = 0; fi < face_ruled.size(); ++fi) {
        for (const int k : {0, 2}) {
            if (face_ruled[fi] < 0)
                continue;
            const int f_idx = static_cast<int>(fi);
            const BRepRef er = ruled_edges(b, f_idx, face_ruled[fi])[k];
            const std::vector<std::tuple<double, Point, Point>> lifted =
                ruled_lift(
                    b,
                    f_idx,
                    er,
                    boundary
                );
            std::vector<Point>& points = boundary.points[er.index];
            if (lifted.size() == points.size()) {
                points.clear();
                for (const std::tuple<double, Point, Point>& sample : lifted)
                    points.push_back(std::get<2>(sample));
            }
        }
    }
}

/// Comparator ordering indices into `lifted` by ascending UV `u` coordinate.
struct RuledSampleULess {
    const std::vector<std::tuple<double, Point, Point>>* lifted = nullptr; // Target sample array

    /// Returns true when sample `i` precedes sample `j` along `u`.
    bool operator()(size_t i, size_t j) const {
        return std::get<1>((*lifted)[i])[0] < std::get<1>((*lifted)[j])[0];
    }
};

/// Returns index permutation sorting `lifted` by increasing `u`.
std::vector<size_t> ruled_order(const std::vector<std::tuple<double, Point, Point>>& lifted) {
    std::vector<size_t> order(lifted.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), RuledSampleULess{&lifted});
    return order;
}

/// Appends non-degenerate ruling quad triangles connecting `bottom` and `top` to `mesh`.
void append_ruled_quad_triangles(
    Mesh& mesh,
    const std::vector<size_t>& bottom,
    const std::vector<size_t>& top,
    const std::vector<size_t>& bottom_order,
    const std::vector<size_t>& top_order
) {
    const size_t n = bottom.size();
    for (size_t k = 0; k + 1 < n; ++k) {
        const std::array<size_t, 4> quad = {
            bottom[bottom_order[k]],
            bottom[bottom_order[k + 1]],
            top[top_order[k + 1]],
            top[top_order[k]],
        };
        const std::array<std::array<size_t, 3>, 2> tris = {{
            {quad[0], quad[1], quad[2]},
            {quad[0], quad[2], quad[3]},
        }};
        for (const std::array<size_t, 3>& triangle : tris) {
            const Point a = mesh.vertex[triangle[0]].position();
            const Point c = mesh.vertex[triangle[1]].position();
            const Point d = mesh.vertex[triangle[2]].position();
            const bool distinct = !same_boundary_point(a, c)
                && !same_boundary_point(c, d) && !same_boundary_point(d, a);
            if (distinct)
                mesh.add_face({triangle[0], triangle[1], triangle[2]});
        }
    }
}

/// Populates paired ruled-face vertices and loop coordinates on `mesh` and `loops`.
void populate_ruled_vertices(
    const NurbsSurface& srf,
    const std::vector<std::tuple<double, Point, Point>>& first,
    const std::vector<std::tuple<double, Point, Point>>& second,
    Mesh& mesh,
    TrimLoops& loops,
    std::vector<size_t>& bottom,
    std::vector<size_t>& top
) {
    const size_t n = first.size();
    loops.uv.resize(1, std::vector<Point>(2 * n));
    loops.xyz.resize(1, std::vector<Point>(2 * n));
    for (size_t k = 0; k < n; ++k) {
        bottom.push_back(strip_vertex(
            srf,
            mesh,
            first[k],
            k
        ));
        top.push_back(strip_vertex(
            srf,
            mesh,
            second[k],
            n + k
        ));
        loops.uv[0][k] = std::get<1>(first[k]);
        loops.xyz[0][k] = std::get<2>(first[k]);
        loops.uv[0][n + k] = std::get<1>(second[k]);
        loops.xyz[0][n + k] = std::get<2>(second[k]);
    }
}

/// Populates paired ruled-face vertices, triangles, winding, and edge tags onto `mesh`.
void build_ruled_mesh_body(
    const NurbsSurface& srf,
    const std::vector<BRepRef>& edges,
    const std::vector<std::tuple<double, Point, Point>>& first,
    const std::vector<std::tuple<double, Point, Point>>& second,
    const std::vector<size_t>& bottom_order,
    const std::vector<size_t>& top_order,
    Mesh& mesh
) {
    const size_t n = first.size();
    TrimLoops loops;
    std::vector<size_t> bottom;
    std::vector<size_t> top;
    populate_ruled_vertices(
        srf,
        first,
        second,
        mesh,
        loops,
        bottom,
        top
    );
    append_ruled_quad_triangles(
        mesh,
        bottom,
        top,
        bottom_order,
        top_order
    );

    const Point& start = std::get<1>(first[bottom_order[0]]);
    wind_to_normal(mesh, srf.normal_at(start[0], start[1]));
    const std::vector<std::tuple<int, size_t, size_t, size_t>> uses = {
        {edges[0].index, 0, 0, n},
        {edges[1].index, 0, n - 1, 2},
        {edges[2].index, 0, n, n},
        {edges[3].index, 0, 2 * n - 1, 2},
    };
    tag_edge_uses(mesh, loops, uses);
}

/// Meshes open 4-edge ruled face `fi` across its agreed `u` ruling stations.
Mesh ruled_mesh(
    const BRep& b,
    int fi,
    int shift,
    EdgeBoundary& boundary
) {
    const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
    const std::vector<BRepRef> edges = ruled_edges(b, fi, shift);
    const std::vector<std::tuple<double, Point, Point>> first =
        ruled_lift(
            b,
            fi,
            edges[0],
            boundary
        );
    std::vector<std::tuple<double, Point, Point>> second =
        ruled_lift(
            b,
            fi,
            edges[2],
            boundary
        );
    const size_t n = first.size();
    if (n >= 2 && second.size() == n) {
        const double u_end = std::get<1>(first[n - 1])[0];
        if (std::abs(u_end - std::get<1>(second[0])[0])
            > std::abs(u_end - std::get<1>(second[n - 1])[0]))
            std::reverse(second.begin(), second.end());
    }

    const std::vector<size_t> bottom_order = ruled_order(first);
    const std::vector<size_t> top_order = ruled_order(second);
    const double tolerance = (srf.domain(0).second - srf.domain(0).first) * 1e-6;
    Mesh mesh;
    if (n < 2 || second.size() != n)
        return mesh;
    for (size_t k = 0; k < n; ++k) {
        if (std::abs(std::get<1>(first[bottom_order[k]])[0] - std::get<1>(second[top_order[k]])[0])
            > tolerance)
            return mesh;
    }
    for (const int k : {1, 3}) {
        if (boundary.points.count(edges[k].index) == 0) {
            const std::pair<Point, Point> ends = edge_ends(b, edges[k].index);
            boundary.points[edges[k].index] = {ends.first, ends.second};
        }
    }
    build_ruled_mesh_body(
        srf,
        edges,
        first,
        second,
        bottom_order,
        top_order,
        mesh
    );
    return mesh;
}

/// Flips triangle windings and vertex normals on every `Reversed` shell face mesh.
void flip_reversed_faces(const BRep& b, std::vector<Mesh>& fmesh) {
    for (int fi = 0; fi < static_cast<int>(fmesh.size()); ++fi) {
        if (b.face_orientation(fi) != BRepOrientation::Reversed)
            continue;
        fmesh[fi].flip();
        for (std::pair<const size_t, VertexData>& entry : fmesh[fi].vertex) {
            const std::optional<std::array<double, 3>> n = entry.second.normal();
            if (n)
                entry.second.set_normal(-(*n)[0], -(*n)[1], -(*n)[2]);
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Cutting helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Builds vertex-keyed polygonal face rings and returns true if all faces and edges are planar.
bool face_rings(const BRep& b, Mesh& rings) {
    bool planar = true;
    for (int vi = 0; vi < b.vertex_count(); ++vi)
        rings.add_vertex(b.m_vertices[vi].point, vi);

    for (int fi = 0; fi < b.face_count(); ++fi) {
        const NurbsSurface& surface = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);
        const Vector mid_n =
            b.normal_at(fi, (u.first + u.second) * 0.5, (v.first + v.second) * 0.5);
        const Plane frame = Plane::from_point_normal(Point(), mid_n);
        std::vector<std::vector<size_t>> loops;
        std::vector<Point> outer;
        planar = planar && is_planar_patch(surface);

        for (const BRepRef& wire : b.m_faces[fi].wires) {
            loops.emplace_back();
            for (const BRepRef& er : b.wire_edges(wire)) {
                const BRepEdge& edge = b.m_edges[er.index];
                if (edge.degenerated || !is_boundary_orientation(er.orientation))
                    continue;
                planar = planar && b.m_curves_3d[edge.curve_3d_index].nurbs().degree() == 1;
                int v_idx = edge.start_vertex;
                if (er.orientation == BRepOrientation::Reversed)
                    v_idx = edge.end_vertex;
                loops.back().push_back(static_cast<size_t>(v_idx));
            }
            if (loops.back().empty())
                loops.pop_back();
        }

        for (size_t vi : loops[0])
            outer.push_back(b.m_vertices[vi].point);
        if (signed_area_in_plane(
            outer,
            frame.origin(),
            frame.x_axis(),
            frame.y_axis()
        ) < 0.0)
            std::reverse(loops[0].begin(), loops[0].end());

        const std::optional<size_t> fk = rings.add_face(loops[0]);
        if (fk && loops.size() > 1)
            rings.set_face_holes(*fk, {loops.begin() + 1, loops.end()});
    }
    return planar;
}

/// Converts vertex-key cycle `ring` on `mesh` into a closed `Polyline`.
Polyline ring_polyline(const Mesh& mesh, const std::vector<size_t>& ring) {
    std::vector<Point> points;
    for (size_t vk : ring)
        points.push_back(mesh.vertex.at(vk).position());
    points.push_back(points.front());
    return Polyline(points);
}

// ═══════════════════════════════════════════════════════════════════════════
// Serialization helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Serializes a list of `BRepRef`s into an ordered JSON array.
nlohmann::ordered_json refs_to_json(const std::vector<BRepRef>& refs) {
    nlohmann::ordered_json arr = nlohmann::ordered_json::array();
    for (const BRepRef& r : refs) {
        nlohmann::ordered_json rj;
        rj["index"] = r.index;
        rj["orientation"] = orientation_to_str(r.orientation);
        arr.push_back(rj);
    }
    return arr;
}

/// Deserializes a list of `BRepRef`s from JSON array `arr`.
std::vector<BRepRef> refs_from_json(const nlohmann::json& arr) {
    std::vector<BRepRef> refs;
    for (const nlohmann::json& r : arr)
        refs.push_back({r.at("index"), orientation_from_str(r.at("orientation"))});
    return refs;
}

/// Serializes `BRepEdge` `e` into an ordered JSON object.
nlohmann::ordered_json edge_to_json(const BRepEdge& e) {
    nlohmann::ordered_json ej;
    if (!e.attributes_json.empty())
        ej["attributes_json"] = e.attributes_json;
    ej["curve_3d_index"] = e.curve_3d_index;
    ej["degenerated"] = e.degenerated;
    ej["end_vertex"] = e.end_vertex;
    if (!e.guid.empty())
        ej["guid"] = e.guid;

    ej["pcurves"] = nlohmann::ordered_json::array();
    for (const BRepCurveOnSurface& pc : e.pcurves) {
        nlohmann::ordered_json pj;
        pj["curve_2d_index"] = pc.curve_2d_index;
        pj["curve_2d_index_2"] = pc.curve_2d_index_2;
        if (pc.range[0] < pc.range[1])
            pj["range"] = pc.range;
        if (pc.range_2[0] < pc.range_2[1])
            pj["range_2"] = pc.range_2;
        pj["surface_index"] = pc.surface_index;
        ej["pcurves"].push_back(pj);
    }

    if (e.range[0] < e.range[1])
        ej["range"] = e.range;
    ej["start_vertex"] = e.start_vertex;
    ej["tolerance"] = e.tolerance;
    return ej;
}

/// Deserializes a `BRepEdge` from JSON object `e`.
BRepEdge edge_from_json(const nlohmann::json& e) {
    BRepEdge be;
    be.attributes_json = e.value("attributes_json", "");
    be.curve_3d_index = e.at("curve_3d_index");
    be.degenerated = e.at("degenerated");
    be.end_vertex = e.at("end_vertex");
    be.guid = e.value("guid", "");
    for (const nlohmann::json& pc : e.at("pcurves")) {
        be.pcurves.push_back({
            pc.at("surface_index"),
            pc.at("curve_2d_index"),
            pc.at("curve_2d_index_2"),
            pc.value("range", std::array<double, 2>{0.0, 0.0}),
            pc.value("range_2", std::array<double, 2>{0.0, 0.0}),
        });
    }
    be.range = e.value("range", std::array<double, 2>{0.0, 0.0});
    be.start_vertex = e.at("start_vertex");
    be.tolerance = e.at("tolerance");
    return be;
}

/// Serializes `BRepFace` `f` into an ordered JSON object.
nlohmann::ordered_json face_to_json(const BRepFace& f) {
    nlohmann::ordered_json fj;
    if (!f.attributes_json.empty())
        fj["attributes_json"] = f.attributes_json;
    if (f.facecolor.a > 0)
        fj["facecolor"] = f.facecolor.jsondump();
    if (!f.guid.empty())
        fj["guid"] = f.guid;
    fj["surface_index"] = f.surface_index;
    fj["tolerance"] = f.tolerance;
    fj["wires"] = refs_to_json(f.wires);
    return fj;
}

/// Deserializes a `BRepFace` from JSON object `f`.
BRepFace face_from_json(const nlohmann::json& f) {
    BRepFace bf;
    bf.attributes_json = f.value("attributes_json", "");
    if (f.contains("facecolor"))
        bf.facecolor = Color::jsonload(f["facecolor"]);
    bf.guid = f.value("guid", "");
    bf.surface_index = f.at("surface_index");
    bf.tolerance = f.at("tolerance");
    bf.wires = refs_from_json(f.at("wires"));
    return bf;
}

/// Serializes `BRepVertex` `v` into an ordered JSON object.
nlohmann::ordered_json vertex_to_json(const BRepVertex& v) {
    nlohmann::ordered_json vj;
    if (!v.attributes_json.empty())
        vj["attributes_json"] = v.attributes_json;
    if (!v.guid.empty())
        vj["guid"] = v.guid;
    vj["point"] = nlohmann::ordered_json::array({v.point[0], v.point[1], v.point[2]});
    vj["tolerance"] = v.tolerance;
    return vj;
}

/// Deserializes a `BRepVertex` from JSON object `v`.
BRepVertex vertex_from_json(const nlohmann::json& v) {
    BRepVertex bv;
    bv.attributes_json = v.value("attributes_json", "");
    bv.guid = v.value("guid", "");
    bv.point = Point(v.at("point").at(0), v.at("point").at(1), v.at("point").at(2));
    bv.tolerance = v.at("tolerance");
    return bv;
}

/// Appends `refs` to repeated protobuf field `out`.
void refs_to_proto(
    const std::vector<BRepRef>& refs,
    google::protobuf::RepeatedPtrField<laika_proto::BRepRef>* out
) {
    for (const BRepRef& r : refs) {
        laika_proto::BRepRef* p = out->Add();
        p->set_index(r.index);
        p->set_orientation(static_cast<laika_proto::BRepOrientation>(r.orientation));
    }
}

/// Reads a `std::vector<BRepRef>` from repeated protobuf field `in`.
std::vector<BRepRef> refs_from_proto(
    const google::protobuf::RepeatedPtrField<laika_proto::BRepRef>& in
) {
    std::vector<BRepRef> refs;
    for (const laika_proto::BRepRef& r : in)
        refs.push_back({r.index(), static_cast<BRepOrientation>(r.orientation())});
    return refs;
}

/// Appends non-empty parameter `range` to repeated protobuf field `out`.
void range_to_proto(
    const std::array<double, 2>& range,
    google::protobuf::RepeatedField<double>* out
) {
    if (range[0] < range[1]) {
        out->Add(range[0]);
        out->Add(range[1]);
    }
}

/// Reads a 2-element parameter range from protobuf field `in`, or `{0, 0}` when unset.
std::array<double, 2> range_from_proto(const google::protobuf::RepeatedField<double>& in) {
    if (in.size() != 2)
        return {0.0, 0.0};
    return {in[0], in[1]};
}

/// Populates protobuf edge `p` from `e`, optionally writing GUID and attribute JSON.
void edge_to_proto(const BRepEdge& e, laika_proto::BRepEdge* p, bool identity) {
    p->set_curve_3d_index(e.curve_3d_index);
    p->set_start_vertex(e.start_vertex);
    p->set_end_vertex(e.end_vertex);
    p->set_tolerance(e.tolerance);
    p->set_degenerated(e.degenerated);
    for (const BRepCurveOnSurface& pc : e.pcurves) {
        laika_proto::BRepCurveOnSurface* q = p->add_pcurves();
        q->set_surface_index(pc.surface_index);
        q->set_curve_2d_index(pc.curve_2d_index);
        q->set_curve_2d_index_2(pc.curve_2d_index_2);
        range_to_proto(pc.range, q->mutable_range());
        range_to_proto(pc.range_2, q->mutable_range_2());
    }
    range_to_proto(e.range, p->mutable_range());
    if (identity) {
        p->set_guid(e.guid);
        p->set_attributes_json(e.attributes_json);
    }
}

/// Reads a `BRepEdge` from protobuf edge `e` and identity carrier `identity`.
BRepEdge edge_from_proto(const laika_proto::BRepEdge& e, const laika_proto::BRepEdge& identity) {
    BRepEdge be;
    be.curve_3d_index = e.curve_3d_index();
    be.start_vertex = e.start_vertex();
    be.end_vertex = e.end_vertex();
    be.tolerance = e.tolerance();
    be.degenerated = e.degenerated();
    for (const laika_proto::BRepCurveOnSurface& pc : e.pcurves()) {
        be.pcurves.push_back({
            pc.surface_index(),
            pc.curve_2d_index(),
            pc.curve_2d_index_2(),
            range_from_proto(pc.range()),
            range_from_proto(pc.range_2()),
        });
    }
    be.range = range_from_proto(e.range());
    be.guid = identity.guid();
    be.attributes_json = identity.attributes_json();
    return be;
}

/// Populates protobuf face `p` from `BRepFace` `f`.
void face_to_proto(const BRepFace& f, laika_proto::BRepFace* p) {
    p->set_surface_index(f.surface_index);
    refs_to_proto(f.wires, p->mutable_wires());
    p->set_tolerance(f.tolerance);
    if (f.facecolor.a > 0)
        *p->mutable_facecolor() = f.facecolor.to_proto();
    p->set_guid(f.guid);
    p->set_attributes_json(f.attributes_json);
}

/// Reads a `BRepFace` from protobuf face `f`.
BRepFace face_from_proto(const laika_proto::BRepFace& f) {
    BRepFace bf;
    bf.surface_index = f.surface_index();
    bf.wires = refs_from_proto(f.wires());
    bf.tolerance = f.tolerance();
    if (f.has_facecolor())
        bf.facecolor = Color::from_proto(f.facecolor());
    bf.guid = f.guid();
    bf.attributes_json = f.attributes_json();
    return bf;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════

/// Constructs an empty BRep.
BRep::BRep() {
}

/// Copies geometry and topology tables while clearing the lazy GUID.
BRep::BRep(const BRep& other) {
    *this = other;
}

/// Copy-assigns geometry and topology tables while clearing the lazy GUID.
BRep& BRep::operator=(const BRep& other) {
    if (this == &other)
        return *this;

    _guid.clear();
    name = other.name;
    is_visible = other.is_visible;
    is_locked = other.is_locked;
    width = other.width;
    surfacecolor = other.surfacecolor;
    units = other.units;
    m_surfaces = other.m_surfaces;
    m_curves_3d = other.m_curves_3d;
    m_curves_2d = other.m_curves_2d;
    m_vertices = other.m_vertices;
    m_edges = other.m_edges;
    m_wires = other.m_wires;
    m_faces = other.m_faces;
    m_shells = other.m_shells;
    m_solids = other.m_solids;
    _mesh = other._mesh;
    _mesh_key = other._mesh_key;
    _face_meshes = other._face_meshes;
    _face_meshes_key = other._face_meshes_key;
    return *this;
}

/// Destroys the BRep.
BRep::~BRep() {
}

// ═══════════════════════════════════════════════════════════════════════════
// Static constructors
// ═══════════════════════════════════════════════════════════════════════════

/// Creates an origin-centered axis-aligned box solid with side lengths `(sx, sy, sz)`.
BRep BRep::create_box(double sx, double sy, double sz) {
    BRep b;
    b.name = "box";
    box_corners(
        b,
        sx,
        sy,
        sz
    );
    PolyFaceBuilder pb{b, {}};
    std::vector<BRepRef> faces;
    for (const std::vector<int>& fv : BOX_FACES)
        faces.push_back({pb.face(quad_patch(b, fv), fv), F});
    b.add_solid({{b.add_shell(faces), F}});
    return b;
}

/// Creates a solid cylinder of `radius` and `height` along `+Z` from the origin.
BRep BRep::create_cylinder(double radius, double height) {
    BRep b;
    b.name = "cylinder";
    const Surface body = Surface::cylinder(
        Point(0.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        radius,
        {0.0, 2.0 * std::numbers::pi, 0.0, height}
    );
    const Point p_bot = body.point_at(0.0, 0.0);
    const Point p_top = body.point_at(0.0, height);
    const int v_bot = b.add_vertex(p_bot);
    const int v_top = b.add_vertex(p_top);
    const int e_bot = b.add_edge(b.add_curve_3d(z_circle(0.0, radius)), v_bot, v_bot);
    const int e_top = b.add_edge(b.add_curve_3d(z_circle(height, radius)), v_top, v_top);
    const int e_seam = b.add_edge(b.add_curve_3d(Curve::line(p_bot, p_top)), v_bot, v_top);
    const int f_body = body_face(
        b,
        b.add_surface(body),
        e_bot,
        e_seam,
        e_top
    );
    const int f_bot = cap_face(b, cap_patch(radius, 0.0, false), e_bot);
    const int f_top = cap_face(b, cap_patch(radius, height, true), e_top);
    b.add_solid({{b.add_shell({{f_body, F}, {f_bot, F}, {f_top, F}}), F}});
    return b;
}

/// Creates an origin-centered solid sphere of `radius`.
BRep BRep::create_sphere(double radius) {
    BRep b;
    b.name = "sphere";
    const Surface srf = Surface::sphere(
        Point(0.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        radius
    );
    const std::pair<double, double> dv = srf.domain(1);
    const int v_s = b.add_vertex(Point(0.0, 0.0, -radius));
    const int v_n = b.add_vertex(Point(0.0, 0.0, radius));
    const Curve meridian = Curve::circle(
        Point(0.0, 0.0, 0.0),
        Vector(1.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        radius,
        dv.first,
        dv.second
    );
    const int e_seam = b.add_edge(b.add_curve_3d(meridian), v_s, v_n);
    const int e_south = b.add_edge(-1, v_s, v_s);
    const int e_north = b.add_edge(-1, v_n, v_n);
    const int fi = body_face(
        b,
        b.add_surface(srf),
        e_south,
        e_seam,
        e_north
    );
    b.add_solid({{b.add_shell({{fi, F}}), F}});
    return b;
}

/// Creates a solid circular cone of base `radius` at `z = 0` and apex at `z = height`.
BRep BRep::create_cone(double radius, double height) {
    BRep b;
    b.name = "cone";
    const Surface body = Surface::cone(
        Point(0.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        radius,
        -std::atan2(radius, height),
        {0.0, 2.0 * std::numbers::pi, 0.0, std::hypot(radius, height)}
    );
    const Point p_base(radius, 0.0, 0.0);
    const Point p_apex(0.0, 0.0, height);
    const int v_base = b.add_vertex(p_base);
    const int v_apex = b.add_vertex(p_apex);
    const int e_base = b.add_edge(b.add_curve_3d(z_circle(0.0, radius)), v_base, v_base);
    const int e_seam = b.add_edge(b.add_curve_3d(Curve::line(p_base, p_apex)), v_base, v_apex);
    const int e_apex = b.add_edge(-1, v_apex, v_apex);
    const int f_body = body_face(
        b,
        b.add_surface(body),
        e_base,
        e_seam,
        e_apex
    );
    const int f_base = cap_face(b, cap_patch(radius, 0.0, false), e_base);
    b.add_solid({{b.add_shell({{f_body, F}, {f_base, F}}), F}});
    return b;
}

/// Creates a solid truncated cone along `+Z` from `radius_base` to `radius_top`.
BRep BRep::create_frustum(double radius_base, double radius_top, double height) {
    if (radius_top == 0.0)
        return create_cone(radius_base, height);
    if (radius_top == radius_base)
        return create_cylinder(radius_base, height);

    BRep b;
    b.name = "frustum";
    const Surface body = Surface::cone(
        Point(0.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        radius_base,
        std::atan2(radius_top - radius_base, height),
        {0.0, 2.0 * std::numbers::pi, 0.0, std::hypot(radius_top - radius_base, height)}
    );
    const Point p_bot(radius_base, 0.0, 0.0);
    const Point p_top(radius_top, 0.0, height);
    const int v_bot = b.add_vertex(p_bot);
    const int v_top = b.add_vertex(p_top);
    const int e_bot = b.add_edge(b.add_curve_3d(z_circle(0.0, radius_base)), v_bot, v_bot);
    const int e_top = b.add_edge(b.add_curve_3d(z_circle(height, radius_top)), v_top, v_top);
    const int e_seam = b.add_edge(b.add_curve_3d(Curve::line(p_bot, p_top)), v_bot, v_top);
    const int f_body = body_face(
        b,
        b.add_surface(body),
        e_bot,
        e_seam,
        e_top
    );
    const int f_bot = cap_face(b, cap_patch(radius_base, 0.0, false), e_bot);
    const int f_top = cap_face(b, cap_patch(radius_top, height, true), e_top);
    b.add_solid({{b.add_shell({{f_body, F}, {f_bot, F}, {f_top, F}}), F}});
    return b;
}

/// Creates a square-base pyramid solid of side `base` in `z = 0` and `height` along `+Z`.
BRep BRep::create_pyramid(double base, double height) {
    BRep b;
    b.name = "pyramid";
    const double h = base * 0.5;
    b.add_vertex(Point(-h, -h, 0.0));
    b.add_vertex(Point(h, -h, 0.0));
    b.add_vertex(Point(h, h, 0.0));
    b.add_vertex(Point(-h, h, 0.0));
    const int v_apex = b.add_vertex(Point(0.0, 0.0, height));
    PolyFaceBuilder pb{b, {}};
    const std::vector<int> fv = {0, 3, 2, 1};
    std::vector<BRepRef> faces = {{pb.face(quad_patch(b, fv), fv), F}};
    for (int i = 0; i < 4; ++i) {
        const Point& a = b.m_vertices[i].point;
        const Point& c = b.m_vertices[(i + 1) % 4].point;
        const Vector up = b.m_vertices[v_apex].point - Point::sum(a, c) * 0.5;
        const NurbsSurface side_patch = bilinear_patch(
            a,
            c,
            a + up,
            c + up
        );
        faces.push_back({pb.face(side_patch, {i, (i + 1) % 4, v_apex}), F});
    }
    b.add_solid({{b.add_shell(faces), F}});
    return b;
}

namespace {

/// Attaches the dual seam pcurves and 4-edge periodic wire of torus surface `si` on `b`.
int build_torus_face(
    BRep& b,
    int si,
    int e_u,
    int e_v
) {
    const std::pair<double, double> du = b.m_surfaces[si].domain(0);
    const std::pair<double, double> dv = b.m_surfaces[si].domain(1);
    const double u0 = du.first;
    const double u1 = du.second;
    const double v0 = dv.first;
    const double v1 = dv.second;
    const int pc_v0 = b.add_curve_2d(edge_uv(
        b,
        e_v,
        u0,
        v0,
        u1,
        v0
    ));
    const int pc_v1 = b.add_curve_2d(edge_uv(
        b,
        e_v,
        u0,
        v1,
        u1,
        v1
    ));
    b.add_pcurve(
        e_v,
        si,
        pc_v0,
        pc_v1
    );
    const int pc_u1 = b.add_curve_2d(edge_uv(
        b,
        e_u,
        u1,
        v0,
        u1,
        v1
    ));
    const int pc_u0 = b.add_curve_2d(edge_uv(
        b,
        e_u,
        u0,
        v0,
        u0,
        v1
    ));
    b.add_pcurve(
        e_u,
        si,
        pc_u1,
        pc_u0
    );
    return b.add_face(si, {{b.add_wire({{e_v, F}, {e_u, F}, {e_v, R}, {e_u, R}}), F}});
}

}

/// Creates an origin-centered torus solid in the XY plane.
BRep BRep::create_torus(double major_radius, double minor_radius) {
    BRep b;
    b.name = "torus";
    const Surface srf = Surface::torus(
        Point(0.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        major_radius,
        minor_radius
    );
    const int v = b.add_vertex(srf.point_at(srf.domain(0).first, srf.domain(1).first));
    const Curve tube_c = Curve::circle(
        Point(major_radius, 0.0, 0.0),
        Vector(1.0, 0.0, 0.0),
        Vector(0.0, 0.0, 1.0),
        minor_radius
    );
    const int e_u = b.add_edge(b.add_curve_3d(tube_c), v, v);
    const int e_v = b.add_edge(b.add_curve_3d(z_circle(0.0, major_radius + minor_radius)), v, v);
    const int fi = build_torus_face(
        b,
        b.add_surface(srf),
        e_u,
        e_v
    );
    b.add_solid({{b.add_shell({{fi, F}}), F}});
    return b;
}

/// Creates an origin-centered box `(sx, sy, sz)` with a cylindrical Z through-hole.
BRep BRep::create_block_with_hole(
    double sx,
    double sy,
    double sz,
    double hole_radius
) {
    BRep b;
    b.name = "block_with_hole";
    const double hz = sz * 0.5;
    box_corners(
        b,
        sx,
        sy,
        sz
    );
    PolyFaceBuilder pb{b, {}};
    std::vector<BRepRef> faces;
    for (int fi = 2; fi < 6; ++fi)
        faces.push_back({pb.face(quad_patch(b, BOX_FACES[fi]), BOX_FACES[fi]), F});

    const Point p_bot(hole_radius, 0.0, -hz);
    const Point p_top(hole_radius, 0.0, hz);
    const int v_bot = b.add_vertex(p_bot);
    const int v_top = b.add_vertex(p_top);
    const int e_bot = b.add_edge(b.add_curve_3d(z_circle(-hz, hole_radius)), v_bot, v_bot);
    const int e_top = b.add_edge(b.add_curve_3d(z_circle(hz, hole_radius)), v_top, v_top);
    const int e_seam = b.add_edge(b.add_curve_3d(Curve::line(p_bot, p_top)), v_bot, v_top);
    const Surface bore = Surface::cylinder(
        Point(0.0, 0.0, -hz),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        hole_radius,
        {0.0, 2.0 * std::numbers::pi, 0.0, sz}
    );
    faces.push_back({body_face(
        b,
        b.add_surface(bore),
        e_bot,
        e_seam,
        e_top
    ), R});

    for (int fi = 0; fi < 2; ++fi) {
        const std::vector<int>& fv = BOX_FACES[fi];
        const int si = b.add_surface(plane_of(quad_patch(b, fv)));
        const std::vector<BRepRef> outer = pb.wire_refs(si, fv);
        int e_hole = e_top;
        if (fi == 0)
            e_hole = e_bot;
        const Curve2d c2d =
            plane_pcurve(b.m_surfaces[si], b.m_curves_3d[b.m_edges[e_hole].curve_3d_index]);
        BRepOrientation o = R;
        if (uv_signed_area(c2d.nurbs()) < 0.0)
            o = F;
        b.add_pcurve(e_hole, si, b.add_curve_2d(c2d));
        faces.push_back(
            {b.add_face(si, {{b.add_wire(outer), F}, {b.add_wire({{e_hole, o}}), F}}), F}
        );
    }
    b.add_solid({{b.add_shell(faces), F}});
    return b;
}

namespace {

/// Welds inner hole polylines onto `b` in frame `(org, xa, ya)` and appends `all_pts`.
std::vector<std::vector<int>> build_polyline_hole_cycles(
    BRep& b,
    const std::vector<Polyline>* face_holes,
    const Point& org,
    const Vector& xa,
    const Vector& ya,
    double outer_area,
    double tol,
    std::vector<Point>& all_pts
) {
    std::vector<std::vector<int>> hole_cycles;
    if (face_holes == nullptr)
        return hole_cycles;
    for (const Polyline& h : *face_holes) {
        std::vector<Point> hp = open_points(h);
        if (hp.size() < 3)
            continue;
        if (signed_area_in_plane(
            hp,
            org,
            xa,
            ya
        ) * outer_area > 0.0)
            std::reverse(hp.begin(), hp.end());

        std::vector<int> cycle;
        for (const Point& pt : hp)
            cycle.push_back(find_or_add_vertex(b, pt, tol));
        hole_cycles.push_back(cycle);
        all_pts.insert(all_pts.end(), hp.begin(), hp.end());
    }
    return hole_cycles;
}

/// Welds the outer vertex cycle of `outer_pl` onto `b` within `tol`, dropping adjacent duplicates.
std::vector<int> weld_outer_polyline_cycle(BRep& b, const Polyline& outer_pl, double tol) {
    const std::vector<Point> given = open_points(outer_pl);
    if (given.size() < 3)
        return {};
    std::vector<int> vi;
    for (const Point& pt : given) {
        const int vertex = find_or_add_vertex(b, pt, tol);
        if (vi.empty() || vi.back() != vertex)
            vi.push_back(vertex);
    }
    if (vi.size() > 1 && vi.back() == vi.front())
        vi.pop_back();
    return vi;
}

/// Appends one welded planar face with optional `face_holes` into `pb` for `BRep::from_polylines`.
void add_polyline_planar_face(
    BRep& b,
    PolyFaceBuilder& pb,
    const Polyline& outer_pl,
    const std::vector<Polyline>* face_holes,
    double tol
) {
    const std::vector<int> vi = weld_outer_polyline_cycle(b, outer_pl, tol);
    if (vi.size() < 3)
        return;

    std::vector<Point> pts;
    for (const int vertex : vi)
        pts.push_back(b.m_vertices[vertex].point);

    Point org;
    Plane plane;
    Polyline(pts).closed().get_fast_plane(org, plane);
    if (!plane.is_valid())
        return;

    const Vector xa = plane.x_axis();
    Vector ya = plane.y_axis();
    if (signed_area_in_plane(
        pts,
        org,
        xa,
        ya
    ) < 0.0)
        ya *= -1.0;

    const double outer_area = signed_area_in_plane(
        pts,
        org,
        xa,
        ya
    );
    std::vector<Point> all_pts = pts;
    const std::vector<std::vector<int>> hole_cycles =
        build_polyline_hole_cycles(
            b,
            face_holes,
            org,
            xa,
            ya,
            outer_area,
            tol,
            all_pts
        );
    pb.face(planar_patch_through(
        all_pts,
        org,
        xa,
        ya
    ), vi, hole_cycles);
}

}

/// Builds planar faces from closed `polylines` and optional `holes`, closing watertight shells.
BRep BRep::from_polylines(
    const std::vector<Polyline>& polylines,
    const std::vector<std::vector<Polyline>>& holes
) {
    BRep b;
    b.name = "polysurface";
    const double tol = 1e-6;
    PolyFaceBuilder pb{b, {}};
    for (size_t pi = 0; pi < polylines.size(); ++pi) {
        const std::vector<Polyline>* face_holes = nullptr;
        if (pi < holes.size())
            face_holes = &holes[pi];
        add_polyline_planar_face(
            b,
            pb,
            polylines[pi],
            face_holes,
            tol
        );
    }
    close_free_faces(b);
    return b;
}

/// Builds planar faces from closed `curves` and optional `holes`, closing watertight shells.
BRep BRep::from_nurbscurves(
    const std::vector<NurbsCurve>& curves,
    const std::vector<std::vector<NurbsCurve>>& holes
) {
    BRep b;
    b.name = "polysurface";
    const double tol = 1e-6;
    for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
        const NurbsCurve& crv = curves[ci];
        std::vector<Point> pts = cv_points(crv);
        if (pts.size() >= 2 && pts.front().distance(pts.back()) < tol)
            pts.pop_back();
        if (pts.size() < 3)
            continue;

        Point org;
        Plane plane;
        Polyline(pts).get_fast_plane(org, plane);
        if (!plane.is_valid())
            continue;

        if (ci < static_cast<int>(holes.size())) {
            for (const NurbsCurve& h : holes[ci]) {
                const std::vector<Point> hp = cv_points(h);
                pts.insert(pts.end(), hp.begin(), hp.end());
            }
        }

        const int si = b.add_surface(
            planar_patch_through(
                pts,
                org,
                plane.x_axis(),
                plane.y_axis()
            )
        );
        std::vector<BRepRef> wires = {{curve_wire(
            b,
            crv,
            si,
            tol
        ), F}};
        if (ci < static_cast<int>(holes.size())) {
            for (const NurbsCurve& h : holes[ci])
                wires.push_back({curve_wire(
                    b,
                    h,
                    si,
                    tol
                ), F});
        }
        b.add_face(si, wires);
    }
    close_free_faces(b);
    return b;
}

// ═══════════════════════════════════════════════════════════════════════════
// Operators
// ═══════════════════════════════════════════════════════════════════════════

/// Compares metadata and geometry/topology table counts, ignoring GUID.
bool BRep::operator==(const BRep& other) const {
    return name == other.name
        && is_visible == other.is_visible
        && is_locked == other.is_locked
        && width == other.width
        && surfacecolor == other.surfacecolor
        && units == other.units
        && m_surfaces.size() == other.m_surfaces.size()
        && m_vertices.size() == other.m_vertices.size()
        && m_edges.size() == other.m_edges.size()
        && m_wires.size() == other.m_wires.size()
        && m_faces.size() == other.m_faces.size()
        && m_shells.size() == other.m_shells.size()
        && m_solids.size() == other.m_solids.size();
}

/// Returns the negation of `operator==`.
bool BRep::operator!=(const BRep& other) const {
    return !(*this == other);
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════

/// Returns the number of vertices.
int BRep::vertex_count() const {
    return static_cast<int>(m_vertices.size());
}

/// Returns the number of edges.
int BRep::edge_count() const {
    return static_cast<int>(m_edges.size());
}

/// Returns the number of wires.
int BRep::wire_count() const {
    return static_cast<int>(m_wires.size());
}

/// Returns the number of faces.
int BRep::face_count() const {
    return static_cast<int>(m_faces.size());
}

/// Returns the number of shells.
int BRep::shell_count() const {
    return static_cast<int>(m_shells.size());
}

/// Returns the number of solids.
int BRep::solid_count() const {
    return static_cast<int>(m_solids.size());
}

namespace {

/// Returns true when `s` is an issue status admitted by `BRep::is_solid()`.
bool is_admitted_solid_issue(brep_check::Status s) {
    return s == brep_check::Status::SolidInsideOut
        || s == brep_check::Status::LoopOrientation
        || s == brep_check::Status::SameParameter
        || s == brep_check::Status::EdgeOffPCurve
        || s == brep_check::Status::VertexOffEdge
        || s == brep_check::Status::EdgeWithoutPCurve;
}

/// Returns true when `s` is an issue status admitted by `BRep::is_valid()`.
bool is_admitted_valid_issue(brep_check::Status s) {
    return is_admitted_solid_issue(s)
        || s == brep_check::Status::EdgeUses
        || s == brep_check::Status::ShellOpen
        || s == brep_check::Status::ShellNotOrientable;
}

}

/// Returns true when `m_faces` is non-empty and `brep_check::check` finds no fatal errors.
bool BRep::is_valid() const {
    if (m_faces.empty())
        return false;
    const brep_check::Report report = brep_check::check(*this);
    for (const brep_check::Issue& issue : report.issues) {
        if (!is_admitted_valid_issue(issue.status))
            return false;
    }
    return true;
}

/// Returns true when every non-degenerated edge of `shell_index` has even multiplicity.
bool BRep::is_closed(int shell_index) const {
    if (shell_index < 0 || shell_index >= static_cast<int>(m_shells.size()))
        return false;

    std::vector<int> uses(m_edges.size(), 0);
    bool boundary = false;
    for (const BRepRef& fr : m_shells[shell_index].faces) {
        if (!in_range(fr.index, m_faces.size()))
            return false;
        for (const BRepRef& wr : m_faces[fr.index].wires) {
            if (!in_range(wr.index, m_wires.size()))
                return false;
            for (const BRepRef& er : wire_edges(wr)) {
                if (!in_range(er.index, m_edges.size()))
                    return false;
                const BRepOrientation orientation = brep_compose(fr.orientation, er.orientation);
                if (m_edges[er.index].degenerated || !is_boundary_orientation(orientation))
                    continue;
                boundary = true;
                ++uses[er.index];
            }
        }
    }

    for (size_t i = 0; i < m_edges.size(); ++i) {
        if (!m_edges[i].degenerated && uses[i] % 2 != 0)
            return false;
    }
    return boundary;
}

/// Returns true when the BRep has at least one structurally valid closed orientable solid.
bool BRep::is_solid() const {
    if (m_solids.empty() || m_faces.empty())
        return false;
    const brep_check::Report report = brep_check::check(*this);
    for (const brep_check::Issue& issue : report.issues) {
        if (!is_admitted_solid_issue(issue.status))
            return false;
    }
    return true;
}

/// Returns the composed orientation of `face_index` in its owning solid or shell.
BRepOrientation BRep::face_orientation(int face_index) const {
    for (const BRepSolid& solid : m_solids) {
        for (const BRepRef& shell : solid.shells) {
            if (!in_range(shell.index, m_shells.size()))
                continue;
            for (const BRepRef& face : m_shells[shell.index].faces) {
                if (face.index == face_index)
                    return brep_compose(shell.orientation, face.orientation);
            }
        }
    }
    for (const BRepShell& s : m_shells) {
        for (const BRepRef& r : s.faces) {
            if (r.index == face_index)
                return r.orientation;
        }
    }
    return BRepOrientation::Forward;
}

/// Finds the pcurve binding of `edge_index` on `surface_index`, or `nullptr` when absent.
const BRepCurveOnSurface* BRep::find_pcurve(int edge_index, int surface_index) const {
    if (edge_index < 0 || edge_index >= static_cast<int>(m_edges.size()))
        return nullptr;
    for (const BRepCurveOnSurface& pc : m_edges[edge_index].pcurves) {
        if (pc.surface_index == surface_index)
            return &pc;
    }
    return nullptr;
}

/// Finds a mutable pcurve binding of `edge_index` on `surface_index`, or `nullptr` when absent.
BRepCurveOnSurface* BRep::find_pcurve(int edge_index, int surface_index) {
    if (edge_index < 0 || edge_index >= static_cast<int>(m_edges.size()))
        return nullptr;
    for (BRepCurveOnSurface& pc : m_edges[edge_index].pcurves) {
        if (pc.surface_index == surface_index)
            return &pc;
    }
    return nullptr;
}

/// Returns the 2D curve pool index of `edge_index` on `face_index` for `orientation`, or `-1`.
int BRep::pcurve_index(int edge_index, int face_index, BRepOrientation orientation) const {
    if (face_index < 0 || face_index >= static_cast<int>(m_faces.size()))
        return -1;
    const BRepCurveOnSurface* pc = find_pcurve(edge_index, m_faces[face_index].surface_index);
    if (pc != nullptr)
        return pc->index_for(orientation);
    return -1;
}

/// Returns the oriented edge uses of `wire` composed with the wire's own orientation.
std::vector<BRepRef> BRep::wire_edges(const BRepRef& wire) const {
    std::vector<BRepRef> out;
    if (wire.index < 0 || wire.index >= static_cast<int>(m_wires.size()))
        return out;
    for (const BRepRef& r : m_wires[wire.index].edges)
        out.push_back({r.index, brep_compose(wire.orientation, r.orientation)});
    if (wire.orientation == BRepOrientation::Reversed)
        std::reverse(out.begin(), out.end());
    return out;
}

/// Returns all faces incident to `edge_index` with their composed edge-use orientations.
std::vector<BRepRef> BRep::edge_faces(int edge_index) const {
    std::vector<BRepRef> out;
    for (int fi = 0; fi < static_cast<int>(m_faces.size()); ++fi) {
        for (const BRepRef& wr : m_faces[fi].wires) {
            for (const BRepRef& er : wire_edges(wr)) {
                if (er.index == edge_index)
                    out.push_back({fi, brep_compose(face_orientation(fi), er.orientation)});
            }
        }
    }
    return out;
}

/// Returns all vertex 3D positions in vertex table order.
std::vector<Point> BRep::vertex_points() const {
    std::vector<Point> pts;
    for (const BRepVertex& v : m_vertices)
        pts.push_back(v.point);
    return pts;
}

/// Returns one outer-wire closed polyline per planar face, index-aligned with `face_planes()`.
std::vector<Polyline> BRep::face_polylines() const {
    if (!is_nurbs())
        return as_nurbs().face_polylines();
    return planar_faces(*this).first;
}

/// Returns outward-oriented planes for all planar faces emitted by `face_polylines()`.
std::vector<Plane> BRep::face_planes() const {
    return planar_faces(*this).second;
}

/// Raises edge and vertex tolerances to cover 3D/pcurve deviations and returns the maximum.
double BRep::update_tolerances() {
    double worst = 0.0;
    for (size_t i = 0; i < m_edges.size(); ++i) {
        const int ei = static_cast<int>(i);
        BRepEdge& e = m_edges[i];
        BRepVertex& vs = m_vertices[e.start_vertex];
        BRepVertex& ve = m_vertices[e.end_vertex];
        const double d = brep_check::deviation(*this, ei);
        if (d > e.tolerance + 1e-7)
            e.tolerance = d;

        std::array<double, 2> reach{e.tolerance, e.tolerance};
        if (e.curve_3d_index >= 0) {
            const std::pair<double, double> range = edge_range(ei);
            const Curve& c = m_curves_3d[e.curve_3d_index];
            reach = {
                std::max(reach[0], c.point_at(range.first).distance(vs.point)),
                std::max(reach[1], c.point_at(range.second).distance(ve.point)),
            };
        }

        for (const BRepCurveOnSurface& pc : e.pcurves) {
            const Surface& srf = m_surfaces[pc.surface_index];
            for (int k = 0; k < 2; ++k) {
                int ci = pc.curve_2d_index;
                if (k != 0)
                    ci = pc.curve_2d_index_2;
                if (ci < 0)
                    continue;

                const std::pair<double, double> range = pcurve_range(pc, k == 1);
                const Point a = m_curves_2d[ci].point_at(range.first);
                const Point z = m_curves_2d[ci].point_at(range.second);
                reach = {
                    std::max(reach[0], srf.point_at(a[0], a[1]).distance(vs.point)),
                    std::max(reach[1], srf.point_at(z[0], z[1]).distance(ve.point)),
                };
            }
        }

        vs.tolerance = std::max(vs.tolerance, reach[0]);
        ve.tolerance = std::max(ve.tolerance, reach[1]);
        worst = std::max({worst, reach[0], reach[1]});
    }
    return worst;
}

/// Computes solid volume from the cached boundary tessellation.
double BRep::volume() const {
    if (!is_nurbs())
        return as_nurbs().volume();
    return mesh().volume();
}

/// Integrates exact solid volume directly over trimmed faces within `tolerance`.
double BRep::volume_exact(double tolerance) const {
    if (!is_nurbs())
        return as_nurbs().volume_exact(tolerance);
    return brep_measure::volume(*this, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Building
// ═══════════════════════════════════════════════════════════════════════════

/// Appends `srf` to the surface pool and returns its index.
int BRep::add_surface(const Surface& srf) {
    m_surfaces.push_back(srf);
    return static_cast<int>(m_surfaces.size()) - 1;
}

/// Appends `crv` to the 3D curve pool and returns its index.
int BRep::add_curve_3d(const Curve& crv) {
    m_curves_3d.push_back(crv);
    return static_cast<int>(m_curves_3d.size()) - 1;
}

/// Appends `crv` to the 2D pcurve pool and returns its index.
int BRep::add_curve_2d(const Curve2d& crv) {
    m_curves_2d.push_back(crv);
    return static_cast<int>(m_curves_2d.size()) - 1;
}

/// Appends a vertex at `pt` with `tolerance` and returns its index.
int BRep::add_vertex(const Point& pt, double tolerance) {
    BRepVertex vertex;
    vertex.point = pt;
    vertex.tolerance = tolerance;
    m_vertices.push_back(vertex);
    return static_cast<int>(m_vertices.size()) - 1;
}

/// Appends an edge (`curve_3d_index < 0` marks a degenerated edge) and returns its index.
int BRep::add_edge(
    int curve_3d_index,
    int start_vertex,
    int end_vertex,
    double tolerance,
    const std::array<double, 2>& range
) {
    BRepEdge e;
    e.curve_3d_index = curve_3d_index;
    e.start_vertex = start_vertex;
    e.end_vertex = end_vertex;
    e.tolerance = tolerance;
    e.degenerated = curve_3d_index < 0;
    e.range = range;
    m_edges.push_back(e);
    return static_cast<int>(m_edges.size()) - 1;
}

/// Attaches or replaces the pcurve binding of `edge_index` on `surface_index`.
void BRep::add_pcurve(
    int edge_index,
    int surface_index,
    int curve_2d_index,
    int curve_2d_index_2,
    const std::array<double, 2>& range,
    const std::array<double, 2>& range_2
) {
    if (BRepCurveOnSurface* pc = find_pcurve(edge_index, surface_index))
        *pc = {surface_index, curve_2d_index, curve_2d_index_2, range, range_2};
    else
        m_edges[edge_index].pcurves.push_back(
            {surface_index, curve_2d_index, curve_2d_index_2, range, range_2}
        );
}

/// Returns the active 3D curve parameter interval of `edge_index`.
std::pair<double, double> BRep::edge_range(int edge_index) const {
    const BRepEdge& e = m_edges[edge_index];
    if (e.range[0] < e.range[1] || e.curve_3d_index < 0)
        return {e.range[0], e.range[1]};
    return m_curves_3d[e.curve_3d_index].domain();
}

/// Returns the active 2D parameter interval of pcurve binding `use`.
std::pair<double, double> BRep::pcurve_range(const BRepCurveOnSurface& use, bool second) const {
    const std::array<double, 2>* range = &use.range;
    int ci = use.curve_2d_index;
    if (second) {
        range = &use.range_2;
        ci = use.curve_2d_index_2;
    }
    if ((*range)[0] < (*range)[1])
        return {(*range)[0], (*range)[1]};
    return m_curves_2d[ci].domain();
}

/// Returns the 3D curve of `edge_index` over its active range as a `NurbsCurve`.
NurbsCurve BRep::edge_nurbs(int edge_index) const {
    return edge_curve(edge_index).nurbs();
}

/// Returns the 2D pcurve of `use` over its active range as a `NurbsCurve`.
NurbsCurve BRep::pcurve_nurbs(const BRepCurveOnSurface& use, bool second) const {
    return pcurve(use, second).nurbs();
}

/// Returns true when any edge or pcurve binding restricts its curve to a sub-range.
bool BRep::has_ranges() const {
    for (const BRepEdge& e : m_edges) {
        if (e.range[0] < e.range[1])
            return true;
        for (const BRepCurveOnSurface& pc : e.pcurves) {
            if (pc.range[0] < pc.range[1] || pc.range_2[0] < pc.range_2[1])
                return true;
        }
    }
    return false;
}

/// Appends a wire from oriented `edges` and returns its index.
int BRep::add_wire(const std::vector<BRepRef>& edges) {
    m_wires.push_back({edges});
    return static_cast<int>(m_wires.size()) - 1;
}

/// Appends a face on `surface_index` bounded by `wires` and returns its index.
int BRep::add_face(int surface_index, const std::vector<BRepRef>& wires, double tolerance) {
    BRepFace f;
    f.surface_index = surface_index;
    f.wires = wires;
    f.tolerance = tolerance;
    m_faces.push_back(f);
    return static_cast<int>(m_faces.size()) - 1;
}

/// Appends a shell from oriented `faces` and returns its index.
int BRep::add_shell(const std::vector<BRepRef>& faces) {
    m_shells.push_back({faces});
    return static_cast<int>(m_shells.size()) - 1;
}

/// Appends a solid from oriented `shells` and returns its index.
int BRep::add_solid(const std::vector<BRepRef>& shells) {
    m_solids.push_back({shells});
    return static_cast<int>(m_solids.size()) - 1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Meshing
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Appends an oriented `BRepRef` array to numeric fingerprint `key`.
void mesh_key_refs(std::vector<double>& key, const std::vector<BRepRef>& refs) {
    key.push_back(static_cast<double>(refs.size()));
    for (const BRepRef& ref : refs) {
        key.push_back(ref.index);
        key.push_back(static_cast<double>(ref.orientation));
    }
}

/// Appends `curve`'s layout, knot vector, and control points to `key`.
void mesh_key_curve(std::vector<double>& key, const NurbsCurve& curve) {
    key.push_back(curve.m_dim);
    key.push_back(curve.m_is_rat);
    key.push_back(curve.m_order);
    key.push_back(curve.m_cv_count);
    key.push_back(curve.m_cv_stride);
    key.push_back(static_cast<double>(curve.m_nurbsknot.size()));
    key.insert(key.end(), curve.m_nurbsknot.begin(), curve.m_nurbsknot.end());
    key.push_back(static_cast<double>(curve.m_cv.size()));
    key.insert(key.end(), curve.m_cv.begin(), curve.m_cv.end());
}

/// Appends `surface`'s layout, knot vectors, and control points to `key`.
void mesh_key_surface(std::vector<double>& key, const NurbsSurface& surface) {
    key.push_back(surface.m_dim);
    key.push_back(surface.m_is_rat);
    for (int dir = 0; dir < 2; ++dir) {
        key.push_back(surface.m_order[dir]);
        key.push_back(surface.m_cv_count[dir]);
        key.push_back(surface.m_cv_stride[dir]);
        key.push_back(static_cast<double>(surface.m_nurbsknot[dir].size()));
        key.insert(key.end(), surface.m_nurbsknot[dir].begin(), surface.m_nurbsknot[dir].end());
    }
    key.push_back(static_cast<double>(surface.m_cv.size()));
    key.insert(key.end(), surface.m_cv.begin(), surface.m_cv.end());
}

/// Appends `edge`'s curve indices, vertices, tolerance, ranges, and pcurves to `key`.
void mesh_key_edge(std::vector<double>& key, const BRepEdge& edge) {
    key.push_back(edge.curve_3d_index);
    key.push_back(edge.start_vertex);
    key.push_back(edge.end_vertex);
    key.push_back(edge.tolerance);
    key.push_back(edge.degenerated);
    key.insert(key.end(), edge.range.begin(), edge.range.end());
    key.push_back(static_cast<double>(edge.pcurves.size()));
    for (const BRepCurveOnSurface& pcurve : edge.pcurves) {
        key.push_back(pcurve.surface_index);
        key.push_back(pcurve.curve_2d_index);
        key.push_back(pcurve.curve_2d_index_2);
        key.insert(key.end(), pcurve.range.begin(), pcurve.range.end());
        key.insert(key.end(), pcurve.range_2.begin(), pcurve.range_2.end());
    }
}

/// Builds a complete numeric fingerprint of all tessellation-relevant tables in `brep`.
std::vector<double> mesh_key(const BRep& brep) {
    std::vector<double> key;
    key.push_back(static_cast<double>(brep.m_surfaces.size()));
    for (const NurbsSurface& surface : nurbs(brep.m_surfaces))
        mesh_key_surface(key, surface);

    key.push_back(static_cast<double>(brep.m_curves_3d.size()));
    for (const NurbsCurve& curve : nurbs(brep.m_curves_3d))
        mesh_key_curve(key, curve);

    key.push_back(static_cast<double>(brep.m_curves_2d.size()));
    for (const NurbsCurve& curve : nurbs(brep.m_curves_2d))
        mesh_key_curve(key, curve);

    key.push_back(static_cast<double>(brep.m_vertices.size()));
    for (const BRepVertex& vertex : brep.m_vertices) {
        key.push_back(vertex.point[0]);
        key.push_back(vertex.point[1]);
        key.push_back(vertex.point[2]);
        key.push_back(vertex.tolerance);
    }

    key.push_back(static_cast<double>(brep.m_edges.size()));
    for (const BRepEdge& edge : brep.m_edges)
        mesh_key_edge(key, edge);

    key.push_back(static_cast<double>(brep.m_wires.size()));
    for (const BRepWire& wire : brep.m_wires)
        mesh_key_refs(key, wire.edges);

    key.push_back(static_cast<double>(brep.m_faces.size()));
    for (const BRepFace& face : brep.m_faces) {
        key.push_back(face.surface_index);
        key.push_back(face.tolerance);
        mesh_key_refs(key, face.wires);
    }

    key.push_back(static_cast<double>(brep.m_shells.size()));
    for (const BRepShell& shell : brep.m_shells)
        mesh_key_refs(key, shell.faces);

    key.push_back(static_cast<double>(brep.m_solids.size()));
    for (const BRepSolid& solid : brep.m_solids)
        mesh_key_refs(key, solid.shells);
    return key;
}

/// Welds per-face meshes of `brep` into a single watertight triangle mesh within `1e-6`.
Mesh weld_face_meshes(const BRep& brep) {
    std::vector<std::vector<Point>> polygons;
    for (const Mesh& fm : brep.face_meshes()) {
        for (const std::pair<const size_t, std::vector<size_t>>& entry : fm.face) {
            std::vector<Point> poly;
            for (const size_t vi : entry.second)
                poly.push_back(fm.vertex.at(vi).position());
            polygons.push_back(poly);
        }
    }
    return Mesh::from_polylines(polygons, 1e-6);
}

/// Tags one vertex `key` with parametric edge and vertex metadata if `(uv, key)` sits on `use`.
void tag_vertex_on_parametric_edge(
    const BRep& brep,
    int face,
    const BRepRef& use,
    const mesh_parametric_metadata::UV& uv,
    Mesh& mesh,
    size_t key
) {
    const int index = brep.pcurve_index(use.index, face, use.orientation);
    if (index < 0)
        return;
    const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
    bool on_boundary = false;
    if (curve.degree() == 1 && curve.cv_count() == 2) {
        const Point first = curve.get_cv(0);
        const Point last = curve.get_cv(1);
        for (int d = 0; d < 2; ++d) {
            on_boundary = on_boundary
                || (first[d] == last[d] && uv[d] == first[d]
                    && uv[1 - d] >= std::min(first[1 - d], last[1 - d])
                    && uv[1 - d] <= std::max(first[1 - d], last[1 - d]));
        }
    }
    const std::string prefix = "brep_edge/" + std::to_string(use.index) + "/";
    const std::string interval = "brep_edge_interval/" + std::to_string(use.index) + "/";
    const Attributes& attrs = mesh.vertex.at(key).attributes;
    for (const std::pair<const std::string, double>& attr : attrs) {
        on_boundary = on_boundary
            || attr.first.starts_with(prefix)
            || attr.first.starts_with(interval);
    }
    if (!on_boundary)
        return;

    mesh.vertex[key].attributes[prefix + "parametric"] = 1.0;
    const BRepEdge& edge = brep.m_edges[use.index];
    const Point point = mesh.vertex.at(key).position();
    for (int vertex : {edge.start_vertex, edge.end_vertex}) {
        if (same_boundary_point(point, brep.m_vertices[vertex].point))
            mesh.vertex[key].attributes["brep_vertex/" + std::to_string(vertex)] = 1.0;
    }
}

/// Tags parametric boundary vertices and face tessellation path metadata on `mesh`.
void tag_parametric_boundaries(
    const BRep& brep,
    int face,
    Mesh& mesh,
    int path
) {
    if (!mesh_parametric_metadata::capture_depth)
        return;
    mesh_parametric_metadata::from_vertices(mesh);
    if (path != 0) {
        for (const std::pair<const size_t, std::vector<size_t>>& triangle : mesh.face)
            mesh.facedata[triangle.first]["tessellation_path"] = path;
    }

    std::vector<BRepRef> edges;
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        const std::vector<BRepRef> uses = brep.wire_edges(wire);
        edges.insert(edges.end(), uses.begin(), uses.end());
    }

    for (const std::pair<const size_t, std::vector<size_t>>& triangle : mesh.face) {
        for (size_t key : triangle.second) {
            mesh_parametric_metadata::UV uv;
            if (!mesh_parametric_metadata::read(
                mesh,
                triangle.first,
                key,
                uv
            ))
                continue;
            for (const BRepRef& use : edges)
                tag_vertex_on_parametric_edge(
                    brep,
                    face,
                    use,
                    uv,
                    mesh,
                    key
                );
        }
    }
}

/// Records any non-point degenerated bridge at `wire[k]` on `boundary.bridges`.
void record_one_degenerated_bridge(
    const BRep& b,
    int fi,
    const std::vector<BRepRef>& wire,
    size_t k,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    const BRepEdge& e = b.m_edges[wire[k].index];
    if (!e.degenerated)
        return;
    std::vector<std::tuple<double, Point, Point>> prev;
    std::vector<std::tuple<double, Point, Point>> cur;
    std::vector<std::tuple<double, Point, Point>> next;
    const size_t prev_k = (k + wire.size() - 1) % wire.size();
    const size_t next_k = (k + 1) % wire.size();
    if (!edge_use_samples(
        b,
        fi,
        wire[prev_k],
        boundary,
        scale,
        angle,
        chord,
        prev
    )
        || !edge_use_samples(
            b,
            fi,
            wire[k],
            boundary,
            scale,
            angle,
            chord,
            cur
        )
        || !edge_use_samples(
            b,
            fi,
            wire[next_k],
            boundary,
            scale,
            angle,
            chord,
            next
        ))
        return;

    std::get<2>(cur.front()) = std::get<2>(prev.back());
    std::get<2>(cur.back()) = std::get<2>(next.front());
    const Point& vp = b.m_vertices[e.start_vertex].point;
    bool non_point = false;
    std::vector<Point> pts;
    for (const std::tuple<double, Point, Point>& s : cur) {
        pts.push_back(std::get<2>(s));
        if (!same_boundary_point(std::get<2>(s), vp))
            non_point = true;
    }
    if (non_point)
        boundary.bridges[e.start_vertex].push_back(std::move(pts));
}

/// Records non-point degenerated edge bridges on `boundary.bridges` across CDT faces.
void collect_degenerated_cdt_bridges(
    const BRep& b,
    const std::vector<bool>& cdt,
    EdgeBoundary& boundary,
    double scale,
    double angle,
    double chord
) {
    for (int fi = 0; fi < b.face_count(); ++fi) {
        if (!cdt[fi])
            continue;
        for (const BRepRef& wr : b.m_faces[fi].wires) {
            std::vector<BRepRef> wire;
            bool has_degen = false;
            for (const BRepRef& er : b.wire_edges(wr)) {
                if (is_boundary_orientation(er.orientation)) {
                    wire.push_back(er);
                    if (b.m_edges[er.index].degenerated)
                        has_degen = true;
                }
            }
            if (wire.size() < 2 || !has_degen)
                continue;
            for (size_t k = 0; k < wire.size(); ++k)
                record_one_degenerated_bridge(
                    b,
                    fi,
                    wire,
                    k,
                    boundary,
                    scale,
                    angle,
                    chord
                );
        }
    }
}

/// Returns true when planar face `fi` has at least one curved non-degenerated boundary edge.
bool planar_face_has_curved_edge(const BRep& b, int fi) {
    const BRepFace& face = b.m_faces[fi];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const bool nonlinear_srf =
        srf.degree(0) > 1 || srf.degree(1) > 1 || srf.is_rational();
    for (const BRepRef& wr : face.wires) {
        for (const BRepRef& er : b.wire_edges(wr)) {
            if (!is_boundary_orientation(er.orientation))
                continue;
            const BRepEdge& e = b.m_edges[er.index];
            if (e.degenerated)
                continue;
            if (nonlinear_srf)
                return true;
            if (e.curve_3d_index >= 0) {
                const NurbsCurve& c3 = b.m_curves_3d[e.curve_3d_index].nurbs();
                if (c3.degree() > 1 || c3.is_rational())
                    return true;
            }
            const int ci = b.pcurve_index(er.index, fi, er.orientation);
            if (ci >= 0) {
                const NurbsCurve& pc = b.m_curves_2d[ci].nurbs();
                if (pc.degree() > 1 || pc.is_rational())
                    return true;
            }
        }
    }
    return false;
}

/// Samples 3D polyline points along one boundary `wire` of planar face `fi` at `steps` per curve.
std::vector<Point> sample_planar_wire_points(
    const BRep& b,
    int fi,
    const NurbsSurface& srf,
    const BRepRef& wr,
    int steps
) {
    std::vector<Point> pts;
    for (const BRepRef& er : b.wire_edges(wr)) {
        if (!is_boundary_orientation(er.orientation) || b.m_edges[er.index].degenerated)
            continue;
        const BRepEdge& edge = b.m_edges[er.index];
        const bool rev = er.orientation == BRepOrientation::Reversed;
        if (edge.curve_3d_index >= 0) {
            const NurbsCurve c3 = b.edge_nurbs(er.index);
            const std::pair<double, double> dom = c3.domain();
            int n = 1;
            if (c3.degree() > 1 || c3.is_rational())
                n = steps;
            for (int k = 0; k < n; ++k) {
                double frac = static_cast<double>(k) / n;
                if (rev)
                    frac = 1.0 - frac;
                pts.push_back(c3.point_at(dom.first + frac * (dom.second - dom.first)));
            }
            continue;
        }
        const int ci = b.pcurve_index(er.index, fi, er.orientation);
        if (ci < 0)
            continue;
        const NurbsCurve& pc = b.m_curves_2d[ci].nurbs();
        const std::pair<double, double> dom = pc.domain();
        int n = 1;
        if (pc.degree() > 1 || pc.is_rational() || srf.degree(0) > 1 || srf.degree(1) > 1)
            n = steps;
        for (int k = 0; k < n; ++k) {
            double frac = static_cast<double>(k) / n;
            if (rev)
                frac = 1.0 - frac;
            const Point uv = pc.point_at(dom.first + frac * (dom.second - dom.first));
            pts.push_back(srf.point_at(uv[0], uv[1]));
        }
    }
    return pts;
}

/// Estimates enclosed area and perimeter of planar face `fi` at `steps` samples per curved edge.
std::pair<double, double> sample_planar_face_area_perimeter(
    const BRep& b,
    int fi,
    int steps
) {
    const BRepFace& face = b.m_faces[fi];
    const NurbsSurface& srf = b.m_surfaces[face.surface_index].nurbs();
    const std::pair<double, double> du = srf.domain(0);
    const std::pair<double, double> dv = srf.domain(1);
    Vector normal = srf.normal_at(0.5 * (du.first + du.second), 0.5 * (dv.first + dv.second));
    if (!normal.normalize_self())
        return {0.0, 0.0};

    std::vector<double> ring_areas;
    double perimeter = 0.0;
    for (const BRepRef& wr : face.wires) {
        const std::vector<Point> pts = sample_planar_wire_points(
            b,
            fi,
            srf,
            wr,
            steps
        );
        if (pts.size() < 3)
            continue;
        Vector vec_area(0.0, 0.0, 0.0);
        for (size_t i = 0; i < pts.size(); ++i) {
            const Point& cur = pts[i];
            const Point& nxt = pts[(i + 1) % pts.size()];
            perimeter += cur.distance(nxt);
            if (i >= 1 && i + 1 < pts.size())
                vec_area += (cur - pts[0]).cross(nxt - pts[0]);
        }
        ring_areas.push_back(0.5 * std::abs(vec_area.dot(normal)));
    }
    if (ring_areas.empty())
        return {0.0, 0.0};
    std::sort(ring_areas.begin(), ring_areas.end());
    double enclosed = ring_areas.back();
    for (size_t i = 0; i + 1 < ring_areas.size(); ++i)
        enclosed -= ring_areas[i];
    return {std::abs(enclosed), perimeter};
}

/// Loosest tolerance among face `fi`, its edges and its vertices.
double face_loosest_tolerance(const BRep& b, int fi) {
    double loosest = b.m_faces[fi].tolerance;
    for (const BRepRef& wr : b.m_faces[fi].wires) {
        for (const BRepRef& er : b.wire_edges(wr)) {
            const BRepEdge& e = b.m_edges[er.index];
            loosest = std::max({loosest, e.tolerance, b.m_vertices[e.start_vertex].tolerance,
                b.m_vertices[e.end_vertex].tolerance});
        }
    }
    return loosest;
}

/// Tightens chord scale caps on curved edges of thin planar annuli or crescents; a slit thinner
/// than its tolerance has nothing to draw and gets none.
void populate_thin_face_scale_caps(
    const BRep& b,
    double scale,
    double chord,
    EdgeBoundary& boundary
) {
    if (scale <= 0.0 || chord <= 0.0)
        return;
    const double global_tol = scale * chord;
    for (int fi = 0; fi < b.face_count(); ++fi) {
        const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
        if (!is_planar_patch(srf) || !planar_face_has_curved_edge(b, fi))
            continue;
        const std::pair<double, double> coarse = sample_planar_face_area_perimeter(b, fi, 16);
        if (coarse.second <= 0.0 || 2.0 * coarse.first >= 4.0 * global_tol * coarse.second)
            continue;
        const std::pair<double, double> fine = sample_planar_face_area_perimeter(b, fi, 256);
        if (fine.second <= 0.0)
            continue;
        const double thickness = 2.0 * fine.first / fine.second;
        const double loosest = face_loosest_tolerance(b, fi);
        const double target_tol = std::max(0.03 * thickness, loosest);
        if (thickness <= loosest || target_tol >= global_tol)
            continue;
        const double cap = target_tol / chord;
        for (const BRepRef& wr : b.m_faces[fi].wires) {
            for (const BRepRef& er : b.wire_edges(wr)) {
                if (!is_boundary_orientation(er.orientation) || b.m_edges[er.index].degenerated)
                    continue;
                const std::map<int, double>::iterator hit = boundary.scale_cap.find(er.index);
                if (hit == boundary.scale_cap.end())
                    boundary.scale_cap[er.index] = cap;
                else
                    hit->second = std::min(hit->second, cap);
            }
        }
    }
}

/// Tessellates state and quality parameters shared across `face_meshes_q` phases.
struct FaceMeshingState {
    double scale = 0.0;                 // Overall BRep diagonal scale
    double angle = 20.0;                // Angular deflection threshold in degrees
    double chord = 0.005;               // Relative chord deflection factor
    bool has_quality = false;           // True when explicit quality override is active
    double max_angle_deg = 0.0;         // Quality override angular limit
    double chord_factor = 0.0;          // Quality override chord factor
    std::vector<bool> face_strip;       // Per-face periodic strip flag
    std::vector<int> face_ruled;        // Per-face ruled wire shift, or -1
    std::vector<bool> face_direct;      // Per-face direct grid flag
    std::vector<bool> rebuild_grid;     // Per-face grid rebuild flag
    std::vector<bool> cdt;              // Per-face CDT triangulation flag
    std::vector<Mesh> fmesh;            // Output per-face meshes
    EdgeBoundary boundary{};            // Shared edge boundaries and loose seats
    std::map<int, std::vector<Point>> surface_seeds; // Cached UV grid seeds per surface
    std::map<int, std::string> unmeshed; // Reason per face without triangles
};

/// Meshes all strip and ruled faces of `b` into `st`.
void mesh_strip_and_ruled_faces(
    const BRep& b,
    const std::vector<bool>& loose,
    FaceMeshingState& st
) {
    const int nf = b.face_count();
    for (int fi = 0; fi < nf; ++fi) {
        st.face_strip[fi] = !loose[fi] && strip_face(b, fi, st.boundary);
        if (st.face_strip[fi])
            st.fmesh[fi] = strip_mesh(
                b,
                fi,
                st.boundary,
                st.scale,
                st.angle,
                st.chord
            );
    }

    for (int fi = 0; fi < nf; ++fi) {
        if (!st.face_strip[fi] && !loose[fi]) {
            st.face_ruled[fi] = ruled_face(b, fi);
            if (mesh_parametric_metadata::capture_depth && st.face_ruled[fi] >= 0
                && ruled_twists(b.m_surfaces[b.m_faces[fi].surface_index].nurbs(), st.angle))
                st.face_ruled[fi] = -1;
        }
    }
    ruled_boundaries(
        b,
        st.face_ruled,
        st.boundary,
        st.scale,
        st.angle,
        st.chord
    );
    for (int fi = 0; fi < nf; ++fi) {
        if (st.face_ruled[fi] < 0)
            continue;
        st.fmesh[fi] = ruled_mesh(
            b,
            fi,
            st.face_ruled[fi],
            st.boundary
        );
        if (st.fmesh[fi].face.empty())
            st.face_ruled[fi] = -1;
    }
}

/// Meshes all strip, ruled, and direct grid faces of `b` and populates `st.boundary`.
void mesh_structured_faces(const BRep& b, FaceMeshingState& st) {
    const int nf = b.face_count();
    std::vector<bool> loose(nf, false);
    for (int fi = 0; fi < nf; ++fi)
        loose[fi] = !st.boundary.loose.empty() && loose_face(b, fi, st.boundary);
    mesh_strip_and_ruled_faces(b, loose, st);

    for (int fi = 0; fi < nf; ++fi)
        st.face_direct[fi] =
            !loose[fi] && !st.face_strip[fi] && st.face_ruled[fi] < 0 && direct_face(b, fi);

    for (int fi = 0; fi < nf; ++fi) {
        if (!st.face_direct[fi])
            continue;
        const NurbsSurface& srf = b.m_surfaces[b.m_faces[fi].surface_index].nurbs();
        if (st.has_quality)
            st.fmesh[fi] =
                RemeshNurbsSurfaceGrid::from_u_v_q(
                    srf,
                    0,
                    0,
                    st.max_angle_deg,
                    st.chord_factor
                );
        else
            st.fmesh[fi] = srf.mesh();
        snap_grid_corners(b, fi, st.fmesh[fi]);
        st.rebuild_grid[fi] = grid_boundaries(
            b,
            fi,
            st.fmesh[fi],
            st.boundary
        );
    }
    refine_shared_boundaries(
        b, st.face_direct, st.rebuild_grid, st.boundary, st.scale, st.angle, st.chord
    );
}

/// Filters cached UV grid `seeds` to points lying inside the UV bounding box of `outer_loop`.
std::vector<Point> filter_seeds_to_loop_box(
    const std::vector<Point>& seeds,
    const std::vector<Point>& outer_loop
) {
    if (seeds.empty() || outer_loop.empty())
        return {};
    double u_lo = outer_loop[0][0];
    double u_hi = outer_loop[0][0];
    double v_lo = outer_loop[0][1];
    double v_hi = outer_loop[0][1];
    for (const Point& p : outer_loop) {
        u_lo = std::min(u_lo, p[0]);
        u_hi = std::max(u_hi, p[0]);
        v_lo = std::min(v_lo, p[1]);
        v_hi = std::max(v_hi, p[1]);
    }
    std::vector<Point> out;
    for (const Point& s : seeds) {
        if (s[0] >= u_lo && s[0] <= u_hi && s[1] >= v_lo && s[1] <= v_hi)
            out.push_back(s);
    }
    return out;
}

/// Triangulates one CDT face `fi` of `b`, or throws the reason it has no triangles.
void mesh_one_cdt_face(const BRep& b, int fi, FaceMeshingState& st) {
    const int s_idx = b.m_faces[fi].surface_index;
    const NurbsSurface& srf = b.m_surfaces[s_idx].nurbs();
    TrimLoops loops;
    std::vector<std::tuple<int, size_t, size_t, size_t>> uses;
    std::vector<std::array<Point, 3>> caps;
    if (!trim_loops(
        b,
        fi,
        st.boundary,
        st.scale,
        st.angle,
        st.chord,
        loops,
        uses,
        caps
    ))
        throw std::runtime_error("an edge use without a pcurve on it");

    if (st.rebuild_grid[fi]) {
        loops.interior_uv = grid_interior_uv(srf, st.fmesh[fi]);
    } else if (!is_planar_patch(srf)) {
        std::map<int, std::vector<Point>>::iterator hit = st.surface_seeds.find(s_idx);
        if (hit == st.surface_seeds.end()) {
            const Mesh grid = RemeshNurbsSurfaceGrid::from_u_v_q(
                srf,
                0,
                0,
                st.angle,
                st.chord
            );
            hit = st.surface_seeds.emplace(s_idx, grid_interior_uv(srf, grid)).first;
        }
        if (!loops.uv.empty())
            loops.interior_uv = filter_seeds_to_loop_box(hit->second, loops.uv[0]);
    }

    if (loops.interior_uv.empty() && is_planar_patch(srf))
        st.fmesh[fi] = planar_loops_mesh(srf, loops);
    else
        st.fmesh[fi] = stretched_loops_mesh(
            srf,
            loops,
            st.angle,
            st.chord
        );
    if (st.fmesh[fi].face.empty())
        throw std::runtime_error("trim loops that cross or touch themselves");

    tag_edge_uses(st.fmesh[fi], loops, uses);
    add_caps(st.fmesh[fi], loops, caps);
}

/// Meshes all CDT faces of `b` after bulging-chord splitting, each on its own when another fails.
void mesh_cdt_faces(const BRep& b, FaceMeshingState& st) {
    const int nf = b.face_count();
    std::vector<int> added(nf, 0);
    for (bool more = !mesh_parametric_metadata::capture_depth; more;) {
        more = false;
        for (int fi = 0; fi < nf; ++fi) {
            while (st.cdt[fi] && added[fi] < 2048) {
                const int ins = split_bulging_chords(
                    b, fi, st.cdt, st.boundary,
                    st.scale, st.angle, st.chord, added[fi]
                );
                if (ins <= 0)
                    break;
                added[fi] += ins;
                more = true;
            }
        }
    }
    collect_degenerated_cdt_bridges(
        b,
        st.cdt,
        st.boundary,
        st.scale,
        st.angle,
        st.chord
    );
    for (int fi = 0; fi < nf; ++fi) {
        if (!st.cdt[fi])
            continue;
        try {
            mesh_one_cdt_face(b, fi, st);
        } catch (const std::runtime_error& error) {
            st.fmesh[fi] = Mesh();
            st.unmeshed[fi] = error.what();
        }
    }
}

/// Synchronizes parametric creases on `st`, finalizes `st.cdt`, and tags face meshes at the end.
void finalize_face_meshes(const BRep& b, FaceMeshingState& st) {
    const int nf = b.face_count();
    std::vector<bool> paced(nf, false);
    for (int fi = 0; fi < nf; ++fi)
        paced[fi] = st.face_strip[fi] || st.face_ruled[fi] >= 0;
    const std::set<int> synchronized =
        synchronize_parametric_boundaries(
            b,
            paced,
            st.boundary,
            st.scale,
            st.angle,
            st.chord
        );
    for (int face : synchronized) {
        st.face_strip[face] = false;
        st.face_ruled[face] = -1;
        st.face_direct[face] = false;
        st.rebuild_grid[face] = true;
    }
    for (int fi = 0; fi < nf; ++fi) {
        if (st.rebuild_grid[fi])
            st.face_direct[fi] = false;
        st.cdt[fi] = !st.face_strip[fi] && st.face_ruled[fi] < 0 && !st.face_direct[fi];
    }

    mesh_cdt_faces(b, st);
    for (int fi = 0; fi < nf; ++fi) {
        if (st.fmesh[fi].face.empty() && !st.cdt[fi])
            st.unmeshed[fi] = "no triangles on its grid";
    }

    for (int face = 0; face < nf; ++face) {
        int path = 0;
        if (st.face_strip[face])
            path = 1;
        else if (st.face_ruled[face] >= 0)
            path = 2;
        else if (st.face_direct[face])
            path = 3;
        tag_parametric_boundaries(
            b,
            face,
            st.fmesh[face],
            path
        );
    }
    flip_reversed_faces(b, st.fmesh);
    if (!st.unmeshed.empty())
        throw FaceMeshError(st.fmesh, st.unmeshed);
}

/// Lists every face of `reasons` with its reason.
std::string unmeshed_text(const std::map<int, std::string>& reasons) {
    std::string text = "BRep::face_meshes: faces without triangles:";
    for (const std::pair<const int, std::string>& entry : reasons)
        text += fmt::format(" {} ({})", entry.first, entry.second);
    return text;
}

}

FaceMeshError::FaceMeshError(
    std::vector<Mesh> drawn,
    const std::map<int, std::string>& reasons
)
    : std::runtime_error(unmeshed_text(reasons)),
      meshes(std::move(drawn)) {
    for (const std::pair<const int, std::string>& entry : reasons)
        faces.push_back(entry.first);
}

/// Returns the cached welded triangle mesh of all faces, rebuilding when geometry changes.
const Mesh& BRep::mesh() const {
    std::vector<double> key = mesh_key(*this);
    if (key == _mesh_key)
        return _mesh;

    _mesh = weld_face_meshes(*this);
    _mesh.guid() = ::guid();
    _mesh_key = std::move(key);
    return _mesh;
}

/// Returns true when the cached mesh matches the current geometry fingerprint.
bool BRep::has_mesh() const {
    return mesh_key(*this) == _mesh_key;
}

/// Returns one unwelded triangle mesh per face in face table order.
std::vector<Mesh> BRep::face_meshes() const {
    if (mesh_parametric_metadata::capture_depth)
        return face_meshes_q(false, 0.0, 0.0);

    std::vector<double> key = mesh_key(*this);
    if (key == _face_meshes_key)
        return _face_meshes;

    _face_meshes = face_meshes_q(false, 0.0, 0.0);
    _face_meshes_key = std::move(key);
    return _face_meshes;
}

/// Returns per-face meshes with an optional `(max_angle_deg, chord_factor)` quality override.
std::vector<Mesh> BRep::face_meshes_q(
    bool has_quality,
    double max_angle_deg,
    double chord_factor
) const {
    if (!is_nurbs())
        return as_nurbs().face_meshes_q(has_quality, max_angle_deg, chord_factor);

    const int nf = static_cast<int>(m_faces.size());
    FaceMeshingState st;
    st.scale = brep_diagonal(*this);
    st.has_quality = has_quality;
    st.max_angle_deg = max_angle_deg;
    st.chord_factor = chord_factor;
    if (has_quality) {
        st.angle = max_angle_deg;
        st.chord = chord_factor;
    }
    st.face_strip.assign(nf, false);
    st.face_ruled.assign(nf, -1);
    st.face_direct.assign(nf, false);
    st.rebuild_grid.assign(nf, false);
    st.cdt.assign(nf, false);
    st.fmesh.resize(nf);
    if (!mesh_parametric_metadata::capture_depth) {
        st.boundary.reach = st.scale * st.chord;
        loose_ends(*this, st.boundary);
    }
    populate_thin_face_scale_caps(
        *this,
        st.scale,
        st.chord,
        st.boundary
    );

    mesh_structured_faces(*this, st);
    finalize_face_meshes(*this, st);
    return st.fmesh;
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════

/// Evaluates the 3D point of `face_index` at surface parameters `(u, v)`.
Point BRep::point_at(int face_index, double u, double v) const {
    if (face_index < 0 || face_index >= static_cast<int>(m_faces.size()))
        return Point();
    return m_surfaces[m_faces[face_index].surface_index].point_at(u, v);
}

/// Evaluates the outward-oriented surface normal of `face_index` at `(u, v)`.
Vector BRep::normal_at(int face_index, double u, double v) const {
    if (face_index < 0 || face_index >= static_cast<int>(m_faces.size()))
        return Vector();
    const Vector n = m_surfaces[m_faces[face_index].surface_index].normal_at(u, v);
    if (face_orientation(face_index) == BRepOrientation::Reversed)
        return -n;
    return n;
}

// ═══════════════════════════════════════════════════════════════════════════
// Transformation
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Returns true when curve kind `k` uses a length-scaled parameter (`Line` or `Parabola`).
bool is_length_parameterized_curve(Curve::Kind k) {
    return k == Curve::Kind::Line || k == Curve::Kind::Parabola;
}

/// Rescales 2D pcurves and sub-ranges of `e` under a uniform similarity of factor `scale`.
void scale_edge_pcurves_for_similarity(
    BRepEdge& e,
    const std::vector<Surface>& surfaces,
    std::vector<Curve2d>& curves_2d,
    std::vector<double>& stretch,
    double scale
) {
    for (BRepCurveOnSurface& use : e.pcurves) {
        const Surface& srf = surfaces[use.surface_index];
        const Surface::Kind kind = srf.kind();
        const bool sweep_len =
            (kind == Surface::Kind::Revolution || kind == Surface::Kind::Extrusion)
            && is_length_parameterized_curve(srf.profile().kind());
        double su = 1.0;
        if (kind == Surface::Kind::Plane || (kind == Surface::Kind::Extrusion && sweep_len))
            su = scale;
        double sv = 1.0;
        if (kind == Surface::Kind::Plane || kind == Surface::Kind::Cylinder
            || kind == Surface::Kind::Cone || kind == Surface::Kind::Extrusion
            || (kind == Surface::Kind::Revolution && sweep_len))
            sv = scale;
        if (!(scale > 0.0) || (su == 1.0 && sv == 1.0))
            continue;

        for (int k = 0; k < 2; ++k) {
            int index = use.curve_2d_index;
            if (k != 0)
                index = use.curve_2d_index_2;
            if (index < 0)
                continue;

            if (stretch[index] == 0.0) {
                Curve2d& pc = curves_2d[index];
                if (pc.kind() == Curve::Kind::Line)
                    stretch[index] = std::hypot(su * pc.x()[0], sv * pc.x()[1]);
                else if (pc.kind() == Curve::Kind::Parabola && su == sv)
                    stretch[index] = su;
                else
                    stretch[index] = 1.0;
                double sz = 1.0;
                if (su == sv)
                    sz = su;
                pc.transform(Xform::scale_xyz(su, sv, sz));
            }

            std::array<double, 2>* range = &use.range;
            if (k != 0)
                range = &use.range_2;
            *range = {(*range)[0] * stretch[index], (*range)[1] * stretch[index]};
        }
    }
}

}

/// Transforms surfaces, 3D curves, vertices, and scaled tolerances in place by `xform`.
void BRep::transform(const Xform& xform) {
    const double scale = Curve::similarity(xform);
    double lin_scale = scale;
    if (!(scale > 0.0)) {
        lin_scale = std::max({
            xform.transform_vector(Vector(1.0, 0.0, 0.0)).magnitude(),
            xform.transform_vector(Vector(0.0, 1.0, 0.0)).magnitude(),
            xform.transform_vector(Vector(0.0, 0.0, 1.0)).magnitude(),
        });
    }
    if (!(scale > 0.0) && !is_nurbs())
        *this = as_nurbs();

    std::vector<double> stretch(m_curves_2d.size(), 0.0);
    for (BRepEdge& e : m_edges) {
        e.tolerance *= lin_scale;
        if (scale > 0.0 && e.curve_3d_index >= 0
            && is_length_parameterized_curve(m_curves_3d[e.curve_3d_index].kind()))
            e.range = {e.range[0] * scale, e.range[1] * scale};
        scale_edge_pcurves_for_similarity(
            e,
            m_surfaces,
            m_curves_2d,
            stretch,
            scale
        );
    }

    for (BRepFace& f : m_faces)
        f.tolerance *= lin_scale;
    for (Surface& srf : m_surfaces)
        srf.transform(xform);
    for (Curve& crv : m_curves_3d)
        crv.transform(xform);
    for (BRepVertex& v : m_vertices) {
        v.point = xform.transform_point(v.point);
        v.tolerance *= lin_scale;
    }
}

/// Returns a copy transformed by `xform`.
BRep BRep::transformed(const Xform& xform) const {
    BRep b = *this;
    b.transform(xform);
    return b;
}

// ═══════════════════════════════════════════════════════════════════════════
// Cutting
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Computes all non-duplicate vertices of the bounded intersection of halfspaces `planes`.
std::vector<Point> halfspace_vertices(const std::vector<Plane>& planes, double tolerance) {
    std::vector<Point> points;
    for (size_t i = 0; i < planes.size(); ++i) {
        for (size_t j = i + 1; j < planes.size(); ++j) {
            for (size_t k = j + 1; k < planes.size(); ++k) {
                const Vector a = planes[i].z_axis();
                const Vector b = planes[j].z_axis();
                const Vector c = planes[k].z_axis();
                const double determinant = a.dot(b.cross(c));
                if (std::abs(determinant) < 1e-12)
                    continue;

                const Point origin = planes[i].origin();
                const double y = b.dot(planes[j].origin() - origin);
                const double z = c.dot(planes[k].origin() - origin);
                const Point point = origin + (c.cross(a) * y + a.cross(b) * z) / determinant;
                bool inside = true;
                for (const Plane& plane : planes) {
                    if (plane.z_axis().dot(point - plane.origin()) > tolerance) {
                        inside = false;
                        break;
                    }
                }
                for (const Point& previous : points) {
                    if (previous.distance(point) <= tolerance) {
                        inside = false;
                        break;
                    }
                }
                if (inside)
                    points.push_back(point);
            }
        }
    }
    return points;
}

/// Builds counter-clockwise convex boundary polylines on each active plane of `planes`.
std::vector<Polyline> halfspace_polylines(
    const std::vector<Plane>& planes,
    const std::vector<Point>& vertices,
    double tolerance
) {
    std::vector<Polyline> polygons;
    for (const Plane& plane : planes) {
        std::vector<Point> points;
        for (const Point& point : vertices) {
            if (std::abs(plane.z_axis().dot(point - plane.origin())) <= tolerance)
                points.push_back(point);
        }
        if (points.size() < 3)
            continue;

        const Point center = Point::centroid(points);
        std::vector<std::pair<double, size_t>> angles;
        for (size_t i = 0; i < points.size(); ++i) {
            const Vector delta = points[i] - center;
            angles.emplace_back(
                std::atan2(delta.dot(plane.y_axis()), delta.dot(plane.x_axis())),
                i
            );
        }
        std::sort(angles.begin(), angles.end());

        std::vector<Point> ordered;
        for (const std::pair<double, size_t>& angle : angles)
            ordered.push_back(points[angle.second]);
        ordered.push_back(ordered.front());
        polygons.emplace_back(ordered);
    }
    return polygons;
}

/// Validates and collects deduplicated shifted outward planes for `BRep::offset_convex`.
std::vector<Plane> collect_shifted_convex_planes(
    const BRep& b,
    double distance,
    double tolerance
) {
    std::vector<Plane> planes = b.face_planes();
    if (planes.size() != b.m_faces.size())
        throw std::invalid_argument("BRep::offset_convex requires planar faces");

    for (const BRepEdge& edge : b.m_edges) {
        if (edge.degenerated || !b.m_curves_3d[edge.curve_3d_index].nurbs().is_linear(tolerance))
            throw std::invalid_argument("BRep::offset_convex requires straight edges");
    }
    for (const Plane& plane : planes) {
        for (const BRepVertex& vertex : b.m_vertices) {
            if (plane.z_axis().dot(vertex.point - plane.origin()) > tolerance)
                throw std::invalid_argument("BRep::offset_convex requires convex geometry");
        }
    }

    std::vector<Plane> unique;
    for (const Plane& plane : planes) {
        bool duplicate = false;
        for (const Plane& previous : unique) {
            if (plane.z_axis().dot(previous.z_axis()) > 1.0 - 1e-12
                && std::abs(plane.z_axis().dot(plane.origin() - previous.origin())) <= tolerance) {
                duplicate = true;
                break;
            }
        }
        if (!duplicate)
            unique.push_back(plane);
    }
    for (Plane& plane : unique)
        plane = Plane(plane.origin() + plane.z_axis() * distance, plane.x_axis(), plane.y_axis());
    return unique;
}

/// Returns true when `vertices` enclose non-degenerate 3D volume above `tolerance`.
bool has_nondegenerate_3d_span(const std::vector<Point>& vertices, double tolerance) {
    if (vertices.size() < 4)
        return false;
    Vector axis;
    for (const Point& point : vertices) {
        const Vector delta = point - vertices[0];
        if (delta.dot(delta) > axis.dot(axis))
            axis = delta;
    }
    Vector normal;
    for (const Point& point : vertices) {
        const Vector cross = axis.cross(point - vertices[0]);
        if (cross.dot(cross) > normal.dot(normal))
            normal = cross;
    }
    double height = 0.0;
    for (const Point& point : vertices)
        height = std::max(height, std::abs(normal.dot(point - vertices[0])));
    return height > tolerance * normal.magnitude();
}

/// Evaluates the 4 corners of a square of half-extent `reach` at height `z` in `plane`'s frame.
std::array<Point, 4> plane_quad_corners(const Plane& plane, double reach, double z) {
    const Point& o = plane.origin();
    const Vector& xa = plane.x_axis();
    const Vector& ya = plane.y_axis();
    const Vector dz = plane.z_axis() * z;
    return {
        o + xa * (-reach) + ya * (-reach) + dz,
        o + xa * reach + ya * (-reach) + dz,
        o + xa * reach + ya * reach + dz,
        o + xa * (-reach) + ya * reach + dz,
    };
}

/// Builds a bounding box solid on the negative `plane.z_axis()` side enclosing `shape`.
BRep half_space(const BRep& shape, const Plane& plane) {
    double reach = 1.0;
    for (const NurbsSurface& surface : nurbs(shape.m_surfaces)) {
        for (int i = 0; i < surface.cv_count(0); ++i) {
            for (int j = 0; j < surface.cv_count(1); ++j)
                reach = std::max(reach, 2.0 * surface.get_cv(i, j).distance(plane.origin()));
        }
    }

    const std::array<Point, 4> top = plane_quad_corners(plane, reach, 0.0);
    const std::array<Point, 4> low = plane_quad_corners(plane, reach, -reach);
    std::vector<Polyline> faces = {
        Polyline({top[0], top[1], top[2], top[3], top[0]}),
        Polyline({low[0], low[1], low[2], low[3], low[0]}),
    };
    for (size_t i = 0; i < 4; ++i) {
        const size_t next = (i + 1) % 4;
        faces.emplace_back(std::vector<Point>{top[i], top[next], low[next], low[i], top[i]});
    }
    return BRep::from_polylines(faces);
}

}

/// Miter-offsets a convex planar solid by signed `distance`, returning empty on full erosion.
BRep BRep::offset_convex(double distance, double tolerance) const {
    if (!is_nurbs())
        return as_nurbs().offset_convex(distance, tolerance);
    if (!std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument(
            "BRep::offset_convex requires finite distance and positive tolerance"
        );
    if (!is_solid() || solid_count() != 1 || m_solids[0].shells.size() != 1)
        throw std::invalid_argument(
            "BRep::offset_convex requires one closed solid without cavities"
        );
    if (distance == 0.0)
        return *this;

    const std::vector<Plane> planes = collect_shifted_convex_planes(*this, distance, tolerance);
    const std::vector<Point> vertices = halfspace_vertices(planes, tolerance);
    if (!has_nondegenerate_3d_span(vertices, tolerance))
        return BRep();

    const std::vector<Polyline> polygons = halfspace_polylines(planes, vertices, tolerance);
    BRep result;
    PolyFaceBuilder builder{result, {}};
    for (const Polyline& polygon : polygons) {
        const std::vector<Point> points = open_points(polygon);
        Point origin;
        Plane plane;
        polygon.get_fast_plane(origin, plane);
        std::vector<int> cycle;
        for (const Point& point : points)
            cycle.push_back(find_or_add_vertex(result, point, tolerance));
        const NurbsSurface surface =
            planar_patch_through(
                points,
                origin,
                plane.x_axis(),
                plane.y_axis()
            );
        builder.face(surface, cycle);
    }
    close_free_faces(result);
    if (!result.is_solid())
        throw std::runtime_error(
            "BRep::offset_convex could not construct a closed offset within tolerance"
        );

    result.name = name;
    result.is_visible = is_visible;
    result.is_locked = is_locked;
    result.width = width;
    result.surfacecolor = surfacecolor;
    return result;
}

/// Computes the solid boolean union of this BRep and `other`.
BRep BRep::boolean_union(const BRep& other, double tolerance) const {
    return brep_boolean::apply(
        *this,
        other,
        brep_boolean::Operation::Union,
        tolerance
    );
}

/// Computes the solid boolean intersection of this BRep and `other`.
BRep BRep::boolean_intersection(const BRep& other, double tolerance) const {
    return brep_boolean::apply(
        *this,
        other,
        brep_boolean::Operation::Intersection,
        tolerance
    );
}

/// Subtracts solid `other` from this BRep.
BRep BRep::boolean_difference(const BRep& other, double tolerance) const {
    return brep_boolean::apply(
        *this,
        other,
        brep_boolean::Operation::Difference,
        tolerance
    );
}

/// Computes the solid symmetric difference (XOR) of this BRep and `other`.
BRep BRep::boolean_xor(const BRep& other, double tolerance) const {
    return brep_boolean::apply(
        *this,
        other,
        brep_boolean::Operation::Xor,
        tolerance
    );
}

/// Offsets a solid or shell BRep natively by signed `distance`.
BRep BRep::offset(double distance, double tolerance, bool sharp) const {
    if (m_solids.empty()) {
        if (!is_nurbs())
            return as_nurbs().offset(distance, tolerance, sharp);
        return brep_offset::shape(*this, distance, tolerance);
    }

    bool box_like = !sharp && solid_count() == 1
        && m_solids[0].shells.size() == 1 && face_count() == 6;
    if (box_like) {
        for (const BRepFace& f : m_faces) {
            const Surface& s = m_surfaces[f.surface_index];
            if (s.kind() != Surface::Kind::Plane
                && Surface::recognized(s.nurbs(), 1e-10).kind() != Surface::Kind::Plane) {
                box_like = false;
                break;
            }
        }
    }

    if (box_like) {
        try {
            if (is_nurbs())
                return brep_offset::shape(*this, distance, tolerance);
            return brep_offset::shape(as_nurbs(), distance, tolerance);
        } catch (const std::invalid_argument&) {
            throw;
        } catch (const std::exception&) {
        }
    }

    try {
        return brep_near::offset_solid(
            *this,
            distance,
            tolerance,
            sharp
        );
    } catch (const std::invalid_argument&) {
        throw;
    } catch (const std::exception&) {
        if (sharp || box_like || solid_count() != 1 || m_solids[0].shells.size() != 1)
            throw;
        if (is_nurbs())
            return brep_offset::shape(*this, distance, tolerance);
        return brep_offset::shape(as_nurbs(), distance, tolerance);
    }
}

/// Cuts the BRep by `plane`, keeping the half-space pointed to by `plane.z_axis()`.
BRep BRep::cut_by_plane(const Plane& plane) const {
    if (!is_nurbs())
        return as_nurbs().cut_by_plane(plane);

    Mesh rings;
    if (!face_rings(*this, rings)) {
        BRep result = boolean_difference(half_space(*this, plane));
        result.name = name;
        result.width = width;
        result.surfacecolor = surfacecolor;
        return result;
    }

    const Mesh cut = rings.cut_by_plane(plane);
    if (cut == rings)
        return *this;
    if (cut.is_empty())
        return BRep();

    std::vector<Polyline> polylines;
    std::vector<std::vector<Polyline>> holes;
    for (const std::pair<const size_t, std::vector<size_t>>& entry : cut.face) {
        polylines.push_back(ring_polyline(cut, entry.second));
        holes.emplace_back();
        const std::map<size_t, std::vector<std::vector<size_t>>>::const_iterator it =
            cut.face_holes.find(entry.first);
        if (it != cut.face_holes.end()) {
            for (const std::vector<size_t>& hole : it->second)
                holes.back().push_back(ring_polyline(cut, hole));
        }
    }

    BRep result = from_polylines(polylines, holes);
    result.name = name;
    result.width = width;
    result.surfacecolor = surfacecolor;
    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Serializes `Curve` or `Curve2d` `c` as its NURBS JSON when freeform, or analytic `Curve` JSON.
nlohmann::ordered_json dump_brep_curve_json(const Curve& c) {
    if (c.kind() == Curve::Kind::Nurbs)
        return c.nurbs().jsondump();
    return c.jsondump();
}

/// Serializes `Surface` `s` as its NURBS JSON when freeform, or analytic `Surface` JSON.
nlohmann::ordered_json dump_brep_surface_json(const Surface& s) {
    if (s.kind() == Surface::Kind::Nurbs)
        return s.nurbs().jsondump();
    return s.jsondump();
}

}

/// Serializes the BRep to an ordered JSON object.
nlohmann::ordered_json BRep::jsondump() const {
    nlohmann::ordered_json j;
    j["curves_2d"] = nlohmann::ordered_json::array();
    for (const Curve2d& c : m_curves_2d)
        j["curves_2d"].push_back(dump_brep_curve_json(c));
    j["curves_3d"] = nlohmann::ordered_json::array();
    for (const Curve& c : m_curves_3d)
        j["curves_3d"].push_back(dump_brep_curve_json(c));
    j["edges"] = nlohmann::ordered_json::array();
    for (const BRepEdge& e : m_edges)
        j["edges"].push_back(edge_to_json(e));
    j["faces"] = nlohmann::ordered_json::array();
    for (const BRepFace& f : m_faces)
        j["faces"].push_back(face_to_json(f));
    j["guid"] = guid();
    j["is_locked"] = is_locked;
    j["is_visible"] = is_visible;
    j["name"] = name;
    j["shells"] = nlohmann::ordered_json::array();
    for (const BRepShell& s : m_shells)
        j["shells"].push_back({{"faces", refs_to_json(s.faces)}});
    j["solids"] = nlohmann::ordered_json::array();
    for (const BRepSolid& s : m_solids)
        j["solids"].push_back({{"shells", refs_to_json(s.shells)}});
    j["surfacecolor"] = surfacecolor.jsondump();
    j["surfaces"] = nlohmann::ordered_json::array();
    for (const Surface& s : m_surfaces)
        j["surfaces"].push_back(dump_brep_surface_json(s));
    j["type"] = "BRep";
    if (!units.empty())
        j["units"] = units;
    j["vertices"] = nlohmann::ordered_json::array();
    for (const BRepVertex& v : m_vertices)
        j["vertices"].push_back(vertex_to_json(v));
    j["width"] = width;
    j["wires"] = nlohmann::ordered_json::array();
    for (const BRepWire& w : m_wires)
        j["wires"].push_back({{"edges", refs_to_json(w.edges)}});
    return j;
}

namespace {

/// Loads geometry pools (`curves_2d`, `curves_3d`, `surfaces`) from JSON `data` into `b`.
void load_brep_geometry_json(const nlohmann::json& data, BRep& b) {
    if (data.contains("curves_2d")) {
        for (const nlohmann::json& c : data["curves_2d"]) {
            if (c.value("type", "") == "Curve")
                b.m_curves_2d.push_back(Curve2d(Curve::jsonload(c)));
            else
                b.m_curves_2d.push_back(Curve2d(NurbsCurve::jsonload(c)));
        }
    }
    if (data.contains("curves_3d")) {
        for (const nlohmann::json& c : data["curves_3d"]) {
            if (c.value("type", "") == "Curve")
                b.m_curves_3d.push_back(Curve::jsonload(c));
            else
                b.m_curves_3d.push_back(Curve(NurbsCurve::jsonload(c)));
        }
    }
    if (data.contains("surfaces")) {
        for (const nlohmann::json& s : data["surfaces"]) {
            if (s.value("type", "") == "Surface")
                b.m_surfaces.push_back(Surface::jsonload(s));
            else
                b.m_surfaces.push_back(Surface(NurbsSurface::jsonload(s)));
        }
    }
}

}

/// Deserializes a BRep from a JSON object.
BRep BRep::jsonload(const nlohmann::json& data) {
    BRep b;
    if (data.contains("guid"))
        b.guid() = data["guid"];
    if (data.contains("name"))
        b.name = data["name"];
    b.is_visible = data.value("is_visible", true);
    b.is_locked = data.value("is_locked", false);
    if (data.contains("width"))
        b.width = data["width"];
    if (data.contains("surfacecolor"))
        b.surfacecolor = Color::jsonload(data["surfacecolor"]);
    b.units = data.value("units", "");
    load_brep_geometry_json(data, b);

    if (data.contains("vertices")) {
        for (const nlohmann::json& v : data["vertices"])
            b.m_vertices.push_back(vertex_from_json(v));
    }
    if (data.contains("edges")) {
        for (const nlohmann::json& e : data["edges"])
            b.m_edges.push_back(edge_from_json(e));
    }
    if (data.contains("wires")) {
        for (const nlohmann::json& w : data["wires"])
            b.m_wires.push_back({refs_from_json(w.at("edges"))});
    }
    if (data.contains("faces")) {
        for (const nlohmann::json& f : data["faces"])
            b.m_faces.push_back(face_from_json(f));
    }
    if (data.contains("shells")) {
        for (const nlohmann::json& s : data["shells"])
            b.m_shells.push_back({refs_from_json(s.at("faces"))});
    }
    if (data.contains("solids")) {
        for (const nlohmann::json& s : data["solids"])
            b.m_solids.push_back({refs_from_json(s.at("shells"))});
    }
    return b;
}

/// Serializes the BRep to a JSON string.
std::string BRep::file_json_dumps() const {
    return jsondump().dump();
}

/// Deserializes a BRep from a JSON string.
BRep BRep::file_json_loads(const std::string& json_string) {
    return jsonload(nlohmann::ordered_json::parse(json_string));
}

/// Writes the BRep to `filename` as formatted JSON.
void BRep::file_json_dump(const std::string& filename) const {
    std::ofstream file(filename);
    file << jsondump().dump(4);
}

/// Reads a BRep from JSON file `filename`.
BRep BRep::file_json_load(const std::string& filename) {
    std::ifstream file(filename);
    nlohmann::json data;
    file >> data;
    return jsonload(data);
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Populates the `BRepExact` sub-message of `proto` from analytic/ranged pools of `b`.
void populate_exact_proto(const BRep& b, laika_proto::BRep& proto) {
    laika_proto::BRepExact* exact = proto.mutable_exact();
    for (const Curve2d& c : b.m_curves_2d)
        *exact->add_curves_2d() = c.to_proto();
    for (const Curve& c : b.m_curves_3d)
        *exact->add_curves_3d() = c.to_proto();
    for (const Surface& s : b.m_surfaces)
        *exact->add_surfaces() = s.to_proto();
    for (const BRepEdge& e : b.m_edges)
        edge_to_proto(e, exact->add_edges(), false);
}

/// Loads geometry pools into `b` from either `proto.exact()` or NURBS pools of `proto`.
void load_proto_geometry_pools(const laika_proto::BRep& proto, bool exact, BRep& b) {
    if (exact) {
        for (const laika_proto::BRepCurve& c : proto.exact().curves_2d())
            b.m_curves_2d.push_back(Curve2d(Curve::from_proto(c)));
        for (const laika_proto::BRepCurve& c : proto.exact().curves_3d())
            b.m_curves_3d.push_back(Curve::from_proto(c));
        for (const laika_proto::BRepSurface& s : proto.exact().surfaces())
            b.m_surfaces.push_back(Surface::from_proto(s));
        return;
    }
    for (const laika_proto::NurbsCurve& c : proto.curves_2d())
        b.m_curves_2d.push_back(NurbsCurve::from_proto(c));
    for (const laika_proto::NurbsCurve& c : proto.curves_3d())
        b.m_curves_3d.push_back(NurbsCurve::from_proto(c));
    for (const laika_proto::NurbsSurface& s : proto.surfaces())
        b.m_surfaces.push_back(NurbsSurface::from_proto(s));
}

}

/// Converts the BRep to its protobuf message representation.
laika_proto::BRep BRep::to_proto() const {
    const BRep plain = as_nurbs();
    laika_proto::BRep proto;
    if (has_guid())
        proto.set_guid(guid());
    proto.set_name(name);
    if (!is_visible)
        proto.set_is_visible(false);
    if (is_locked)
        proto.set_is_locked(true);
    proto.set_width(width);
    proto.set_units(units);

    for (const NurbsCurve& c : nurbs(plain.m_curves_2d))
        *proto.add_curves_2d() = c.to_proto();
    for (const NurbsCurve& c : nurbs(plain.m_curves_3d))
        *proto.add_curves_3d() = c.to_proto();
    for (const NurbsSurface& s : nurbs(plain.m_surfaces))
        *proto.add_surfaces() = s.to_proto();

    for (const BRepVertex& v : m_vertices) {
        laika_proto::BRepVertex* p = proto.add_vertices();
        p->mutable_point()->set_x(v.point[0]);
        p->mutable_point()->set_y(v.point[1]);
        p->mutable_point()->set_z(v.point[2]);
        p->set_tolerance(v.tolerance);
        p->set_guid(v.guid);
        p->set_attributes_json(v.attributes_json);
    }
    for (const BRepEdge& e : plain.m_edges)
        edge_to_proto(e, proto.add_edges(), true);
    for (const BRepWire& w : m_wires)
        refs_to_proto(w.edges, proto.add_wires()->mutable_edges());
    for (const BRepFace& f : m_faces)
        face_to_proto(f, proto.add_faces());
    for (const BRepShell& s : m_shells)
        refs_to_proto(s.faces, proto.add_shells()->mutable_faces());
    for (const BRepSolid& s : m_solids)
        refs_to_proto(s.shells, proto.add_solids()->mutable_shells());

    *proto.mutable_surfacecolor() = surfacecolor.to_proto();
    if (!is_nurbs())
        populate_exact_proto(*this, proto);
    return proto;
}

/// Constructs a BRep from its protobuf message representation.
BRep BRep::from_proto(const laika_proto::BRep& proto) {
    BRep b;
    if (!proto.guid().empty())
        b.guid() = proto.guid();
    b.name = proto.name();
    b.is_visible = !proto.has_is_visible() || proto.is_visible();
    b.is_locked = proto.is_locked();
    b.width = proto.width();
    b.units = proto.units();

    const bool exact = proto.has_exact() && proto.exact().edges_size() == proto.edges_size();
    load_proto_geometry_pools(proto, exact, b);

    for (const laika_proto::BRepVertex& v : proto.vertices()) {
        b.m_vertices.push_back({
            Point(v.point().x(), v.point().y(), v.point().z()),
            v.tolerance(),
            v.guid(),
            v.attributes_json(),
        });
    }
    for (int i = 0; i < proto.edges_size(); ++i) {
        if (exact)
            b.m_edges.push_back(edge_from_proto(proto.exact().edges(i), proto.edges(i)));
        else
            b.m_edges.push_back(edge_from_proto(proto.edges(i), proto.edges(i)));
    }
    for (const laika_proto::BRepWire& w : proto.wires())
        b.m_wires.push_back({refs_from_proto(w.edges())});
    for (const laika_proto::BRepFace& f : proto.faces())
        b.m_faces.push_back(face_from_proto(f));
    for (const laika_proto::BRepShell& s : proto.shells())
        b.m_shells.push_back({refs_from_proto(s.faces())});
    for (const laika_proto::BRepSolid& s : proto.solids())
        b.m_solids.push_back({refs_from_proto(s.shells())});

    b.surfacecolor = Color::from_proto(proto.surfacecolor());
    return b;
}

/// Serializes the BRep to binary protobuf bytes.
std::string BRep::pb_dumps() const {
    return to_proto().SerializeAsString();
}

/// Deserializes a BRep from binary protobuf bytes.
BRep BRep::pb_loads(const std::string& data) {
    laika_proto::BRep proto;
    if (!proto.ParseFromString(data))
        throw std::runtime_error("Failed to parse BRep protobuf data");
    return from_proto(proto);
}

/// Writes binary protobuf bytes of the BRep to `filename`.
void BRep::pb_dump(const std::string& filename) const {
    const std::string data = pb_dumps();
    std::ofstream file(filename, std::ios::binary);
    file.write(data.data(), static_cast<std::streamsize>(data.size()));
}

/// Reads a BRep from binary protobuf file `filename`.
BRep BRep::pb_load(const std::string& filename) {
    std::ifstream file(filename, std::ios::binary);
    const std::string data(
        (std::istreambuf_iterator<char>(file)),
        std::istreambuf_iterator<char>()
    );
    return pb_loads(data);
}

// ═══════════════════════════════════════════════════════════════════════════
// String
// ═══════════════════════════════════════════════════════════════════════════

/// Returns a compact single-line summary string.
std::string BRep::str() const {
    return fmt::format(
        "BRep(name={}, faces={}, edges={}, vertices={})",
        name,
        face_count(),
        edge_count(),
        vertex_count()
    );
}

/// Returns a multi-line summary string including solid validity.
std::string BRep::repr() const {
    std::string solid_str = "false";
    if (is_solid())
        solid_str = "true";
    return fmt::format(
        "BRep(\n  name={},\n  faces={},\n  edges={},\n  vertices={},\n  solid={}\n)",
        name,
        face_count(),
        edge_count(),
        vertex_count(),
        solid_str
    );
}

/// Streams `brep.str()` to `os`.
std::ostream& operator<<(std::ostream& os, const BRep& brep) {
    os << brep.str();
    return os;
}

}
