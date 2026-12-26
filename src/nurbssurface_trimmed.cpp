#include "nurbssurface_trimmed.h"
#include "exact_orientation.h"
#include "mesh_parametric_metadata.h"
#include "closest.h"
#include "fmt/core.h"
#include "nurbssurface_trimmed.pb.h"
#include "primitives.h"
#include "remesh_nurbssurface_grid.h"
#include <array>
#include <fstream>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <unordered_map>

namespace laika_cpp {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Helpers
// ═══════════════════════════════════════════════════════════════════════════
/// Normal on the side of a C0 knot line that belongs to the triangle around center.
Vector crease_side_normal(
    const NurbsSurface& surface,
    const std::array<std::vector<double>, 2>& knots,
    const std::array<double, 2>& center,
    std::array<double, 2> uv
) {

    for (int dir = 0; dir < 2; ++dir)
        if (std::find(knots[dir].begin(), knots[dir].end(), uv[dir]) != knots[dir].end())
            uv[dir] = std::nextafter(uv[dir], center[dir]);

    return surface.normal_at(uv[0], uv[1]);
}

/// The edges of the trim loops by rows of v, so a point asks only the edges beside it.
struct LoopRows {

    /// An edge of a loop.
    struct Edge {
        double u0; // Start u.
        double v0; // Start v.
        double u1; // End u.
        double v1; // End v.
        int loop; // Loop it belongs to.
    };

    std::array<double, 4> bounds; // UV box of the outer loop.
    size_t loop_count; // Number of loops.
    double low = std::numeric_limits<double>::infinity(); // Least v of any edge.
    double high = -std::numeric_limits<double>::infinity(); // Largest v of any edge.
    std::vector<std::vector<Edge>> rows; // Edges reaching into each row.

    /// Sort the edges of the loops into rows, given the UV box of the outer loop.
    LoopRows(
        const std::vector<std::vector<Point>>& loops_uv,
        const std::array<double, 4>& outer_bounds
    );

    /// Row of a v, monotone in v.
    size_t row(double v) const {

        const double last = static_cast<double>(rows.size() - 1);
        const double share = (v - low) / (high - low);

        if (!(share > 0.0))
            return 0;

        return static_cast<size_t>(std::min(share * last, last));
    }

    /// True when (u, v) lies inside the outer loop and outside every inner one.
    bool inside(double u, double v) const;
};

LoopRows::LoopRows(
    const std::vector<std::vector<Point>>& loops_uv,
    const std::array<double, 4>& outer_bounds
)
    : bounds(outer_bounds),
    loop_count(loops_uv.size()) {

    double count = 0.0;
    double climb = 0.0;

    for (const std::vector<Point>& loop : loops_uv)
        for (size_t i = 0; i < loop.size(); ++i) {
            low = std::min(low, loop[i][1]);
            high = std::max(high, loop[i][1]);
            climb += std::abs(loop[(i + 1) % loop.size()][1] - loop[i][1]);
            count += 1.0;
        }

    if (climb > 0.0)
        rows.resize(static_cast<size_t>(std::min(0.5 * count, 4.0 * count * (high - low) / climb)));

    rows.resize(std::max<size_t>(1, rows.size()));

    for (size_t li = 0; li < loops_uv.size(); ++li)
        for (size_t i = 0; i < loops_uv[li].size(); ++i) {
            const Point& a = loops_uv[li][i];
            const Point& b = loops_uv[li][(i + 1) % loops_uv[li].size()];

            if (a[1] == b[1])
                continue;

            const Edge edge{a[0], a[1], b[0], b[1], static_cast<int>(li)};
            const size_t last = row(std::max(a[1], b[1]));

            for (size_t k = row(std::min(a[1], b[1])); k <= last; ++k)
                rows[k].push_back(edge);
        }
}

bool LoopRows::inside(double u, double v) const {

    if (u < bounds[0] || v < bounds[1] || u > bounds[2] || v > bounds[3])
        return false;

    std::vector<int> winding(loop_count, 0);

    for (const Edge& edge : rows[row(v)]) {
        if ((edge.v0 <= v) == (edge.v1 <= v))
            continue;

        const double cross = exact_orientation::orient2d(
            edge.u0,
            edge.v0,
            edge.u1,
            edge.v1,
            u,
            v
        );

        if (edge.v0 <= v && cross > 0.0)
            ++winding[edge.loop];

        if (edge.v0 > v && cross < 0.0)
            --winding[edge.loop];
    }

    if (winding[0] == 0)
        return false;

    for (size_t li = 1; li < loop_count; ++li)
        if (winding[li] != 0)
            return false;

    return true;
}

/// Surface point at (u, v) as a plain array.
std::array<double, 3> eval3(const NurbsSurface& srf, double u, double v) {

    const Point p = srf.point_at(u, v);

    return {p[0], p[1], p[2]};
}

/// Signed distance of the surface point at (u, v) to the plane (q, n).
double plane_field(
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    double u,
    double v
) {

    const std::array<double, 3> p = eval3(srf, u, v);

    return (p[0] - q[0]) * n[0] + (p[1] - q[1]) * n[1] + (p[2] - q[2]) * n[2];
}

/// Newton steps of (u, v) onto the plane (q, n) along the field gradient.
void refine_crossing(
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    double& u,
    double& v
) {

    for (int it = 0; it < 12; ++it) {
        const double fv = plane_field(
            srf,
            q,
            n,
            u,
            v
        );

        if (std::abs(fv) < 1e-9)
            break;

        const double h = 1e-4;
        std::array<double, 3> a = eval3(srf, u + h, v);
        std::array<double, 3> b = eval3(srf, u - h, v);
        std::array<double, 3> c = eval3(srf, u, v + h);
        std::array<double, 3> d = eval3(srf, u, v - h);
        const double gu = ((a[0] - b[0]) * n[0] + (a[1] - b[1]) * n[1] + (a[2] - b[2]) * n[2]) /
            (2 * h);
        const double gv = ((c[0] - d[0]) * n[0] + (c[1] - d[1]) * n[1] + (c[2] - d[2]) * n[2]) /
            (2 * h);
        const double g2 = gu * gu + gv * gv;

        if (g2 < 1e-20)
            break;

        u -= fv * gu / g2;
        v -= fv * gv / g2;
    }
}

/// UV point at t along dir on the line w of the other direction.
std::array<double, 2> on_line(int dir, double t, double w) {

    if (dir == 0)
        return {t, w};

    return {w, t};
}

/// Degrees the normal turns along dir over [t0, t1] on the line smid, summed over four steps.
double span_turn(
    const NurbsSurface& srf,
    int dir,
    double t0,
    double t1,
    double smid
) {

    double ma = 0.0;
    Vector pn(0.0, 0.0, 0.0);

    for (int k = 0; k <= 4; ++k) {
        const double t = t0 + k * (t1 - t0) / 4.0;
        const std::array<double, 2> uv = on_line(dir, t, smid);
        const Vector nm = srf.normal_at(uv[0], uv[1]);

        if (k > 0) {
            const double d = std::max(-1.0, std::min(1.0, pn.dot(nm)));
            ma += std::acos(d) * 180.0 / std::numbers::pi;
        }

        pn = nm;
    }

    return ma;
}

/// Largest distance of the quarter points along dir over [t0, t1] from their chord.
double span_deviation(
    const NurbsSurface& srf,
    int dir,
    double t0,
    double t1,
    double smid
) {

    const std::array<double, 2> uv0 = on_line(dir, t0, smid);
    const std::array<double, 3> p0 = eval3(srf, uv0[0], uv0[1]);
    const std::array<double, 2> uv1 = on_line(dir, t1, smid);
    const std::array<double, 3> p1 = eval3(srf, uv1[0], uv1[1]);
    double dev = 0.0;

    for (int k = 1; k <= 3; ++k) {
        const double fr = k / 4.0;
        const double tm = t0 + fr * (t1 - t0);
        const std::array<double, 2> uv = on_line(dir, tm, smid);
        const std::array<double, 3> pm = eval3(srf, uv[0], uv[1]);
        const double lx = p0[0] + fr * (p1[0] - p0[0]);
        const double ly = p0[1] + fr * (p1[1] - p0[1]);
        const double lz = p0[2] + fr * (p1[2] - p0[2]);
        const double dd = std::sqrt(
            (pm[0] - lx) * (pm[0] - lx) + (pm[1] - ly) * (pm[1] - ly) + (pm[2] - lz) * (pm[2] - lz)
        );

        if (dd > dev)
            dev = dd;
    }

    return dev;
}

/// Steps per span along dir that keep the normal's turn and the chord's deviation small.
std::vector<int> span_subdivisions(
    const NurbsSurface& srf,
    int dir,
    const std::vector<double>& sp,
    const std::vector<double>& osp,
    int deg,
    double max_angle_deg,
    double chord_tol
) {

    const int n = (int)sp.size() - 1;
    int least;

    if (deg > 1)
        least = 2;
    else
        least = 1;

    std::vector<int> subs(n, least);
    const double smid = (osp.front() + osp.back()) * 0.5;

    for (int i = 0; i < n; ++i) {
        const double t0 = sp[i];
        const double t1 = sp[i + 1];

        if (deg > 1) {
            const double ma = span_turn(
                srf,
                dir,
                t0,
                t1,
                smid
            );
            subs[i] = std::max(
                subs[i],
                std::max(1, std::min((int)std::ceil(ma / max_angle_deg), 64))
            );
        }

        const double dev = span_deviation(
            srf,
            dir,
            t0,
            t1,
            smid
        );

        if (dev > chord_tol)
            subs[i] = std::max(subs[i], std::min((int)std::ceil(std::sqrt(dev / chord_tol)), 64));
    }

    return subs;
}

/// Grid parameters: each span of sp cut into subs[i] equal steps, ending on the last knot.
std::vector<double> span_parameters(const std::vector<double>& sp, const std::vector<int>& subs) {

    std::vector<double> out;

    for (int i = 0; i + 1 < (int)sp.size(); ++i)
        for (int s = 0; s < subs[i]; ++s)
            out.push_back(sp[i] + s * (sp[i + 1] - sp[i]) / subs[i]);

    out.push_back(sp.back());

    return out;
}

/// Span-adaptive grid parameters in u and v; false when the surface has no span in a direction.
bool span_grid(
    const NurbsSurface& srf,
    double max_angle_deg,
    double chord_tol,
    std::vector<double>& us,
    std::vector<double>& vs
) {

    const std::vector<double> usp = srf.get_span_vector(0);
    const std::vector<double> vsp = srf.get_span_vector(1);

    if (usp.size() < 2 || vsp.size() < 2)
        return false;

    us = span_parameters(
        usp,
        span_subdivisions(
            srf,
            0,
            usp,
            vsp,
            srf.degree(0),
            max_angle_deg,
            chord_tol
        )
    );
    vs = span_parameters(
        vsp,
        span_subdivisions(
            srf,
            1,
            vsp,
            usp,
            srf.degree(1),
            max_angle_deg,
            chord_tol
        )
    );

    return us.size() >= 2 && vs.size() >= 2;
}

/// Unit normal as a plain array, or none when degenerate.
bool unit3(const Vector& n, std::array<double, 3>& out) {

    const double nl = std::sqrt(n.magnitude_squared());

    if (nl < 1e-12)
        return false;

    out = {n[0] / nl, n[1] / nl, n[2] / nl};

    return true;
}

/// Parameters of the 2D segment crossing p1p2 x p3p4, or false when parallel or outside.
bool segment_intersection(
    const std::array<double, 2>& p1,
    const std::array<double, 2>& p2,
    const std::array<double, 2>& p3,
    const std::array<double, 2>& p4,
    double& s_out,
    double& t_out
) {

    const double d1u = p2[0] - p1[0];
    const double d1v = p2[1] - p1[1];
    const double d2u = p4[0] - p3[0];
    const double d2v = p4[1] - p3[1];
    const double den = d1u * d2v - d1v * d2u;

    if (std::abs(den) < 1e-20)
        return false;

    const double s = ((p3[0] - p1[0]) * d2v - (p3[1] - p1[1]) * d2u) / den;
    const double t = ((p3[0] - p1[0]) * d1v - (p3[1] - p1[1]) * d1u) / den;

    if (s < -1e-12 || s > 1.0 + 1e-12 || t < -1e-12 || t > 1.0 + 1e-12)
        return false;

    s_out = s;
    t_out = t;

    return true;
}

/// Newton refinement of a UV curve-curve crossing (ta, tb), clamped to the domains.
void newton_curve_curve(
    const NurbsCurve& ca,
    double& ta,
    const NurbsCurve& cb,
    double& tb,
    double tol
) {

    for (int it = 0; it < 8; ++it) {
        const std::vector<Vector> da = ca.evaluate(ta, 1);
        const std::vector<Vector> db = cb.evaluate(tb, 1);
        const double fu = da[0][0] - db[0][0];
        const double fv = da[0][1] - db[0][1];

        if (std::hypot(fu, fv) < tol)
            break;

        const double j00 = da[1][0];
        const double j01 = -db[1][0];
        const double j10 = da[1][1];
        const double j11 = -db[1][1];
        const double den = j00 * j11 - j01 * j10;

        if (std::abs(den) < 1e-20)
            break;

        ta -= (fu * j11 - j01 * fv) / den;
        tb -= (j00 * fv - fu * j10) / den;
        const std::pair<double, double> adom = ca.domain();
        const std::pair<double, double> bdom = cb.domain();
        ta = std::min(std::max(ta, adom.first), adom.second);
        tb = std::min(std::max(tb, bdom.first), bdom.second);
    }
}

/// Signed area of a closed UV loop sampled at 64 parameters.
double loop_signed_area(const NurbsCurve& loop) {

    const int n = 64;
    const std::pair<double, double> ldom = loop.domain();
    const double l0 = ldom.first;
    const double l1 = ldom.second;
    double s = 0.0;
    Point prev = loop.point_at(l0);

    for (int i = 1; i <= n; ++i) {
        Point p = loop.point_at(l0 + (l1 - l0) * i / n);
        s += prev[0] * p[1] - p[0] * prev[1];
        prev = p;
    }

    return s * 0.5;
}

/// Plane coordinates of pt in the affine frame (p00, u_axis, v_axis).
Point project_to_uv(
    const Point& pt,
    const Point& p00,
    const Vector& u_axis,
    const Vector& v_axis,
    double u_len2,
    double v_len2
) {

    const Vector d = pt - p00;

    return Point(d.dot(u_axis) / u_len2, d.dot(v_axis) / v_len2, 0.0);
}

// ═══════════════════════════════════════════════════════════════════════════
// VertexWelder
// ═══════════════════════════════════════════════════════════════════════════
/// Adds 3D points to a mesh, returning the existing vertex when one lies within tol.
class VertexWelder {
private:
    Mesh& mesh_; // Mesh receiving the vertices.
    double tol_; // Weld tolerance.
    double cell_; // Hash cell size.
    std::map<std::tuple<long long, long long, long long>, std::vector<std::pair<Point, size_t>>>
        cells_; // Vertices per cell.

public:

    /// Construct over a mesh with a weld tolerance and a hash cell size.
    VertexWelder(Mesh& mesh, double tol, double cell) : mesh_(mesh), tol_(tol), cell_(cell) {
    }

    /// Weld a 3D point, returning the existing vertex within tol or a new one.
    size_t weld(const Point& p) {

        const long long ci = (long long)std::floor(p[0] / cell_);
        const long long cj = (long long)std::floor(p[1] / cell_);
        const long long ck = (long long)std::floor(p[2] / cell_);

        for (long long di = -1; di <= 1; ++di)
            for (long long dj = -1; dj <= 1; ++dj)
                for (long long dk = -1; dk <= 1; ++dk) {
                    const auto it = cells_.find(std::make_tuple(ci + di, cj + dj, ck + dk));

                    if (it == cells_.end())
                        continue;

                    for (const std::pair<Point, size_t>& entry : it->second)
                        if ((entry.first - p).magnitude_squared() <= tol_ * tol_)
                            return entry.second;
                }

        const size_t vk = mesh_.add_vertex(p);
        cells_[std::make_tuple(ci, cj, ck)].push_back({p, vk});

        return vk;
    }

    /// Existing welded vertex within cell_ of p, or SIZE_MAX when none exists.
    size_t find_existing(const Point& p) const {

        const long long ci = static_cast<long long>(std::floor(p[0] / cell_));
        const long long cj = static_cast<long long>(std::floor(p[1] / cell_));
        const long long ck = static_cast<long long>(std::floor(p[2] / cell_));
        size_t best = SIZE_MAX;
        double best_d2 = cell_ * cell_;

        for (long long di = -1; di <= 1; ++di)
            for (long long dj = -1; dj <= 1; ++dj)
                for (long long dk = -1; dk <= 1; ++dk) {
                    const std::map<
                        std::tuple<long long, long long, long long>,
                        std::vector<std::pair<Point, size_t>>>::const_iterator it =
                        cells_.find(std::make_tuple(ci + di, cj + dj, ck + dk));

                    if (it == cells_.end())
                        continue;

                    for (const std::pair<Point, size_t>& entry : it->second) {
                        const double d2 = (entry.first - p).magnitude_squared();

                        if (d2 <= best_d2) {
                            best_d2 = d2;
                            best = entry.second;
                        }
                    }
                }

        return best;
    }

    /// Weld the surface point at (u, v); a new vertex gets the surface normal.
    size_t weld_surface(const NurbsSurface& srf, double u, double v) {

        const size_t before = mesh_.number_of_vertices();
        const size_t vk = weld(srf.point_at(u, v));

        if (mesh_.number_of_vertices() > before) {
            const Vector nm = srf.normal_at(u, v);
            mesh_.vertex[vk].set_normal(nm[0], nm[1], nm[2]);
        }

        return vk;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Plane clipping
// ═══════════════════════════════════════════════════════════════════════════
/// Welded polygon of the part of a grid cell where the field is <= 0, its edge crossings refined.
std::vector<size_t> clip_cell(
    VertexWelder& welder,
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    const std::array<double, 4>& cu,
    const std::array<double, 4>& cv,
    const std::array<double, 4>& fc
) {

    const bool in[4] = {fc[0] <= 0, fc[1] <= 0, fc[2] <= 0, fc[3] <= 0};
    std::vector<size_t> poly;

    for (int k = 0; k < 4; ++k) {
        const int kn = (k + 1) % 4;

        if (in[k])
            poly.push_back(welder.weld_surface(srf, cu[k], cv[k]));

        if (in[k] != in[kn]) {
            double t;

            if (std::abs(fc[k] - fc[kn]) > 1e-30)
                t = fc[k] / (fc[k] - fc[kn]);
            else
                t = 0.5;

            double u = cu[k] + (cu[kn] - cu[k]) * t;
            double v = cv[k] + (cv[kn] - cv[k]) * t;
            refine_crossing(
                srf,
                q,
                n,
                u,
                v
            );
            poly.push_back(welder.weld_surface(srf, u, v));
        }
    }

    return poly;
}

/// Fan a welded polygon into the mesh, skipping triangles with a repeated vertex.
void add_fan(Mesh& mesh, const std::vector<size_t>& poly) {

    for (size_t t = 1; t + 1 < poly.size(); ++t) {
        const size_t a = poly[0];
        const size_t b = poly[t];
        const size_t c = poly[t + 1];

        if (a == b || b == c || c == a)
            continue;

        mesh.add_face({a, b, c});
    }
}

/// Two UV triangles per cell of the grid us x vs.
std::vector<std::array<std::array<double, 2>, 3>> grid_triangles(
    const std::vector<double>& us,
    const std::vector<double>& vs
) {

    std::vector<std::array<std::array<double, 2>, 3>> tris;
    tris.reserve((us.size() - 1) * (vs.size() - 1) * 2);

    for (size_t i = 0; i + 1 < us.size(); ++i) {
        for (size_t j = 0; j + 1 < vs.size(); ++j) {
            const std::array<double, 2> a = {us[i], vs[j]};
            const std::array<double, 2> b = {us[i + 1], vs[j]};
            const std::array<double, 2> c = {us[i + 1], vs[j + 1]};
            const std::array<double, 2> d = {us[i], vs[j + 1]};
            tris.push_back({a, b, c});
            tris.push_back({a, c, d});
        }
    }

    return tris;
}

/// Plane field at every point of a parameter grid.
std::vector<std::vector<double>> plane_fields(
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    const std::vector<double>& us,
    const std::vector<double>& vs
) {

    std::vector<std::vector<double>> field(us.size(), std::vector<double>(vs.size()));

    for (size_t i = 0; i < us.size(); ++i)
        for (size_t j = 0; j < vs.size(); ++j)
            field[i][j] = plane_field(
                srf,
                q,
                n,
                us[i],
                vs[j]
            );

    return field;
}

/// Add the part of every cell of a parameter grid behind a plane to the mesh.
void add_clipped_cells(
    Mesh& result,
    VertexWelder& welder,
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    const std::vector<double>& us,
    const std::vector<double>& vs
) {

    const std::vector<std::vector<double>> field = plane_fields(
        srf,
        q,
        n,
        us,
        vs
    );

    for (size_t i = 0; i + 1 < us.size(); ++i) {
        for (size_t j = 0; j + 1 < vs.size(); ++j) {
            const std::array<double, 4> cu = {us[i], us[i + 1], us[i + 1], us[i]};
            const std::array<double, 4> cv = {vs[j], vs[j], vs[j + 1], vs[j + 1]};
            const std::array<double, 4> fc =
                {field[i][j], field[i + 1][j], field[i + 1][j + 1], field[i][j + 1]};
            add_fan(
                result,
                clip_cell(
                    welder,
                    srf,
                    q,
                    n,
                    cu,
                    cv,
                    fc
                )
            );
        }
    }
}

/// Corners of a UV triangle clipped to the half (S-q).n <= 1e-9.
std::vector<std::array<double, 2>> clip_triangle(
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    const std::array<std::array<double, 2>, 3>& tri
) {

    const double eps = 1e-9;
    std::vector<std::array<double, 2>> poly;

    for (int e = 0; e < 3; ++e) {
        const std::array<double, 2>& p = tri[e];
        const std::array<double, 2>& r = tri[(e + 1) % 3];
        const double fp = plane_field(
            srf,
            q,
            n,
            p[0],
            p[1]
        );
        const double fr = plane_field(
            srf,
            q,
            n,
            r[0],
            r[1]
        );

        if (fp <= eps)
            poly.push_back(p);

        if ((fp <= eps) == (fr <= eps))
            continue;

        double t = 0.5;

        if (std::abs(fp - fr) > 1e-30)
            t = fp / (fp - fr);

        double cu = p[0] + (r[0] - p[0]) * t;
        double cv = p[1] + (r[1] - p[1]) * t;
        refine_crossing(
            srf,
            q,
            n,
            cu,
            cv
        );
        poly.push_back({cu, cv});
    }

    return poly;
}

/// UV triangles clipped to the half (S-q).n <= 1e-9, each kept part fanned from its first corner.
std::vector<std::array<std::array<double, 2>, 3>> clip_triangles(
    const NurbsSurface& srf,
    const std::array<double, 3>& q,
    const std::array<double, 3>& n,
    const std::vector<std::array<std::array<double, 2>, 3>>& tris
) {

    std::vector<std::array<std::array<double, 2>, 3>> next;

    for (const std::array<std::array<double, 2>, 3>& tri : tris) {
        const std::vector<std::array<double, 2>> poly = clip_triangle(
            srf,
            q,
            n,
            tri
        );

        for (size_t w = 1; w + 1 < poly.size(); ++w)
            next.push_back({poly[0], poly[w], poly[w + 1]});
    }

    return next;
}

/// Mesh of UV triangles lifted onto the surface and welded, degenerate faces skipped.
Mesh weld_triangles(
    const NurbsSurface& srf,
    const std::vector<std::array<std::array<double, 2>, 3>>& tris,
    double weld_tol
) {

    Mesh result;
    VertexWelder welder(result, weld_tol, weld_tol);

    for (const std::array<std::array<double, 2>, 3>& t : tris) {
        const size_t a = welder.weld_surface(srf, t[0][0], t[0][1]);
        const size_t b = welder.weld_surface(srf, t[1][0], t[1][1]);
        const size_t c = welder.weld_surface(srf, t[2][0], t[2][1]);

        if (a == b || b == c || c == a)
            continue;

        result.add_face({a, b, c});
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// UVGraph
// ═══════════════════════════════════════════════════════════════════════════
/// Snapped UV vertices of the split graph: points within snap of each other share one id.
class UVVertexPool {
private:
    double snap_; // Snap distance.
    std::map<std::pair<long long, long long>, std::vector<int>> cells_; // Ids per cell.

public:
    std::vector<std::array<double, 2>> verts; // UV position per id.

    /// Construct with the snap distance.
    explicit UVVertexPool(double snap) : snap_(snap) {
    }

    /// Id of the vertex within snap of p, a new one when none.
    int id(const std::array<double, 2>& p) {

        const long long ci = (long long)std::floor(p[0] / snap_);
        const long long cj = (long long)std::floor(p[1] / snap_);

        for (int di = -1; di <= 1; ++di) {
            for (int dj = -1; dj <= 1; ++dj) {
                const auto bucket = cells_.find({ci + di, cj + dj});

                if (bucket == cells_.end())
                    continue;

                for (int vk : bucket->second) {
                    const std::array<double, 2>& q = verts[vk];

                    if (std::hypot(q[0] - p[0], q[1] - p[1]) <= snap_)
                        return vk;
                }
            }
        }

        const int vk = (int)verts.size();
        verts.push_back({p[0], p[1]});
        cells_[{ci, cj}].push_back(vk);

        return vk;
    }
};

/// Graph edge between two pool vertices on pcurve cidx (negative: a domain border) over [ta, tb].
struct SplitEdge {
    int a; // First pool vertex.
    int b; // Second pool vertex.
    int cidx; // Pcurve index, negative for a domain border.
    double ta; // Parameter at a.
    double tb; // Parameter at b.
};

/// Directed copy of a split edge: fwd when it runs a -> b.
struct HalfEdge {
    int tail; // Start vertex.
    int head; // End vertex.
    int eidx; // Split edge index.
    int fwd; // 1 when it runs a -> b.
};

/// UV domain of the split surface and the distance under which UV points snap together.
struct SplitDomain {
    double u0; // Start of the u domain.
    double u1; // End of the u domain.
    double v0; // Start of the v domain.
    double v1; // End of the v domain.
    double snap; // Snap distance in UV.
};

/// Sampled pcurve in UV with the parameter of each sample.
struct UVPoly {
    int cidx; // Pcurve index, negative for a domain border.
    std::vector<std::array<double, 2>> pts; // UV samples.
    std::vector<double> ts; // Parameter per sample.
};

/// Consecutive half-edges of a cycle on one pcurve.
struct Run {
    int cidx; // Pcurve index, negative for a domain border.
    int va; // First vertex.
    int vb; // Last vertex.
    double ta; // Parameter at va.
    double tb; // Parameter at vb.
};

/// Domain of the surface with the snap distance, 1e-7 of the shorter side without a tolerance.
SplitDomain split_domain(const NurbsSurface& srf, double tolerance) {

    const std::pair<double, double> dom_u = srf.domain(0);
    const std::pair<double, double> dom_v = srf.domain(1);
    const double u0 = dom_u.first;
    const double u1 = dom_u.second;
    const double v0 = dom_v.first;
    const double v1 = dom_v.second;
    const double range_u = u1 - u0;
    const double range_v = v1 - v0;

    const std::vector<double> spans_u = srf.get_span_vector(0);
    const std::vector<double> spans_v = srf.get_span_vector(1);
    const int nu = std::max((int)spans_u.size() - 1, 1) * 4;
    const int nv = std::max((int)spans_v.size() - 1, 1) * 4;
    const double du = range_u / nu;
    const double dv = range_v / nv;
    const double mu = (u0 + u1) * 0.5;
    const double mv = (v0 + v1) * 0.5;
    const Point pmid = srf.point_at(mu, mv);
    const double uv_to_3d_u = pmid.distance(srf.point_at(std::min(mu + du, u1), mv)) / du;
    const double uv_to_3d_v = pmid.distance(srf.point_at(mu, std::min(mv + dv, v1))) / dv;
    double uv_to_3d = std::max(uv_to_3d_u, uv_to_3d_v);

    if (uv_to_3d < 1e-10)
        uv_to_3d = 1.0;

    if (tolerance > 0.0)
        return {u0, u1, v0, v1, std::max(1e-9, tolerance / uv_to_3d)};

    return {u0, u1, v0, v1, std::min(range_u, range_v) * 1e-7};
}

/// Snap a UV point onto the domain border when within the snap distance of it.
void snap_to_border(std::array<double, 2>& p, const SplitDomain& dom) {

    if (std::abs(p[0] - dom.u0) < dom.snap)
        p[0] = dom.u0;

    if (std::abs(p[0] - dom.u1) < dom.snap)
        p[0] = dom.u1;

    if (std::abs(p[1] - dom.v0) < dom.snap)
        p[1] = dom.v0;

    if (std::abs(p[1] - dom.v1) < dom.snap)
        p[1] = dom.v1;
}

/// Insert the middle of every chord farther than samp_tol from the curve; the count inserted.
int refine_samples(
    const NurbsCurve& crv,
    std::vector<std::array<double, 3>>& entries,
    double samp_tol
) {

    int inserted = 0;
    size_t i = 0;

    while (i + 1 < entries.size()) {
        const std::array<double, 3> a = entries[i];
        const std::array<double, 3> b = entries[i + 1];
        const double tm = (a[0] + b[0]) * 0.5;
        const Point pm = crv.point_at(tm);
        const double exu = b[1] - a[1];
        const double exv = b[2] - a[2];
        const double l2 = exu * exu + exv * exv;
        double dev = 0.0;

        if (l2 > 1e-30) {
            const double s = ((pm[0] - a[1]) * exu + (pm[1] - a[2]) * exv) / l2;
            const double cx = a[1] + s * exu;
            const double cy = a[2] + s * exv;
            dev = std::hypot(pm[0] - cx, pm[1] - cy);
        }

        if (dev > samp_tol && entries.size() < 4096) {
            entries.insert(entries.begin() + i + 1, {tm, pm[0], pm[1]});
            inserted += 1;
            i += 2;
        } else {
            i += 1;
        }
    }

    return inserted;
}

/// Samples (t, u, v) of a pcurve: uniform in t, then up to six passes of chord refinement.
std::vector<std::array<double, 3>> sample_pcurve(const NurbsCurve& crv, double samp_tol) {

    const std::pair<double, double> cdom = crv.domain();
    const double ct0 = cdom.first;
    const double ct1 = cdom.second;
    const int n = std::min(std::max(crv.cv_count() * 4, 16), 2048);
    std::vector<std::array<double, 3>> entries;

    for (int i = 0; i <= n; ++i) {
        const double t = ct0 + (ct1 - ct0) * i / n;
        const Point p = crv.point_at(t);
        entries.push_back({t, p[0], p[1]});
    }

    for (int depth = 0; depth < 6; ++depth)
        if (refine_samples(crv, entries, samp_tol) == 0)
            break;

    return entries;
}

/// Polyline of pcurve cidx, clamped into the domain, snapped to the border, repeats dropped.
UVPoly clamp_samples(
    const std::vector<std::array<double, 3>>& entries,
    int cidx,
    const SplitDomain& dom
) {

    UVPoly poly{cidx, {}, {}};

    for (const std::array<double, 3>& e : entries) {
        std::array<double, 2> p = {
            std::min(std::max(e[1], dom.u0), dom.u1),
            std::min(std::max(e[2], dom.v0), dom.v1)
        };
        snap_to_border(p, dom);

        if (!poly.pts.empty() && std::abs(p[0] - poly.pts.back()[0]) < 1e-15 &&
            std::abs(p[1] - poly.pts.back()[1]) < 1e-15)
            continue;

        poly.pts.push_back(p);
        poly.ts.push_back(e[0]);
    }

    return poly;
}

/// True when every point lies within the snap distance of one domain side.
bool on_border(const std::vector<std::array<double, 2>>& pts, const SplitDomain& dom) {

    bool on_u0 = true;
    bool on_u1 = true;
    bool on_v0 = true;
    bool on_v1 = true;

    for (const std::array<double, 2>& p : pts) {
        if (std::abs(p[0] - dom.u0) >= dom.snap)
            on_u0 = false;

        if (std::abs(p[0] - dom.u1) >= dom.snap)
            on_u1 = false;

        if (std::abs(p[1] - dom.v0) >= dom.snap)
            on_v0 = false;

        if (std::abs(p[1] - dom.v1) >= dom.snap)
            on_v1 = false;
    }

    return on_u0 || on_u1 || on_v0 || on_v1;
}

/// Length of a UV polyline.
double polyline_length(const std::vector<std::array<double, 2>>& pts) {

    double ext = 0.0;

    for (size_t k = 1; k < pts.size(); ++k)
        ext += std::hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);

    return ext;
}

/// Polylines of the pcurves long enough and off the border, then the four domain sides.
std::vector<UVPoly> uv_polylines(const std::vector<NurbsCurve>& pcurves, const SplitDomain& dom) {

    const double range_u = dom.u1 - dom.u0;
    const double range_v = dom.v1 - dom.v0;
    const double samp_tol = std::max(range_u, range_v) * 2e-5;
    const double min_ext = std::max(dom.snap * 8.0, std::min(range_u, range_v) * 1e-5);
    std::vector<UVPoly> polylines;

    for (int cidx = 0; cidx < (int)pcurves.size(); ++cidx) {
        if (!pcurves[cidx].is_valid())
            continue;

        const UVPoly poly = clamp_samples(sample_pcurve(pcurves[cidx], samp_tol), cidx, dom);

        if (poly.pts.size() >= 2 && !on_border(poly.pts, dom) &&
            polyline_length(poly.pts) >= min_ext)
            polylines.push_back(poly);
    }

    polylines.push_back({-1, {{dom.u0, dom.v0}, {dom.u1, dom.v0}}, {dom.u0, dom.u1}});
    polylines.push_back({-2, {{dom.u1, dom.v0}, {dom.u1, dom.v1}}, {dom.v0, dom.v1}});
    polylines.push_back({-3, {{dom.u1, dom.v1}, {dom.u0, dom.v1}}, {dom.u1, dom.u0}});
    polylines.push_back({-4, {{dom.u0, dom.v1}, {dom.u0, dom.v0}}, {dom.v1, dom.v0}});

    return polylines;
}

/// UV bounds (umin, umax, vmin, vmax) of a polyline.
std::array<double, 4> uv_bounds(const std::vector<std::array<double, 2>>& pts) {

    std::array<double, 4> bounds = {pts[0][0], pts[0][0], pts[0][1], pts[0][1]};

    for (const std::array<double, 2>& p : pts) {
        bounds[0] = std::min(bounds[0], p[0]);
        bounds[1] = std::max(bounds[1], p[0]);
        bounds[2] = std::min(bounds[2], p[1]);
        bounds[3] = std::max(bounds[3], p[1]);
    }

    return bounds;
}

/// True when the bounds of B meet the bounds of A grown by snap.
bool boxes_overlap(const UVPoly& A, const UVPoly& B, double snap) {

    const std::array<double, 4> a = uv_bounds(A.pts);
    const std::array<double, 4> b = uv_bounds(B.pts);

    return !(b[0] > a[1] + snap || b[1] < a[0] - snap || b[2] > a[3] + snap || b[3] < a[2] - snap);
}

/// Parameter of a point along domain side cidx: u at the bottom and top, v at the left and right.
double border_parameter(int cidx, const std::array<double, 2>& hp) {

    if (cidx == -1 || cidx == -3)
        return hp[0];

    return hp[1];
}

/// UV point of a crossing moved onto its pcurves and snapped to the border; ta and tb follow it.
std::array<double, 2> crossing_point(
    int acidx,
    double& ta,
    int bcidx,
    double& tb,
    const std::array<double, 2>& hit,
    const std::vector<NurbsCurve>& pcurves,
    const SplitDomain& dom
) {

    std::array<double, 2> hp = hit;

    if (acidx >= 0 && bcidx >= 0)
        newton_curve_curve(
            pcurves[acidx],
            ta,
            pcurves[bcidx],
            tb,
            dom.snap * 0.01
        );

    if (acidx >= 0) {
        const Point pa = pcurves[acidx].point_at(ta);
        hp = {pa[0], pa[1]};
    } else if (bcidx >= 0) {
        const Point pb = pcurves[bcidx].point_at(tb);
        hp = {pb[0], pb[1]};
    }

    snap_to_border(hp, dom);

    if (bcidx < 0)
        tb = border_parameter(bcidx, hp);

    if (acidx < 0)
        ta = border_parameter(acidx, hp);

    return hp;
}

/// Crossings of polylines pi and pj as events (fraction, u, v, parameter) on each crossed segment.
void add_crossings(
    const std::vector<UVPoly>& polylines,
    int pi,
    int pj,
    const std::vector<NurbsCurve>& pcurves,
    const SplitDomain& dom,
    std::map<std::pair<int, int>, std::vector<std::array<double, 4>>>& splits
) {

    const UVPoly& A = polylines[pi];
    const UVPoly& B = polylines[pj];

    for (int ia = 0; ia + 1 < (int)A.pts.size(); ++ia) {
        for (int ib = 0; ib + 1 < (int)B.pts.size(); ++ib) {
            double s;
            double t;

            if (!segment_intersection(
                A.pts[ia],
                A.pts[ia + 1],
                B.pts[ib],
                B.pts[ib + 1],
                s,
                t
            ))
                continue;

            double ta = A.ts[ia] + (A.ts[ia + 1] - A.ts[ia]) * s;
            double tb = B.ts[ib] + (B.ts[ib + 1] - B.ts[ib]) * t;
            const std::array<double, 2> hit = {
                A.pts[ia][0] + (A.pts[ia + 1][0] - A.pts[ia][0]) * s,
                A.pts[ia][1] + (A.pts[ia + 1][1] - A.pts[ia][1]) * s
            };
            const std::array<double, 2> hp = crossing_point(
                A.cidx,
                ta,
                B.cidx,
                tb,
                hit,
                pcurves,
                dom
            );
            splits[{pi, ia}].push_back({s, hp[0], hp[1], ta});
            splits[{pj, ib}].push_back({t, hp[0], hp[1], tb});
        }
    }
}

/// Crossings of every pair of polylines with a pcurve, keyed by (polyline, segment).
std::map<std::pair<int, int>, std::vector<std::array<double, 4>>> polyline_crossings(
    const std::vector<UVPoly>& polylines,
    const std::vector<NurbsCurve>& pcurves,
    const SplitDomain& dom
) {

    std::map<std::pair<int, int>, std::vector<std::array<double, 4>>> splits;

    for (int pi = 0; pi < (int)polylines.size(); ++pi)
        for (int pj = pi + 1; pj < (int)polylines.size(); ++pj)
            if ((polylines[pi].cidx >= 0 || polylines[pj].cidx >= 0) &&
                boxes_overlap(polylines[pi], polylines[pj], dom.snap))
                add_crossings(
                    polylines,
                    pi,
                    pj,
                    pcurves,
                    dom,
                    splits
                );

    return splits;
}

/// Graph edges along every polyline between consecutive pool vertices, crossings included.
std::vector<SplitEdge> split_edges(
    const std::vector<UVPoly>& polylines,
    const std::map<std::pair<int, int>, std::vector<std::array<double, 4>>>& splits,
    UVVertexPool& pool
) {

    std::vector<SplitEdge> edges;

    for (int pi = 0; pi < (int)polylines.size(); ++pi) {
        const UVPoly& poly = polylines[pi];
        std::vector<std::pair<int, double>> chain;

        for (int i = 0; i < (int)poly.pts.size(); ++i) {
            chain.push_back({pool.id(poly.pts[i]), poly.ts[i]});
            const auto sit = splits.find({pi, i});

            if (i + 1 < (int)poly.pts.size() && sit != splits.end()) {
                std::vector<std::array<double, 4>> evs = sit->second;
                std::sort(evs.begin(), evs.end());

                for (const std::array<double, 4>& ev : evs)
                    chain.push_back({pool.id({ev[1], ev[2]}), ev[3]});
            }
        }

        for (int i = 0; i + 1 < (int)chain.size(); ++i) {
            const int a = chain[i].first;
            const int b = chain[i + 1].first;

            if (a == b)
                continue;

            edges.push_back({a, b, poly.cidx, chain[i].second, chain[i + 1].second});
        }
    }

    return edges;
}

/// Edges left after repeatedly dropping every edge with an end of degree one.
std::vector<SplitEdge> prune_dangling(const std::vector<SplitEdge>& edges) {

    std::vector<bool> alive(edges.size(), true);
    bool changed = true;

    for (size_t pass = 0; changed && pass <= edges.size(); ++pass) {
        changed = false;
        std::map<int, int> degree;

        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (!alive[ei])
                continue;

            degree[edges[ei].a] += 1;
            degree[edges[ei].b] += 1;
        }

        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (!alive[ei])
                continue;

            if (degree[edges[ei].a] == 1 || degree[edges[ei].b] == 1) {
                alive[ei] = false;
                changed = true;
            }
        }
    }

    std::vector<SplitEdge> live_edges;

    for (size_t ei = 0; ei < edges.size(); ++ei)
        if (alive[ei])
            live_edges.push_back(edges[ei]);

    return live_edges;
}

/// Two opposite half-edges per edge, the forward one at the even index.
std::vector<HalfEdge> half_edges(const std::vector<SplitEdge>& edges) {

    std::vector<HalfEdge> hes;

    for (int ei = 0; ei < (int)edges.size(); ++ei) {
        hes.push_back({edges[ei].a, edges[ei].b, ei, 1});
        hes.push_back({edges[ei].b, edges[ei].a, ei, 0});
    }

    return hes;
}

/// Successor of every half-edge around its face, taken from the angle-sorted fan of its end.
std::vector<int> next_half_edges(
    const std::vector<HalfEdge>& hes,
    const std::vector<std::array<double, 2>>& verts
) {

    std::vector<std::vector<int>> out_map(verts.size());

    for (int hi = 0; hi < (int)hes.size(); ++hi)
        out_map[hes[hi].tail].push_back(hi);

    for (size_t vid = 0; vid < out_map.size(); ++vid) {
        std::vector<std::pair<double, int>> fan;

        for (int hi : out_map[vid]) {
            const double angle = std::atan2(
                verts[hes[hi].head][1] - verts[vid][1],
                verts[hes[hi].head][0] - verts[vid][0]
            );
            fan.push_back({angle, hi});
        }

        std::sort(fan.begin(), fan.end());

        for (size_t k = 0; k < fan.size(); ++k)
            out_map[vid][k] = fan[k].second;
    }

    std::vector<int> next_he(hes.size(), -1);

    for (const std::vector<int>& outs : out_map)
        for (size_t pos = 0; pos < outs.size(); ++pos)
            next_he[outs[pos] ^ 1] = outs[(pos + outs.size() - 1) % outs.size()];

    return next_he;
}

/// Cycles of at least two half-edges traced through next_he, each half-edge in one cycle.
std::vector<std::vector<int>> face_cycles(const std::vector<int>& next_he) {

    std::vector<bool> visited(next_he.size(), false);
    std::vector<std::vector<int>> faces;

    for (int hi = 0; hi < (int)next_he.size(); ++hi) {
        if (visited[hi])
            continue;

        std::vector<int> cycle;
        int cur = hi;

        while (cur >= 0 && !visited[cur]) {
            visited[cur] = true;
            cycle.push_back(cur);
            cur = next_he[cur];
        }

        if (cycle.size() >= 2)
            faces.push_back(cycle);
    }

    return faces;
}

/// Signed area of a half-edge cycle.
double cycle_area(
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::vector<std::array<double, 2>>& verts
) {

    double s = 0.0;

    for (int hi : cycle) {
        const std::array<double, 2>& a = verts[hes[hi].tail];
        const std::array<double, 2>& b = verts[hes[hi].head];
        s += a[0] * b[1] - b[0] * a[1];
    }

    return s * 0.5;
}

/// True when a cycle passes through a vertex of the domain border.
bool touches_border(
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::set<int>& border_vids
) {

    for (int hi : cycle)
        if (border_vids.count(hes[hi].tail))
            return true;

    return false;
}

/// Face cycles by orientation: faces with their area, and holes clear of the domain border.
void classify_faces(
    const std::vector<std::vector<int>>& faces,
    const std::vector<HalfEdge>& hes,
    const std::vector<std::array<double, 2>>& verts,
    const std::vector<SplitEdge>& edges,
    double snap,
    std::vector<std::pair<std::vector<int>, double>>& pos_faces,
    std::vector<std::vector<int>>& neg_faces
) {

    std::set<int> border_vids;

    for (const SplitEdge& e : edges) {
        if (e.cidx < 0) {
            border_vids.insert(e.a);
            border_vids.insert(e.b);
        }
    }

    for (const std::vector<int>& cycle : faces) {
        const double area = cycle_area(cycle, hes, verts);

        if (area > snap * snap)
            pos_faces.push_back({cycle, area});
        else if (area < -snap * snap && !touches_border(cycle, hes, border_vids))
            neg_faces.push_back(cycle);
    }
}

/// Even-odd test of p against a half-edge cycle.
bool point_in_cycle(
    const std::array<double, 2>& p,
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::vector<std::array<double, 2>>& verts
) {

    bool inside = false;

    for (int hi : cycle) {
        const std::array<double, 2>& a = verts[hes[hi].tail];
        const std::array<double, 2>& b = verts[hes[hi].head];

        if ((a[1] > p[1]) != (b[1] > p[1]) &&
            p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0])
            inside = !inside;
    }

    return inside;
}

/// True when two cycles pass through the same set of vertices.
bool same_vertices(
    const std::vector<int>& a,
    const std::vector<int>& b,
    const std::vector<HalfEdge>& hes
) {

    std::set<int> a_vids;
    std::set<int> b_vids;

    for (int hi : a)
        a_vids.insert(hes[hi].tail);

    for (int hi : b)
        b_vids.insert(hes[hi].tail);

    return a_vids == b_vids;
}

/// Holes per positive face, each in the smallest face that contains it and has other vertices.
std::vector<std::vector<std::vector<int>>> assign_holes(
    const std::vector<std::vector<int>>& neg_faces,
    const std::vector<std::pair<std::vector<int>, double>>& pos_faces,
    const std::vector<HalfEdge>& hes,
    const std::vector<std::array<double, 2>>& verts
) {

    std::vector<std::vector<std::vector<int>>> holes_of(pos_faces.size());

    for (const std::vector<int>& cycle : neg_faces) {
        const std::array<double, 2>& sample = verts[hes[cycle[0]].tail];
        int best = -1;
        double best_area = std::numeric_limits<double>::infinity();

        for (int fi = 0; fi < (int)pos_faces.size(); ++fi) {
            const std::vector<int>& fc = pos_faces[fi].first;
            const double area = pos_faces[fi].second;

            if (area < best_area &&
                point_in_cycle(
                    sample,
                    fc,
                    hes,
                    verts
                ) &&
                !same_vertices(cycle, fc, hes)) {
                best = fi;
                best_area = area;
            }
        }

        if (best >= 0)
            holes_of[best].push_back(cycle);
    }

    return holes_of;
}

/// Runs of a cycle: consecutive half-edges on one pcurve merged.
std::vector<Run> cycle_runs(
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::vector<SplitEdge>& edges
) {

    std::vector<Run> runs;

    for (int hi : cycle) {
        const HalfEdge& he = hes[hi];
        const SplitEdge& e = edges[he.eidx];
        double ta = e.ta;
        double tb = e.tb;

        if (!he.fwd)
            std::swap(ta, tb);

        if (!runs.empty() && runs.back().cidx == e.cidx && runs.back().vb == he.tail) {
            runs.back().vb = he.head;
            runs.back().tb = tb;
        } else {
            runs.push_back({e.cidx, he.tail, he.head, ta, tb});
        }
    }

    return runs;
}

/// Pcurve piece of a run, trimmed and oriented along it; false when it cannot be cut.
bool run_piece(const Run& run, const std::vector<NurbsCurve>& pcurves, NurbsCurve& piece) {

    if (run.cidx < 0)
        return false;

    const NurbsCurve& crv = pcurves[run.cidx];
    const std::pair<double, double> cdom = crv.domain();
    const double c0 = cdom.first;
    const double c1 = cdom.second;
    const double lo = std::max(c0, std::min(run.ta, run.tb));
    const double hi_ = std::min(c1, std::max(run.ta, run.tb));
    piece = crv;

    if (hi_ - lo < (c1 - c0) - 1e-12 && hi_ - lo > 1e-14) {
        if (!piece.trim(lo, hi_))
            return false;
    } else if (hi_ - lo <= 1e-14 && !(run.va == run.vb && piece.is_closed())) {
        return false;
    }

    if (!piece.is_valid())
        return false;

    return run.ta <= run.tb || piece.reverse();
}

/// Pieces of a cycle: trimmed pcurve runs, straight UV segments where a run cannot be cut.
std::vector<NurbsCurve> cycle_to_segments(
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::vector<SplitEdge>& edges,
    const std::vector<std::array<double, 2>>& verts,
    const std::vector<NurbsCurve>& pcurves
) {

    std::vector<NurbsCurve> pieces;

    for (const Run& run : cycle_runs(cycle, hes, edges)) {
        NurbsCurve piece;

        if (run_piece(run, pcurves, piece)) {
            pieces.push_back(piece);
            continue;
        }

        const std::array<double, 2>& pa = verts[run.va];
        const std::array<double, 2>& pb = verts[run.vb];

        if (std::hypot(pb[0] - pa[0], pb[1] - pa[1]) > 1e-14)
            pieces.push_back(
                NurbsCurve::create(false, 1, {Point(pa[0], pa[1], 0.0), Point(pb[0], pb[1], 0.0)})
            );
    }

    return pieces;
}

/// Close a curve whose ends lie within tol by moving its last control point.
bool close_curve(NurbsCurve& curve, double tol) {

    if (curve.is_closed())
        return true;

    if (curve.point_at_start().distance(curve.point_at_end()) > tol)
        return false;

    const int last = curve.cv_count() - 1;
    double x;
    double y;
    double z;
    double w;
    double xe;
    double ye;
    double ze;
    double we;

    if (!curve.get_cv_4d(
        0,
        x,
        y,
        z,
        w
    ) ||
        !curve.get_cv_4d(
            last,
            xe,
            ye,
            ze,
            we
        ))
        return false;

    return curve.set_cv_4d(
        last,
        x,
        y,
        z,
        we
    ) &&
        curve.is_closed();
}

/// Closed loop of a cycle: the joined pieces when they close, else the vertex polygon.
NurbsCurve cycle_to_loop(
    const std::vector<int>& cycle,
    const std::vector<HalfEdge>& hes,
    const std::vector<SplitEdge>& edges,
    const std::vector<std::array<double, 2>>& verts,
    const std::vector<NurbsCurve>& pcurves,
    double snap_uv
) {

    const std::vector<NurbsCurve> pieces = cycle_to_segments(
        cycle,
        hes,
        edges,
        verts,
        pcurves
    );

    if (pieces.empty())
        return NurbsCurve();

    const double join_tol = snap_uv * 4.0;
    std::vector<NurbsCurve> joined = NurbsCurve::join(pieces, join_tol);

    if (joined.size() == 1 && joined[0].is_valid() && close_curve(joined[0], join_tol))
        return joined[0];

    std::vector<Point> loop_pts;

    for (int hi : cycle) {
        const std::array<double, 2>& a = verts[hes[hi].tail];
        loop_pts.push_back(Point(a[0], a[1], 0.0));
    }

    loop_pts.push_back(Point(loop_pts[0][0], loop_pts[0][1], 0.0));

    return NurbsCurve::create(false, 1, loop_pts);
}

/// Turn a loop counter-clockwise for sign 1, clockwise for -1; false when it is invalid or stays.
bool orient_loop(NurbsCurve& loop, double sign) {
    return loop.is_valid() && (!(loop_signed_area(loop) * sign < 0.0) || loop.reverse());
}

/// Add the trimmed face of an outer cycle and its hole cycles, unless the outer loop is invalid.
void add_face_of_cycles(
    std::vector<NurbsSurfaceTrimmed>& faces,
    const NurbsSurface& srf,
    const std::vector<int>& outer_cycle,
    const std::vector<std::vector<int>>& hole_cycles,
    const std::vector<HalfEdge>& hes,
    const std::vector<SplitEdge>& edges,
    const std::vector<std::array<double, 2>>& verts,
    const std::vector<NurbsCurve>& pcurves,
    double snap_uv
) {

    NurbsCurve outer = cycle_to_loop(
        outer_cycle,
        hes,
        edges,
        verts,
        pcurves,
        snap_uv
    );

    if (!orient_loop(outer, 1.0))
        return;

    NurbsSurfaceTrimmed face = NurbsSurfaceTrimmed::create(srf, outer);

    for (const std::vector<int>& cycle : hole_cycles) {
        NurbsCurve hole = cycle_to_loop(
            cycle,
            hes,
            edges,
            verts,
            pcurves,
            snap_uv
        );

        if (orient_loop(hole, -1.0))
            face.add_inner_loop(hole);
    }

    faces.push_back(face);
}

// ═══════════════════════════════════════════════════════════════════════════
// FlatMap64
// ═══════════════════════════════════════════════════════════════════════════
/// Open-addressing hash map from uint64 keys, linear probing, power-of-two capacity.
template <typename V>
class FlatMap64 {
    static constexpr uint64_t EMPTY_KEY = ~uint64_t(0); // Key of a free slot.

    /// One hash slot.
    struct Slot {
        uint64_t key = EMPTY_KEY; // Key, EMPTY_KEY when free.
        V value; // Stored value.
    };

    std::vector<Slot> slots_; // Slot table.
    size_t size_ = 0; // Occupied slots.
    size_t shift_ = 64; // Right shift mapping a hash into the table.

    /// Smallest r with 2^r >= n.
    static size_t log2_pot(size_t n) {

        size_t r = 0;

        while ((size_t(1) << r) < n)
            ++r;

        return r;
    }

    /// Home slot of a key.
    size_t probe(uint64_t key) const {
        return (size_t)((key * uint64_t(0x9E3779B97F4A7C15ULL)) >> shift_);
    }

    /// Double the table and reinsert every entry.
    void grow() {

        size_t new_cap;

        if (slots_.empty())
            new_cap = 16;
        else
            new_cap = slots_.size() * 2;

        std::vector<Slot> old = std::move(slots_);
        slots_.assign(new_cap, Slot{EMPTY_KEY, V{}});
        shift_ = 64 - log2_pot(new_cap);
        size_ = 0;

        for (Slot& s : old)
            if (s.key != EMPTY_KEY)
                insert_impl(s.key, std::move(s.value));
    }

    /// Insert or overwrite without growing.
    void insert_impl(uint64_t key, V val) {

        size_t mask = slots_.size() - 1;
        size_t i = probe(key);

        while (slots_[i].key != EMPTY_KEY) {
            if (slots_[i].key == key) {
                slots_[i].value = std::move(val);

                return;
            }

            i = (i + 1) & mask;
        }

        slots_[i].key = key;
        slots_[i].value = std::move(val);
        ++size_;
    }

public:

    /// Construct an empty map.
    FlatMap64() = default;

    /// Reserve room for n entries at half load.
    void reserve(size_t n) {

        size_t need = n * 2;

        if (need <= slots_.size())
            return;

        size_t cap = 16;

        while (cap < need)
            cap *= 2;

        std::vector<Slot> old = std::move(slots_);
        slots_.assign(cap, Slot{EMPTY_KEY, V{}});
        shift_ = 64 - log2_pot(cap);
        size_ = 0;

        for (Slot& s : old)
            if (s.key != EMPTY_KEY)
                insert_impl(s.key, std::move(s.value));
    }

    /// Value of a key, null when absent.
    V* find(uint64_t key) {

        if (slots_.empty())
            return nullptr;

        size_t mask = slots_.size() - 1;
        size_t i = probe(key);

        while (slots_[i].key != EMPTY_KEY) {
            if (slots_[i].key == key)
                return &slots_[i].value;

            i = (i + 1) & mask;
        }

        return nullptr;
    }

    /// Const value of a key, null when absent.
    const V* find(uint64_t key) const {

        if (slots_.empty())
            return nullptr;

        size_t mask = slots_.size() - 1;
        size_t i = probe(key);

        while (slots_[i].key != EMPTY_KEY) {
            if (slots_[i].key == key)
                return &slots_[i].value;

            i = (i + 1) & mask;
        }

        return nullptr;
    }

    /// Value of a key, inserted default-constructed when absent.
    V& operator[](uint64_t key) {

        if (size_ * 2 >= slots_.size())
            grow();

        size_t mask = slots_.size() - 1;
        size_t i = probe(key);

        while (slots_[i].key != EMPTY_KEY) {

            if (slots_[i].key == key)
                return slots_[i].value;

            i = (i + 1) & mask;
        }

        slots_[i].key = key;
        slots_[i].value = V{};
        ++size_;

        return slots_[i].value;
    }

    /// Remove a key, backward-shifting the probe run.
    void erase(uint64_t key) {

        if (slots_.empty())
            return;

        size_t mask = slots_.size() - 1;
        size_t i = probe(key);

        while (slots_[i].key != EMPTY_KEY) {
            if (slots_[i].key == key) {
                --size_;
                size_t j = i;

                for (size_t step = 0; step < slots_.size(); ++step) {
                    j = (j + 1) & mask;

                    if (slots_[j].key == EMPTY_KEY)
                        break;

                    size_t k = probe(slots_[j].key);
                    const bool ordered = i <= j;
                    const bool move = (ordered && (k <= i || k > j)) || (k <= i && k > j);

                    if (move) {
                        slots_[i] = std::move(slots_[j]);
                        i = j;
                    }
                }

                slots_[i].key = EMPTY_KEY;

                return;
            }

            i = (i + 1) & mask;
        }
    }

    /// Free every slot.
    void clear() {

        for (Slot& s : slots_)
            s.key = EMPTY_KEY;

        size_ = 0;
    }

    /// Number of entries.
    size_t size() const {
        return size_;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Delaunay2D
// ═══════════════════════════════════════════════════════════════════════════
/// UV vertex of the triangulation.
struct Vertex2D {
    double x = 0.0; // U coordinate.
    double y = 0.0; // V coordinate.
};

/// Triangle with per-edge neighbours; edge k is opposite vertex k.
struct Triangle {
    int v[3] = {-1, -1, -1}; // Vertex indices.
    int adj[3] = {-1, -1, -1}; // Neighbour across each edge, -1 on the hull.
    bool constrained[3] = {false, false, false}; // True where an edge is a constraint.
    bool alive = true; // False once removed.
};

/// Incremental constrained Delaunay triangulation in UV with Bowyer-Watson insertion.
class Delaunay2D {
private:

    /// Edge of the cavity polygon.
    struct BEdge {
        int e0; // Start vertex.
        int e1; // End vertex.
        bool constrained = false; // True when the edge is a constraint.
    };

    std::array<std::vector<double>, 2> crease_knots_; // Knots of the creases per direction.
    double coincident_tol2_ = 1e-12; // Squared UV coincidence threshold.
    int visit_epoch_ = 0; // Stamp of the current search.
    std::vector<int> visit_stamp_; // Last search stamp per triangle.
    mutable std::vector<int> bad_; // Triangles whose circumcircle holds the new point.
    mutable std::vector<BEdge> polygon_; // Cavity boundary of the current insertion.
    mutable std::vector<std::pair<int, int>> split_constraints_; // Constrained edges split at vi.
    std::vector<int>
        incident_; // A triangle made last at each vertex, so a fan is found without a scan.

public:
    std::vector<Vertex2D> vertices; // Vertices, the super triangle first.
    std::vector<Triangle> triangles; // Triangle pool, dead ones flagged.
    int super_v[3] = {-1, -1, -1}; // Super triangle vertices.
    FlatMap64<std::pair<int, int>> edge_map; // Hull edge -> (triangle, edge index).
    int last_found = 0; // Triangle the last locate ended in.

    /// Order-independent key of an edge.
    static uint64_t edge_key(int a, int b) {
        return ((uint64_t)(uint32_t)std::min(a, b) << 32) | (uint64_t)(uint32_t)std::max(a, b);
    }

    /// Construct with a super triangle around the box (umin, vmin, umax, vmax).
    Delaunay2D(
        const std::array<double, 4>& box,
        const std::array<std::vector<double>, 2>& crease_knots
    );

    /// Insert a point and return its vertex index, the existing one when coincident.
    int insert(double x, double y);

    /// True when the point lies on a constrained side of the triangle holding it.
    bool on_constraint(double x, double y) const;

    /// Force the edge v0-v1 into the triangulation by flipping the edges it crosses.
    bool insert_constraint(int v0, int v1);

    /// Drop the triangles touching the super triangle.
    void cleanup();

    /// Vertex index triples of the live triangles.
    std::vector<std::array<int, 3>> get_triangles() const;

    /// Positive when d lies inside the circumcircle of a, b, c.
    static double in_circumcircle(
        double ax,
        double ay,
        double bx,
        double by,
        double cx,
        double cy,
        double dx,
        double dy
    );

    /// Twice the signed area of a, b, c with an exact sign.
    static double orient2d(
        double ax,
        double ay,
        double bx,
        double by,
        double cx,
        double cy
    );

    /// Triangle containing (x, y) by walking from start_tri, -1 when none.
    int locate(double x, double y, int start_tri = 0) const;

private:

    /// True when triangle ti has vertex v.
    bool has_vertex(int ti, int v) const {
        return triangles[ti].v[0] == v || triangles[ti].v[1] == v || triangles[ti].v[2] == v;
    }

    /// Corner of triangle ti holding vertex v, -1 when none does.
    int vertex_index(int ti, int v) const;

    /// Vertex of triangle ti across its edge shared with triangle nb, -1 when there is none.
    int opposite_vertex(int ti, int nb) const;

    /// Nearby vertex in triangle ti with identical side/on incidence at every crease.
    int find_coincident_in_tri(int ti, double u, double v) const;

    /// Nearby triangle vertex with identical side/on incidence at every crease.
    int find_coincident(int start, double u, double v) const;

    /// True when p lies inside the circle through three points, whichever way round they are given.
    static bool circle_holds(
        const Vertex2D& a,
        const Vertex2D& b,
        const Vertex2D& c,
        const Vertex2D& p
    );

    /// True when (x, y) lies inside the circumcircle of triangle ti.
    bool circumcircle_contains(int ti, double x, double y) const;

    /// Pull neighbours across collinear cavity boundary edges into bad_ so no hole forms.
    void expand_collinear_cavity(double u, double v);

    /// Drop non-star-shaped triangles from bad_ so every cavity wall faces (u, v).
    void prune_non_star_cavity(int start, double u, double v);

    /// Fill bad_ with the triangles around start whose circumcircle holds (x, y).
    void collect_cavity(int start, double x, double y);

    /// Fill polygon_ with the edges of the bad_ triangles that face a good neighbour or the hull.
    void cavity_polygon();

    /// Replace the bad_ triangles by a fan from vertex vi to the polygon_ edges.
    void fill_cavity(int vi);

    /// Mark v0-v1 constrained when it already is a triangle edge; false when it is not.
    bool constrain_existing(int v0, int v1);

    /// Lowest live triangle with vertex v, -1 when none.
    int first_triangle_at(int v) const;

    /// True when candidate lies collinearly strictly between v0 and v1.
    bool collinear_between(int v0, int v1, int candidate) const;

    /// Inspect one incident triangle at v0 for crossing or collinearity along v0-v1.
    int check_crossed_triangle(
        int ti,
        int v0,
        int v1,
        int& ivl,
        int& ivr,
        int& split_v
    ) const;

    /// Triangle at v0 whose far edge the segment v0-v1 crosses, with that edge's ends, or -1.
    int first_crossed(
        int start_ti,
        int v0,
        int v1,
        int& ivl,
        int& ivr,
        int& split_v
    ) const;

    /// Walk the triangles crossed by v0-v1, collecting the vertices left and right of it.
    void walk_crossed(
        int v0,
        int v1,
        int ivl,
        int ivr,
        std::vector<int>& poly_l,
        std::vector<int>& poly_r,
        std::vector<int>& intersected,
        int& split_v
    ) const;

    /// Replace the crossed triangles by a triangulation on either side of v0-v1 and constrain it.
    void retriangulate(
        int v0,
        int v1,
        const std::vector<int>& poly_l,
        const std::vector<int>& poly_r,
        const std::vector<int>& intersected
    );

    /// Vertex of a chain whose circumcircle over its base is empty, last when all are on a line.
    size_t chain_apex(const std::vector<int>& chain, size_t first, size_t last) const;

    /// Triangulate a chain of vertices over its base with empty circumcircles.
    void triangulate_chain(const std::vector<int>& chain);

    /// Constrain the edges of new triangles that their older neighbours hold constrained.
    void inherit_constraints(int first_new);

    /// Mark the edge v0-v1 constrained in every live triangle that has it.
    void mark_edge(int v0, int v1);

    /// New counter-clockwise triangle over three vertices; skipped when degenerate.
    void add_triangle(int pa, int pb, int pc);

    /// Record the hull edges of triangle ti in the edge map.
    void register_edges(int ti);

    /// Drop the hull edges of triangle ti from the edge map and its neighbours.
    void unregister_edges(int ti);
};

double Delaunay2D::in_circumcircle(
    double ax,
    double ay,
    double bx,
    double by,
    double cx,
    double cy,
    double dx,
    double dy
) {

    const double adx = ax - dx;
    const double ady = ay - dy;
    const double bdx = bx - dx;
    const double bdy = by - dy;
    const double cdx = cx - dx;
    const double cdy = cy - dy;

    return (adx * adx + ady * ady) * (bdx * cdy - cdx * bdy) +
        (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy) +
        (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady);
}

double Delaunay2D::orient2d(
    double ax,
    double ay,
    double bx,
    double by,
    double cx,
    double cy
) {
    return exact_orientation::orient2d(
        ax,
        ay,
        bx,
        by,
        cx,
        cy
    );
}

bool Delaunay2D::circle_holds(
    const Vertex2D& a,
    const Vertex2D& b,
    const Vertex2D& c,
    const Vertex2D& p
) {

    if (orient2d(
        a.x,
        a.y,
        b.x,
        b.y,
        c.x,
        c.y
    ) > 0)
        return in_circumcircle(
            a.x,
            a.y,
            b.x,
            b.y,
            c.x,
            c.y,
            p.x,
            p.y
        ) > 0;

    return in_circumcircle(
        a.x,
        a.y,
        c.x,
        c.y,
        b.x,
        b.y,
        p.x,
        p.y
    ) > 0;
}

void Delaunay2D::register_edges(int ti) {

    const Triangle& t = triangles[ti];

    for (int v : t.v) {
        if (v >= (int)incident_.size())
            incident_.resize(v + 1, -1);

        incident_[v] = ti;
    }

    for (int k = 0; k < 3; ++k) {
        const int a = t.v[(k + 1) % 3];
        const int b = t.v[(k + 2) % 3];
        const uint64_t key = edge_key(a, b);
        std::pair<int, int>* val = edge_map.find(key);

        if (val) {
            const int oti = val->first;
            const int ok = val->second;
            triangles[ti].adj[k] = oti;
            triangles[oti].adj[ok] = ti;
            edge_map.erase(key);
        } else {
            edge_map[key] = {ti, k};
        }
    }
}

void Delaunay2D::unregister_edges(int ti) {

    const Triangle& t = triangles[ti];

    for (int k = 0; k < 3; ++k) {
        const int a = t.v[(k + 1) % 3];
        const int b = t.v[(k + 2) % 3];
        const uint64_t key = edge_key(a, b);
        const int adj_ti = t.adj[k];

        if (adj_ti >= 0 && triangles[adj_ti].alive) {
            Triangle& adj = triangles[adj_ti];

            for (int kk = 0; kk < 3; ++kk)
                if (adj.adj[kk] == ti) {
                    adj.adj[kk] = -1;
                    edge_map[edge_key(adj.v[(kk + 1) % 3], adj.v[(kk + 2) % 3])] = {adj_ti, kk};
                    break;
                }
        } else {
            std::pair<int, int>* val = edge_map.find(key);

            if (val && val->first == ti)
                edge_map.erase(key);
        }
    }
}

Delaunay2D::Delaunay2D(
    const std::array<double, 4>& box,
    const std::array<std::vector<double>, 2>& crease_knots
)
    : crease_knots_(crease_knots) {

    const double dx = box[2] - box[0];
    const double dy = box[3] - box[1];
    const double d = std::max({dx, dy, 1e-12});
    const double min_span = std::max(std::min(dx, dy), 1e-15);
    coincident_tol2_ = std::min(1e-12, 1e-12 * min_span * min_span);
    const double cx = (box[0] + box[2]) * 0.5;
    const double cy = (box[1] + box[3]) * 0.5;
    const double scale = 20.0;
    vertices.push_back({cx - scale * d, cy - scale * d});
    vertices.push_back({cx + scale * d, cy - scale * d});
    vertices.push_back({cx, cy + scale * d});
    super_v[0] = 0;
    super_v[1] = 1;
    super_v[2] = 2;
    triangles.reserve(4096);
    vertices.reserve(2048);
    edge_map.reserve(2048);
    visit_stamp_.reserve(4096);
    bad_.reserve(32);
    polygon_.reserve(32);
    Triangle t;
    t.v[0] = 0;
    t.v[1] = 1;
    t.v[2] = 2;
    triangles.push_back(t);
    register_edges(0);
}

int Delaunay2D::locate(double x, double y, int start_tri) const {

    if (start_tri < 0 || start_tri >= (int)triangles.size() || !triangles[start_tri].alive) {
        start_tri = (int)triangles.size() - 1;

        while (start_tri >= 0 && !triangles[start_tri].alive)
            --start_tri;

        if (start_tri < 0)
            return -1;
    }

    int cur = start_tri;
    const int max_iter = (int)triangles.size();

    for (int iter = 0; iter < max_iter; ++iter) {
        const Triangle& tri = triangles[cur];
        bool moved = false;

        for (int k = 0; k < 3; ++k) {
            const int a = tri.v[k];
            const int b = tri.v[(k + 1) % 3];

            if (orient2d(
                vertices[a].x,
                vertices[a].y,
                vertices[b].x,
                vertices[b].y,
                x,
                y
            ) < 0) {
                const int opp = (k + 2) % 3;

                if (tri.adj[opp] >= 0 && triangles[tri.adj[opp]].alive) {
                    cur = tri.adj[opp];
                    moved = true;
                    break;
                }
            }
        }

        if (!moved)
            return cur;
    }

    return cur;
}

int Delaunay2D::insert(double x, double y) {

    const int start = locate(x, y, last_found);
    const int existing = find_coincident(start, x, y);

    if (existing >= 0)
        return existing;

    const int vi = (int)vertices.size();
    vertices.push_back({x, y});
    collect_cavity(start, x, y);

    if (bad_.empty()) {
        vertices.pop_back();

        return -1;
    }

    cavity_polygon();
    fill_cavity(vi);
    last_found = (int)triangles.size() - 1;

    return vi;
}

int Delaunay2D::vertex_index(int ti, int v) const {

    for (int k = 0; k < 3; ++k)
        if (triangles[ti].v[k] == v)
            return k;

    return -1;
}

int Delaunay2D::opposite_vertex(int ti, int nb) const {

    for (int k = 0; k < 3; ++k)
        if (triangles[ti].adj[k] == nb)
            return triangles[ti].v[k];

    return -1;
}

int Delaunay2D::find_coincident_in_tri(int ti, double u, double v) const {

    if (ti < 0 || !triangles[ti].alive)
        return -1;

    for (int k = 0; k < 3; ++k) {
        const int vi = triangles[ti].v[k];
        const double ddx = vertices[vi].x - u;
        const double ddy = vertices[vi].y - v;

        if (!(ddx * ddx + ddy * ddy < coincident_tol2_))
            continue;

        bool compatible = true;
        const std::array<double, 2> first = {vertices[vi].x, vertices[vi].y};
        const std::array<double, 2> second = {u, v};

        for (int dir = 0; dir < 2; ++dir)
            for (double knot : crease_knots_[dir])
                compatible = compatible && ((first[dir] < knot) == (second[dir] < knot)) &&
                    ((first[dir] > knot) == (second[dir] > knot));

        if (compatible)
            return vi;
    }

    return -1;
}

int Delaunay2D::find_coincident(int start, double x, double y) const {

    if (start < 0 || !triangles[start].alive)
        return -1;

    const int hit = find_coincident_in_tri(start, x, y);

    if (hit >= 0)
        return hit;

    for (int k = 0; k < 3; ++k) {
        const int nbHit = find_coincident_in_tri(triangles[start].adj[k], x, y);

        if (nbHit >= 0)
            return nbHit;
    }

    return -1;
}

bool Delaunay2D::circumcircle_contains(int ti, double x, double y) const {

    const Triangle& tri = triangles[ti];
    const Vertex2D& a = vertices[tri.v[0]];
    const Vertex2D& b = vertices[tri.v[1]];
    const Vertex2D& c = vertices[tri.v[2]];

    return circle_holds(
        a,
        b,
        c,
        {x, y}
    );
}

/// Scale-relative orient2d collinearity bound for UV segment `a-b` of squared length `len2`.
double uv_collinear_tol(const Vertex2D& a, const Vertex2D& b, double len2) {

    const double scale = std::max({
        1.0,
        std::abs(a.x),
        std::abs(a.y),
        std::abs(b.x),
        std::abs(b.y)
    });

    return std::max({
        1e-20,
        1e-12 * len2,
        1e-13 * scale * std::sqrt(len2)
    });
}

bool Delaunay2D::on_constraint(double x, double y) const {

    const int ti = locate(x, y, last_found);

    if (ti < 0 || !triangles[ti].alive)
        return false;

    const Triangle& tri = triangles[ti];

    for (int k = 0; k < 3; ++k) {
        if (!tri.constrained[k])
            continue;

        const Vertex2D& a = vertices[tri.v[(k + 1) % 3]];
        const Vertex2D& b = vertices[tri.v[(k + 2) % 3]];
        const double len2 = (b.x - a.x) * (b.x - a.x) + (b.y - a.y) * (b.y - a.y);
        const double o = orient2d(
            x,
            y,
            a.x,
            a.y,
            b.x,
            b.y
        );
        const double dot = (a.x - x) * (b.x - x) + (a.y - y) * (b.y - y);

        if (std::abs(o) <= uv_collinear_tol(a, b, len2) && dot <= 1e-12 * len2)
            return true;
    }

    return false;
}

void Delaunay2D::expand_collinear_cavity(double u, double v) {

    split_constraints_.clear();
    ++visit_epoch_;

    for (int ti : bad_)
        visit_stamp_[ti] = visit_epoch_;

    bool added = true;

    while (added) {
        added = false;
        const size_t count = bad_.size();

        for (size_t idx = 0; idx < count; ++idx) {
            const int ti = bad_[idx];
            const Triangle& tri = triangles[ti];

            for (int k = 0; k < 3; ++k) {
                const int nb = tri.adj[k];

                if (nb < 0 || !triangles[nb].alive || visit_stamp_[nb] == visit_epoch_)
                    continue;

                const int e0 = tri.v[(k + 1) % 3];
                const int e1 = tri.v[(k + 2) % 3];
                const double dx = vertices[e1].x - vertices[e0].x;
                const double dy = vertices[e1].y - vertices[e0].y;
                const double len2 = dx * dx + dy * dy;
                const double col_tol = uv_collinear_tol(vertices[e0], vertices[e1], len2);
                const double o = orient2d(
                    u,
                    v,
                    vertices[e0].x,
                    vertices[e0].y,
                    vertices[e1].x,
                    vertices[e1].y
                );
                const double dot = (vertices[e0].x - u) * (vertices[e1].x - u) +
                    (vertices[e0].y - v) * (vertices[e1].y - v);

                if (std::abs(o) > col_tol || dot > 1e-12 * len2)
                    continue;

                if (tri.constrained[k])
                    split_constraints_.push_back({e0, e1});

                visit_stamp_[nb] = visit_epoch_;
                bad_.push_back(nb);
                added = true;
            }
        }
    }
}

void Delaunay2D::prune_non_star_cavity(int start, double u, double v) {

    ++visit_epoch_;

    for (int ti : bad_)
        visit_stamp_[ti] = visit_epoch_;

    bool removed = true;

    while (removed && bad_.size() > 1) {
        removed = false;

        for (size_t idx = 0; idx < bad_.size(); ++idx) {
            const int ti = bad_[idx];

            if (ti < 0 || ti == start)
                continue;

            const Triangle& tri = triangles[ti];
            bool bad_wall = false;

            for (int k = 0; k < 3; ++k) {
                const int nb = tri.adj[k];

                if (nb >= 0 && visit_stamp_[nb] == visit_epoch_)
                    continue;

                const int e0 = tri.v[(k + 1) % 3];
                const int e1 = tri.v[(k + 2) % 3];
                const double o = orient2d(
                    u,
                    v,
                    vertices[e0].x,
                    vertices[e0].y,
                    vertices[e1].x,
                    vertices[e1].y
                );

                if (o <= 0.0) {
                    bad_wall = true;
                    break;
                }
            }

            if (bad_wall) {
                visit_stamp_[ti] = 0;
                bad_[idx] = -1;
                removed = true;
            }
        }

        if (removed)
            std::erase(bad_, -1);
    }
}

void Delaunay2D::collect_cavity(int start, double x, double y) {

    ++visit_epoch_;

    if ((int)visit_stamp_.size() < (int)triangles.size() + 64)
        visit_stamp_.resize(triangles.size() + 64, 0);

    bad_.clear();

    if (start >= 0 && triangles[start].alive) {
        bad_.push_back(start);
        visit_stamp_[start] = visit_epoch_;
    }

    for (size_t front = 0; front < bad_.size(); ++front) {
        const int ti = bad_[front];

        if (!triangles[ti].alive || (front > 0 && !circumcircle_contains(ti, x, y))) {
            bad_[front] = -1;
            continue;
        }

        for (int k = 0; k < 3; ++k) {
            const int nb = triangles[ti].adj[k];

            if (triangles[ti].constrained[k] || nb < 0 || visit_stamp_[nb] == visit_epoch_)
                continue;

            visit_stamp_[nb] = visit_epoch_;
            bad_.push_back(nb);
        }
    }

    std::erase(bad_, -1);

    if (!bad_.empty()) {
        prune_non_star_cavity(start, x, y);
        expand_collinear_cavity(x, y);
    }
}

void Delaunay2D::cavity_polygon() {

    polygon_.clear();
    ++visit_epoch_;

    for (int ti : bad_)
        visit_stamp_[ti] = visit_epoch_;

    for (int ti : bad_) {
        const Triangle& tri = triangles[ti];

        for (int k = 0; k < 3; ++k) {
            const int nb = tri.adj[k];

            if (nb < 0 || visit_stamp_[nb] != visit_epoch_)
                polygon_.push_back({tri.v[(k + 1) % 3], tri.v[(k + 2) % 3], tri.constrained[k]});
        }
    }
}

void Delaunay2D::fill_cavity(int vi) {

    for (int ti : bad_) {
        unregister_edges(ti);
        triangles[ti].alive = false;
    }

    for (const BEdge& edge : polygon_) {
        const double dx = vertices[edge.e1].x - vertices[edge.e0].x;
        const double dy = vertices[edge.e1].y - vertices[edge.e0].y;
        const double len2 = dx * dx + dy * dy;
        const double col_tol = uv_collinear_tol(vertices[edge.e0], vertices[edge.e1], len2);
        const double o = orient2d(
            vertices[vi].x,
            vertices[vi].y,
            vertices[edge.e0].x,
            vertices[edge.e0].y,
            vertices[edge.e1].x,
            vertices[edge.e1].y
        );

        const double dot =
            (vertices[edge.e0].x - vertices[vi].x) * (vertices[edge.e1].x - vertices[vi].x) +
            (vertices[edge.e0].y - vertices[vi].y) * (vertices[edge.e1].y - vertices[vi].y);

        if (o == 0.0 || (std::abs(o) <= col_tol && dot <= 1e-12 * len2))
            continue;

        const int new_ti = (int)triangles.size();
        Triangle nt;
        nt.v[0] = vi;

        if (o > 0) {
            nt.v[1] = edge.e0;
            nt.v[2] = edge.e1;
        } else {
            nt.v[1] = edge.e1;
            nt.v[2] = edge.e0;
        }

        nt.constrained[0] = edge.constrained;
        triangles.push_back(nt);
        register_edges(new_ti);
    }

    for (const std::pair<int, int>& sc : split_constraints_) {
        mark_edge(vi, sc.first);
        mark_edge(vi, sc.second);
    }
}

bool Delaunay2D::insert_constraint(int v0, int v1) {

    if (v0 == v1 || constrain_existing(v0, v1))
        return true;

    const int start_ti = first_triangle_at(v0);

    if (start_ti < 0)
        return false;

    int ivl = -1;
    int ivr = -1;
    int split_v = -1;
    const int it = first_crossed(
        start_ti,
        v0,
        v1,
        ivl,
        ivr,
        split_v
    );

    if (split_v >= 0)
        return insert_constraint(v0, split_v) && insert_constraint(split_v, v1);

    if (it < 0)
        return false;

    std::vector<int> poly_l = {v0, ivl};
    std::vector<int> poly_r = {v0, ivr};
    std::vector<int> intersected = {it};
    walk_crossed(
        v0,
        v1,
        ivl,
        ivr,
        poly_l,
        poly_r,
        intersected,
        split_v
    );

    if (split_v >= 0)
        return insert_constraint(v0, split_v) && insert_constraint(split_v, v1);

    if (!has_vertex(intersected.back(), v1))
        return false;

    poly_l.push_back(v1);
    poly_r.push_back(v1);
    retriangulate(
        v0,
        v1,
        poly_l,
        poly_r,
        intersected
    );

    return constrain_existing(v0, v1);
}

bool Delaunay2D::constrain_existing(int v0, int v1) {

    const int start = first_triangle_at(v0);

    for (int way = 1; way <= 2 && start >= 0; ++way)
        for (int ti = start, steps = 0; ti >= 0 && triangles[ti].alive && steps < 4096; ++steps) {
            const int at = vertex_index(ti, v0);

            for (int j = 0; j < 3; ++j) {
                if (j == at || triangles[ti].v[j] != v1)
                    continue;

                const int edge = 3 - at - j;
                triangles[ti].constrained[edge] = true;
                const int nb = triangles[ti].adj[edge];

                if (nb >= 0 && triangles[nb].alive)
                    for (int kk = 0; kk < 3; ++kk)
                        if (triangles[nb].adj[kk] == ti) {
                            triangles[nb].constrained[kk] = true;
                            break;
                        }

                return true;
            }

            ti = triangles[ti].adj[(at + way) % 3];

            if (ti == start)
                break;
        }

    return false;
}

int Delaunay2D::first_triangle_at(int v) const {

    if (v < (int)incident_.size() && incident_[v] >= 0 && triangles[incident_[v]].alive &&
        has_vertex(incident_[v], v))
        return incident_[v];

    for (int ti = 0; ti < (int)triangles.size(); ++ti)
        if (triangles[ti].alive && has_vertex(ti, v))
            return ti;

    return -1;
}

bool Delaunay2D::collinear_between(int v0, int v1, int candidate) const {

    if (candidate == v0 || candidate == v1)
        return false;

    const double dx = vertices[v1].x - vertices[v0].x;
    const double dy = vertices[v1].y - vertices[v0].y;
    const double len2 = dx * dx + dy * dy;
    const double cx = vertices[candidate].x - vertices[v0].x;
    const double cy = vertices[candidate].y - vertices[v0].y;
    const double dot = cx * dx + cy * dy;

    if (!(dot > 0.0 && dot < len2))
        return false;

    const double o = orient2d(
        vertices[v0].x,
        vertices[v0].y,
        vertices[v1].x,
        vertices[v1].y,
        vertices[candidate].x,
        vertices[candidate].y
    );

    return std::abs(o) <= uv_collinear_tol(vertices[v0], vertices[v1], len2);
}

int Delaunay2D::check_crossed_triangle(
    int ti,
    int v0,
    int v1,
    int& ivl,
    int& ivr,
    int& split_v
) const {

    const Triangle& t = triangles[ti];
    const int k_v0 = vertex_index(ti, v0);

    if (k_v0 < 0)
        return -1;

    const int ip2 = t.v[(k_v0 + 1) % 3];
    const int ip1 = t.v[(k_v0 + 2) % 3];

    if (collinear_between(v0, v1, ip1)) {
        split_v = ip1;
        return -2;
    }

    if (collinear_between(v0, v1, ip2)) {
        split_v = ip2;
        return -2;
    }

    const double op2 = orient2d(
        vertices[v0].x,
        vertices[v0].y,
        vertices[v1].x,
        vertices[v1].y,
        vertices[ip2].x,
        vertices[ip2].y
    );
    const double op1 = orient2d(
        vertices[v0].x,
        vertices[v0].y,
        vertices[v1].x,
        vertices[v1].y,
        vertices[ip1].x,
        vertices[ip1].y
    );

    if (op2 < 0.0 && op1 > 0.0) {
        ivl = ip1;
        ivr = ip2;
        return ti;
    }

    return -1;
}

int Delaunay2D::first_crossed(
    int start_ti,
    int v0,
    int v1,
    int& ivl,
    int& ivr,
    int& split_v
) const {

    const int walk_guard = (int)triangles.size() + 4;

    for (int way = 1; way <= 2; ++way) {
        int ti = start_ti;

        for (int g = 0; g < walk_guard && ti >= 0 && triangles[ti].alive; ++g) {
            const int hit = check_crossed_triangle(
                ti,
                v0,
                v1,
                ivl,
                ivr,
                split_v
            );

            if (hit != -1)
                return hit;

            const int k_v0 = vertex_index(ti, v0);
            ti = triangles[ti].adj[(k_v0 + way) % 3];

            if (ti == start_ti)
                break;
        }
    }

    for (int ti = 0; ti < (int)triangles.size(); ++ti) {
        if (!triangles[ti].alive || !has_vertex(ti, v0))
            continue;

        const int hit = check_crossed_triangle(
            ti,
            v0,
            v1,
            ivl,
            ivr,
            split_v
        );

        if (hit != -1)
            return hit;
    }

    return -1;
}

void Delaunay2D::walk_crossed(
    int v0,
    int v1,
    int ivl,
    int ivr,
    std::vector<int>& poly_l,
    std::vector<int>& poly_r,
    std::vector<int>& intersected,
    int& split_v
) const {

    const Vertex2D& a = vertices[v0];
    const Vertex2D& b = vertices[v1];
    const int cross_guard = (int)triangles.size() * 2 + 8;
    int iv = v0;
    int cur_it = intersected[0];

    for (int g = 0; g < cross_guard && !has_vertex(cur_it, v1); ++g) {
        const int k_iv = vertex_index(cur_it, iv);

        if (k_iv < 0)
            break;

        const int i_topo = triangles[cur_it].adj[k_iv];

        if (i_topo < 0 || !triangles[i_topo].alive)
            break;

        const int i_vopo = opposite_vertex(i_topo, cur_it);

        if (i_vopo < 0)
            break;

        if (collinear_between(v0, v1, i_vopo)) {
            split_v = i_vopo;
            return;
        }

        const double o = orient2d(
            a.x,
            a.y,
            b.x,
            b.y,
            vertices[i_vopo].x,
            vertices[i_vopo].y
        );

        if (o < 0) {
            if (i_vopo != v1)
                poly_r.push_back(i_vopo);

            iv = ivr;
            ivr = i_vopo;
        } else {
            if (i_vopo != v1)
                poly_l.push_back(i_vopo);

            iv = ivl;
            ivl = i_vopo;
        }

        intersected.push_back(i_topo);
        cur_it = i_topo;
    }
}

void Delaunay2D::retriangulate(
    int v0,
    int v1,
    const std::vector<int>& poly_l,
    const std::vector<int>& poly_r,
    const std::vector<int>& intersected
) {

    for (int ti : intersected) {
        unregister_edges(ti);
        triangles[ti].alive = false;
    }

    const int first_new = (int)triangles.size();

    triangulate_chain(poly_l);
    triangulate_chain(poly_r);
    inherit_constraints(first_new);
    mark_edge(v0, v1);
}

size_t Delaunay2D::chain_apex(const std::vector<int>& chain, size_t first, size_t last) const {

    const Vertex2D& a = vertices[chain[first]];
    const Vertex2D& b = vertices[chain[last]];
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    const double col_tol = uv_collinear_tol(a, b, dx * dx + dy * dy);
    size_t apex = last;

    for (size_t i = first + 1; i < last; ++i) {
        const Vertex2D& p = vertices[chain[i]];

        if (std::abs(orient2d(
            a.x,
            a.y,
            b.x,
            b.y,
            p.x,
            p.y
        )) <= col_tol)
            continue;

        if (apex == last ||
            circle_holds(
                a,
                b,
                vertices[chain[apex]],
                p
            ))
            apex = i;
    }

    return apex;
}

void Delaunay2D::triangulate_chain(const std::vector<int>& chain) {

    std::vector<std::pair<size_t, size_t>> stack = {{0, chain.size() - 1}};
    std::vector<std::array<int, 3>> found;

    while (!stack.empty()) {
        const std::pair<size_t, size_t> base = stack.back();
        stack.pop_back();

        if (base.second - base.first < 2)
            continue;

        const size_t apex = chain_apex(chain, base.first, base.second);

        if (apex == base.second)
            continue;

        found.push_back({chain[base.first], chain[base.second], chain[apex]});
        stack.push_back({base.first, apex});
        stack.push_back({apex, base.second});
    }

    for (size_t k = found.size(); k > 0; --k)
        add_triangle(found[k - 1][0], found[k - 1][1], found[k - 1][2]);
}

void Delaunay2D::inherit_constraints(int first_new) {

    for (int new_ti = first_new; new_ti < (int)triangles.size(); ++new_ti) {
        if (!triangles[new_ti].alive)
            continue;

        Triangle& nt = triangles[new_ti];

        for (int k = 0; k < 3; ++k) {
            const int nb = nt.adj[k];

            if (nb < 0 || nb >= first_new || !triangles[nb].alive)
                continue;

            const Triangle& nb_t = triangles[nb];

            for (int kk = 0; kk < 3; ++kk)
                if (nb_t.adj[kk] == new_ti && nb_t.constrained[kk]) {
                    nt.constrained[k] = true;
                    break;
                }
        }
    }
}

void Delaunay2D::mark_edge(int v0, int v1) {

    for (Triangle& tri : triangles) {
        if (!tri.alive)
            continue;

        for (int k = 0; k < 3; ++k) {
            const int e0 = tri.v[(k + 1) % 3];
            const int e1 = tri.v[(k + 2) % 3];

            if ((e0 == v0 && e1 == v1) || (e0 == v1 && e1 == v0))
                tri.constrained[k] = true;
        }
    }
}

void Delaunay2D::add_triangle(int pa, int pb, int pc) {

    const double o = orient2d(
        vertices[pa].x,
        vertices[pa].y,
        vertices[pb].x,
        vertices[pb].y,
        vertices[pc].x,
        vertices[pc].y
    );

    if (o == 0.0)
        return;

    Triangle nt;
    nt.v[0] = pa;

    if (o > 0) {
        nt.v[1] = pb;
        nt.v[2] = pc;
    } else {
        nt.v[1] = pc;
        nt.v[2] = pb;
    }

    const int new_ti = (int)triangles.size();
    triangles.push_back(nt);
    register_edges(new_ti);
}

void Delaunay2D::cleanup() {

    for (Triangle& tri : triangles) {
        if (!tri.alive)
            continue;

        for (int k = 0; k < 3; ++k)
            if (tri.v[k] == super_v[0] || tri.v[k] == super_v[1] || tri.v[k] == super_v[2]) {
                unregister_edges((int)(&tri - &triangles[0]));
                tri.alive = false;
                break;
            }
    }

    last_found = 0;

    for (int i = 0; i < (int)triangles.size(); ++i)
        if (triangles[i].alive) {
            last_found = i;
            break;
        }
}

std::vector<std::array<int, 3>> Delaunay2D::get_triangles() const {

    std::vector<std::array<int, 3>> result;

    for (const Triangle& tri : triangles) {
        if (!tri.alive)
            continue;

        const double o = orient2d(
            vertices[tri.v[0]].x,
            vertices[tri.v[0]].y,
            vertices[tri.v[1]].x,
            vertices[tri.v[1]].y,
            vertices[tri.v[2]].x,
            vertices[tri.v[2]].y
        );

        if (o > 0)
            result.push_back({tri.v[0], tri.v[1], tri.v[2]});
        else
            result.push_back({tri.v[0], tri.v[2], tri.v[1]});
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Triangulation
// ═══════════════════════════════════════════════════════════════════════════
/// Loop polygon in UV before refinement, without the closing repeat.
std::vector<Point> loop_points(const NurbsCurve& crv) {

    std::vector<Point> raw;

    if (crv.degree() <= 1 && !crv.is_rational()) {
        for (int i = 0; i < crv.cv_count(); ++i)
            raw.push_back(crv.get_cv(i));
    } else {
        const int n = std::min(std::max(crv.cv_count() * 4, 16), 2048);
        raw = crv.divide_by_count(n).first;
    }

    while (raw.size() > 1) {
        const double dx = raw.front()[0] - raw.back()[0];
        const double dy = raw.front()[1] - raw.back()[1];

        if (dx * dx + dy * dy < 1e-20)
            raw.pop_back();
        else
            break;
    }

    return raw;
}

/// Append the UV points of an edge without its end, halved up to six times until within deflection.
void subdivide_edge(
    const NurbsSurface& srf,
    const Point& start,
    const Point& end,
    double deflection,
    std::vector<Point>& out
) {

    std::vector<std::tuple<Point, Point, int>> stack = {{start, end, 0}};

    while (!stack.empty()) {
        Point a;
        Point b;
        int depth;
        std::tie(a, b, depth) = stack.back();
        stack.pop_back();
        const double mu = (a[0] + b[0]) * 0.5;
        const double mv = (a[1] + b[1]) * 0.5;
        const Point pa = srf.point_at(a[0], a[1]);
        const Point pm = srf.point_at(mu, mv);
        const Vector edge = srf.point_at(b[0], b[1]) - pa;
        const double l2 = edge.magnitude_squared();
        double dev = 0.0;

        if (l2 > 1e-30) {
            const double t = (pm - pa).dot(edge) / l2;
            dev = std::sqrt((pm - (pa + edge * t)).magnitude_squared());
        } else {
            dev = std::sqrt((pm - pa).magnitude_squared());
        }

        if (dev > deflection && depth < 6) {
            stack.push_back({Point(mu, mv, 0.0), b, depth + 1});
            stack.push_back({a, Point(mu, mv, 0.0), depth + 1});
        } else {
            out.push_back(a);
        }
    }
}

/// True when the normal turns across a knot line, which arcs of a sphere do not.
bool turns_across(const NurbsSurface& surface, int dir, double knot) {

    const std::pair<double, double> span = surface.domain(dir);
    const std::pair<double, double> along = surface.domain(1 - dir);
    const double step = 1e-7 * (span.second - span.first);

    for (int k = 0; k < 9; ++k) {
        const double w = along.first + (k + 0.5) / 9 * (along.second - along.first);
        Vector normals[2];
        bool defined = true;

        for (int side = 0; side < 2; ++side) {
            double off;

            if (side)
                off = step;
            else
                off = -step;

            const std::array<double, 2> uv = on_line(dir, knot + off, w);
            const std::vector<Vector> d = surface.evaluate(uv[0], uv[1], 1);
            normals[side] = d[1].cross(d[2]);
            defined = defined && normals[side].normalize_self();
        }

        if (defined && normals[0].dot(normals[1]) < 1 - 1e-8)
            return true;
    }

    return false;
}

/// Interior knots per direction across which the normal turns: the creases of the surface.
std::array<std::vector<double>, 2> find_crease_knots(const NurbsSurface& surface) {

    std::array<std::vector<double>, 2> crease_knots;

    for (int dir = 0; dir < 2; ++dir) {
        const std::pair<double, double> domain = surface.domain(dir);
        const std::vector<double>& knots = surface.m_nurbsknot[dir];

        for (double knot : knots) {
            if (knot <= domain.first || knot >= domain.second ||
                std::find(crease_knots[dir].begin(), crease_knots[dir].end(), knot) !=
                crease_knots[dir].end())
                continue;

            if (std::count(knots.begin(), knots.end(), knot) >= surface.degree(dir) &&
                turns_across(surface, dir, knot))
                crease_knots[dir].push_back(knot);
        }
    }

    return crease_knots;
}

/// UV bounds (umin, vmin, umax, vmax) of a loop polygon.
std::array<double, 4> loop_bounds(const std::vector<Point>& pts) {

    std::array<double, 4> bounds = {1e30, 1e30, -1e30, -1e30};

    for (const Point& p : pts) {
        if (p[0] < bounds[0])
            bounds[0] = p[0];

        if (p[1] < bounds[1])
            bounds[1] = p[1];

        if (p[0] > bounds[2])
            bounds[2] = p[0];

        if (p[1] > bounds[3])
            bounds[3] = p[1];
    }

    return bounds;
}

/// Constrain loop edge i in pieces cut where it crosses crease knot lines, and record them.
void insert_loop_edge(
    Delaunay2D& dt,
    const std::vector<Point>& pts,
    const std::vector<int>& vis,
    size_t li,
    size_t i,
    const std::array<std::vector<double>, 2>& crease_knots,
    std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals
) {

    const size_t j = (i + 1) % vis.size();
    std::vector<std::pair<double, int>> events = {{0.0, vis[i]}, {1.0, vis[j]}};

    for (int dir = 0; dir < 2; ++dir) {
        const double delta = pts[j][dir] - pts[i][dir];

        if (delta == 0.0)
            continue;

        for (double knot : crease_knots[dir]) {
            const double t = (knot - pts[i][dir]) / delta;

            if (t <= 0.0 || t >= 1.0)
                continue;

            double uv[2] = {
                pts[i][0] + t * (pts[j][0] - pts[i][0]),
                pts[i][1] + t * (pts[j][1] - pts[i][1])
            };
            uv[dir] = knot;
            const int vi = dt.insert(uv[0], uv[1]);

            if (vi < 0)
                throw std::runtime_error("Trim triangulation could not insert a crease crossing");

            boundary_intervals[vi] = {li, i, t};

            events.push_back({t, vi});
        }
    }

    std::sort(events.begin(), events.end());

    for (size_t k = 1; k < events.size(); ++k)
        if (events[k - 1].second >= 0 && events[k].second >= 0 &&
            events[k - 1].second != events[k].second)
            if (!dt.insert_constraint(events[k - 1].second, events[k].second))
                throw std::runtime_error(
                    "Trim triangulation could not preserve a boundary constraint"
                );
}

/// Insert each loop's vertices, then constrain its edges; the vertex index of every loop sample.
std::vector<std::vector<int>> insert_loops(
    Delaunay2D& dt,
    const std::vector<std::vector<Point>>& loops_uv,
    const std::array<std::vector<double>, 2>& crease_knots,
    std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals
) {

    std::vector<std::vector<int>> loop_vids;

    for (size_t li = 0; li < loops_uv.size(); ++li) {
        std::vector<int> vis;

        for (const Point& p : loops_uv[li]) {
            const int vertex = dt.insert(p[0], p[1]);

            if (vertex < 0)
                throw std::runtime_error("Trim triangulation could not insert a boundary vertex");

            vis.push_back(vertex);
        }

        for (size_t i = 0; i < vis.size(); ++i)
            insert_loop_edge(
                dt,
                loops_uv[li],
                vis,
                li,
                i,
                crease_knots,
                boundary_intervals
            );

        loop_vids.push_back(vis);
    }

    return loop_vids;
}

/// A knot line of the surface along which its normal jumps.
struct CreaseLine {
    const NurbsSurface& surface; // The surface.
    const std::array<std::vector<double>, 2>& crease_knots; // All crease knots per direction.
    int dir; // Direction whose knot it is.
    double knot; // The knot.
    double deflection; // Greatest distance of a chord from the line.
    double cos_max_angle; // Cosine of the greatest turn of the normal.

    /// UV point at a parameter along the line.
    std::array<double, 2> at(double along) const {

        std::array<double, 2> uv = {knot, knot};
        uv[1 - dir] = along;

        return uv;
    }

    /// True when the line leaves its chord or the normals on either side of it turn too far.
    bool needs_station(double low, double high) const {

        const std::array<double, 2> a = at(low);
        const std::array<double, 2> b = at(high);
        const std::array<double, 2> m = at((low + high) * 0.5);
        const Point pa = surface.point_at(a[0], a[1]);
        const Point pb = surface.point_at(b[0], b[1]);
        const Point center((pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5);

        if (surface.point_at(m[0], m[1]).distance(center) > deflection)
            return true;

        const std::pair<double, double> domain = surface.domain(dir);

        for (double side : {-1.0, 1.0}) {
            std::array<double, 2> beside = m;
            beside[dir] += side * (domain.second - domain.first) * 1e-6;
            const Vector na = crease_side_normal(
                surface,
                crease_knots,
                beside,
                a
            );
            const Vector nb = crease_side_normal(
                surface,
                crease_knots,
                beside,
                b
            );

            if (na.dot(nb) < cos_max_angle)
                return true;
        }

        return false;
    }

    /// Parameters between two on the line, in order, halved up to six times where needed.
    std::vector<double> stations(double low, double high) const {

        std::vector<double> found;
        std::vector<std::tuple<double, double, int>> stack = {{low, high, 0}};

        while (!stack.empty()) {
            const std::tuple<double, double, int> part = stack.back();
            stack.pop_back();
            const double from = std::get<0>(part);
            const double to = std::get<1>(part);
            const int depth = std::get<2>(part);

            if (depth >= 6 || !needs_station(from, to))
                continue;

            const double middle = (from + to) * 0.5;
            found.push_back(middle);
            stack.push_back({from, middle, depth + 1});
            stack.push_back({middle, to, depth + 1});
        }

        std::sort(found.begin(), found.end());

        return found;
    }

    /// Vertices of a triangulation on the line as (parameter, vertex), in order.
    std::vector<std::pair<double, int>> vertices_on(const Delaunay2D& dt) const {

        std::vector<std::pair<double, int>> nodes;

        for (size_t vi = 0; vi < dt.vertices.size(); ++vi) {
            const std::array<double, 2> uv = {dt.vertices[vi].x, dt.vertices[vi].y};

            if (uv[dir] == knot)
                nodes.push_back({uv[1 - dir], (int)vi});
        }

        std::sort(nodes.begin(), nodes.end());

        return nodes;
    }
};

/// Insert stations along a crease line, since refinement never splits a constrained edge.
void insert_stations(Delaunay2D& dt, const CreaseLine& line, const LoopRows& loops) {

    const std::vector<std::pair<double, int>> nodes = line.vertices_on(dt);

    for (size_t k = 1; k < nodes.size(); ++k) {
        const std::array<double, 2> middle = line.at((nodes[k - 1].first + nodes[k].first) * 0.5);

        if (!loops.inside(middle[0], middle[1]))
            continue;

        for (double station : line.stations(nodes[k - 1].first, nodes[k].first)) {
            const std::array<double, 2> uv = line.at(station);

            if (dt.insert(uv[0], uv[1]) < 0)
                throw std::runtime_error("Trim triangulation could not insert a crease station");
        }
    }
}

/// Constrain a crease line between consecutive vertices on it inside the loops.
void constrain_crease(Delaunay2D& dt, const CreaseLine& line, const LoopRows& loops) {

    const std::vector<std::pair<double, int>> nodes = line.vertices_on(dt);

    for (size_t k = 1; k < nodes.size(); ++k) {
        const std::array<double, 2> middle = line.at((nodes[k - 1].first + nodes[k].first) * 0.5);

        if (!loops.inside(middle[0], middle[1]))
            continue;

        if (!dt.insert_constraint(nodes[k - 1].second, nodes[k].second))
            throw std::runtime_error("Trim triangulation could not preserve a crease constraint");
    }
}

/// Insert the crossings and stations of the crease lines, then constrain the lines.
void insert_crease_lines(
    Delaunay2D& dt,
    const NurbsSurface& surface,
    const LoopRows& loops,
    const std::array<std::vector<double>, 2>& crease_knots,
    double deflection,
    double cos_max_angle
) {

    for (double u : crease_knots[0])
        for (double v : crease_knots[1])
            if (loops.inside(u, v) && dt.insert(u, v) < 0)
                throw std::runtime_error("Trim triangulation could not insert a crease vertex");

    std::vector<CreaseLine> lines;

    for (int dir = 0; dir < 2; ++dir)
        for (double knot : crease_knots[dir])
            lines.push_back({surface, crease_knots, dir, knot, deflection, cos_max_angle});

    for (const CreaseLine& line : lines)
        insert_stations(dt, line, loops);

    for (const CreaseLine& line : lines)
        constrain_crease(dt, line, loops);
}

/// Drop the super triangle and every triangle whose centroid lies outside the loops.
void trim_outside(Delaunay2D& dt, const LoopRows& loops) {

    dt.cleanup();

    for (Triangle& tri : dt.triangles) {
        if (!tri.alive)
            continue;

        const double cu = (dt.vertices[tri.v[0]].x + dt.vertices[tri.v[1]].x +
            dt.vertices[tri.v[2]].x) /
            3.0;
        const double cv = (dt.vertices[tri.v[0]].y + dt.vertices[tri.v[1]].y +
            dt.vertices[tri.v[2]].y) /
            3.0;

        if (!loops.inside(cu, cv))
            tri.alive = false;
    }
}

/// The constrained sides of the live triangulation, as vertex pairs in increasing order.
std::set<std::pair<int, int>> constrained_sides(const Delaunay2D& dt) {

    std::set<std::pair<int, int>> sides;

    for (const Triangle& tri : dt.triangles)
        if (tri.alive)
            for (int k = 0; k < 3; ++k)
                if (tri.constrained[k])
                    sides.insert(std::minmax(tri.v[(k + 1) % 3], tri.v[(k + 2) % 3]));

    return sides;
}

/// Corner of a triangle that is on neither of two vertices.
int third_corner(const std::array<int, 3>& tri, int a, int b) {

    for (int k = 0; k < 2; ++k)
        if (tri[k] != a && tri[k] != b)
            return tri[k];

    return tri[2];
}

/// True when `surface` collapses to a point along at least one boundary side.
bool has_singular_pole(const NurbsSurface& surface) {

    for (int side = 0; side < 4; ++side)
        if (surface.is_singular(side))
            return true;

    return false;
}

/// Flips of free edges that make triangles Delaunay on the surface instead of in UV.
struct SurfaceFlips {
    const Delaunay2D& dt; // The triangulation in UV.
    const NurbsSurface& surface; // The curved surface.
    const std::vector<Point>& points; // Surface point per vertex.
    std::vector<std::array<int, 3>>& tris; // The triangles to change.
    double deflection; // Chord deflection bound.
    double cos_max_angle; // Cosine of the normal tilt bound.
    bool has_poles; // Whether `surface` has a singular pole boundary.
    std::set<std::pair<int, int>> fixed; // Constrained edges, which stay.
    std::unordered_map<int64_t, size_t> owner = {}; // Triangle on the left of each directed edge.
    std::vector<std::pair<int, int>> queue = {}; // Edges still to test.

    SurfaceFlips(
        const Delaunay2D& dt,
        const NurbsSurface& surface,
        const std::vector<Point>& points,
        std::vector<std::array<int, 3>>& tris,
        double deflection,
        double cos_max_angle
    )
        : dt(dt),
        surface(surface),
        points(points),
        tris(tris),
        deflection(deflection),
        cos_max_angle(cos_max_angle),
        has_poles(has_singular_pole(surface)),
        fixed(constrained_sides(dt)) {
    }

    /// Key of a directed edge.
    static int64_t edge(int from, int to) {
        return (static_cast<int64_t>(from) << 32) | static_cast<uint32_t>(to);
    }

    /// Angle at a corner between two others, -1 when it has none.
    double angle(int apex, int a, int b) const {

        Vector first = points[a] - points[apex];
        Vector second = points[b] - points[apex];

        if (!first.normalize_self() || !second.normalize_self())
            return -1.0;

        return std::acos(std::clamp(first.dot(second), -1.0, 1.0));
    }

    /// True when three vertices run counter-clockwise in UV.
    bool ccw(int a, int b, int c) const {

        const Vertex2D& p = dt.vertices[a];
        const Vertex2D& q = dt.vertices[b];
        const Vertex2D& r = dt.vertices[c];

        return Delaunay2D::orient2d(
            p.x,
            p.y,
            q.x,
            q.y,
            r.x,
            r.y
        ) > 0;
    }

    /// Normal of a triangle on the surface points, twice its area long.
    Vector facing(int p, int q, int r) const {
        return (points[q] - points[p]).cross(points[r] - points[p]);
    }

    /// Record a triangle as the owner of its edges.
    void claim(size_t t) {

        for (int k = 0; k < 3; ++k)
            owner[edge(tris[t][k], tris[t][(k + 1) % 3])] = t;
    }

    /// Forget the owners of a triangle's edges.
    void release(size_t t) {

        for (int k = 0; k < 3; ++k)
            owner.erase(edge(tris[t][k], tris[t][(k + 1) % 3]));
    }

    /// UV midpoint of edge (p, q).
    std::array<double, 2> edge_midpoint_uv(int p_idx, int q_idx) const {

        const Vertex2D& p = dt.vertices[p_idx];
        const Vertex2D& q = dt.vertices[q_idx];

        return {0.5 * (p.x + q.x), 0.5 * (p.y + q.y)};
    }

    /// True when the flipped diagonal cd stays within surface chord and normal bounds.
    bool suits_surface(
        int a,
        int b,
        int c,
        int d,
        const Vector& before
    ) const {

        if (has_poles)
            return true;

        const std::array<double, 2> m_ab = edge_midpoint_uv(a, b);
        const std::array<double, 2> m_cd = edge_midpoint_uv(c, d);
        const Point mid_ab = points[a] + (points[b] - points[a]) * 0.5;
        const Point mid_cd = points[c] + (points[d] - points[c]) * 0.5;
        const double sag_ab = surface.point_at(m_ab[0], m_ab[1]).distance(mid_ab);
        const std::vector<Vector> eval_cd = surface.evaluate(m_cd[0], m_cd[1], 1);
        const Point surf_cd(eval_cd[0][0], eval_cd[0][1], eval_cd[0][2]);
        const double sag_cd = surf_cd.distance(mid_cd);

        if (sag_cd > std::max(sag_ab * 1.05, deflection))
            return false;

        Vector n_cd = eval_cd[2].cross(eval_cd[1]);

        if (!n_cd.normalize_self())
            return true;

        if (n_cd.dot(before) < 0.0)
            n_cd.reverse();

        Vector n1 = facing(c, a, d);
        Vector n2 = facing(d, b, c);

        if (!n1.normalize_self() || !n2.normalize_self())
            return false;

        const double min_after = std::min(n1.dot(n_cd), n2.dot(n_cd));
        Vector b1 = facing(a, b, c);
        Vector b2 = facing(b, a, d);
        double min_before = -1.0;

        if (b1.normalize_self() && b2.normalize_self())
            min_before = std::min(b1.dot(n_cd), b2.dot(n_cd));

        if (min_after > min_before + 1e-6)
            return true;

        if (sag_cd > sag_ab * 1.05 + 1e-12) {
            const Vector nc = surface.normal_at(dt.vertices[c].x, dt.vertices[c].y);
            const Vector nd = surface.normal_at(dt.vertices[d].x, dt.vertices[d].y);

            if (nc.magnitude_squared() > 0.5 && nd.magnitude_squared() > 0.5 &&
                nc.dot(nd) < cos_max_angle)
                return false;
        }

        return min_after >= cos_max_angle;
    }

    /// True when the edge ab is better as cd by its opposite angles, with no triangle turned over.
    bool improves(
        int a,
        int b,
        int c,
        int d
    ) const {

        const double gamma = angle(c, a, b);
        const double delta = angle(d, b, a);

        if (gamma < 0 || delta < 0 || gamma + delta <= std::numbers::pi * (1 + 1e-9))
            return false;

        if (!ccw(c, a, d) || !ccw(d, b, c) || angle(a, c, d) < 0 || angle(b, d, c) < 0)
            return false;

        const Vector before = facing(a, b, c) + facing(b, a, d);

        if (facing(c, a, d).dot(before) <= 0 || facing(d, b, c).dot(before) <= 0)
            return false;

        return suits_surface(
            a,
            b,
            c,
            d,
            before
        );
    }

    /// Test an edge and flip it where that improves its two triangles.
    void test(int a, int b) {

        const std::unordered_map<int64_t, size_t>::const_iterator first = owner.find(edge(a, b));
        const std::unordered_map<int64_t, size_t>::const_iterator second = owner.find(edge(b, a));

        if (first == owner.end() || second == owner.end() || fixed.count(std::minmax(a, b)))
            return;

        const size_t i1 = first->second;
        const size_t i2 = second->second;
        const int c = third_corner(tris[i1], a, b);
        const int d = third_corner(tris[i2], a, b);

        if (!improves(
            a,
            b,
            c,
            d
        ))
            return;

        release(i1);
        release(i2);
        tris[i1] = {c, a, d};
        tris[i2] = {d, b, c};
        claim(i1);
        claim(i2);
        queue.push_back(std::minmax(a, c));
        queue.push_back(std::minmax(c, b));
        queue.push_back(std::minmax(b, d));
        queue.push_back(std::minmax(d, a));
    }

    /// Flip until no edge improves or the budget is used up.
    void run() {

        for (size_t t = 0; t < tris.size(); ++t)
            claim(t);

        for (const std::array<int, 3>& tri : tris)
            for (int k = 0; k < 3; ++k)
                queue.push_back(std::minmax(tri[k], tri[(k + 1) % 3]));

        for (size_t budget = 10 * tris.size() + 100; !queue.empty() && budget > 0; --budget) {
            const std::pair<int, int> next = queue.back();
            queue.pop_back();
            test(next.first, next.second);
        }
    }
};

/// Flip the free edges to suit the surface, which removes needles near poles.
void flip_to_surface(
    const Delaunay2D& dt,
    const NurbsSurface& surface,
    const std::vector<Point>& points,
    std::vector<std::array<int, 3>>& tris,
    double deflection,
    double cos_max_angle
) {
    SurfaceFlips(
        dt,
        surface,
        points,
        tris,
        deflection,
        cos_max_angle
    ).run();
}

/// True when two corners of a triangle are one point, as along a pole line.
bool is_collapsed(const std::array<Point, 3>& corners) {

    for (int k = 0; k < 3; ++k) {
        const double side = corners[k].distance(corners[(k + 1) % 3]);

        if (side <= 1e-9 * corners[k].distance(corners[(k + 2) % 3]))
            return true;
    }

    return false;
}

/// True when a flat triangle leaves the surface or tilts from its normal at a sample.
bool off_surface(
    const NurbsSurface& surface,
    const std::array<std::array<double, 2>, 3>& uv,
    const std::array<Point, 3>& corners,
    double deflection,
    double cos_max_angle
) {

    if (is_collapsed(corners))
        return false;

    Vector plane = (corners[1] - corners[0]).cross(corners[2] - corners[0]);

    if (!plane.normalize_self())
        return false;

    const double third = 1.0 / 3.0;
    const std::array<std::array<double, 3>, 7> weights = {
        {
            {1, 0, 0},
            {0, 1, 0},
            {0, 0, 1},
            {.5, .5, 0},
            {0, .5, .5},
            {.5, 0, .5},
            {third, third, third}
        }
    };

    for (const std::array<double, 3>& w : weights) {
        double u = 0;
        double v = 0;

        for (int k = 0; k < 3; ++k) {
            const double weight = .999 * w[k] + .001 * third;
            u += weight * uv[k][0];
            v += weight * uv[k][1];
        }

        const std::vector<Vector> d = surface.evaluate(u, v, 1);

        if (std::abs((Point(d[0][0], d[0][1], d[0][2]) - corners[0]).dot(plane)) > deflection)
            return true;

        Vector normal = d[1].cross(d[2]);

        if (normal.normalize_self() && std::abs(normal.dot(plane)) < cos_max_angle)
            return true;
    }

    return false;
}

/// The parameter lines along which the surface collapses to one point, as (fixed direction, value).
std::vector<std::pair<int, double>> pole_lines(const NurbsSurface& surface) {

    std::vector<std::pair<int, double>> lines;

    for (int side = 0; side < 4; ++side)
        if (surface.is_singular(side)) {
            const int dir = 1 - side % 2;
            const std::pair<double, double> domain = surface.domain(dir);
            double at;

            if (side == 0 || side == 3)
                at = domain.first;
            else
                at = domain.second;

            lines.push_back({dir, at});
        }

    return lines;
}

/// Give a corner on a pole line the mean parameter of the other two corners.
void seat_poles(
    const std::vector<std::pair<int, double>>& lines,
    std::array<std::array<double, 2>, 3>& uv
) {

    for (const std::pair<int, double>& line : lines)
        for (int k = 0; k < 3; ++k)
            if (uv[k][line.first] == line.second && uv[(k + 1) % 3][line.first] != line.second &&
                uv[(k + 2) % 3][line.first] != line.second)
                uv[k][1 - line.first] = (uv[(k + 1) % 3][1 - line.first] +
                    uv[(k + 2) % 3][1 - line.first]) /
                    2;
}

/// A constrained side as a chord of the surface.
struct Barrier {
    std::array<Point, 2> chord; // Its ends.
    Vector normal; // Normal of the surface at its middle.
    std::array<double, 4> box; // Its UV box (umin, umax, vmin, vmax) grown by half its UV length.
    double sag; // Distance of the surface from the chord at its middle.

    /// True when a point near the side would make a thin, tilted triangle with it.
    bool blocks(
        const std::array<double, 2>& uv,
        const Point& point,
        const Vector& at,
        double slope,
        double cos_max_angle
    ) const {

        if (uv[0] < box[0] || uv[0] > box[1] || uv[1] < box[2] || uv[1] > box[3])
            return false;

        if (std::abs(at.dot(normal)) <= cos_max_angle ||
            (chord[0] - point).dot(chord[1] - point) > 0)
            return false;

        const Vector along = chord[1] - chord[0];
        const double len2 = along.magnitude_squared();
        double t = 0.5;

        if (len2 > 0.0)
            t = (point - chord[0]).dot(along) / len2;

        const double height = along.cross(point - chord[0]).magnitude();

        return 4.0 * t * (1.0 - t) * sag >
            0.25 * slope * height / std::max(std::sqrt(len2), 1e-300);
    }
};

/// The constrained sides, filed by the cells of a UV grid that their boxes cover.
struct Barriers {
    std::vector<Barrier> sides; // The sides.
    double cell = 1; // UV size of the grid cells.
    std::unordered_map<int64_t, std::vector<int>> cells; // Sides per cell.
    std::vector<int> wide; // Sides over more cells than are worth filing, checked everywhere.

    /// Key of the cell that holds a UV point.
    int64_t key(double u, double v) const {

        const int64_t column = static_cast<int64_t>(std::floor(u / cell)) << 32;

        return column ^ static_cast<int64_t>(static_cast<uint32_t>(std::floor(v / cell)));
    }

    /// Add a side between two vertices.
    void add(
        const Delaunay2D& dt,
        const NurbsSurface& surface,
        const Point& start,
        const Point& end,
        const std::pair<int, int>& side
    ) {

        const Vertex2D& a = dt.vertices[side.first];
        const Vertex2D& b = dt.vertices[side.second];
        const double mu = (a.x + b.x) / 2;
        const double mv = (a.y + b.y) / 2;
        const double sag = surface.point_at(mu, mv).distance(start + (end - start) * 0.5);
        const double reach = 0.5 * std::hypot(b.x - a.x, b.y - a.y);
        const std::array<double, 4> box = {
            std::min(a.x, b.x) - reach,
            std::max(a.x, b.x) + reach,
            std::min(a.y, b.y) - reach,
            std::max(a.y, b.y) + reach
        };
        sides.push_back({{start, end}, surface.normal_at(mu, mv), box, sag});
    }

    /// Take the median size of the boxes as the size of the cells.
    void set_cell() {

        std::vector<double> sizes;

        for (const Barrier& side : sides)
            sizes.push_back(std::max(side.box[1] - side.box[0], side.box[3] - side.box[2]));

        std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end());
        cell = std::max(sizes[sizes.size() / 2], 1e-12);
    }

    /// File a side under every cell its box covers.
    void file(int k) {

        const std::array<double, 4>& box = sides[k].box;
        const double u0 = std::floor(box[0] / cell);
        const double u1 = std::floor(box[1] / cell);
        const double v0 = std::floor(box[2] / cell);
        const double v1 = std::floor(box[3] / cell);

        if ((u1 - u0 + 1) * (v1 - v0 + 1) > 256) {
            wide.push_back(k);

            return;
        }

        for (double u = u0; u <= u1; ++u)
            for (double v = v0; v <= v1; ++v)
                cells[key((u + .5) * cell, (v + .5) * cell)].push_back(k);
    }
};

/// The constrained sides of a triangulation, ready to be asked about points near them.
Barriers barriers(
    const Delaunay2D& dt,
    const NurbsSurface& surface,
    const std::vector<Point>& points
) {

    Barriers result;

    for (const std::pair<int, int>& side : constrained_sides(dt))
        result.add(
            dt,
            surface,
            points[side.first],
            points[side.second],
            side
        );

    if (result.sides.empty())
        return result;

    result.set_cell();

    for (int k = 0; k < (int)result.sides.size(); ++k)
        result.file(k);

    return result;
}

/// True when a constrained side is too near a UV point for a new vertex there.
bool blocked(
    const Barriers& barriers,
    const NurbsSurface& surface,
    const std::array<double, 2>& uv,
    double slope,
    double cos_max_angle
) {

    const std::unordered_map<int64_t, std::vector<int>>::const_iterator filed = barriers.cells.find(
        barriers.key(uv[0], uv[1])
    );

    if (filed == barriers.cells.end() && barriers.wide.empty())
        return false;

    const Point point = surface.point_at(uv[0], uv[1]);
    const Vector normal = surface.normal_at(uv[0], uv[1]);

    for (int k : barriers.wide)
        if (barriers.sides[k].blocks(
            uv,
            point,
            normal,
            slope,
            cos_max_angle
        ))
            return true;

    if (filed == barriers.cells.end())
        return false;

    for (int k : filed->second)
        if (barriers.sides[k].blocks(
            uv,
            point,
            normal,
            slope,
            cos_max_angle
        ))
            return true;

    return false;
}

/// Tangent of an angle given by its cosine.
double tangent_of(double cosine) {
    return std::sqrt(1 - cosine * cosine) / cosine;
}

/// Append the surface points of the vertices that have none yet.
void add_surface_points(
    const Delaunay2D& dt,
    const NurbsSurface& surface,
    std::vector<Point>& points
) {

    for (size_t vi = points.size(); vi < dt.vertices.size(); ++vi)
        points.push_back(surface.point_at(dt.vertices[vi].x, dt.vertices[vi].y));
}

/// Centroid of a UV triangle.
std::array<double, 2> centroid(const std::array<std::array<double, 2>, 3>& uv) {
    return {(uv[0][0] + uv[1][0] + uv[2][0]) / 3, (uv[0][1] + uv[1][1] + uv[2][1]) / 3};
}

/// Refinement by the centroids of triangles off the surface, which stays Delaunay in UV.
struct SurfaceRefiner {
    Delaunay2D& dt; // The triangulation.
    const NurbsSurface& surface; // The surface.
    const LoopRows& loops; // The trim loops.
    double deflection; // Greatest distance from the surface.
    double cos_max_angle; // Cosine of the greatest tilt.
    std::vector<Point> points = {}; // Surface point per vertex.
    std::unordered_map<uint64_t, bool> inside = {}; // Whether a triangle lies inside the loops.
    std::unordered_map<uint64_t, bool> held = {}; // Whether a triangle holds the bounds.
    std::vector<std::pair<int, double>> poles = {}; // Pole lines of the surface.
    Barriers sides = {}; // The constrained sides, which never change here.

    /// Order-independent key of a triangle.
    static uint64_t key(std::array<int, 3> tri) {

        std::sort(tri.begin(), tri.end());

        return (static_cast<uint64_t>(tri[0]) << 42) ^ (static_cast<uint64_t>(tri[1]) << 21) ^
            static_cast<uint64_t>(tri[2]);
    }

    /// UV corners of a triangle.
    std::array<std::array<double, 2>, 3> corners_uv(const std::array<int, 3>& tri) const {

        std::array<std::array<double, 2>, 3> uv;

        for (int k = 0; k < 3; ++k)
            uv[k] = {dt.vertices[tri[k]].x, dt.vertices[tri[k]].y};

        return uv;
    }

    /// True when a triangle's centroid lies inside the loops.
    bool is_inside(const std::array<int, 3>& tri) {

        const std::pair<std::unordered_map<uint64_t, bool>::iterator, bool> found =
            inside.try_emplace(key(tri), false);

        if (found.second) {
            const std::array<double, 2> center = centroid(corners_uv(tri));
            found.first->second = loops.inside(center[0], center[1]);
        }

        return found.first->second;
    }

    /// True when a triangle is on the surface or too small for its tilt to matter.
    bool is_held(
        const std::array<int, 3>& tri,
        const std::array<std::array<double, 2>, 3>& seated
    ) {

        const std::pair<std::unordered_map<uint64_t, bool>::iterator, bool> found =
            held.try_emplace(key(tri), false);

        if (found.second) {
            const Point& a = points[tri[0]];
            const Point& b = points[tri[1]];
            const Point& c = points[tri[2]];
            const double size = std::max({a.distance(b), b.distance(c), c.distance(a)});
            found.first->second = size <= deflection / 16 ||
                !off_surface(
                    surface,
                    seated,
                    {a, b, c},
                    deflection,
                    cos_max_angle
                );
        }

        return found.first->second;
    }

    /// The triangles inside the loops, flipped to the surface.
    std::vector<std::array<int, 3>> flipped_triangles() {

        std::vector<std::array<int, 3>> tris;

        for (const std::array<int, 3>& tri : dt.get_triangles())
            if (is_inside(tri))
                tris.push_back(tri);

        flip_to_surface(
            dt,
            surface,
            points,
            tris,
            deflection,
            cos_max_angle
        );

        return tris;
    }

    /// Centroids of the triangles off the surface that no constrained side blocks.
    std::vector<std::array<double, 2>> new_points() {

        const double slope = tangent_of(cos_max_angle);
        std::vector<std::array<double, 2>> centers;

        for (const std::array<int, 3>& tri : flipped_triangles()) {
            std::array<std::array<double, 2>, 3> uv = corners_uv(tri);
            seat_poles(poles, uv);

            if (is_held(tri, uv))
                continue;

            const std::array<double, 2> center = centroid(uv);
            const double twice_area = (uv[1][0] - uv[0][0]) * (uv[2][1] - uv[0][1]) -
                (uv[2][0] - uv[0][0]) * (uv[1][1] - uv[0][1]);

            if (twice_area != 0 &&
                !blocked(
                    sides,
                    surface,
                    center,
                    slope,
                    cos_max_angle
                ))
                centers.push_back(center);
        }

        return centers;
    }

    /// Refine in rounds until no triangle asks for a point.
    void run() {

        poles = pole_lines(surface);
        add_surface_points(dt, surface, points);
        sides = barriers(dt, surface, points);

        for (int round = 0; round < 32 && dt.vertices.size() < 200000; ++round) {
            add_surface_points(dt, surface, points);
            const std::vector<std::array<double, 2>> centers = new_points();

            if (centers.empty())
                return;

            for (const std::array<double, 2>& center : centers)
                dt.insert(center[0], center[1]);
        }
    }
};

/// True when a triangle spans a crease knot line in either direction.
bool crosses_crease(
    const std::vector<std::array<int, 3>>& tris,
    const Delaunay2D& dt,
    const std::array<std::vector<double>, 2>& crease_knots
) {

    for (const std::array<int, 3>& tri : tris)
        for (int dir = 0; dir < 2; ++dir) {
            double low = INFINITY;
            double high = -INFINITY;

            for (int vi : tri) {
                const std::array<double, 2> uv = {dt.vertices[vi].x, dt.vertices[vi].y};
                const double value = uv[dir];
                low = std::min(low, value);
                high = std::max(high, value);
            }

            for (double knot : crease_knots[dir])
                if (low < knot && knot < high)
                    return true;
        }

    return false;
}

/// Triangles of a triangulation, flipped to the surface.
std::vector<std::array<int, 3>> surface_triangles(
    const Delaunay2D& dt,
    const NurbsSurface& surface,
    double deflection,
    double cos_max_angle
) {

    std::vector<Point> points;
    add_surface_points(dt, surface, points);
    std::vector<std::array<int, 3>> tris = dt.get_triangles();
    flip_to_surface(
        dt,
        surface,
        points,
        tris,
        deflection,
        cos_max_angle
    );

    return tris;
}

/// Move the loop samples beside a crease knot onto it.
void snap_to_creases(
    const NurbsSurface& surface,
    const std::array<std::vector<double>, 2>& crease_knots,
    std::vector<std::vector<Point>>& loops_uv
) {

    for (int dir = 0; dir < 2; ++dir) {
        const std::pair<double, double> domain = surface.domain(dir);
        const double reach = 1e-9 * (domain.second - domain.first);

        for (std::vector<Point>& loop : loops_uv)
            for (Point& point : loop)
                for (double knot : crease_knots[dir])
                    if (std::abs(point[dir] - knot) <= reach)
                        point[dir] = knot;
    }
}

/// Insert the interior points that lie inside the loops, off and clear of the constrained sides.
void insert_seeds(
    Delaunay2D& dt,
    const NurbsSurface& surface,
    const LoopRows& loops,
    const std::vector<Point>& interior_uv,
    double cos_max_angle
) {

    std::vector<Point> points;
    add_surface_points(dt, surface, points);
    const Barriers sides = barriers(dt, surface, points);
    const double slope = tangent_of(cos_max_angle);

    for (const Point& p : interior_uv)
        if (loops.inside(p[0], p[1]) && !dt.on_constraint(p[0], p[1]) &&
            !blocked(
                sides,
                surface,
                {p[0], p[1]},
                slope,
                cos_max_angle
            ))
            dt.insert(p[0], p[1]);
}

/// Loop and sample of the 3D point given for each triangulation vertex, (-1, -1) where none is.
std::vector<std::pair<int, int>> given_points(
    size_t count,
    const TrimLoops& loops,
    const std::vector<std::vector<int>>& loop_vids
) {

    std::vector<std::pair<int, int>> given(count, {-1, -1});

    for (size_t li = 0; li < loop_vids.size() && li < loops.xyz.size(); ++li)
        for (size_t k = 0; k < loop_vids[li].size() && k < loops.xyz[li].size(); ++k)
            if (loop_vids[li][k] >= 0)
                given[loop_vids[li][k]] = {(int)li, (int)k};

    return given;
}

/// 3D point of a vertex: its loop point, the chord at a crossing, else the surface point.
Point vertex_point(
    const NurbsSurface& surface,
    const Delaunay2D& dt,
    int vi,
    const TrimLoops& loops,
    const std::vector<std::pair<int, int>>& given,
    const std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals
) {

    if (given[vi].first >= 0)
        return loops.xyz[given[vi].first][given[vi].second];

    const auto interval = boundary_intervals.find(vi);

    if (interval != boundary_intervals.end() && !loops.xyz.empty()) {
        size_t li;
        size_t segment;
        double t;
        std::tie(li, segment, t) = interval->second;
        const Point& a = loops.xyz[li][segment];
        const Point& b = loops.xyz[li][(segment + 1) % loops.xyz[li].size()];

        return a + (b - a) * t;
    }

    return surface.point_at(dt.vertices[vi].x, dt.vertices[vi].y);
}

/// Welded mesh vertex of every triangulation vertex a triangle uses, SIZE_MAX for the others.
std::vector<size_t> weld_vertices(
    VertexWelder& welder,
    const NurbsSurface& surface,
    const Delaunay2D& dt,
    const std::vector<std::array<int, 3>>& tris,
    const TrimLoops& loops,
    const std::vector<std::vector<int>>& loop_vids,
    const std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals
) {

    const std::vector<std::pair<int, int>> given = given_points(
        dt.vertices.size(),
        loops,
        loop_vids
    );
    std::vector<size_t> vert_map(dt.vertices.size(), SIZE_MAX);

    for (const std::array<int, 3>& tri : tris)
        for (int vi : tri)
            if (vert_map[vi] == SIZE_MAX)
                vert_map[vi] = welder.weld(vertex_point(
                    surface,
                    dt,
                    vi,
                    loops,
                    given,
                    boundary_intervals
                ));

    if (!tris.empty())
        for (const std::vector<int>& vids : loop_vids)
            for (int vi : vids)
                if (vi >= 0 && vert_map[vi] == SIZE_MAX)
                    vert_map[vi] = welder.find_existing(vertex_point(
                        surface,
                        dt,
                        vi,
                        loops,
                        given,
                        boundary_intervals
                    ));

    return vert_map;
}

/// One face per triangle over its welded vertices, collapsed ones skipped.
void add_faces(
    Mesh& mesh,
    const Delaunay2D& dt,
    const std::vector<std::array<int, 3>>& tris,
    const std::vector<size_t>& vert_map,
    const std::vector<std::pair<int, double>>& poles
) {

    for (const std::array<int, 3>& tri : tris) {
        const size_t v0 = vert_map[tri[0]];
        const size_t v1 = vert_map[tri[1]];
        const size_t v2 = vert_map[tri[2]];

        if (v0 == v1 || v1 == v2 || v2 == v0)
            continue;

        const std::optional<size_t> face = mesh.add_face({v0, v1, v2});

        if (face && mesh_parametric_metadata::capture_depth) {
            std::array<mesh_parametric_metadata::UV, 3> uv = {
                {
                    {dt.vertices[tri[0]].x, dt.vertices[tri[0]].y},
                    {dt.vertices[tri[1]].x, dt.vertices[tri[1]].y},
                    {dt.vertices[tri[2]].x, dt.vertices[tri[2]].y}
                }
            };
            seat_poles(poles, uv);
            mesh_parametric_metadata::triangle(
                mesh,
                *face,
                {v0, v1, v2},
                uv,
                5
            );
        }
    }
}

/// Area-weighted sum of the face normals around each mesh vertex.
std::map<size_t, Vector> fan_normals(const Mesh& mesh) {

    std::map<size_t, Vector> fan;

    for (const std::pair<const size_t, std::vector<size_t>>& entry : mesh.face) {
        const std::vector<size_t>& verts = entry.second;
        const Point a = mesh.vertex.at(verts[0]).position();
        const Point b = mesh.vertex.at(verts[1]).position();
        const Point c = mesh.vertex.at(verts[2]).position();
        const Vector n = (b - a).cross(c - a);

        for (size_t vk : verts)
            fan[vk] += n;
    }

    return fan;
}

/// Unit normal of a vertex's fan, z where it has none.
Vector fan_normal(const std::map<size_t, Vector>& fan, size_t vertex) {

    const std::map<size_t, Vector>::const_iterator it = fan.find(vertex);

    if (it == fan.end())
        return Vector(0.0, 0.0, 1.0);

    const double length = std::sqrt(it->second.magnitude_squared());

    if (!std::isfinite(length) || !(length > 0.0))
        return Vector(0.0, 0.0, 1.0);

    return it->second / length;
}

/// Set normal, u and v of every used vertex, the fan normal where the surface has none.
void set_vertex_normals(
    Mesh& mesh,
    const NurbsSurface& surface,
    const Delaunay2D& dt,
    const std::vector<size_t>& vert_map
) {

    const std::map<size_t, Vector> fan = fan_normals(mesh);

    for (size_t vi = 0; vi < vert_map.size(); ++vi) {
        if (vert_map[vi] == SIZE_MAX)
            continue;

        VertexData& vd = mesh.vertex[vert_map[vi]];
        const std::vector<Vector> derivatives = surface.evaluate(
            dt.vertices[vi].x,
            dt.vertices[vi].y,
            1
        );
        Vector nrm(0.0, 0.0, 0.0);

        if (derivatives.size() >= 3)
            nrm = derivatives[2].cross(derivatives[1]);

        const double nl = std::sqrt(nrm.magnitude_squared());

        if (std::isfinite(nl) && nl > 0.0) {
            nrm = nrm / nl;
        } else {
            nrm = fan_normal(fan, vert_map[vi]);
        }

        vd.set_normal(nrm[0], nrm[1], nrm[2]);
        vd.attributes["u"] = dt.vertices[vi].x;
        vd.attributes["v"] = dt.vertices[vi].y;
    }
}

/// Tag loop vertices and knot crossings, the latter with their chord parameter.
void tag_boundary(
    Mesh& mesh,
    const std::vector<std::vector<int>>& loop_vids,
    const std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals,
    const std::vector<size_t>& vert_map
) {

    for (size_t li = 0; li < loop_vids.size(); ++li) {
        for (size_t k = 0; k < loop_vids[li].size(); ++k) {
            const int vi = loop_vids[li][k];
            const std::string key = "boundary/" + std::to_string(li) + "/" + std::to_string(k);

            if (vi >= 0 && vert_map[vi] != SIZE_MAX)
                mesh.vertex[vert_map[vi]].attributes[key] = 1.0;
        }
    }

    for (const std::pair<const int, std::tuple<size_t, size_t, double>>& entry :
        boundary_intervals) {
        const size_t li = std::get<0>(entry.second);
        const size_t segment = std::get<1>(entry.second);
        const std::string key = "boundary_interval/" + std::to_string(li) + "/" +
            std::to_string(segment);

        if (vert_map[entry.first] != SIZE_MAX)
            mesh.vertex[vert_map[entry.first]].attributes[key] = std::get<2>(entry.second);
    }
}

/// Cosine of an angle in degrees held between 0.1 and 179.
double turn_cosine(double max_angle_deg) {
    return std::cos(std::min(std::max(max_angle_deg, 0.1), 179.0) * std::numbers::pi / 180.0);
}

/// Mesh of the triangles on the surface with normals, parameters and boundary tags.
Mesh lift(
    const NurbsSurface& surface,
    const Delaunay2D& dt,
    const std::vector<std::array<int, 3>>& tris,
    const TrimLoops& loops,
    const std::vector<std::vector<int>>& loop_vids,
    const std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals,
    double weld_tol
) {

    double reach;

    if (loops.xyz.empty())
        reach = weld_tol;
    else
        reach = 0.0;

    Mesh result;
    VertexWelder welder(result, reach, weld_tol);
    const std::vector<size_t> vert_map = weld_vertices(
        welder,
        surface,
        dt,
        tris,
        loops,
        loop_vids,
        boundary_intervals
    );
    add_faces(
        result,
        dt,
        tris,
        vert_map,
        pole_lines(surface)
    );
    set_vertex_normals(
        result,
        surface,
        dt,
        vert_map
    );
    tag_boundary(
        result,
        loop_vids,
        boundary_intervals,
        vert_map
    );

    return result;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurfaceTrimmed::NurbsSurfaceTrimmed() {
}

NurbsSurfaceTrimmed::NurbsSurfaceTrimmed(const NurbsSurfaceTrimmed& other) {
    deep_copy_from(other);
}

NurbsSurfaceTrimmed& NurbsSurfaceTrimmed::operator=(const NurbsSurfaceTrimmed& other) {

    if (this != &other)
        deep_copy_from(other);

    return *this;
}

NurbsSurfaceTrimmed::~NurbsSurfaceTrimmed() {
}

// ═══════════════════════════════════════════════════════════════════════════
// Static constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurfaceTrimmed NurbsSurfaceTrimmed::create(
    const NurbsSurface& surface,
    const NurbsCurve& outer_loop
) {

    NurbsSurfaceTrimmed ts;
    ts.m_surface = surface;
    ts.m_outer_loop = outer_loop;

    return ts;
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::create_planar(const NurbsCurve& boundary) {

    NurbsSurface srf = Primitives::create_planar(boundary);

    if (!srf.is_valid())
        return NurbsSurfaceTrimmed();

    const Point p00 = srf.get_cv(0, 0);
    const Vector u_axis = srf.get_cv(1, 0) - p00;
    const Vector v_axis = srf.get_cv(0, 1) - p00;
    const double u_len2 = u_axis.magnitude_squared();
    const double v_len2 = v_axis.magnitude_squared();

    if (u_len2 < 1e-28 || v_len2 < 1e-28)
        return NurbsSurfaceTrimmed();

    std::vector<Point> uv_pts;

    if (boundary.degree() <= 1) {
        for (int i = 0; i < boundary.cv_count(); ++i)
            uv_pts.push_back(project_to_uv(
                boundary.get_cv(i),
                p00,
                u_axis,
                v_axis,
                u_len2,
                v_len2
            ));
    } else {
        const std::vector<double> spans = boundary.get_span_vector();

        const int n_sub = 10;

        for (size_t si = 0; si + 1 < spans.size(); ++si)
            for (int k = 0; k <= n_sub; ++k) {
                const double t = spans[si] + (spans[si + 1] - spans[si]) * k / n_sub;
                const Point uv = project_to_uv(
                    boundary.point_at(t),
                    p00,
                    u_axis,
                    v_axis,
                    u_len2,
                    v_len2
                );

                if (uv_pts.empty() || (uv - uv_pts.back()).magnitude_squared() > 1e-24)
                    uv_pts.push_back(uv);
            }
    }

    NurbsSurfaceTrimmed ts;
    ts.m_surface = srf;

    if (uv_pts.size() >= 3)
        ts.m_outer_loop = NurbsCurve::create(false, 1, uv_pts);

    return ts;
}

std::vector<NurbsSurfaceTrimmed> NurbsSurfaceTrimmed::split_by_uv_curves(
    const NurbsSurface& srf,
    const std::vector<NurbsCurve>& pcurves,
    double tolerance
) {

    if (!srf.is_valid())
        return {};

    const SplitDomain dom = split_domain(srf, tolerance);
    const std::vector<UVPoly> polylines = uv_polylines(pcurves, dom);
    UVVertexPool pool(dom.snap);
    const std::map<std::pair<int, int>, std::vector<std::array<double, 4>>> splits =
        polyline_crossings(polylines, pcurves, dom);
    const std::vector<SplitEdge> live_edges = prune_dangling(split_edges(polylines, splits, pool));

    if (live_edges.empty())
        return {};

    const std::vector<std::array<double, 2>>& verts = pool.verts;
    const std::vector<HalfEdge> hes = half_edges(live_edges);
    std::vector<std::pair<std::vector<int>, double>> pos_faces;
    std::vector<std::vector<int>> neg_faces;
    const std::vector<std::vector<int>> faces = face_cycles(next_half_edges(hes, verts));
    classify_faces(
        faces,
        hes,
        verts,
        live_edges,
        dom.snap,
        pos_faces,
        neg_faces
    );
    const std::vector<std::vector<std::vector<int>>> holes_of = assign_holes(
        neg_faces,
        pos_faces,
        hes,
        verts
    );
    std::vector<NurbsSurfaceTrimmed> result;

    for (size_t fi = 0; fi < pos_faces.size(); ++fi)
        add_face_of_cycles(
            result,
            srf,
            pos_faces[fi].first,
            holes_of[fi],
            hes,
            live_edges,
            verts,
            pcurves,
            dom.snap
        );

    return result;
}

std::vector<NurbsSurfaceTrimmed> NurbsSurfaceTrimmed::split_by_planes(
    const NurbsSurface& srf,
    const std::vector<std::pair<Point, Vector>>& planes
) {

    std::vector<NurbsSurfaceTrimmed> out;
    const int k = (int)planes.size();

    if (k == 0 || k > 16)
        return out;

    for (int mask = 0; mask < (1 << k); ++mask) {
        std::vector<std::pair<Point, Vector>> cp;

        for (int i = 0; i < k; ++i) {
            const Point& q = planes[i].first;
            const Vector& n = planes[i].second;

            if (((mask >> i) & 1) == 1)
                cp.push_back({q, Vector(-n[0], -n[1], -n[2])});
            else
                cp.push_back({q, Vector(n[0], n[1], n[2])});
        }

        NurbsSurfaceTrimmed ts;
        ts.m_surface = srf;
        Mesh m = ts.mesh_by_planes(cp, 20.0, 0.01);

        if (m.number_of_faces() > 0)
            out.push_back(ts);
    }

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Operators
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsSurfaceTrimmed::operator==(const NurbsSurfaceTrimmed& other) const {

    if (name != other.name)
        return false;

    if (width != other.width)
        return false;

    if (surfacecolor != other.surfacecolor)
        return false;

    if (m_surface != other.m_surface)
        return false;

    if (m_outer_loop != other.m_outer_loop)
        return false;

    return m_inner_loops == other.m_inner_loops;
}

bool NurbsSurfaceTrimmed::operator!=(const NurbsSurfaceTrimmed& other) const {
    return !(*this == other);
}

// ═══════════════════════════════════════════════════════════════════════════
// Transformation
// ═══════════════════════════════════════════════════════════════════════════
void NurbsSurfaceTrimmed::transform(const Xform& xform) {
    m_surface.transform(xform);
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::transformed(const Xform& xform) const {

    NurbsSurfaceTrimmed ts = *this;
    ts.transform(xform);

    return ts;
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurface NurbsSurfaceTrimmed::surface() const {
    return m_surface;
}

NurbsCurve NurbsSurfaceTrimmed::get_outer_loop() const {
    return m_outer_loop;
}

void NurbsSurfaceTrimmed::set_outer_loop(const NurbsCurve& loop) {
    m_outer_loop = loop;
}

bool NurbsSurfaceTrimmed::is_trimmed() const {
    return m_outer_loop.is_valid();
}

bool NurbsSurfaceTrimmed::is_valid() const {
    return m_surface.is_valid();
}

// ═══════════════════════════════════════════════════════════════════════════
// Inner loops
// ═══════════════════════════════════════════════════════════════════════════
void NurbsSurfaceTrimmed::add_inner_loop(const NurbsCurve& loop_2d) {
    m_inner_loops.push_back(loop_2d);
}

void NurbsSurfaceTrimmed::add_hole(const NurbsCurve& curve_3d) {

    const std::pair<double, double> dom = curve_3d.domain();
    const std::pair<double, double> sdom_u = m_surface.domain(0);
    const std::pair<double, double> sdom_v = m_surface.domain(1);
    const double range_u = sdom_u.second - sdom_u.first;
    const double range_v = sdom_v.second - sdom_v.first;
    const int n_samples = std::min(std::max(curve_3d.cv_count() * 4, 32), 2048);
    std::vector<Point> uv_pts;

    for (int i = 0; i < n_samples; ++i) {
        const double t = dom.first + (dom.second - dom.first) * i / n_samples;
        const Point pt3d = curve_3d.point_at(t);
        double u;
        double v;
        std::tie(u, v, std::ignore) = Closest::surface_point(m_surface, pt3d);
        const double nu = (u - sdom_u.first) / range_u;
        const double nv = (v - sdom_v.first) / range_v;
        uv_pts.push_back(Point(nu, nv, 0.0));
    }

    if (uv_pts.size() >= 3)
        m_inner_loops.push_back(NurbsCurve::create(true, 1, uv_pts));
}

void NurbsSurfaceTrimmed::add_holes(const std::vector<NurbsCurve>& curves_3d) {

    for (const NurbsCurve& crv : curves_3d)
        add_hole(crv);
}

NurbsCurve NurbsSurfaceTrimmed::get_inner_loop(int index) const {
    return m_inner_loops[index];
}

int NurbsSurfaceTrimmed::inner_loop_count() const {
    return static_cast<int>(m_inner_loops.size());
}

void NurbsSurfaceTrimmed::clear_inner_loops() {
    m_inner_loops.clear();
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════
Point NurbsSurfaceTrimmed::point_at(double u, double v) const {
    return m_surface.point_at(u, v);
}

Vector NurbsSurfaceTrimmed::normal_at(double u, double v) const {
    return m_surface.normal_at(u, v);
}

// ═══════════════════════════════════════════════════════════════════════════
// Meshing
// ═══════════════════════════════════════════════════════════════════════════
Mesh NurbsSurfaceTrimmed::mesh() const {
    return mesh_q(20.0, 0.005);
}

Mesh NurbsSurfaceTrimmed::mesh_q(double max_angle_deg, double chord_factor) const {

    if (!is_trimmed())
        return m_surface.mesh();

    const double deflection = bbox_diagonal() * chord_factor;

    TrimLoops loops;
    loops.uv.push_back(discretize_loop(m_outer_loop, deflection));

    for (const NurbsCurve& inner : m_inner_loops)
        loops.uv.push_back(discretize_loop(inner, deflection));

    return triangulate(loops, max_angle_deg, chord_factor);
}

std::array<std::vector<double>, 2> NurbsSurfaceTrimmed::crease_knots(const NurbsSurface& surface) {

    return find_crease_knots(surface);
}

Mesh NurbsSurfaceTrimmed::mesh_loops(
    const TrimLoops& loops,
    double max_angle_deg,
    double chord_factor
) const {

    if (loops.uv.empty() || !std::isfinite(max_angle_deg) || max_angle_deg <= 0.0 ||
        !std::isfinite(chord_factor) || chord_factor <= 0.0 ||
        (!loops.xyz.empty() && loops.xyz.size() != loops.uv.size()))

        return Mesh();

    size_t expected = 0;

    for (size_t li = 0; li < loops.uv.size(); ++li) {
        const std::vector<Point>& points = loops.uv[li];

        if (points.size() < 3 || (!loops.xyz.empty() && loops.xyz[li].size() != points.size()))
            return Mesh();

        for (const Point& point : points)
            if (!std::isfinite(point[0]) || !std::isfinite(point[1]))
                return Mesh();

        if (!loops.xyz.empty())
            for (const Point& point : loops.xyz[li])
                if (!std::isfinite(point[0]) || !std::isfinite(point[1]) ||
                    !std::isfinite(point[2]))
                    return Mesh();

        expected += points.size();
    }

    Mesh result = triangulate(loops, max_angle_deg, chord_factor);
    std::set<std::string> actual;

    for (const std::pair<const size_t, VertexData>& entry : result.vertex)
        for (const std::pair<const std::string, double>& attribute : entry.second.attributes)
            if (attribute.first.starts_with("boundary/"))
                actual.insert(attribute.first);

    if (actual.size() != expected)
        return Mesh();

    return result;
}

Mesh NurbsSurfaceTrimmed::mesh_by_plane(
    const Point& q0,
    const Vector& normal,
    double max_angle_deg,
    double chord_factor
) const {

    const NurbsSurface& srf = m_surface;
    std::array<double, 3> n;

    if (!unit3(normal, n))
        return srf.mesh();

    const std::array<double, 3> q = {q0[0], q0[1], q0[2]};
    const double bbox_diag = bbox_diagonal();
    std::vector<double> us;
    std::vector<double> vs;

    if (!span_grid(
        srf,
        max_angle_deg,
        bbox_diag * chord_factor,
        us,
        vs
    ))
        return srf.mesh();

    Mesh result;
    const double weld_tol = bbox_diag * 1e-5;
    VertexWelder welder(result, weld_tol, weld_tol);

    add_clipped_cells(
        result,
        welder,
        srf,
        q,
        n,
        us,
        vs
    );

    if (result.face.empty())
        return srf.mesh();

    return result;
}

Mesh NurbsSurfaceTrimmed::mesh_by_planes(
    const std::vector<std::pair<Point, Vector>>& planes,
    double max_angle_deg,
    double chord_factor
) const {

    const NurbsSurface& srf = m_surface;
    std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>> pl;

    for (const std::pair<Point, Vector>& qn : planes) {
        std::array<double, 3> n;

        if (!unit3(qn.second, n))
            continue;

        pl.push_back({{qn.first[0], qn.first[1], qn.first[2]}, n});
    }

    if (pl.empty())
        return srf.mesh();

    const double bbox_diag = bbox_diagonal();
    std::vector<double> us;
    std::vector<double> vs;

    if (!span_grid(
        srf,
        max_angle_deg,
        bbox_diag * chord_factor,
        us,
        vs
    ))
        return srf.mesh();

    std::vector<std::array<std::array<double, 2>, 3>> tris = grid_triangles(us, vs);

    for (const std::pair<std::array<double, 3>, std::array<double, 3>>& plane : pl) {
        tris = clip_triangles(
            srf,
            plane.first,
            plane.second,
            tris
        );

        if (tris.empty())
            break;
    }

    if (tris.empty())
        return Mesh();

    const Mesh result = weld_triangles(srf, tris, bbox_diag * 1e-5);

    if (result.face.empty())
        return Mesh();

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════
nlohmann::ordered_json NurbsSurfaceTrimmed::jsondump() const {

    nlohmann::ordered_json j;
    j["guid"] = guid();
    j["inner_loops"] = nlohmann::ordered_json::array();

    for (const NurbsCurve& loop : m_inner_loops)
        j["inner_loops"].push_back(loop.jsondump());

    j["name"] = name;

    if (m_outer_loop.is_valid())
        j["outer_loop"] = m_outer_loop.jsondump();

    j["surface"] = m_surface.jsondump();
    j["surfacecolor"] = surfacecolor.jsondump();
    j["type"] = "NurbsSurfaceTrimmed";
    j["width"] = width;

    return j;
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::jsonload(const nlohmann::json& data) {

    NurbsSurfaceTrimmed ts;

    if (data.contains("guid"))
        ts.guid() = data["guid"];

    if (data.contains("name"))
        ts.name = data["name"];

    if (data.contains("width"))
        ts.width = data["width"];

    if (data.contains("surfacecolor"))
        ts.surfacecolor = Color::jsonload(data["surfacecolor"]);

    if (data.contains("surface"))
        ts.m_surface = NurbsSurface::jsonload(data["surface"]);

    if (data.contains("outer_loop"))
        ts.m_outer_loop = NurbsCurve::jsonload(data["outer_loop"]);

    if (data.contains("inner_loops"))
        for (const nlohmann::json& loop_data : data["inner_loops"])
            ts.m_inner_loops.push_back(NurbsCurve::jsonload(loop_data));

    return ts;
}

std::string NurbsSurfaceTrimmed::file_json_dumps() const {
    return jsondump().dump();
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::file_json_loads(const std::string& json_string) {
    return jsonload(nlohmann::ordered_json::parse(json_string));
}

void NurbsSurfaceTrimmed::file_json_dump(const std::string& filename) const {

    std::ofstream file(filename);
    file << jsondump().dump(4);
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::file_json_load(const std::string& filename) {

    std::ifstream file(filename);
    nlohmann::json data;
    file >> data;

    return jsonload(data);
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════
laika_proto::NurbsSurfaceTrimmed NurbsSurfaceTrimmed::to_proto() const {

    laika_proto::NurbsSurfaceTrimmed proto;

    if (has_guid())
        proto.set_guid(guid());

    proto.set_name(name);
    proto.set_width(width);
    *proto.mutable_surface() = m_surface.to_proto();

    if (is_trimmed())
        *proto.mutable_outer_loop() = m_outer_loop.to_proto();

    for (const NurbsCurve& inner : m_inner_loops)
        *proto.add_inner_loops() = inner.to_proto();

    *proto.mutable_surfacecolor() = surfacecolor.to_proto();

    return proto;
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::from_proto(const laika_proto::NurbsSurfaceTrimmed& proto) {

    NurbsSurfaceTrimmed ts;

    if (!proto.guid().empty())
        ts.guid() = proto.guid();

    ts.name = proto.name();
    ts.width = proto.width();

    if (proto.has_surface())
        ts.m_surface = NurbsSurface::from_proto(proto.surface());

    if (proto.has_outer_loop())
        ts.m_outer_loop = NurbsCurve::from_proto(proto.outer_loop());

    for (const laika_proto::NurbsCurve& loop : proto.inner_loops())
        ts.m_inner_loops.push_back(NurbsCurve::from_proto(loop));

    ts.surfacecolor = Color::from_proto(proto.surfacecolor());

    return ts;
}

std::string NurbsSurfaceTrimmed::pb_dumps() const {
    return to_proto().SerializeAsString();
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::pb_loads(const std::string& data) {

    laika_proto::NurbsSurfaceTrimmed proto;

    if (!proto.ParseFromString(data))
        throw std::runtime_error("Failed to parse NurbsSurfaceTrimmed protobuf data");

    return from_proto(proto);
}

void NurbsSurfaceTrimmed::pb_dump(const std::string& filename) const {

    const std::string data = pb_dumps();
    std::ofstream file(filename, std::ios::binary);
    file.write(data.data(), data.size());
}

NurbsSurfaceTrimmed NurbsSurfaceTrimmed::pb_load(const std::string& filename) {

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
std::string NurbsSurfaceTrimmed::str() const {

    std::string_view trimmed;

    if (is_trimmed())
        trimmed = "true";
    else
        trimmed = "false";

    return fmt::format(
        "NurbsSurfaceTrimmed(name={}, trimmed={}, holes={})",
        name,
        trimmed,
        inner_loop_count()
    );
}

std::string NurbsSurfaceTrimmed::repr() const {

    std::string_view trimmed;

    if (is_trimmed())
        trimmed = "true";
    else
        trimmed = "false";

    return fmt::format(
        "NurbsSurfaceTrimmed(\n  name={},\n  trimmed={},\n  holes={},\n  surface={}\n)",
        name,
        trimmed,
        inner_loop_count(),
        m_surface.str()
    );
}

std::ostream& operator<<(std::ostream& os, const NurbsSurfaceTrimmed& ts) {

    os << ts.str();

    return os;
}

// ═══════════════════════════════════════════════════════════════════════════
// Private helpers
// ═══════════════════════════════════════════════════════════════════════════
void NurbsSurfaceTrimmed::deep_copy_from(const NurbsSurfaceTrimmed& src) {

    _guid.clear();
    name = src.name;
    width = src.width;
    surfacecolor = src.surfacecolor;
    m_surface = src.m_surface;
    m_outer_loop = src.m_outer_loop;
    m_inner_loops = src.m_inner_loops;
}

double NurbsSurfaceTrimmed::bbox_diagonal() const {

    double bmin[3] = {1e30, 1e30, 1e30};
    double bmax[3] = {-1e30, -1e30, -1e30};

    for (int i = 0; i < m_surface.cv_count(0); ++i)
        for (int j = 0; j < m_surface.cv_count(1); ++j) {
            Point p = m_surface.get_cv(i, j);

            for (int k = 0; k < 3; ++k) {
                if (p[k] < bmin[k])
                    bmin[k] = p[k];

                if (p[k] > bmax[k])
                    bmax[k] = p[k];
            }
        }

    double bbox_diag = std::sqrt(
        (bmax[0] - bmin[0]) * (bmax[0] - bmin[0]) + (bmax[1] - bmin[1]) * (bmax[1] - bmin[1]) +
            (bmax[2] - bmin[2]) * (bmax[2] - bmin[2])
    );

    if (bbox_diag < 1e-12)
        return 1.0;

    return bbox_diag;
}

std::vector<Point> NurbsSurfaceTrimmed::discretize_loop(
    const NurbsCurve& crv,
    double deflection
) const {

    const std::vector<Point> raw = loop_points(crv);

    if (raw.size() < 2)
        return raw;

    std::vector<Point> out;
    out.reserve(raw.size() * 2);

    for (size_t i = 0; i < raw.size(); ++i)
        subdivide_edge(
            m_surface,
            raw[i],
            raw[(i + 1) % raw.size()],
            deflection,
            out
        );

    return out;
}

/// Inserts trimmed loops, creases, interior seeds, and refines `dt` to `deflection`.
std::vector<std::vector<int>> populate_trimmed_cdt(
    Delaunay2D& dt,
    const NurbsSurface& surface,
    const TrimLoops& loops,
    const LoopRows& rows,
    const std::array<std::vector<double>, 2>& crease_knots,
    double deflection,
    double cos_max_angle,
    std::map<int, std::tuple<size_t, size_t, double>>& boundary_intervals
) {

    std::vector<std::vector<int>> loop_vids = insert_loops(
        dt,
        loops.uv,
        crease_knots,
        boundary_intervals
    );
    insert_crease_lines(
        dt,
        surface,
        rows,
        crease_knots,
        deflection,
        cos_max_angle
    );
    insert_seeds(
        dt,
        surface,
        rows,
        loops.interior_uv,
        cos_max_angle
    );
    SurfaceRefiner{dt, surface, rows, deflection, cos_max_angle}.run();
    trim_outside(dt, rows);

    return loop_vids;
}

Mesh NurbsSurfaceTrimmed::triangulate(
    const TrimLoops& given,
    double max_angle_deg,
    double chord_factor
) const {

    if (given.uv.empty() || given.uv[0].size() < 3)
        return m_surface.mesh();

    const std::array<std::vector<double>, 2> crease_knots = find_crease_knots(m_surface);
    TrimLoops loops = given;
    snap_to_creases(m_surface, crease_knots, loops.uv);

    const double bbox_diag = bbox_diagonal();
    const double deflection = bbox_diag * chord_factor;
    const double cos_max_angle = turn_cosine(max_angle_deg);
    const std::array<double, 4> bounds = loop_bounds(loops.uv[0]);
    const LoopRows rows(loops.uv, bounds);

    Delaunay2D dt(bounds, crease_knots);
    std::map<int, std::tuple<size_t, size_t, double>> boundary_intervals;
    const std::vector<std::vector<int>> loop_vids = populate_trimmed_cdt(
        dt,
        m_surface,
        loops,
        rows,
        crease_knots,
        deflection,
        cos_max_angle,
        boundary_intervals
    );
    const std::vector<std::array<int, 3>> tris = surface_triangles(
        dt,
        m_surface,
        deflection,
        cos_max_angle
    );

    if (tris.empty() || crosses_crease(tris, dt, crease_knots))
        return Mesh();

    Mesh result = lift(
        m_surface,
        dt,
        tris,
        loops,
        loop_vids,
        boundary_intervals,
        bbox_diag * 1e-5
    );
    RemeshNurbsSurfaceGrid::split_crease_normals(m_surface, result);

    return result;
}

}
