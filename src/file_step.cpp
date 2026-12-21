#include "file_step_internal.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "closest.h"
#include "nurbs_coincidence.h"
#include "nurbs_offset.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include "fmt/core.h"
#include <fstream>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>


namespace laika_cpp::file_step {

/// Return the point at local coordinates in the axis frame.
static Point axis_point(const Axis2& a, double lx, double ly, double lz) {
    return a.origin + a.ax * lx + a.ay * ly + a.az * lz;
}

/// Return the angle of pt around the axis in radians.
static double angle_of(const Axis2& a, const Point& pt) {

    const Vector d = pt - a.origin;

    return std::atan2(d.dot(a.ay), d.dot(a.ax));
}

/// Parameter within one quarter-arc rational span (w = sqrt(2)/2) whose angle is theta.
static double arc_param_of_angle(double theta) {

    if (theta <= 0)
        return 0.0;

    if (theta >= PI_2)
        return 1.0;

    const double w = std::sqrt(2.0) / 2.0;
    double tau = theta / PI_2;

    for (int it = 0; it < 8; it++) {
        const double o = 1.0 - tau;
        const double x = o * o + 2 * w * tau * o;
        const double y = 2 * w * tau * o + tau * tau;
        const double dx = -2 * o + 2 * w * (1 - 2 * tau);
        const double dy = 2 * w * (1 - 2 * tau) + 2 * tau;
        const double f = std::atan2(y, x) - theta;
        const double df = (x * dy - y * dx) / std::max(x * x + y * y, 1e-30);

        if (std::abs(df) < 1e-30)
            break;

        const double step = f / df;
        tau = std::clamp(tau - step, 0.0, 1.0);

        if (std::abs(step) < 1e-15)
            break;
    }

    return tau;
}

/// Chart coordinate of an angle: quarter-arc spans counted from quarter q0, corrected for the projective span parameterization.
double chart_u_of_angle(double ang, int q0) {

    const double q = ang / PI_2 - q0;
    const double spanf = std::floor(q + 1e-12);

    return spanf + arc_param_of_angle((q - spanf) * PI_2);
}

/// Angle of a chart coordinate, the inverse of chart_u_of_angle.
double angle_of_chart_u(double u, int q0) {

    const double spanf = std::floor(u);
    const double t = u - spanf;
    const double side = std::sqrt(2.0) * t * (1.0 - t);

    return (q0 + spanf) * PI_2 + std::atan2(t * t + side, (1.0 - t) * (1.0 - t) + side);
}

/// Cos, sin and weight of the quarter-arc chart nodes from quarter q0: even nodes on the arc, odd nodes at the tangent corners.
static std::tuple<std::vector<double>, std::vector<double>, std::vector<double>> arc_nodes(double q0, int nspans) {

    const int n = 2 * nspans + 1;
    std::vector<double> ca(n);
    std::vector<double> sa(n);
    std::vector<double> cw(n);

    for (int i = 0; i < n; i++) {
        const bool mid = i % 2 == 1;
        const double a0 = (q0 + i / 2) * PI_2;
        const double a1 = (q0 + i / 2 + 1) * PI_2;
        ca[i] = mid ? std::cos(a0) + std::cos(a1) : std::cos(a0);
        sa[i] = mid ? std::sin(a0) + std::sin(a1) : std::sin(a0);
        cw[i] = mid ? std::sqrt(2.0) / 2.0 : 1.0;
    }

    return {ca, sa, cw};
}

/// Integer knots of nspans quarter arcs: 0, 0, 1, 1, ..., nspans, nspans.
static std::vector<double> quarter_knots(int nspans) {

    std::vector<double> knots = {0.0, 0.0};

    for (int s = 1; s < nspans; s++) {
        knots.push_back(s);
        knots.push_back(s);
    }

    knots.push_back(nspans);
    knots.push_back(nspans);

    return knots;
}

/// Canonical (s, t) of a 3D point; radial_ok is false at a pole or apex and within 1e-7 of it, where the angle means nothing.
std::tuple<double, double, bool> an_st_of(const AnFace& an, const Point& p) {

    const Vector d = p - an.a.origin;
    const double x = d.dot(an.a.ax);
    const double y = d.dot(an.a.ay);
    const double z = d.dot(an.a.az);
    const double rho = std::sqrt(x * x + y * y);
    const double s = std::atan2(y, x);
    const bool radial_ok = rho > 1e-7;

    if (an.kind == 2)
        return {s, z, radial_ok};

    // The foot on the generator through the point (ElSLib::ConeParameters), so a point off the cone keeps its distance; past the apex the generator runs on the opposite side.
    if (an.kind == 3) {
        const double sa = std::sin(an.r2);
        const double ca = std::cos(an.r2);
        const bool beyond = std::abs((-rho - an.radius) * ca - z * sa) < std::abs((rho - an.radius) * ca - z * sa);

        return {beyond ? s + PI : s, ((beyond ? -rho : rho) - an.radius) * sa + z * ca, radial_ok};
    }

    if (an.kind == 4)
        return {s, std::atan2(z, rho), radial_ok};

    // A spindle torus (minor radius beyond the major one) also reaches a point from the opposite side of the axis.
    const double outer = std::abs((rho - an.radius) * (rho - an.radius) + z * z - an.r2 * an.r2);
    const double inner = std::abs((rho + an.radius) * (rho + an.radius) + z * z - an.r2 * an.r2);

    if (inner < outer)
        return {s + PI, std::atan2(z, -rho - an.radius), radial_ok};

    return {s, std::atan2(z, rho - an.radius), radial_ok};
}

/// Evaluate the analytic surface at chart parameters s, t.
Point an_eval(const AnFace& an, double s, double t) {

    const double cs = std::cos(s);
    const double sn = std::sin(s);

    if (an.kind == 2)
        return axis_point(an.a, an.radius * cs, an.radius * sn, t);

    if (an.kind == 3) {
        const double r = an.radius + t * std::sin(an.r2);

        return axis_point(an.a, r * cs, r * sn, t * std::cos(an.r2));
    }

    const double ct = std::cos(t);
    const double st = std::sin(t);

    if (an.kind == 4)
        return axis_point(an.a, an.radius * ct * cs, an.radius * ct * sn, an.radius * st);

    const double r = an.radius + an.r2 * ct;

    return axis_point(an.a, r * cs, r * sn, an.r2 * st);
}

/// ShapeAnalysis_Surface::IsDegenerated(P3d, preci): the apex of a cone, a pole of a sphere or a point where a torus meets its axis lies within preci of p.
bool an_pole_near(const AnFace& an, const Point& p, double preci) {

    std::vector<double> ts;

    if (an.kind == 3 && std::sin(an.r2) != 0.0)
        ts = {-an.radius / std::sin(an.r2)};
    else if (an.kind == 4)
        ts = {-PI_2, PI_2};
    else if (an.kind == 5 && std::abs(an.radius) <= std::abs(an.r2))
        ts = {-std::acos(-an.radius / an.r2), std::acos(-an.radius / an.r2)};

    return std::any_of(ts.begin(), ts.end(), [&](double t) { return an_eval(an, 0.0, t).distance(p) <= preci; });
}

/// Kernel NURBS window of an analytic surface: nsu quarter arcs from quarter su0 in u; v is linear on [t0, t1] for cylinder and cone, nsv quarter arcs from sv0 for sphere and torus.
static NurbsSurface build_analytic_nurbs(const AnFace& an, int su0, int nsu, double t0, double t1, int sv0, int nsv) {

    std::vector<double> ca;
    std::vector<double> sa;
    std::vector<double> cw;
    std::tie(ca, sa, cw) = arc_nodes(su0, nsu);

    const int nu = 2 * nsu + 1;

    if (an.kind == 2 || an.kind == 3) {
        NurbsSurface srf(3, true, 3, 2, nu, 2);
        srf.m_nurbsknot[0] = quarter_knots(nsu);
        srf.m_nurbsknot[1] = {t0, t1};

        for (int j = 0; j < 2; j++) {
            const double t = j == 0 ? t0 : t1;
            const double r = an.kind == 2 ? an.radius : an.radius + t * std::sin(an.r2);
            const double z = an.kind == 2 ? t : t * std::cos(an.r2);

            for (int i = 0; i < nu; i++) {
                const Point p = axis_point(an.a, r * ca[i], r * sa[i], z);

                if (!srf.set_cv_4d(i, j, cw[i] * p[0], cw[i] * p[1], cw[i] * p[2], cw[i]))
                    return NurbsSurface();
            }
        }

        return srf;
    }

    std::vector<double> cb;
    std::vector<double> sb;
    std::vector<double> vw;
    std::tie(cb, sb, vw) = arc_nodes(sv0, nsv);

    const int nv = 2 * nsv + 1;
    NurbsSurface srf(3, true, 3, 3, nu, nv);
    srf.m_nurbsknot[0] = quarter_knots(nsu);
    srf.m_nurbsknot[1] = quarter_knots(nsv);

    for (int j = 0; j < nv; j++) {
        const double r = an.kind == 4 ? an.radius * cb[j] : an.radius + an.r2 * cb[j];
        const double z = an.kind == 4 ? an.radius * sb[j] : an.r2 * sb[j];

        for (int i = 0; i < nu; i++) {
            const Point p = axis_point(an.a, r * ca[i], r * sa[i], z);
            const double wij = cw[i] * vw[j];

            if (!srf.set_cv_4d(i, j, wij * p[0], wij * p[1], wij * p[2], wij))
                return NurbsSurface();
        }
    }

    return srf;
}

/// Bilinear patch of the plane with axis a over [u0, u1] x [v0, v1].
static NurbsSurface plane_surface(const Axis2& a, double u0, double u1, double v0, double v1) {

    NurbsSurface out(3, false, 2, 2, 2, 2);
    out.m_nurbsknot[0] = {u0, u1};
    out.m_nurbsknot[1] = {v0, v1};

    const bool ok = out.set_cv(0, 0, axis_point(a, u0, v0, 0.0)) && out.set_cv(0, 1, axis_point(a, u0, v1, 0.0)) &&
        out.set_cv(1, 0, axis_point(a, u1, v0, 0.0)) && out.set_cv(1, 1, axis_point(a, u1, v1, 0.0));

    return ok ? out : NurbsSurface();
}

/// Parameter-space image of a 3D point under an affine projector.
std::pair<double, double> project(const Proj& pr, const Point& pt) {

    const Vector d = pt - pr.a.origin;

    return {pr.u0 + d.dot(pr.a.ax), pr.v0 + d.dot(pr.a.ay)};
}

/// Require an exact Cartesian parallelogram before proposing an affine inverse.
static bool affine_patch_frame(const NurbsSurface& srf, Point& origin, Vector& eu, Vector& ev) {
    if (!srf.is_valid() || srf.dimension() != 3 || srf.degree(0) != 1 || srf.degree(1) != 1 ||
        srf.cv_count(0) != 2 || srf.cv_count(1) != 2)
        return false;
    const double weight = srf.weight(0, 0);
    if (!(weight > 0.0) || !std::isfinite(weight))
        return false;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            double x, y, z, w;
            if (!srf.get_cv_4d(i, j, x, y, z, w) || w != weight)
                return false;
            const Point point = srf.get_cv(i, j);
            const double homogeneous[3] = {x, y, z};
            for (int d = 0; d < 3; ++d)
                if (!nurbs_coincidence::exact_products_equal(point[d], w, homogeneous[d], 1.0))
                    return false;
        }
    origin = srf.get_cv(0, 0);
    const Point pu = srf.get_cv(1, 0), pv = srf.get_cv(0, 1), opposite = srf.get_cv(1, 1);
    for (int d = 0; d < 3; ++d) {
        double upper;
        if (!nurbs_coincidence::exact_difference(pu[d], origin[d], eu[d]) ||
            !nurbs_coincidence::exact_difference(pv[d], origin[d], ev[d]) ||
            !nurbs_coincidence::exact_difference(opposite[d], pu[d], upper) || upper != ev[d])
            return false;
    }
    return true;
}

/// Raw-chart Gram dual; the rounded inverse remains a proposal checked on each edge.
static Proj bilinear_projector(const NurbsSurface& srf) {
    Proj pr;
    Vector eu, ev;
    if (!affine_patch_frame(srf, pr.a.origin, eu, ev))
        return pr;
    const auto u = srf.domain(0), v = srf.domain(1);
    const double du = u.second - u.first, dv = v.second - v.first;
    if (!std::isfinite(u.first) || !std::isfinite(v.first) || !std::isfinite(du) ||
        !std::isfinite(dv) || !(du > 0.0) || !(dv > 0.0))
        return pr;
    nurbs_interval::Interval uu, vv, uv;
    for (int d = 0; d < 3; ++d) {
        uu = uu + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(eu[d]);
        vv = vv + nurbs_interval::Interval(ev[d]) * nurbs_interval::Interval(ev[d]);
        uv = uv + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(ev[d]);
    }
    const auto determinant = uu * vv - uv * uv;
    const double eu2 = eu.dot(eu), ev2 = ev.dot(ev), cross = eu.dot(ev);
    const double det = std::fma(eu2, ev2, -cross * cross);
    if (!nurbs_interval::finite(determinant) || !(determinant.lo > 0.0) ||
        !std::isfinite(det) || !(det > 0.0))
        return pr;
    pr.a.ax = (eu * ev2 - ev * cross) * (du / det);
    pr.a.ay = (ev * eu2 - eu * cross) * (dv / det);
    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(pr.a.ax[d]) || !std::isfinite(pr.a.ay[d]))
            return Proj();
    pr.u0 = u.first;
    pr.v0 = v.first;
    pr.kind = 1;
    pr.a.ok = true;
    return pr;
}

// Curve helpers
// ═══════════════════════════════════════════════════════════════════════════
/// Exact rational arc on the circle (axis a, radius rad) or the ellipse (radii rad, rad2) from vs to ve, the full curve when they coincide.
NurbsCurve circle_nurbs(const Axis2& a, double rad, const Point& vs, const Point& ve,
                               int requested_spans, bool force_open, double rad2) {

    const double ry = rad2 > 0.0 ? rad2 : rad;
    const auto angle = [&](const Point& p) { return std::atan2((p - a.origin).dot(a.ay) / ry, (p - a.origin).dot(a.ax) / rad); };
    const double sa = angle(vs);
    double ea = angle(ve);

    if (force_open && ea == sa)
        return NurbsCurve(); // Distinct Cartesian trims with unresolved angular extent.

    if (!force_open && vs.distance(ve) < 1e-10)
        ea = sa + 2.0 * PI;
    else if (ea <= sa)
        ea += 2.0 * PI;

    const double span = ea - sa;
    const int ns = requested_spans > 0 ? requested_spans : std::max(1, (int)std::ceil(std::abs(span) / PI_2));
    if (ns < 1 || !(span > 0) || !(span / ns < PI))
        return NurbsCurve();
    const int n_cp = 2 * ns + 1;
    const double wm = std::cos(span / (2.0 * ns));
    NurbsCurve crv(3, true, 3, n_cp);
    crv.m_nurbsknot[0] = sa;
    crv.m_nurbsknot[1] = sa;

    for (int s = 1; s < ns; s++) {
        crv.m_nurbsknot[2 * s] = sa + s * span / ns;
        crv.m_nurbsknot[2 * s + 1] = sa + s * span / ns;
    }

    crv.m_nurbsknot[2 * ns] = ea;
    crv.m_nurbsknot[2 * ns + 1] = ea;

    for (int i = 0; i < n_cp; i++) {
        const bool mid = i % 2 == 1;
        const double ang = sa + (i / 2 + (mid ? 0.5 : 0.0)) * span / ns;
        const double w = mid ? wm : 1.0;
        const Point p = a.origin + (a.ax * (rad * std::cos(ang)) + a.ay * (ry * std::sin(ang))) * (1.0 / (mid ? wm : 1.0));

        if (!crv.set_cv_4d(i, w * p[0], w * p[1], w * p[2], w))
            return NurbsCurve();
    }

    return crv;
}

/// Exact polynomial arc of the parabola (axis a, focal distance focal) from vs to ve.
static NurbsCurve parabola_nurbs(const Axis2& a, double focal, const Point& vs, const Point& ve) {

    Curve p = Curve::parabola(a.origin, a.ax, a.ay, focal, -1.0, 1.0);
    double t0 = p.closest_parameter(vs), t1 = p.closest_parameter(ve);

    if (!std::isfinite(t0 + t1) || t0 == t1)
        return NurbsCurve();

    if (t0 > t1) {
        p.reverse();
        t0 = -t0;
        t1 = -t1;
    }

    return p.set_domain(t0, t1) ? p.nurbs() : NurbsCurve();
}

/// Exact rational arc of the hyperbola (axis a, semi-axes ra, rb) from vs to ve: one conic span, weight cosh of half the parameter span.
static NurbsCurve hyperbola_nurbs(const Axis2& a, double ra, double rb, const Point& vs, const Point& ve) {

    const double t0 = std::asinh((vs - a.origin).dot(a.ay) / rb);
    const double t1 = std::asinh((ve - a.origin).dot(a.ay) / rb);
    const double h = 0.5 * (t1 - t0);
    const double w = std::cosh(h);
    const Point m = a.origin + (a.ax * (ra * std::cosh(t0 + h)) + a.ay * (rb * std::sinh(t0 + h))) * (1.0 / w);
    NurbsCurve crv(3, true, 3, 3);
    crv.m_nurbsknot = {0, 0, 1, 1};

    if (!(h != 0.0) || !crv.set_cv_4d(0, vs[0], vs[1], vs[2], 1.0) || !crv.set_cv_4d(1, w * m[0], w * m[1], w * m[2], w) ||
        !crv.set_cv_4d(2, ve[0], ve[1], ve[2], 1.0))
        return NurbsCurve();

    return crv;
}

/// Degree-1 pcurve from (u0, v0) to (u1, v1).
static NurbsCurve uv_line(double u0, double v0, double u1, double v1) {
    return NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)});
}

/// Exact pcurve of a 3D curve under an affine projector: control points map one to one, weights unchanged.
NurbsCurve exact_pcurve(const Proj& proj, const NurbsCurve& c3) {

    if (proj.kind != 1 || !c3.is_valid() || c3.cv_count() < 2)
        return NurbsCurve();

    NurbsCurve p2(3, c3.is_rational(), c3.order(), c3.cv_count());
    p2.m_nurbsknot = c3.m_nurbsknot;

    for (int ci = 0; ci < c3.cv_count(); ci++) {
        double wx = 0.0;
        double wy = 0.0;
        double wz = 0.0;
        double w = 0.0;
        std::tie(wx, wy, wz, w) = c3.get_cv_4d(ci);

        if (std::abs(w) < 1e-300)
            return NurbsCurve();

        double u = 0.0;
        double v = 0.0;
        std::tie(u, v) = project(proj, Point(wx / w, wy / w, wz / w));

        if (!p2.set_cv_4d(ci, u * w, v * w, 0.0, w))
            return NurbsCurve();
    }

    return p2.is_valid() ? p2 : NurbsCurve();
}

// Surface grid
// ═══════════════════════════════════════════════════════════════════════════
/// ns x ns surface points over the domain, row-major with u slowest.
static std::vector<Point> surface_grid(const NurbsSurface& srf, int ns) {

    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = srf.domain(0);
    std::tie(v0, v1) = srf.domain(1);

    std::vector<Point> grid;

    for (int i = 0; i < ns; i++)
        for (int j = 0; j < ns; j++)
            grid.push_back(Point(srf.point(u0 + (u1 - u0) * i / (ns - 1), v0 + (v1 - v0) * j / (ns - 1))));

    return grid;
}

/// Return the largest distance from the first grid point.
static double grid_scale(const std::vector<Point>& grid) {

    double scale = 0.0;

    for (const Point& p : grid)
        scale = std::max(scale, p.distance(grid[0]));

    return scale;
}

/// True when the first and last row (along_u) or column coincide within tol.
static bool grid_closed(const std::vector<Point>& grid, int ns, double tol, bool along_u) {

    for (int k = 0; k < ns; k++) {
        const Point& a = along_u ? grid[k] : grid[k * ns];
        const Point& b = along_u ? grid[(ns - 1) * ns + k] : grid[k * ns + ns - 1];

        if (a.distance(b) > tol)
            return false;
    }

    return true;
}

/// True when column j collapses to one point (a pole or apex).
static bool grid_degenerate(const std::vector<Point>& grid, int ns, double tol, int j) {

    for (int k = 1; k < ns; k++)
        if (grid[k * ns + j].distance(grid[j]) > tol)
            return false;

    return true;
}

/// Read a FACE_BOUND or FACE_OUTER_BOUND with its EDGE_LOOP.
std::optional<Bound> bound_loop(const StepReader& r, int bid) {

    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

    if (bent && !bsub)
        bsub = bent->find("FACE_BOUND");

    if (!bsub)
        return std::nullopt;

    const StepEntity* lent = r.get(first_ref(bsub->params));
    const StepSubEntity* loop = lent ? lent->find("EDGE_LOOP") : nullptr;

    if (!loop)
        return std::nullopt;

    Bound b;
    b.is_outer = bent->has("FACE_OUTER_BOUND");
    b.orient = last_flag(bsub->params, true);
    b.oe_refs = list_refs(loop->params);

    return b;
}

/// VERTEX_POINT id of a FACE_BOUND / FACE_OUTER_BOUND over a VERTEX_LOOP, -1 otherwise.
int vertex_loop_ref(const StepReader& r, int bid) {

    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

    if (bent && !bsub)
        bsub = bent->find("FACE_BOUND");

    const StepEntity* lent = bsub ? r.get(first_ref(bsub->params)) : nullptr;
    const StepSubEntity* vl = lent ? lent->find("VERTEX_LOOP") : nullptr;

    return vl ? std::max(0, first_ref(vl->params)) : -1;
}

/// EDGE_CURVE id (-1 when missing) and orientation of an ORIENTED_EDGE.
std::pair<int, bool> oriented_edge(const StepReader& r, int oe_id) {

    const StepEntity* oent = r.get(oe_id);
    const StepSubEntity* oe = oent ? oent->find("ORIENTED_EDGE") : nullptr;

    if (!oe)
        return {-1, true};

    const std::vector<int> refs = all_refs(oe->params);

    return {refs.empty() ? -1 : refs.back(), last_flag(oe->params, true)};
}

/// Start vertex, end vertex and geometry ids of an EDGE_CURVE; empty when missing.
std::vector<int> edge_refs(const StepReader& r, int ec_ref) {

    const StepEntity* ecent = r.get(ec_ref);
    const StepSubEntity* ec = ecent ? ecent->find("EDGE_CURVE") : nullptr;

    return ec ? all_refs(ec->params) : std::vector<int>();
}

/// Return the geometry id of an EDGE_CURVE, or -1.
int edge_geom_id(const StepReader& r, int ec_ref) {

    const std::vector<int> refs = edge_refs(r, ec_ref);

    return refs.size() >= 3 ? refs[2] : -1;
}

/// (EDGE_CURVE id, reversed) of each edge of a bound in wire order on the surface: the loop runs backwards when its orientation differs from the face's same_sense, the face then carrying the sense (StepToTopoDS_TranslateFace).
std::vector<std::pair<int, bool>> bound_uses(const StepReader& r, const Bound& b, bool same_sense) {

    const bool flip = b.orient != same_sense;
    std::vector<std::pair<int, bool>> uses;

    for (int oe_id : b.oe_refs) {
        const std::pair<int, bool> oe = oriented_edge(r, oe_id);
        uses.push_back({oe.first, oe.second == flip});
    }

    if (flip)
        std::reverse(uses.begin(), uses.end());

    return uses;
}

/// Face ids of a CLOSED_SHELL in sets joined by shared edges, one solid each (as OCCT splits a shell of disjoint parts), or of an OPEN_SHELL in one set; none for anything else.
static std::vector<std::vector<int>> shell_parts(const StepReader& r, int shell_id) {

    const StepEntity* sent = r.get(shell_id);
    const StepSubEntity* shell = sent ? sent->find("CLOSED_SHELL") : nullptr;
    const std::vector<int> faces = shell ? list_refs(shell->params) : sent && sent->find("OPEN_SHELL") ? list_refs(sent->find("OPEN_SHELL")->params) : std::vector<int>();

    if (!shell || faces.empty())
        return faces.empty() ? std::vector<std::vector<int>>() : std::vector<std::vector<int>>{faces};

    std::vector<int> part(faces.size());
    std::unordered_map<int, int> edge_part;

    for (size_t i = 0; i < faces.size(); i++)
        part[i] = (int)i;

    const auto root = [&](int i) {
        while (part[i] != i)
            i = part[i] = part[part[i]];

        return i;
    };

    for (size_t i = 0; i < faces.size(); i++) {
        const StepEntity* face = r.get(faces[i]);
        const StepSubEntity* sub = face ? face->find("ADVANCED_FACE") : nullptr;

        if (face && !sub)
            sub = face->find("FACE_SURFACE");

        for (int bid : sub ? list_refs(sub->params) : std::vector<int>())
            if (const std::optional<Bound> b = bound_loop(r, bid))
                for (int oe : b->oe_refs) {
                    const int ec = oriented_edge(r, oe).first;
                    const auto it = edge_part.emplace(ec, (int)i).first;
                    part[root((int)i)] = root(it->second);
                }
    }

    std::map<int, std::vector<int>> sets;

    for (size_t i = 0; i < faces.size(); i++)
        sets[root((int)i)].push_back(faces[i]);

    std::vector<std::vector<int>> out;

    for (const auto& kv : sets)
        out.push_back(kv.second);

    return out;
}


/// Numeric value of a *_MEASURE_WITH_UNIT parameter, typed or bare.
std::vector<double> StepReader::measure_nums(const StepSubEntity* sub) {

    if (!sub || sub->params.empty())
        return {};

    const std::vector<double> direct = nums(sub->params);

    return direct.empty() ? nums(sub->params[0].list) : direct;
}

/// Radians per plane angle unit of the first GLOBAL_UNIT_ASSIGNED_CONTEXT (or standalone PLANE_ANGLE_UNIT, or degree cones in unitless pre-standard files).
double StepReader::angle_unit() const {

    const auto unit_factor = [&](int unit) -> std::optional<double> {
        const StepEntity* u = get(unit);

        if (!u || !u->has("PLANE_ANGLE_UNIT"))
            return std::nullopt;

        const StepSubEntity* conversion = u->find("CONVERSION_BASED_UNIT");
        const StepEntity* measure = conversion ? get(first_ref(conversion->params)) : nullptr;
        const StepSubEntity* with_unit = measure ? measure->find("PLANE_ANGLE_MEASURE_WITH_UNIT") : nullptr;
        const std::vector<double> factor = measure_nums(with_unit);

        return factor.empty() ? 1.0 : factor[0];
    };

    for (int id : sf.ids_of_type("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
        for (int unit : list_refs(get(id)->find("GLOBAL_UNIT_ASSIGNED_CONTEXT")->params))
            if (const auto f = unit_factor(unit))
                return *f;

    for (int unit : sf.ids_of_type("PLANE_ANGLE_UNIT"))
        if (const auto f = unit_factor(unit))
            return *f;

    for (int id : sf.ids_of_type("CONICAL_SURFACE")) {
        const StepSubEntity* cone = get(id)->find("CONICAL_SURFACE");
        const std::vector<double> rr = cone ? nums(cone->params) : std::vector<double>();

        if (rr.size() > 1 && std::abs(rr[1]) >= PI_2 && std::abs(rr[1]) < 90.0)
            return PI / 180.0;
    }

    return 1.0;
}

/// Length of the first UNCERTAINTY_MEASURE_WITH_UNIT, else 0.
double StepReader::uncertainty() const {

    if (file_uncertainty)
        return *file_uncertainty;

    file_uncertainty = 0.0;

    for (int id : sf.ids_of_type("UNCERTAINTY_MEASURE_WITH_UNIT")) {
        const std::vector<double> value = measure_nums(get(id)->find("UNCERTAINTY_MEASURE_WITH_UNIT"));

        if (!value.empty())
            return *(file_uncertainty = value[0]);
    }

    return 0.0;
}

/// Return the entity with this id, or null.
const StepEntity* StepReader::get(int id) const {

    const auto it = sf.entities.find(id);

    return it == sf.entities.end() ? nullptr : &it->second;
}

/// Read a CARTESIAN_POINT, caching by id.
Point StepReader::get_point(int id) {

    const auto it = pt_cache.find(id);

    if (it != pt_cache.end())
        return it->second;

    Point pt(0, 0, 0);
    const StepEntity* e = get(id);
    const StepSubEntity* sub = e ? e->find("CARTESIAN_POINT") : nullptr;
    const std::vector<double> c = sub ? coords(sub->params) : std::vector<double>();

    if (c.size() >= 3)
        pt = Point(c[0], c[1], c[2]);
    else if (c.size() == 2)
        pt = Point(c[0], c[1], 0.0);

    return pt_cache[id] = pt;
}

/// Read the CARTESIAN_POINT of a VERTEX_POINT, none when missing.
std::optional<Point> StepReader::get_vertex_point(int id) {

    const StepEntity* e = get(id);
    const StepSubEntity* sub = e ? e->find("VERTEX_POINT") : nullptr;
    const int ref = sub ? first_ref(sub->params) : -1;

    if (ref < 0)
        return std::nullopt;

    return get_point(ref);
}

/// Read a DIRECTION as a unit vector, caching by id.
Vector StepReader::get_direction(int id) {

    const auto it = dir_cache.find(id);

    if (it != dir_cache.end())
        return it->second;

    Vector v(0, 0, 1);
    const StepEntity* e = get(id);
    const StepSubEntity* sub = e ? e->find("DIRECTION") : nullptr;
    const std::vector<double> c = sub ? coords(sub->params) : std::vector<double>();

    if (c.size() >= 3)
        v = Vector(c[0], c[1], c[2]);

    return dir_cache[id] = v;
}

/// AXIS2_PLACEMENT_3D as an orthonormal frame: az normalized, ax made orthogonal to it, ay = az x ax.
Axis2 StepReader::get_axis2(int id) {

    const auto it = ax_cache.find(id);

    if (it != ax_cache.end())
        return it->second;

    Axis2 a;
    const StepEntity* e = get(id);
    const StepSubEntity* sub = e ? e->find("AXIS2_PLACEMENT_3D") : nullptr;
    const std::vector<int> refs = sub ? all_refs(sub->params) : std::vector<int>();

    if (refs.empty())
        return ax_cache[id] = a;

    a.origin = get_point(refs[0]);
    a.az = refs.size() > 1 ? get_direction(refs[1]) : Vector(0, 0, 1);

    const double ln = a.az.magnitude();

    if (ln > 1e-12)
        a.az = a.az * (1.0 / ln);

    if (refs.size() > 2)
        a.ax = get_direction(refs[2]);
    else {
        // No reference direction: the X gp_Ax2(P, V) takes, so angles start where OCCT's do.
        const double x = a.az[0], y = a.az[1], z = a.az[2], ax = std::abs(x), ay = std::abs(y), az = std::abs(z);
        a.ax = ay <= ax && ay <= az ? (ax > az ? Vector(-z, 0, x) : Vector(z, 0, -x)) : ax <= ay && ax <= az ? (ay > az ? Vector(0, -z, y) : Vector(0, z, -y)) : ax > ay ? Vector(-y, x, 0) : Vector(y, -x, 0);
    }

    a.ax = a.ax - a.az * a.ax.dot(a.az);

    const double xn = a.ax.magnitude();

    if (xn > 1e-12)
        a.ax = a.ax * (1.0 / xn);

    a.ay = a.az.cross(a.ax);
    a.ok = true;

    return ax_cache[id] = a;
}

/// B_SPLINE_CURVE_WITH_KNOTS, simple or complex with RATIONAL_B_SPLINE_CURVE; invalid when malformed.
NurbsCurve StepReader::get_nurbs_curve(int id) {

    const StepEntity* e = get(id);
    const std::optional<CurveParams> cp = e ? curve_params(*e) : std::nullopt;

    if (!cp)
        return NurbsCurve();

    const int order = cp->degree + 1;
    std::vector<double> full = expand_knots(cp->knots, cp->mults);

    if (full.size() != cp->pt_refs.size() + order)
        return NurbsCurve();

    // StepToGeom::MakeBSplineCurve: an end knot's multiplicity above the order is dropped with the poles it holds.
    const int head = std::max(0, (int)std::count(full.begin(), full.end(), full.front()) - order);
    const int tail = std::max(0, (int)std::count(full.begin(), full.end(), full.back()) - order);
    const int cv_count = (int)cp->pt_refs.size() - head - tail;

    if (cv_count < order)
        return NurbsCurve();

    full = std::vector<double>(full.begin() + head, full.end() - tail);

    const std::vector<double> internal = internal_from_full(full);
    const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_CURVE");
    const bool is_rat = rat != nullptr;
    const std::vector<double> weights =
        is_rat && !rat->params.empty() ? dbl_list(rat->params[0]) : std::vector<double>();

    NurbsCurve nc(3, is_rat, order, cv_count);

    if (nc.m_nurbsknot.size() != internal.size())
        return NurbsCurve();

    nc.m_nurbsknot = internal;

    for (int i = 0; i < cv_count; i++) {
        const Point pt = get_point(cp->pt_refs[head + i]);
        const double w = is_rat && head + i < (int)weights.size() ? weights[head + i] : 1.0;

        if (!nc.set_cv_4d(i, w * pt[0], w * pt[1], w * pt[2], w))
            return NurbsCurve();
    }

    return nc;
}

/// Unwind nested OFFSET_SURFACE entities to (basis_surface_id, total_offset_distance).
std::pair<int, double> StepReader::resolve_offset(int id) const {

    double distance = 0.0;

    for (int depth = 0; depth < MAX_DEPTH; ++depth) {
        const StepEntity* e = get(id);
        const StepSubEntity* off = e ? e->find("OFFSET_SURFACE") : nullptr;

        if (!off)
            return {id, distance};

        const int basis = first_ref(off->params);
        const std::vector<double> dd = nums(off->params);

        if (basis < 0 || dd.empty() || !std::isfinite(dd[0]))
            return {-1, 0.0};

        distance += dd[0];
        id = basis;
    }

    return {-1, 0.0};
}

/// Fallback offset NURBS surface preserving (u, v) domain when strict C1/singularity checks reject CAD surfaces.
NurbsSurface StepReader::fit_offset_nurbs_surface(const NurbsSurface& basis, double distance, double tol) {

    const auto [u0, u1] = basis.domain(0);
    const auto [v0, v1] = basis.domain(1);

    const auto init_params = [](const std::vector<double>& spans) {
        std::vector<double> p;

        for (size_t i = 0; i + 1 < spans.size(); ++i) {
            const int sub = spans.size() == 2 ? 8 : 4;

            for (int j = 0; j < sub; ++j)
                p.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / sub);
        }

        if (!spans.empty())
            p.push_back(spans.back());

        return p;
    };

    const auto raw_normal = [&](double u, double v, Vector& out) {
        const std::vector<Vector> d = basis.evaluate(u, v, 1);
        const Vector area = d[2].cross(d[1]);
        const double lu = d[2].magnitude(), lv = d[1].magnitude(), la = area.magnitude();

        if (std::isfinite(la) && la > 1e-12 * lu * lv) {
            out = area / la;
            return true;
        }

        return false;
    };

    const auto safe_normal = [&](double u, double v) {
        Vector n(0, 0, 1);

        if (raw_normal(u, v, n))
            return n;

        const double um = 0.5 * (u0 + u1), vm = 0.5 * (v0 + v1);
        const double du = (u1 - u0) * 1e-6, dv = (v1 - v0) * 1e-6;

        for (const auto& [su, sv] : {std::pair<double, double>{1, 0}, {0, 1}, {1, 1}, {10, 10}}) {
            const double uu = u + (u <= um ? su * du : -su * du);
            const double vv = v + (v <= vm ? sv * dv : -sv * dv);

            if (raw_normal(std::clamp(uu, u0, u1), std::clamp(vv, v0, v1), n))
                return n;
        }

        return n;
    };

    const auto eval_off = [&](double u, double v) { return basis.point_at(u, v) + safe_normal(u, v) * distance; };

    std::vector<double> u = init_params(basis.get_span_vector(0));
    std::vector<double> v = init_params(basis.get_span_vector(1));
    NurbsSurface best;

    for (int iter = 0; iter < 8; ++iter) {
        std::vector<NurbsCurve> rows;

        for (double a : u) {
            std::vector<Point> pts;

            for (double b : v)
                pts.push_back(eval_off(a, b));

            rows.push_back(NurbsCurve::create_interpolated(pts, v));

            if (!rows.back().is_valid())
                return best;
        }

        std::vector<NurbsCurve> cols;

        for (int j = 0; j < rows[0].cv_count(); ++j) {
            std::vector<Point> pts;

            for (const NurbsCurve& row : rows)
                pts.push_back(row.get_cv(j));

            cols.push_back(NurbsCurve::create_interpolated(pts, u));

            if (!cols.back().is_valid())
                return best;
        }

        NurbsSurface srf(3, false, 4, 4, cols[0].cv_count(), rows[0].cv_count());
        srf.m_nurbsknot[0] = cols[0].m_nurbsknot;
        srf.m_nurbsknot[1] = rows[0].m_nurbsknot;

        for (int i = 0; i < srf.cv_count(0); ++i)
            for (int j = 0; j < srf.cv_count(1); ++j)
                srf.set_cv(i, j, cols[j].get_cv(i));

        best = srf;
        std::vector<bool> split_u(u.size() - 1, false), split_v(v.size() - 1, false);
        bool ok = true;

        for (size_t i = 0; i + 1 < u.size(); ++i)
            for (size_t j = 0; j + 1 < v.size(); ++j)
                for (int a = 1; a < 4; ++a)
                    for (int b = 1; b < 4; ++b) {
                        const double uu = u[i] + (u[i + 1] - u[i]) * a / 4.0;
                        const double vv = v[j] + (v[j + 1] - v[j]) * b / 4.0;

                        if (eval_off(uu, vv).distance(srf.point_at(uu, vv)) > tol * 0.25) {
                            split_u[i] = true;
                            split_v[j] = true;
                            ok = false;
                        }
                    }

        if (ok || u.size() > 129 || v.size() > 129)
            return best;

        const auto refine = [](std::vector<double>& p, const std::vector<bool>& sp) {
            std::vector<double> next;

            for (size_t i = 0; i + 1 < p.size(); ++i) {
                next.push_back(p[i]);

                if (sp[i])
                    next.push_back(0.5 * (p[i] + p[i + 1]));
            }

            next.push_back(p.back());
            p = std::move(next);
        };

        refine(u, split_u);
        refine(v, split_v);
    }

    return best;
}

/// B_SPLINE_SURFACE_WITH_KNOTS, simple or complex with RATIONAL_B_SPLINE_SURFACE, or OFFSET_SURFACE over one; invalid when malformed.
NurbsSurface StepReader::get_nurbs_surface(int id) {

    const auto [basis_id, offset] = resolve_offset(id);

    if (basis_id < 0)
        return NurbsSurface();

    if (basis_id != id && offset != 0.0) {
        if (const auto it = offset_srf_cache.find(id); it != offset_srf_cache.end())
            return it->second;

        const NurbsSurface basis = get_nurbs_surface(basis_id);

        if (!basis.is_valid())
            return NurbsSurface();

        const double tol = std::max(1e-7, uncertainty());
        NurbsSurface off;

        try {
            off = nurbs_offset::surface(basis, offset, tol);
        } catch (...) {
            off = fit_offset_nurbs_surface(basis, offset, tol);
        }

        return off.is_valid() ? (offset_srf_cache[id] = off) : NurbsSurface();
    }

    const StepEntity* e = get(basis_id);
    const std::optional<SurfaceParams> sp = e ? surface_params(*e) : std::nullopt;

    if (!sp)
        return NurbsSurface();

    const int cv_u = (int)sp->ctrl_pts.size();
    const int cv_v = (int)sp->ctrl_pts[0].size();
    const std::vector<double> full_u = expand_knots(sp->u_knots, sp->u_mults);
    const std::vector<double> full_v = expand_knots(sp->v_knots, sp->v_mults);

    if ((int)full_u.size() != cv_u + sp->u_deg + 1 || (int)full_v.size() != cv_v + sp->v_deg + 1)
        return NurbsSurface();

    const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_SURFACE");
    const bool is_rat = rat != nullptr;
    const std::vector<std::vector<double>> weights =
        is_rat && !rat->params.empty() ? dbl_list_list(rat->params[0]) : std::vector<std::vector<double>>();

    NurbsSurface srf(3, is_rat, sp->u_deg + 1, sp->v_deg + 1, cv_u, cv_v);
    srf.m_nurbsknot[0] = internal_from_full(full_u);
    srf.m_nurbsknot[1] = internal_from_full(full_v);

    for (int u = 0; u < cv_u; u++)
        for (int v = 0; v < cv_v && v < (int)sp->ctrl_pts[u].size(); v++) {
            const Point pt = get_point(sp->ctrl_pts[u][v]);
            const double w = is_rat && u < (int)weights.size() && v < (int)weights[u].size() ? weights[u][v] : 1.0;

            if (!srf.set_cv_4d(u, v, w * pt[0], w * pt[1], w * pt[2], w))
                return NurbsSurface();
        }

    return srf.is_valid() ? srf : NurbsSurface();
}

/// The SURFACE_CURVE, SEAM_CURVE or INTERSECTION_CURVE part of a curve entity, or null.
const StepSubEntity* StepReader::surface_curve(int curve_id) const {

    const StepEntity* e = get(curve_id);

    for (const char* type : {"SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE"})
        if (const StepSubEntity* sc = e ? e->find(type) : nullptr)
            return sc;

    return nullptr;
}

/// The 3D basis curve behind a SURFACE_CURVE, SEAM_CURVE or INTERSECTION_CURVE, the id itself otherwise.
int StepReader::basis_curve_of(int curve_id) const {

    const StepSubEntity* sc = surface_curve(curve_id);

    const int ref = sc ? first_ref(sc->params) : -1;

    return ref >= 0 ? ref : curve_id;
}

/// n points along a curve entity: a B-spline or a circle arc between the vertices, else the two vertices.
std::vector<Point> StepReader::sample_curve(int curve_id, const Point& v_start, const Point& v_end, int n) {

    const std::vector<Point> ends = {v_start, v_end};
    int id = basis_curve_of(curve_id);

    for (int depth = 0; depth < MAX_DEPTH; depth++) {
        const StepEntity* e = get(id);
        const StepSubEntity* tc = e ? e->find("TRIMMED_CURVE") : nullptr;

        if (!tc)
            break;

        id = basis_curve_of(first_ref(tc->params));
    }

    const StepEntity* e = get(id);

    if (!e)
        return ends;

    if (e->has("B_SPLINE_CURVE_WITH_KNOTS")) {
        const NurbsCurve nc = get_nurbs_curve(id);

        return nc.is_valid() ? sample_nurbs(nc, n) : ends;
    }

    const StepSubEntity* circle = e->find("CIRCLE");

    if (!circle)
        return ends;

    const int ax_ref = first_ref(circle->params);
    const std::vector<double> rr = nums(circle->params);
    const double rad = rr.empty() ? 0.0 : rr[0];
    const Axis2 a = get_axis2(ax_ref);

    if (ax_ref < 0 || rad == 0 || !a.ok)
        return ends;

    const double sa = angle_of(a, v_start);
    double ea = angle_of(a, v_end);

    if (ea <= sa)
        ea += 2.0 * PI;

    std::vector<Point> pts;

    for (int i = 0; i < n; i++) {
        const double ang = n > 1 ? sa + (ea - sa) * i / (n - 1) : sa;
        pts.push_back(a.origin + (a.ax * std::cos(ang) + a.ay * std::sin(ang)) * rad);
    }

    return pts;
}

/// Return the parameter projector of a surface (including offset planes).
Proj StepReader::get_projector(int surface_id) {

    Proj pr;
    const auto [basis_id, offset] = resolve_offset(surface_id);
    const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;
    const StepSubEntity* plane = e ? e->find("PLANE") : nullptr;
    const int ref = plane ? first_ref(plane->params) : -1;

    if (ref < 0)
        return pr;

    pr.a = get_axis2(ref);
    pr.a.origin = pr.a.origin + pr.a.az * offset;
    pr.kind = 1;

    return pr;
}

/// Kernel surface of a surface entity: the B-spline itself, an offset B-spline, or a (possibly offset) plane patch over the padded uv window.
NurbsSurface StepReader::fill_surface(int id, double u0, double u1, double v0, double v1) {

    const auto [basis_id, offset] = resolve_offset(id);
    const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;

    if (e && surface_params(*e))
        return get_nurbs_surface(id);

    const StepSubEntity* plane = e ? e->find("PLANE") : nullptr;
    const int ax_ref = plane ? first_ref(plane->params) : -1;
    Axis2 a = get_axis2(ax_ref);

    if (ax_ref < 0 || !a.ok)
        return NurbsSurface();

    a.origin = a.origin + a.az * offset;
    const double pad_u = std::max(1e-6, 0.01 * (u1 - u0));
    const double pad_v = std::max(1e-6, 0.01 * (v1 - v0));

    return plane_surface(a, u0 - pad_u, u1 + pad_u, v0 - pad_v, v1 + pad_v);
}

/// The file's LINE, CIRCLE, ELLIPSE, PARABOLA or HYPERBOLA behind a curve entity; none otherwise.
std::optional<Curve> StepReader::curve_of(int curve_id, int depth) {

    const StepEntity* e = get(curve_id);

    if (!e || depth > MAX_DEPTH)
        return std::nullopt;

    if (const StepSubEntity* trim = e->find("TRIMMED_CURVE"))
        return curve_of(basis_curve_of(first_ref(trim->params)), depth + 1);

    if (const auto line = line_of(curve_id))
        return line->second.magnitude() > 0.0 ? std::optional<Curve>(Curve::line(line->first, line->second, 0.0, 1.0)) : std::nullopt;

    for (const char* type : {"CIRCLE", "ELLIPSE", "PARABOLA", "HYPERBOLA"})
        if (const StepSubEntity* conic = e->find(type)) {
            const Axis2 a = get_axis2(first_ref(conic->params));
            const std::vector<double> rr = nums(conic->params);
            const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");

            if (!a.ok || rr.empty() || !(rr[0] > 0.0) || (two && (rr.size() < 2 || !(rr[1] > 0.0))))
                return std::nullopt;

            if (e->has("PARABOLA"))
                return Curve::parabola(a.origin, a.ax, a.ay, rr[0], -1.0, 1.0);

            if (e->has("HYPERBOLA"))
                return Curve::hyperbola(a.origin, a.ax, a.ay, rr[0], rr[1], -1.0, 1.0);

            return two ? Curve::ellipse(a.origin, a.ax, a.ay, rr[0], rr[1]) : Curve::circle(a.origin, a.ax, a.ay, rr[0]);
        }

    return std::nullopt;
}

/// Profile curve of a swept surface: B-spline, analytic curve or trimmed curve.
std::optional<Curve> StepReader::swept_curve_of(int curve_id, int depth) {

    const StepEntity* e = get(curve_id);

    if (!e || depth > MAX_DEPTH)
        return std::nullopt;

    if (const StepSubEntity* trim = e->find("TRIMMED_CURVE")) {
        const int basis = basis_curve_of(first_ref(trim->params));
        std::optional<Curve> c = swept_curve_of(basis, depth + 1);

        if (!c || trim->params.size() < 4)
            return c;

        double t[2] = {NAN, NAN};

        for (int k = 0; k < 2; ++k)
            for (const StepParam& item : trim->params[2 + k].list)
                if (item.str == "PARAMETER_VALUE" && !item.list.empty())
                    t[k] = item.list[0].num;

        const auto line3 = line_of(basis);
        const double scale = c->period() > 0.0 ? angle_unit() : line3 ? line3->second.magnitude() : 1.0;

        if (std::isfinite(t[0] + t[1]) && t[0] != t[1] && scale > 0.0)
            c->set_domain(std::min(t[0] * scale, t[1] * scale), std::max(t[0] * scale, t[1] * scale));

        return c;
    }

    if (curve_params(*e)) {
        const NurbsCurve nc = get_nurbs_curve(curve_id);

        return nc.is_valid() ? std::optional<Curve>(Curve(nc)) : std::nullopt;
    }

    return curve_of(curve_id, depth);
}

/// Offset a swept Surface preserving its (u, v) parameterization along the profile.
Surface StepReader::offset_swept(const Surface& s, double distance, double tol, std::optional<double> p_hint) {

    if (distance == 0.0)
        return s;

    const bool turned = s.kind() == Surface::Kind::Revolution;
    const Curve prof = s.profile();
    const auto [t0, t1] = prof.domain();
    const double dt = (t1 - t0) * 1e-6;

    const auto normal_at = [&](double t) {
        const auto eval = [&](double at) {
            const std::vector<Vector> c = prof.evaluate(at, 1);
            const Point pos(c[0][0], c[0][1], c[0][2]);
            const Vector n = turned ? (s.z().cross(pos - s.origin())).cross(c[1]) : c[1].cross(s.z());
            const double m = n.magnitude();
            return std::make_pair(m > 1e-12 * (1.0 + c[1].magnitude()) ? n / m : Vector(0, 0, 0), m > 1e-12 * (1.0 + c[1].magnitude()));
        };

        if (const auto [n, ok] = eval(t); ok)
            return n;

        const double shifted = t <= 0.5 * (t0 + t1) ? std::min(t1, t + dt) : std::max(t0, t - dt);
        return eval(shifted).first;
    };

    if (!turned && prof.kind() == Curve::Kind::Line) {
        const Vector n = normal_at(0.5 * (t0 + t1));

        if (!(n.magnitude() > 0.5))
            return Surface();

        return Surface::extrusion(Curve::line(prof.origin() + n * distance, prof.x(), t0, t1), s.z(), 0.0, 1.0);
    }

    if (prof.kind() == Curve::Kind::Circle) {
        const bool aligned = turned
            ? std::abs(prof.z().dot(s.z())) <= 1e-12 && std::abs((prof.origin() - s.origin()).dot(prof.z())) <= 1e-12 * (1.0 + prof.origin().distance(s.origin()))
            : prof.z().cross(s.z()).magnitude() <= 1e-12;

        if (aligned) {
            const double tm = p_hint ? *p_hint : t0 + 0.37 * (t1 - t0);
            const Vector n = normal_at(tm);
            const Vector rad = (prof.point_at(tm) - prof.origin()).normalized();
            const double r_off = prof.radius() + n.dot(rad) * distance;

            if (r_off > 1e-12 && std::abs(std::abs(n.dot(rad)) - 1.0) <= 1e-9) {
                Curve c = Curve::circle(prof.origin(), prof.x(), prof.y(), r_off);
                c.set_domain(t0, t1);
                return turned ? Surface::revolution(s.origin(), s.z(), c, 0.0, 2.0 * PI) : Surface::extrusion(c, s.z(), 0.0, 1.0);
            }
        }
    }

    const auto point_off = [&](double t) { return prof.point_at(t) + normal_at(t) * distance; };
    const bool periodic = prof.period() > 0.0;
    const double h = (t1 - t0) * 1e-5;
    const Vector d0 = periodic
        ? (point_off(t0 + h) - point_off(t1 - h)) * (0.5 / h)
        : Vector();
    std::vector<double> ts;

    if (prof.kind() == Curve::Kind::Nurbs) {
        const std::vector<double> spans = prof.nurbs().get_span_vector();

        for (size_t i = 0; i + 1 < spans.size(); ++i)
            for (int j = 0; j < 4; ++j)
                ts.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / 4.0);

        if (!spans.empty())
            ts.push_back(spans.back());
    } else {
        for (int i = 0; i <= 32; ++i)
            ts.push_back(t0 + (t1 - t0) * i / 32.0);
    }

    NurbsCurve best;

    for (int iter = 0; iter < 8; ++iter) {
        std::vector<Point> pts;
        pts.reserve(ts.size());

        for (double t : ts)
            pts.push_back(point_off(t));

        if (periodic && !pts.empty())
            pts.back() = pts.front();

        const NurbsCurve c = periodic
            ? NurbsCurve::create_interpolated_with_end_derivatives(pts, ts, d0, d0)
            : NurbsCurve::create_interpolated(pts, ts);

        if (!c.is_valid())
            break;

        best = c;
        std::vector<bool> split(ts.size() - 1, false);
        bool ok = true;

        for (size_t i = 0; i + 1 < ts.size(); ++i)
            for (int k = 1; k < 4; ++k) {
                const double t = ts[i] + (ts[i + 1] - ts[i]) * k / 4.0;

                if (point_off(t).distance(c.point_at(t)) > tol * 0.05) {
                    split[i] = true;
                    ok = false;
                    break;
                }
            }

        if (ok || ts.size() > 513)
            break;

        std::vector<double> next;

        for (size_t i = 0; i + 1 < ts.size(); ++i) {
            next.push_back(ts[i]);

            if (split[i])
                next.push_back(0.5 * (ts[i] + ts[i + 1]));
        }

        next.push_back(ts.back());
        ts = std::move(next);
    }

    if (!best.is_valid())
        return Surface();

    return turned ? Surface::revolution(s.origin(), s.z(), Curve(best), 0.0, 2.0 * PI) : Surface::extrusion(Curve(best), s.z(), 0.0, 1.0);
}

/// SURFACE_OF_REVOLUTION or SURFACE_OF_LINEAR_EXTRUSION (including OFFSET_SURFACE over one) with its STEP pcurve parameter scales (u_scale, v_scale); none otherwise.
std::optional<std::tuple<Surface, double, double>> StepReader::swept_surface(int id, const Point* hint_pt) {

    const auto [basis_id, offset] = resolve_offset(id);
    const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;
    std::optional<std::tuple<Surface, double, double>> res;

    if (const StepSubEntity* rev = e ? e->find("SURFACE_OF_REVOLUTION") : nullptr) {
        const std::vector<int> refs = all_refs(rev->params);
        const StepSubEntity* axis = refs.size() > 1 && get(refs[1]) ? get(refs[1])->find("AXIS1_PLACEMENT") : nullptr;
        const std::vector<int> ax_refs = axis ? all_refs(axis->params) : std::vector<int>();
        const std::optional<Curve> profile = !ax_refs.empty() ? swept_curve_of(basis_curve_of(refs[0])) : std::nullopt;
        const Vector z = ax_refs.size() > 1 ? get_direction(ax_refs[1]) : Vector(0, 0, 1);

        if (!profile || !profile->is_valid() || !(z.magnitude() > 1e-12))
            return std::nullopt;

        const auto line3 = line_of(basis_curve_of(refs[0]));
        const double vs = profile->period() > 0.0 ? angle_unit() : line3 && line3->second.magnitude() > 0.0 ? line3->second.magnitude() : 1.0;

        res = std::make_tuple(Surface::revolution(get_point(ax_refs[0]), z, *profile, 0.0, 2.0 * PI), angle_unit(), vs);
    } else if (const StepSubEntity* ext = e ? e->find("SURFACE_OF_LINEAR_EXTRUSION") : nullptr) {
        const std::vector<int> refs = all_refs(ext->params);
        const std::optional<Curve> profile = refs.size() > 1 ? swept_curve_of(basis_curve_of(refs[0])) : std::nullopt;
        const StepEntity* ve = refs.size() > 1 ? get(refs[1]) : nullptr;
        const StepSubEntity* vec = ve ? ve->find("VECTOR") : nullptr;
        const std::vector<double> mag = vec ? nums(vec->params) : std::vector<double>();
        const Vector dir = vec ? get_direction(first_ref(vec->params)) : Vector(0, 0, 0);

        if (!profile || !profile->is_valid() || mag.empty() || !(std::abs(mag[0]) > 0.0) || !(dir.magnitude() > 1e-12))
            return std::nullopt;

        const Vector axis = dir.normalized() * mag[0];

        if (profile->kind() == Curve::Kind::Line && profile->x().cross(axis.normalized()).magnitude() <= 1e-12)
            return std::nullopt;

        const auto line3 = line_of(basis_curve_of(refs[0]));
        const double us = profile->period() > 0.0 ? angle_unit() : line3 && line3->second.magnitude() > 0.0 ? line3->second.magnitude() : 1.0;

        res = std::make_tuple(Surface::extrusion(*profile, axis, 0.0, 1.0), us, std::abs(mag[0]));
    }

    if (res && offset != 0.0) {
        const Surface& base = std::get<0>(*res);
        std::optional<double> p_hint;
        if (hint_pt) {
            const auto uv = base.closest_parameters(*hint_pt);
            p_hint = base.kind() == Surface::Kind::Revolution ? uv.second : uv.first;
        }
        Surface off = offset_swept(base, offset, std::max(1e-7, uncertainty()), p_hint);

        if (!off.is_valid())
            return std::nullopt;

        std::get<0>(*res) = std::move(off);
    }

    return res;
}

/// CYLINDRICAL, CONICAL, SPHERICAL or TOROIDAL_SURFACE (including OFFSET_SURFACE over one) as an analytic face; kind 0 otherwise.
AnFace StepReader::get_analytic_srf(int id, bool* flip_sense) {

    AnFace an;
    const auto [basis_id, offset] = resolve_offset(id);
    const StepEntity* e = basis_id >= 0 ? get(basis_id) : nullptr;

    if (!e)
        return an;

    const std::vector<std::string> kinds =
        {"CYLINDRICAL_SURFACE", "CONICAL_SURFACE", "SPHERICAL_SURFACE", "TOROIDAL_SURFACE"};

    for (size_t i = 0; i < kinds.size(); i++) {
        const StepSubEntity* sub = e->find(kinds[i]);

        if (!sub)
            continue;

        const int ax_ref = first_ref(sub->params);

        if (ax_ref < 0)
            return an;

        an.a = get_axis2(ax_ref);

        if (!an.a.ok)
            return an;

        const std::vector<double> rr = nums(sub->params);
        int kind = (int)i + 2;
        double radius = rr.empty() ? 0.0 : rr[0];
        double r2 = rr.size() > 1 ? rr[1] * (kind == 3 ? angle_unit() : 1.0) : 0.0;

        if (kind == 5 && radius == 0.0 && r2 > 0.0) {
            kind = 4;
            radius = r2;
            r2 = 0.0;
        }

        if (!std::isfinite(radius) || !std::isfinite(r2) || (kind == 3 ? radius < 0.0 : radius <= 0.0) || (kind == 5 && r2 <= 0.0))
            return AnFace();

        if (offset != 0.0) {
            if (kind == 2) {
                radius += offset;

                if (radius < 0.0) {
                    radius = -radius;
                    an.a.ax = an.a.ax * -1.0;
                    an.a.ay = an.a.ay * -1.0;

                    if (flip_sense)
                        *flip_sense = !*flip_sense;
                }
            } else if (kind == 3) {
                an.a.origin = an.a.origin - an.a.az * (offset * std::sin(r2));
                radius += offset * std::cos(r2);

                if (radius < 0.0 && std::abs(std::sin(r2)) > 1e-12) {
                    const double t0 = -radius / std::sin(r2);
                    an.a.origin = an.a.origin + an.a.az * (t0 * std::cos(r2));
                    radius = 0.0;
                }
            } else if (kind == 4) {
                radius += offset;

                if (radius < 0.0) {
                    radius = -radius;
                    an.a.ax = an.a.ax * -1.0;
                    an.a.az = an.a.az * -1.0;

                    if (flip_sense)
                        *flip_sense = !*flip_sense;
                }
            } else {
                r2 += offset;

                if (r2 < 0.0) {
                    r2 = -r2;

                    if (flip_sense)
                        *flip_sense = !*flip_sense;
                }
            }

            if ((kind == 3 ? radius < 0.0 : radius <= 0.0) || (kind == 5 && r2 <= 0.0))
                return AnFace();
        }

        an.kind = kind;
        an.radius = radius;
        an.r2 = r2;

        return an;
    }

    return an;
}

/// Source 2D analytic frame; do not interpret a 2D direction as a 3D default axis.
Axis2 StepReader::pcurve_circle_axis(int id) {
    const StepEntity* entity = get(id);
    const StepSubEntity* placement = entity ? entity->find("AXIS2_PLACEMENT_2D") : nullptr;
    if (!placement) return get_axis2(id);
    const auto references = all_refs(placement->params);
    Axis2 axis;
    if (references.empty()) return axis;
    const StepEntity* origin = get(references[0]);
    const StepSubEntity* point = origin ? origin->find("CARTESIAN_POINT") : nullptr;
    const auto xy = point ? coords(point->params) : std::vector<double>();
    if (xy.size() != 2 || !std::isfinite(xy[0]) || !std::isfinite(xy[1])) return axis;
    axis.origin = Point(xy[0], xy[1], 0);
    if (references.size() > 1) {
        const StepEntity* direction = get(references[1]);
        const StepSubEntity* item = direction ? direction->find("DIRECTION") : nullptr;
        const auto values = item ? coords(item->params) : std::vector<double>();
        if (values.size() != 2 || !std::isfinite(values[0]) || !std::isfinite(values[1])) return axis;
        const double norm = std::hypot(values[0], values[1]);
        if (!(norm > 0) || !std::isfinite(norm)) return axis;
        axis.ax = Vector(values[0] / norm, values[1] / norm, 0);
    }
    axis.ay = Vector(-axis.ax[1], axis.ax[0], 0);
    axis.ok = true;
    return axis;
}

/// Transfer the original rational cos/sin law, not equal-angle samples, to its source UV circle.
NurbsCurve StepReader::source_circle_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world) {
    const StepEntity* source = get(basis_curve_of(geometry_id));
    const StepSubEntity* circle = source ? source->find("CIRCLE") : nullptr;
    const StepEntity* image = get(pcurve_id);
    const StepSubEntity* pcircle = image ? image->find("CIRCLE") : nullptr;
    if (!circle || !pcircle || !world.is_valid() || world.dimension() != 3) return NurbsCurve();
    const Axis2 from = get_axis2(first_ref(circle->params));
    const Axis2 to = pcurve_circle_axis(first_ref(pcircle->params));
    const auto radii = nums(circle->params), pradii = nums(pcircle->params);
    if (!from.ok || !to.ok || radii.empty() || pradii.empty() || !(radii[0] > 0) ||
        !(pradii[0] > 0) || !std::isfinite(radii[0]) || !std::isfinite(pradii[0]) ||
        to.origin[2] != 0 || to.ax[2] != 0 || to.ay[2] != 0) return NurbsCurve();
    const double ratio = pradii[0] / radii[0];
    if (!std::isfinite(ratio)) return NurbsCurve();
    NurbsCurve result(3, world.is_rational(), world.order(), world.cv_count());
    result.m_nurbsknot = world.m_nurbsknot;
    for (int i = 0; i < world.cv_count(); ++i) {
        const double weight = world.weight(i);
        if (!(weight > 0) || !std::isfinite(weight)) return NurbsCurve();
        const Vector radial = world.get_cv(i) - from.origin;
        const Point uv = to.origin + to.ax * (ratio * radial.dot(from.ax)) +
            to.ay * (ratio * radial.dot(from.ay));
        if (!std::isfinite(uv[0]) || !std::isfinite(uv[1]) ||
            !result.set_cv_4d(i, uv[0] * weight, uv[1] * weight, 0, weight)) return NurbsCurve();
    }
    return result.is_valid() ? result : NurbsCurve();
}

/// Point and scaled direction of a LINE (its VECTOR's unit orientation times magnitude); none otherwise.
std::optional<std::pair<Point, Vector>> StepReader::line_of(int id) {
    const StepEntity* e = get(id);
    const StepSubEntity* line = e ? e->find("LINE") : nullptr;
    const std::vector<int> refs = line ? all_refs(line->params) : std::vector<int>();
    const StepEntity* v = refs.size() > 1 ? get(refs[1]) : nullptr;
    const StepSubEntity* vector = v ? v->find("VECTOR") : nullptr;
    const std::vector<double> magnitude = vector ? nums(vector->params) : std::vector<double>();
    if (!vector || magnitude.empty()) return std::nullopt;
    const StepEntity* d = get(first_ref(vector->params));
    const std::vector<double> xyz = d && d->find("DIRECTION") ? coords(d->find("DIRECTION")->params) : std::vector<double>();
    if (xyz.size() < 2) return std::nullopt;
    const Vector dir(xyz[0], xyz[1], xyz.size() > 2 ? xyz[2] : 0.0);
    if (!(dir.magnitude() > 0.0)) return std::nullopt;
    return std::make_pair(get_point(refs[0]), dir.normalized() * magnitude[0]);
}

/// A 2D LINE pcurve over the parameters its edge's 3D basis takes at the world curve's ends (a SURFACE_CURVE shares one parameter).
NurbsCurve StepReader::source_line_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world) {
    const int basis = basis_curve_of(geometry_id);
    const auto image = line_of(pcurve_id);
    if (!image || !world.is_valid()) return NurbsCurve();
    double t0 = NAN, t1 = NAN;
    const auto unwrap = [&](double& a, double& b, double origin, double period, double tm_raw, bool fwd_tan, bool closed_world, bool snap_end) {
        if (!(period > 0.0)) return;
        if (snap_end && std::abs(a - (origin + period)) <= 1e-7)
            a = origin;
        if (closed_world)
            b = a + (fwd_tan ? period : -period);
        else {
            const double tm = Curve::wrapped(tm_raw, a, period);
            const double fwd = Curve::wrapped(b, a, period);
            b = a < tm && tm < fwd ? fwd : fwd - period;
        }
    };
    const bool closed_world = world.point_at_start().distance(world.point_at_end()) <= 1e-7 && world.is_closed();
    const Vector wtan = world.tangent_at(world.domain_start());
    if (const auto line3 = line_of(basis); line3 && line3->second.dot(line3->second) > 0.0) {
        t0 = (world.point_at_start() - line3->first).dot(line3->second) / line3->second.dot(line3->second);
        t1 = (world.point_at_end() - line3->first).dot(line3->second) / line3->second.dot(line3->second);
    } else if (const NurbsCurve nc = get_nurbs_curve(basis); nc.is_valid()) {
        t0 = nc.closest_parameter(world.point_at_start());
        t1 = nc.closest_parameter(world.point_at_end());
        if (nc.is_closed()) {
            const double period = nc.domain_end() - nc.domain_start();
            const double tm_raw = nc.closest_parameter(world.point_at(world.domain_middle()));
            const bool snap = closed_world || tm_raw - nc.domain_start() < 0.5 * period;
            unwrap(t0, t1, nc.domain_start(), period, tm_raw, nc.tangent_at(t0).dot(wtan) >= 0.0, closed_world, snap);
        }
    } else if (const auto c = curve_of(basis)) {
        t0 = c->closest_parameter(world.point_at_start());
        t1 = c->closest_parameter(world.point_at_end());
        if (c->period() > 0.0) {
            unwrap(t0, t1, 0.0, c->period(), c->closest_parameter(world.point_at(world.domain_middle())),
                   c->tangent_at(std::abs(t0 - c->period()) <= 1e-7 ? 0.0 : t0).dot(wtan) >= 0.0, closed_world, true);
            if (angle_unit() > 0.0) {
                t0 /= angle_unit();
                t1 /= angle_unit();
            }
        }
    }
    if (!std::isfinite(t0) || !std::isfinite(t1) || t0 == t1) return NurbsCurve();
    return NurbsCurve::create(false, 1, {image->first + image->second * t0, image->first + image->second * t1});
}

/// A 2D TRIMMED_CURVE of a B-spline or LINE between PARAMETER_VALUE trims; invalid otherwise.
NurbsCurve StepReader::trimmed_pcurve(int id) {
    const StepEntity* e = get(id);
    const StepSubEntity* trim = e ? e->find("TRIMMED_CURVE") : nullptr;
    if (!trim || trim->params.size() < 4) return NurbsCurve();
    double t[2] = {NAN, NAN};
    for (int k = 0; k < 2; ++k)
        for (const StepParam& item : trim->params[2 + k].list)
            if (item.str == "PARAMETER_VALUE" && !item.list.empty()) t[k] = item.list[0].num;
    const int basis = first_ref(trim->params);
    NurbsCurve c = get_nurbs_curve(basis);
    if (const auto line = line_of(basis)) c = NurbsCurve::create(false, 1, {line->first + line->second * t[0], line->first + line->second * t[1]});
    else if (!c.is_valid() || !std::isfinite(t[0] + t[1]) || !c.trim(std::min(t[0], t[1]), std::max(t[0], t[1])) || (t[0] > t[1] && !c.reverse())) return NurbsCurve();
    return c;
}

/// All original NURBS pcurves on this exact support, including like-seams.
std::vector<NurbsCurve> StepReader::original_pcurves(int geometry_id, int surface_id, const NurbsCurve& world) {
    const StepSubEntity* source = surface_curve(geometry_id);
    std::vector<NurbsCurve> curves;
    if (!source) return curves;
    for (int associated : list_refs(source->params)) {
        const StepEntity* item = get(associated);
        const StepSubEntity* pc = item ? item->find("PCURVE") : nullptr;
        const auto references = pc ? all_refs(pc->params) : std::vector<int>();
        if (references.size() < 2 || references[0] != surface_id) continue;
        const StepEntity* representation = get(references[1]);
        const StepSubEntity* definition = representation ? representation->find("DEFINITIONAL_REPRESENTATION") : nullptr;
        if (definition && definition->params.empty()) definition = representation->find("REPRESENTATION");
        const auto items = definition ? list_refs(definition->params) : std::vector<int>();
        if (items.empty()) continue;
        NurbsCurve curve = get_nurbs_curve(items.front());
        if (!curve.is_valid()) curve = trimmed_pcurve(items.front());
        if (!curve.is_valid()) curve = source_circle_pcurve(geometry_id, items.front(), world);
        if (!curve.is_valid()) curve = source_line_pcurve(geometry_id, items.front(), world);
        if (curve.is_valid()) curves.push_back(std::move(curve));
    }
    return curves;
}


/// Whether a degenerated edge was made across a gap that the curves of later edges would close: read again with the reach they give its vertex.
bool BRepBuilder::reread() const {
    for (const auto& [vertex, under] : lacking)
        if (reach.at(vertex) > under)
            return true;
    return false;
}

/// Return the brep vertex of a VERTEX_POINT, creating it once.
int BRepBuilder::get_vertex(int vp_id) {

    const auto it = vmap.find(vp_id);

    if (it != vmap.end())
        return it->second;

    const std::optional<Point> p = r.get_vertex_point(vp_id);

    if (!p)
        throw std::runtime_error("vertex #" + std::to_string(vp_id) + " is not a VERTEX_POINT");

    return vmap[vp_id] = brep.add_vertex(*p);
}

/// Cartesian trim selectors of a circle are physical bounds, not disposable wrappers.
std::optional<Point> BRepBuilder::cartesian_trim(const StepParam& selector) {
    for (int id : all_refs(selector.list)) {
        const StepEntity* point = r.get(id);
        if (point && point->has("CARTESIAN_POINT")) return r.get_point(id);
    }
    return std::nullopt;
}

/// Partition is a proposal; preserve the actual trim angles and circular locus.
int BRepBuilder::trimmed_circle_quarter_count(const Axis2& axis, double radius, const Point& start, const Point& end) const {
    const double first = angle_of(axis, start);
    double last = angle_of(axis, end);
    if (last == first) return 0;
    if (last < first) last += 2 * PI;
    const double span = last - first;
    const int quarters = static_cast<int>(std::floor(span / PI_2 + .5));
    if (quarters < 1 || quarters > 4 || !(span / quarters < PI)) return 0;
    const double endpoint_gap = 2 * radius * std::abs(std::sin((span - quarters * PI_2) * .5));
    return std::isfinite(endpoint_gap) && endpoint_gap <= tolerance ? quarters : 0;
}

NurbsCurve BRepBuilder::trimmed_circle(const StepSubEntity& trim, const Point& start, const Point& end,
                          bool edge_sense) {
    if (trim.params.size() < 6 || trim.params[4].tag != StepTag::Enum ||
        (trim.params[4].str != "T" && trim.params[4].str != "F") ||
        trim.params[5].tag != StepTag::Enum || trim.params[5].str != "CARTESIAN")
        return NurbsCurve();
    const int basis_id = first_ref(trim.params);
    const StepEntity* basis = r.get(basis_id);
    const StepSubEntity* circle = basis ? basis->find("CIRCLE") : nullptr;
    const auto first = cartesian_trim(trim.params[2]), last = cartesian_trim(trim.params[3]);
    if (!circle || !first || !last || first->distance(*last) == 0) return NurbsCurve();
    const Point expected_start = edge_sense ? *first : *last;
    const Point expected_end = edge_sense ? *last : *first;
    if (!(start.distance(expected_start) <= tolerance) || !(end.distance(expected_end) <= tolerance))
        return NurbsCurve();
    const int axis_id = first_ref(circle->params);
    const auto radii = nums(circle->params);
    const Axis2 axis = r.get_axis2(axis_id);
    if (!axis.ok || radii.empty() || !std::isfinite(radii[0]) || !(radii[0] > 0)) return NurbsCurve();
    for (const Point& endpoint : {start, end}) {
        const double angle = angle_of(axis, endpoint);
        const Point on_circle = axis.origin + (axis.ax * std::cos(angle) + axis.ay * std::sin(angle)) * radii[0];
        if (!(on_circle.distance(endpoint) <= tolerance)) return NurbsCurve();
    }
    const bool forward = (trim.params[4].str == "T") == edge_sense;
    const Point& arc_start = forward ? start : end;
    const Point& arc_end = forward ? end : start;
    const int quarters = trimmed_circle_quarter_count(axis, radii[0], arc_start, arc_end);
    NurbsCurve result = circle_nurbs(axis, radii[0], arc_start, arc_end, quarters, true);
    if (!forward && !result.reverse()) return NurbsCurve();
    return result;
}

/// The part of a basis B-spline between the edge vertices, the whole curve when its ends are already there.
NurbsCurve BRepBuilder::trimmed_to(NurbsCurve c, const Point& vs, const Point& ve) const {

    const double tol = std::max(tolerance, r.uncertainty());
    const double t0 = c.closest_parameter(vs);
    const double t1 = c.closest_parameter(ve);
    const double span = c.domain_end() - c.domain_start();
    double extent = 0.0;

    for (int k = 1; k <= 8; ++k)
        extent = std::max(extent, c.point_at(c.domain_start() + span * k / 8.0).distance(c.point_at_start()));

    const double loop_tol = extent > 0.0 ? std::max(tol, 1e-2 * extent) : tol;

    if (vs.distance(ve) <= tol && c.point_at_start().distance(c.point_at_end()) <= loop_tol) {
        if (t0 > c.domain_start() + 1e-9 * span && t0 < c.domain_end() - 1e-9 * span &&
            c.point_at(t0).distance(vs) + tol < std::min(c.point_at_start().distance(vs), c.point_at_end().distance(vs))) {
            NurbsCurve head = c, tail = c;

            if (head.trim(t0, c.domain_end()) && tail.trim(c.domain_start(), t0)) {
                const NurbsCurve reamed = joined(head, tail);

                if (reamed.is_valid())
                    return reamed;
            }
        }

        return c;
    }

    if (std::abs(t0 - c.domain_start()) <= 1e-9 * span && std::abs(t1 - c.domain_end()) <= 1e-9 * span)
        return c;

    const double first = !(t0 < t1) && c.point_at_start().distance(vs) <= tol ? c.domain_start() : t0;
    const double last = !(first < t1) && c.point_at_end().distance(ve) <= tol ? c.domain_end() : t1;
    NurbsCurve head = c;
    NurbsCurve tail = c;

    if (!(first < last) && c.point_at_start().distance(c.point_at_end()) <= loop_tol && head.trim(t0, c.domain_end()) &&
        tail.trim(c.domain_start(), t1)) {
        const NurbsCurve wrapped = joined(head, tail);

        if (wrapped.is_valid())
            return wrapped;
    }

    if (first > last + 1e-12 * span) {
        NurbsCurve rev = c;

        if (rev.trim(last, first) && rev.reverse())
            return rev;
    }

    if (std::abs(first - last) <= 1e-12 * span) {
        if (c.point_at_end().distance(vs) + c.point_at_start().distance(ve) < c.point_at_start().distance(vs) + c.point_at_end().distance(ve))
            c.reverse();

        return c;
    }

    if (!(first < last) || !c.trim(first, last))
        throw std::runtime_error("edge vertices do not bound a part of its B-spline curve");

    return c;
}

/// Exact 3D curve of an edge from vs to ve on its basis: line, polyline, circle, ellipse, hyperbola or B-spline, trimmed to the vertices; throws for any other curve.
NurbsCurve BRepBuilder::edge_curve(int curve_id, const Point& vs, const Point& ve, bool edge_sense, int depth) {

    const StepEntity* e = r.get(curve_id);

    if (!e || depth > MAX_DEPTH)
        throw std::runtime_error("edge curve #" + std::to_string(curve_id) + " is missing");

    if (const StepSubEntity* trim = e->find("TRIMMED_CURVE")) {
        const NurbsCurve arc = trimmed_circle(*trim, vs, ve, edge_sense);

        return arc.is_valid() ? arc : edge_curve(r.basis_curve_of(first_ref(trim->params)), vs, ve, edge_sense, depth + 1);
    }

    // A vertex beside the file's line stays there and its tolerance reaches the edge; a line as far from both is shifted onto them.
    if (e->has("LINE")) {
        const std::optional<Curve> line = r.curve_of(curve_id);
        const double precision = std::max(tolerance, r.uncertainty());
        Point a = line ? line->closest_point(vs) : vs, b = line ? line->closest_point(ve) : ve;
        const double off_a = a.distance(vs), off_b = b.distance(ve);

        if (std::max(off_a, off_b) > precision && std::abs(off_a - off_b) < precision && std::abs(a.distance(b) - vs.distance(ve)) < tolerance)
            b = vs + (b - a), a = vs;

        return NurbsCurve::create(false, 1, {a.distance(vs) > tolerance ? a : vs, b.distance(ve) > tolerance ? b : ve});
    }

    if (const StepSubEntity* polyline = e->find("POLYLINE")) {
        std::vector<Point> pts;

        for (int id : list_refs(polyline->params))
            pts.push_back(r.get_point(id));

        if (!edge_sense)
            std::reverse(pts.begin(), pts.end());

        return NurbsCurve::create(false, 1, pts);
    }

    if (curve_params(*e)) {
        NurbsCurve c = r.get_nurbs_curve(curve_id);

        if (!c.is_valid() || (!edge_sense && !c.reverse()))
            throw std::runtime_error("B-spline curve #" + std::to_string(curve_id) + " is invalid");

        return trimmed_to(c, vs, ve);
    }

    for (const char* type : {"CIRCLE", "ELLIPSE", "PARABOLA", "HYPERBOLA"}) {
        const StepSubEntity* conic = e->find(type);

        if (!conic)
            continue;

        const Axis2 a = r.get_axis2(first_ref(conic->params));
        const std::vector<double> rr = nums(conic->params);
        const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");

        if (!a.ok || rr.empty() || !(rr[0] > 0.0) || (two && (rr.size() < 2 || !(rr[1] > 0.0))))
            throw std::runtime_error(std::string(type) + " #" + std::to_string(curve_id) + " is invalid");

        if (e->has("PARABOLA"))
            return parabola_nurbs(a, rr[0], vs, ve);

        if (e->has("HYPERBOLA"))
            return hyperbola_nurbs(a, rr[0], rr[1], vs, ve);

        const double r2 = e->has("ELLIPSE") ? rr[1] : 0.0;
        NurbsCurve arc = edge_sense ? circle_nurbs(a, rr[0], vs, ve, 0, false, r2) : circle_nurbs(a, rr[0], ve, vs, 0, false, r2);

        if (!edge_sense && !arc.reverse())
            return NurbsCurve();

        return arc;
    }

    throw std::runtime_error("curve #" + std::to_string(curve_id) + " " + (e->parts.empty() ? "" : e->parts[0].type) + " is not supported");
}

/// BRep edge of an EDGE_CURVE with its exact curve, made once.
int BRepBuilder::get_edge(int ec_id) {

    const auto it = emap.find(ec_id);

    if (it != emap.end())
        return it->second;

    const std::vector<int> refs = edge_refs(r, ec_id);

    if (refs.size() < 3)
        throw std::runtime_error("edge #" + std::to_string(ec_id) + " is not an EDGE_CURVE");

    const int sv = get_vertex(refs[0]);
    const int ev = get_vertex(refs[1]);
    const bool edge_sense = last_flag(r.get(ec_id)->find("EDGE_CURVE")->params, true);
    const NurbsCurve crv3d = edge_curve(r.basis_curve_of(refs[2]), brep.m_vertices[sv].point, brep.m_vertices[ev].point, edge_sense);

    if (!crv3d.is_valid())
        throw std::runtime_error("edge #" + std::to_string(ec_id) + " has no valid curve");

    reach[sv] = std::max(reach[sv], crv3d.point_at_start().distance(brep.m_vertices[sv].point));
    reach[ev] = std::max(reach[ev], crv3d.point_at_end().distance(brep.m_vertices[ev].point));

    return emap[ec_id] = brep.add_edge(brep.add_curve_3d(crv3d), sv, ev);
}

/// Loops of an analytic face, each edge use with canonical (s, t) samples of its curve unwrapped along the traversal; inner loops shifted by whole turns onto the outer one; precision is ShapeFix's on the face.
std::vector<Loop> BRepBuilder::analytic_loops(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an, double& precision) {

    std::vector<Loop> loops;

    for (int bid : bound_refs) {
        if (vertex_loop_ref(r, bid) >= 0)
            continue;

        const std::optional<Bound> b = bound_loop(r, bid);

        if (!b)
            throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

        Loop lp;
        lp.is_outer = b->is_outer;
        lp.projected = true;

        for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
            if (an.kind == 4)
                split_at_poles(get_edge(use.first), an);

            for (int edge : pieces(get_edge(use.first), use.second)) {
                LoopEdge le;
                le.edge_idx = edge;
                le.reversed = use.second;
                le.uv = use_st(an, lp, le.edge_idx, le.reversed);
                lp.edges.push_back(le);
            }
        }

        loops.push_back(lp);
    }

    const bool none_outer = std::none_of(loops.begin(), loops.end(), [](const Loop& lp) { return lp.is_outer; });
    precision = face_precision(loops);
    for (Loop& lp : loops)
        align_at_poles(lp, an, lp.is_outer || bound_refs.size() == 1, none_outer, [&](const LoopEdge& le) { return leaves_pole(an, le, precision); });

    join_seamless(loops, an, bound_refs);
    add_natural_bound(loops, an, bound_refs);
    pick_outer_loop(loops);
    split_seams(loops, 2.0 * PI, an.kind == 5 ? 2.0 * PI : 0.0);
    center_inner_loops(loops, 2.0 * PI);

    return loops;
}

/// Fitted pcurves of one loop in the chart, plus a degenerated edge across each pole or apex gap between consecutive edges.
std::vector<PendingEdge> BRepBuilder::analytic_pending(const Loop& lp, const AnFace& an, const Window& w, const NurbsSurface& srf, double precision) {

    const std::vector<std::vector<Point>> chains = analytic_chains(lp, an, w, [&](const LoopEdge& le) { return leaves_pole(an, le, precision); });
    const Preimage pre = [&](const Point& p, const Point& guess) { return analytic_uv(an, w, p, guess); };
    std::vector<PendingEdge> pl;

    for (size_t k = 0; k < lp.edges.size(); k++) {
        std::vector<Point> seeds = chains[k];

        if (lp.edges[k].reversed)
            std::reverse(seeds.begin(), seeds.end());

        pl.push_back({lp.edges[k].edge_idx, lp.edges[k].reversed, use_pcurve(lp.edges[k].edge_idx, lp.edges[k].reversed, srf, pre, seeds)});
    }

    std::vector<PendingEdge> out;

    for (size_t k = 0; k < pl.size(); k++) {
        out.push_back(pl[k]);

        const PendingEdge& next = pl[(k + 1) % pl.size()];
        const Point a2 = pl[k].c2d.point_at_end();
        const Point b2 = next.c2d.point_at_start();
        const BRepEdge& be = brep.m_edges[pl[k].edge];
        const int vertex = pl[k].reversed ? be.start_vertex : be.end_vertex;

        const Point pa = chart_eval(an, w, a2);
        const Point pb = chart_eval(an, w, b2);
        const Point pm = chart_eval(an, w, Point(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]), 0.0));
        const double held = vertex_tolerance(vertex), reach = precision < held ? 2.0 * held : precision;

        // ShapeFix_Wire::FixDegenerated (ShapeAnalysis_Wire::CheckDegenerated): a degenerated edge only where the vertex lies within its reach of a pole or an apex
        // and the gap's ends and middle within it of each other (ShapeAnalysis_Surface::IsDegenerated).
        if (std::abs(a2[0] - b2[0]) + std::abs(a2[1] - b2[1]) <= 1e-12 * (1.0 + std::abs(a2[0]) + std::abs(a2[1])) ||
            std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)}) > reach || !an_pole_near(an, brep.m_vertices[vertex].point, reach))
            continue;

        // With no curve of its own the edge is its vertex: where the pcurve strays beyond the vertex's tolerance, at the 23 points our check holds it at, its tolerance reaches it.
        double off = 0.0;
        for (int k = 0; k <= 22; ++k)
            off = std::max(off, chart_eval(an, w, Point(a2[0] + (b2[0] - a2[0]) * k / 22, a2[1] + (b2[1] - a2[1]) * k / 22, 0.0)).distance(brep.m_vertices[vertex].point));

        out.push_back({brep.add_edge(-1, vertex, vertex, off > held ? off : 0.0), false, polyline_nurbs({a2, b2}, 2)});
    }

    return out;
}

/// Face on a cylinder, cone, sphere or torus: the exact kernel window of its loops with pcurves fitted in it.
void BRepBuilder::add_face_analytic(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an) {

    double precision = 0.0;
    std::vector<Loop> loops = analytic_loops(bound_refs, same_sense, an, precision);
    const std::optional<Window> w = analytic_window(loops, an);

    if (!w)
        throw std::runtime_error("analytic face has no chart window");

    const NurbsSurface srf = build_analytic_nurbs(an, w->su0, w->nsu, w->t0, w->t1, w->sv0, w->nsv);

    if (!srf.is_valid())
        throw std::runtime_error("analytic surface is invalid");

    const int srf_idx = brep.add_surface(srf);
    forms[srf_idx] = form_of(an, w->su0, w->nsu, w->t0, w->t1, w->sv0, w->nsv);
    outer_first(loops);

    std::vector<std::vector<PendingEdge>> pending;

    for (const Loop& lp : loops) {
        pending.push_back(analytic_pending(lp, an, *w, srf, precision));
        for (const PendingEdge& use : pending.back())
            hold(use, srf);
    }

    finish_face(srf_idx, !same_sense, pending);
}

/// Point of a VERTEX_POINT, far away when missing.
Point BRepBuilder::step_point_of(int vp_id) {
    return r.get_vertex_point(vp_id).value_or(Point(1e300, 1e300, 1e300));
}

/// The file vertex at q when one of the given VERTEX_POINTs sits there, else a new vertex.
int BRepBuilder::topo_vertex_at(const std::vector<int>& vl_vertex_ids, const Point& q, double tol) {

    for (int vid : vl_vertex_ids)
        if (step_point_of(vid).distance(q) <= tol)
            return get_vertex(vid);

    return brep.add_vertex(q);
}

/// Kernel surface of a VERTEX_LOOP face: the whole sphere or torus, the B-spline itself, invalid otherwise.
NurbsSurface BRepBuilder::vertex_loop_surface(int surface_ref) {

    const AnFace an = r.get_analytic_srf(surface_ref);

    if (an.kind == 4)
        return build_analytic_nurbs(an, 0, 4, 0, 0, -1, 2);

    if (an.kind == 5)
        return build_analytic_nurbs(an, 0, 4, 0, 0, 0, 4);

    if (an.kind == 0) {
        const NurbsSurface ns = r.get_nurbs_surface(surface_ref);
        if (ns.is_valid())
            return ns;
        if (const auto sw = r.swept_surface(surface_ref))
            return std::get<0>(*sw).nurbs();
    }

    return NurbsSurface();
}

/// Wire of a sphere-like surface: a degenerated edge at each pole and the seam used both ways; empty when the seam is invalid.
std::vector<PendingEdge> BRepBuilder::pole_wire(
    const NurbsSurface& srf,
    const std::vector<Point>& grid,
    const std::vector<int>& vl_vertex_ids,
    double tol
) {

    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = srf.domain(0);
    std::tie(v0, v1) = srf.domain(1);

    const int v_lo = topo_vertex_at(vl_vertex_ids, grid[0], tol);
    const int v_hi = topo_vertex_at(vl_vertex_ids, grid[NS - 1], tol);
    const NurbsCurve seam = srf.iso_curve(1, u0);

    if (!seam.is_valid())
        return {};

    const int ei_seam = brep.add_edge(brep.add_curve_3d(seam), v_lo, v_hi);
    const int ei_lo = brep.add_edge(-1, v_lo, v_lo);
    const int ei_hi = brep.add_edge(-1, v_hi, v_hi);

    return {
        {ei_lo, false, uv_line(u0, v0, u1, v0)},
        {ei_seam, false, uv_line(u1, v0, u1, v1)},
        {ei_hi, false, uv_line(u1, v1, u0, v1)},
        {ei_seam, true, uv_line(u0, v1, u0, v0)},
    };
}

/// Wire of a torus-like surface: the u seam and the v seam each used both ways; empty when a seam is invalid.
std::vector<PendingEdge> BRepBuilder::seam_wire(
    const NurbsSurface& srf,
    const std::vector<Point>& grid,
    const std::vector<int>& vl_vertex_ids,
    double tol
) {

    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = srf.domain(0);
    std::tie(v0, v1) = srf.domain(1);

    const int vtx = topo_vertex_at(vl_vertex_ids, grid[0], tol);
    const NurbsCurve c_u = srf.iso_curve(1, u0);
    const NurbsCurve c_v = srf.iso_curve(0, v0);

    if (!c_u.is_valid() || !c_v.is_valid())
        return {};

    const int ei_u = brep.add_edge(brep.add_curve_3d(c_u), vtx, vtx);
    const int ei_v = brep.add_edge(brep.add_curve_3d(c_v), vtx, vtx);

    return {
        {ei_v, false, uv_line(u0, v0, u1, v0)},
        {ei_u, false, uv_line(u1, v0, u1, v1)},
        {ei_v, true, uv_line(u1, v1, u0, v1)},
        {ei_u, true, uv_line(u0, v1, u0, v0)},
    };
}

/// Face bounded only by VERTEX_LOOPs: the whole surface, with seam and pole edges read off the surface (sphere-like or torus-like).
bool BRepBuilder::add_face_vertex_loop(const std::vector<int>& vl_vertex_ids, int surface_ref, bool same_sense) {

    const NurbsSurface srf = vertex_loop_surface(surface_ref);

    if (!srf.is_valid())
        return false;

    const std::vector<Point> grid = surface_grid(srf, NS);
    const double tol = grid_scale(grid) * 1e-7;

    if (!(tol > 0))
        return false;

    const bool closed_u = grid_closed(grid, NS, tol, true);
    const bool closed_v = grid_closed(grid, NS, tol, false);
    const bool degen_v0 = grid_degenerate(grid, NS, tol, 0);
    const bool degen_v1 = grid_degenerate(grid, NS, tol, NS - 1);

    if (!closed_u || !((degen_v0 && degen_v1) || closed_v))
        return false;

    const int si = brep.add_surface(srf);
    bool flip = false;
    const AnFace whole = r.get_analytic_srf(surface_ref, &flip);

    if (whole.kind == 4 || whole.kind == 5)
        forms[si] = form_of(whole, 0, 4, 0.0, 0.0, whole.kind == 4 ? -1 : 0, whole.kind == 4 ? 2 : 4);

    const std::vector<PendingEdge> wire =
        degen_v0 && degen_v1 ? pole_wire(srf, grid, vl_vertex_ids, tol) : seam_wire(srf, grid, vl_vertex_ids, tol);

    if (wire.empty())
        return false;

    finish_face(si, !(same_sense ^ (whole.kind >= 2 && flip)), {wire});

    return true;
}

/// VERTEX_POINT ids of the VERTEX_LOOP bounds; empty when any bound is an EDGE_LOOP.
std::vector<int> BRepBuilder::vertex_loop_ids(const std::vector<int>& bound_refs) const {

    std::vector<int> ids;

    for (int bid : bound_refs) {
        const StepEntity* bent = r.get(bid);
        const StepSubEntity* bsub = bent ? bent->find("FACE_OUTER_BOUND") : nullptr;

        if (bent && !bsub)
            bsub = bent->find("FACE_BOUND");

        const StepEntity* lent = bsub ? r.get(first_ref(bsub->params)) : nullptr;

        if (!lent)
            continue;

        if (lent->has("EDGE_LOOP"))
            return {};

        const StepSubEntity* vl = lent->find("VERTEX_LOOP");
        const int ref = vl ? first_ref(vl->params) : -1;

        if (ref >= 0)
            ids.push_back(ref);
    }

    return ids;
}

/// The file's pcurve of an edge on a B-spline surface: one certified against the world curve at the tolerance (error 0), else the one of least deviation (error); the forward or reversed seam alias by the use, a seam the face uses twice on one pcurve given its second alias.
std::optional<NurbsCurve> BRepBuilder::source_pcurve(int edge, int geometry_id, int surface_id, const NurbsSurface& support, bool forward, bool seam, bool whole_loop, double& error) {
    const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    const int basis_srf = r.resolve_offset(surface_id).first;
    const StepEntity* source = basis_srf >= 0 ? r.get(basis_srf) : nullptr;
    if (!support.is_valid() || !source || !surface_params(*source)) return std::nullopt;
    const auto deviation = [&](const NurbsCurve& pc) { return control_deviation(world, pc, [&](double u, double v) { return support.point(u, v); }); };
    std::vector<NurbsCurve> accepted, loose;
    const std::pair<double, double> periods = surface_periods(support);
    for (NurbsCurve pc : r.original_pcurves(geometry_id, surface_id, world)) {
        const Point middle = pc.point_at(pc.domain_middle());
        double shift[2] = {0.0, 0.0};
        for (int d = 0; d < 2; ++d) {
            const double period = d == 0 ? periods.first : periods.second;
            const auto domain = support.domain(d);
            if (period > 0.0 && (middle[d] < domain.first - 1e-9 * period || middle[d] > domain.second + 1e-9 * period))
                shift[d] = -period * std::floor((middle[d] - domain.first) / period);
        }
        for (int i = 0; i < pc.cv_count() && (shift[0] != 0.0 || shift[1] != 0.0); ++i) {
            const auto [x, y, z, w] = pc.get_cv_4d(i);
            pc.set_cv_4d(i, x + shift[0] * w, y + shift[1] * w, z, w);
        }
        // A pcurve of the whole curve an edge takes a stretch of shares the curve's parameter (SURFACE_CURVE): the edge's stretch of it is the edge's pcurve.
        if (NurbsCurve part = pc; pc.domain_start() <= world.domain_start() && world.domain_end() <= pc.domain_end() && world.domain_end() - world.domain_start() < pc.domain_end() - pc.domain_start() &&
            part.trim(world.domain_start(), world.domain_end()) && deviation(part) < deviation(pc))
            pc = std::move(part);
        NurbsCurve flipped = pc;
        if (!flipped.reverse()) continue;
        const auto matched = [&](const NurbsCurve& item) {
            return curve_surface_intersection::same_parameter(world, item, support, tolerance) == curve_surface_intersection::ParameterMatch::Matched;
        };
        bool is_accepted = false;
        if (matched(pc)) {
            is_accepted = true;
        } else if (matched(flipped)) {
            pc = std::move(flipped);
            is_accepted = true;
        } else {
            const NurbsCurve cut_pc = trim_loose_pcurve(pc, world, support, whole_loop, edge);
            const NurbsCurve cut_flip = trim_loose_pcurve(flipped, world, support, whole_loop, edge);
            NurbsCurve cut = deviation(cut_flip) < deviation(cut_pc) ? cut_flip : cut_pc;
            if (matched(cut)) {
                pc = std::move(cut);
                is_accepted = true;
            } else {
                pc = std::move(cut);
            }
        }
        const bool duplicate = std::any_of(accepted.begin(), accepted.end(), [&](const NurbsCurve& item) { return item.jsondump() == pc.jsondump(); });
        if (duplicate) continue;
        if (is_accepted) accepted.push_back(std::move(pc));
        else loose.push_back(std::move(pc));
    }
    std::vector<NurbsCurve>& pick = accepted.empty() ? loose : accepted;
    if (pick.empty()) return std::nullopt;
    if (seam && pick.size() == 1) pick.push_back(pick[0]);
    // A seam the file gives one boundary line for twice has its second alias a period across.
    for (int d = 0; d < 2 && pick.size() == 2; ++d) {
        const double period = d == 0 ? periods.first : periods.second;
        const auto along = [&](const NurbsCurve& pc, double bound) {
            for (double f : {0.0, 0.5, 1.0})
                if (std::abs(pc.point_at(pc.domain_start() + f * (pc.domain_end() - pc.domain_start()))[d] - bound) > 1e-9 * period) return false;
            return true;
        };
        const auto domain = support.domain(d);
        const bool low = along(pick[0], domain.first) && along(pick[1], domain.first);
        if (!(period > 0.0) || !(low || (along(pick[0], domain.second) && along(pick[1], domain.second)))) continue;
        for (int i = 0; i < pick[1].cv_count(); ++i) {
            const auto [x, y, z, w] = pick[1].get_cv_4d(i);
            const double shift = (low ? period : -period) * w;
            pick[1].set_cv_4d(i, x + (d == 0 ? shift : 0.0), y + (d == 1 ? shift : 0.0), z, w);
        }
    }
    if (pick.size() > 1 && deviation(pick[1]) < deviation(pick[0])) std::swap(pick[0], pick[1]);
    const int selected = pick.size() == 2 && deviation(pick[1]) <= 2.0 * deviation(pick[0]) + tolerance ? forward_seam(pick) : -1;
    NurbsCurve pc = selected < 0 ? pick.front() : pick[forward ? selected : 1 - selected];
    error = 0.0;
    if (!accepted.empty()) return pc;
    // XSAlgo_ShapeProcessor::CheckPCurve: the file's pcurve stays where its ends lie within the file's uncertainty of the curve's and its deviation is under
    // twice that, the edge and its vertices taking the deviation; cut first to the points nearest to the curve's ends where every edge of the loop has one.
    BRepEdge& be = brep.m_edges[edge];
    const double precision = r.uncertainty();
    const auto off = [&](const Point& uv, const Point& p) { return Point(support.point(uv[0], uv[1])).distance(p); };
    error = deviation(pc);
    if (off(pc.point_at_start(), world.point_at_start()) <= precision && off(pc.point_at_end(), world.point_at_end()) <= precision && error <= std::min(1.0, 2.0 * precision)) {
        be.tolerance = std::max(be.tolerance, error);
        for (const int vertex : {be.start_vertex, be.end_vertex})
            reach[vertex] = std::max(reach[vertex], error);
        error = 0.0;
    }
    return pc;
}

/// Loops of a face on a plane or B-spline surface: uv seeds of each edge use in curve order, exact pcurves under an affine projector or certified from the file.
void BRepBuilder::projected_loops(
    const std::vector<int>& bound_refs,
    const Proj& proj,
    const NurbsSurface& proj_srf,
    int surface_ref,
    bool same_sense,
    std::vector<Loop>& loops
) {

    const Proj exact = proj.kind == 1 ? proj : bilinear_projector(proj_srf);
    std::map<int, int> uses;
    for (int bid : bound_refs)
        if (const std::optional<Bound> b = bound_loop(r, bid))
            for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense))
                ++uses[use.first];

    for (int bid : bound_refs) {
        if (vertex_loop_ref(r, bid) >= 0)
            continue;

        const std::optional<Bound> b = bound_loop(r, bid);

        if (!b)
            throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

        Loop lp;
        lp.is_outer = b->is_outer;

        const std::vector<std::pair<int, bool>> chain = bound_uses(r, *b, same_sense);
        const bool whole_loop = proj.kind == 0 && std::all_of(chain.begin(), chain.end(), [&](const std::pair<int, bool>& use) {
            return !r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs()).empty();
        });

        for (const std::pair<int, bool>& use : chain) {
            LoopEdge le;
            le.edge_idx = get_edge(use.first);
            le.reversed = use.second;
            const BRepEdge& edge = brep.m_edges[le.edge_idx];

            if (proj.kind == 1 && edge.pcurves.empty() && brep.m_curves_3d[edge.curve_3d_index].kind() == Curve::Kind::Nurbs) {
                NurbsCurve c = brep.m_curves_3d[edge.curve_3d_index].nurbs();
                bool cut = false;

                for (int k = 0; k < 30 && remove_loop(c, proj, brep.m_vertices[edge.start_vertex].point, brep.m_vertices[edge.end_vertex].point, tolerance); k++)
                    cut = true;

                if (cut)
                    brep.m_curves_3d[edge.curve_3d_index] = Curve(c);
            }

            const NurbsCurve& world = brep.m_curves_3d[edge.curve_3d_index].nurbs();
            const std::optional<NurbsCurve> pc = source_pcurve(le.edge_idx, edge_geom_id(r, use.first), surface_ref, proj_srf, !le.reversed, uses[use.first] == 2, whole_loop, le.error);

            if (pc) {
                le.pc2d = *pc;
                le.exact = le.error == 0.0;
                le.source_pcurve = true;
                le.uv = sample_nurbs(le.pc2d, 48);
                if (!le.exact && le.error > std::max(tolerance, r.uncertainty()) && proj_srf.is_valid()) {
                    const std::vector<Point> pts = sample_nurbs(world, 48);
                    const std::vector<Point> alt = uv_of_samples(proj, proj_srf, pts);
                    double alt_err = 0.0;
                    for (size_t k = 0; k < pts.size() && k < alt.size(); ++k)
                        alt_err = std::max(alt_err, Point(proj_srf.point(alt[k][0], alt[k][1])).distance(pts[k]));
                    if (alt_err < 0.25 * le.error) {
                        le.uv = alt;
                        le.source_pcurve = false;
                    }
                }
                lp.edges.push_back(std::move(le));
                continue;
            }

            le.uv = uv_of_samples(proj, proj_srf, sample_nurbs(world, 48));
            le.pc2d = exact_pcurve(exact, world);
            le.exact = le.pc2d.is_valid() && (proj.kind == 1 || curve_surface_intersection::same_parameter(world, le.pc2d, proj_srf, tolerance) ==
                curve_surface_intersection::ParameterMatch::Matched);
            lp.edges.push_back(le);
        }

        loops.push_back(lp);
    }

    pick_outer_loop(loops);
}

/// Pending edges of a loop, with a degenerated edge across each uv gap at one vertex whose image stays within its reach.
std::vector<PendingEdge> BRepBuilder::projected_pending(const Loop& loop, const NurbsSurface& support, double precision) {
    const auto original = pending_of(loop);
    const std::array<double, 2> bound = partial_bounds(support);
    const double inverse = std::max(bound[0] > 0 ? 1.0 / bound[0] : 0.0, bound[1] > 0 ? 1.0 / bound[1] : 0.0);
    const double max_tolerance = std::max(1.0, r.uncertainty());
    std::vector<PendingEdge> result;
    for (size_t i = 0; i < original.size(); ++i) {
        const auto& current = original[i];
        const auto& next = original[(i + 1) % original.size()];
        result.push_back(current);
        if (!support.is_valid() || !current.c2d.is_valid() || !next.c2d.is_valid())
            continue;
        const auto& first_edge = brep.m_edges.at(current.edge);
        const auto& second_edge = brep.m_edges.at(next.edge);
        const int vertex = current.reversed ? first_edge.start_vertex : first_edge.end_vertex;
        const int next_vertex = next.reversed ? second_edge.end_vertex : second_edge.start_vertex;
        if (vertex != next_vertex)
            continue;
        const Point a = current.c2d.point_at_end(), b = next.c2d.point_at_start();
        if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
            continue;
        // ShapeFix_Wire::FixDegenerated, then FixLacking: with the tolerance the vertex has after the faces before, a degenerated edge where the image of the
        // gap spans under a tenth of the length the surface's partial bounds give it (ShapeAnalysis_Surface::IsDegenerated), on a side of the surface that
        // shrinks to the vertex or where the gap asks more than the precision; else the vertex's tolerance covers it.
        const Point& point = brep.m_vertices.at(vertex).point;
        const Point pa = Point(support.point(a[0], a[1])), pb = Point(support.point(b[0], b[1]));
        const Point pm = Point(support.point(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])));
        const double held = vertex_tolerance(vertex), reach = precision < held ? 2.0 * held : precision;
        const double span = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
        const bool collapsed = std::hypot((b[0] - a[0]) * bound[0], (b[1] - a[1]) * bound[1]) > 10.0 * span;
        const double needed = a.distance(b) / (2.0 * inverse);
        const bool pole = collapsed && span <= reach && 2.0 * needed > precision && at_pole(support, point, reach);

        if (!pole && needed < held)
            continue;
        if (pole || (needed >= precision && (needed >= max_tolerance || (collapsed && span <= 2.0 * held)) && point.distance(pm) <= held)) {
            result.push_back({brep.add_edge(-1, vertex, vertex), false, polyline_nurbs({a, b}, 2)});
            if (!pole)
                lacking.push_back({vertex, needed});
        } else if (needed < max_tolerance)
            held_tolerance[vertex] = std::max(held, 1.001 * needed);
    }
    return result;
}

/// Certified or closest original pcurve of an edge on a swept Surface, in the surface's true (u, v) parameters.
std::optional<NurbsCurve> BRepBuilder::swept_source_pcurve(int edge, int geometry_id, int surface_id, const Surface& support, double tau_u, double tau_v, double us, double vs, bool forward, bool seam, bool whole_loop, double& error) {

    const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    const auto deviation = [&](const NurbsCurve& pc) { return control_deviation(world, pc, [&](double u, double v) { return support.point_at(u, v); }); };
    std::vector<NurbsCurve> accepted, loose;
    const std::array<std::pair<double, double>, 4> scales = {{{us, vs}, {us, 1.0}, {1.0, vs}, {1.0, 1.0}}};

    for (const NurbsCurve& raw : r.original_pcurves(geometry_id, surface_id, world)) {
        NurbsCurve best;
        double best_dev = INFINITY;

        for (const auto& [su, sv] : scales) {
            NurbsCurve pc = raw;

            for (int i = 0; i < pc.cv_count(); ++i) {
                const auto [x, y, z, w] = pc.get_cv_4d(i);
                pc.set_cv_4d(i, x * su, y * sv, z, w);
            }

            NurbsCurve flipped = pc;

            if (flipped.reverse() && deviation(flipped) < deviation(pc))
                std::swap(pc, flipped);

            if (const double d = deviation(pc); d < best_dev) {
                best_dev = d;
                best = std::move(pc);
            }
        }

        if (!best.is_valid())
            continue;

        const auto same = [&](const NurbsCurve& item) { return item.jsondump() == best.jsondump(); };

        if (std::any_of(accepted.begin(), accepted.end(), same) || std::any_of(loose.begin(), loose.end(), same))
            continue;

        if (best_dev <= tolerance)
            accepted.push_back(std::move(best));
        else
            loose.push_back(trim_loose_pcurve(std::move(best), world, support, whole_loop, edge));
    }

    std::vector<NurbsCurve>& pick = accepted.empty() ? loose : accepted;

    if (pick.empty())
        return std::nullopt;

    if (seam && pick.size() == 1)
        pick.push_back(pick[0]);

    if (pick.size() == 2 && pick[0].point_at(pick[0].domain_middle()).distance(pick[1].point_at(pick[1].domain_middle())) <= 1e-7)
        for (int d = 0; d < 2; ++d) {
            const double period = d == 0 ? tau_u : tau_v;

            if (!(period > 0.0) || std::abs(pick[0].point_at_end()[d] - pick[0].point_at_start()[d]) > 1e-7 * period)
                continue;

            const double m = pick[0].point_at(pick[0].domain_middle())[d];
            const double shift = m <= 0.5 * period ? period : -period;

            for (int i = 0; i < pick[1].cv_count(); ++i) {
                const auto [x, y, z, w] = pick[1].get_cv_4d(i);
                pick[1].set_cv_4d(i, x + (d == 0 ? shift * w : 0.0), y + (d == 1 ? shift * w : 0.0), z, w);
            }

            break;
        }

    if (pick.size() > 1 && deviation(pick[1]) < deviation(pick[0]))
        std::swap(pick[0], pick[1]);

    const int selected = pick.size() == 2 && deviation(pick[1]) <= 2.0 * deviation(pick[0]) + tolerance ? forward_seam(pick) : -1;
    NurbsCurve pc = selected < 0 ? pick.front() : pick[forward ? selected : 1 - selected];
    error = 0.0;

    if (!accepted.empty())
        return pc;

    BRepEdge& be = brep.m_edges[edge];
    const double precision = r.uncertainty();

    const auto off = [&](const Point& uv, const Point& p) { return support.point_at(uv[0], uv[1]).distance(p); };
    error = deviation(pc);

    if (off(pc.point_at_start(), world.point_at_start()) <= precision && off(pc.point_at_end(), world.point_at_end()) <= precision && error <= std::min(1.0, 2.0 * precision)) {
        be.tolerance = std::max(be.tolerance, error);
        for (const int vertex : {be.start_vertex, be.end_vertex})
            reach[vertex] = std::max(reach[vertex], error);
        error = 0.0;
    }

    return pc;
}

/// Face on a SURFACE_OF_REVOLUTION or SURFACE_OF_LINEAR_EXTRUSION in the surface's true (u, v) parameters.
void BRepBuilder::add_face_swept(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, Surface s, double u_scale, double v_scale) {

    const bool turned = s.kind() == Surface::Kind::Revolution;
    const int pdir = turned ? 1 : 0;
    const Curve prof = s.profile();
    double reach_3d = 1.0;
    std::map<int, int> uses;

    for (int bid : bound_refs)
        if (const std::optional<Bound> b = bound_loop(r, bid))
            for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                ++uses[use.first];
                const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs();
                for (double f : {0.0, 0.5, 1.0})
                    reach_3d = std::max(reach_3d, w.point_at(w.domain_start() + f * (w.domain_end() - w.domain_start())).distance(prof.origin()));
            }

    reach_3d += turned ? s.origin().distance(prof.origin()) : 0.0;

    if (prof.kind() == Curve::Kind::Line || prof.kind() == Curve::Kind::Parabola || prof.kind() == Curve::Kind::Hyperbola) {
        double bound = prof.kind() == Curve::Kind::Line
            ? reach_3d / std::max(1e-3, turned ? 1.0 : prof.x().cross(s.z()).magnitude()) + 10.0
            : reach_3d * 4.0 + 10.0;

        if (prof.kind() == Curve::Kind::Hyperbola)
            bound = std::asinh(bound / prof.minor()) + 2.0;

        s.set_domain(pdir, -bound, bound);
    } else if (turned && (prof.kind() == Curve::Kind::Circle || prof.kind() == Curve::Kind::Ellipse) &&
               (prof.origin() - s.origin()).cross(s.z()).magnitude() <= tolerance && std::abs(prof.z().dot(s.z())) <= 1e-7) {
        const double v0 = prof.closest_parameter(prof.origin() - s.z() * prof.radius());
        s.set_domain(1, v0, v0 + PI);
    }

    const auto axial = [&](const Point& p) {
        return turned && (p - s.origin()).cross(s.z()).magnitude() <= 1e-9 * (1.0 + (p - s.origin()).magnitude());
    };
    const auto swept_period = [&](int d) {
        if (s.period(d) > 0.0)
            return s.period(d);
        return d == pdir && s.profile().kind() == Curve::Kind::Nurbs && s.profile().nurbs().is_closed()
            ? s.profile().domain().second - s.profile().domain().first
            : 0.0;
    };
    const double tau_u = swept_period(0), tau_v = swept_period(1);
    std::vector<Loop> loops;

    for (int bid : bound_refs) {
        if (vertex_loop_ref(r, bid) >= 0)
            continue;

        const std::optional<Bound> b = bound_loop(r, bid);

        if (!b)
            throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

        Loop lp;
        lp.is_outer = b->is_outer;
        const std::vector<std::pair<int, bool>> chain = bound_uses(r, *b, same_sense);
        const bool whole_loop = std::all_of(chain.begin(), chain.end(), [&](const std::pair<int, bool>& use) {
            return !r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs()).empty();
        });

        for (const std::pair<int, bool>& use : chain)
            for (int edge_idx : pieces(get_edge(use.first), use.second)) {
                LoopEdge le;
                le.edge_idx = edge_idx;
                le.reversed = use.second;
                const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
                const std::optional<NurbsCurve> pc =
                    swept_source_pcurve(le.edge_idx, edge_geom_id(r, use.first), surface_ref, s, tau_u, tau_v, u_scale, v_scale, !le.reversed, uses[use.first] == 2, whole_loop, le.error);

                if (pc) {
                    le.pc2d = *pc;
                    le.exact = le.error == 0.0;
                    le.source_pcurve = true;
                    le.uv = sample_nurbs(le.pc2d, 48);
                    lp.edges.push_back(std::move(le));
                    continue;
                }

                const std::vector<Point> pts = sample_nurbs(world, 48);

                for (size_t k = 0; k < pts.size(); ++k) {
                    auto [u, v] = s.closest_parameters(pts[k]);
                    if (axial(pts[k]) && k > 0)
                        u = le.uv.back()[0];
                    if (k > 0 && tau_u > 0.0)
                        u += tau_u * std::round((le.uv.back()[0] - u) / tau_u);
                    if (k > 0 && tau_v > 0.0)
                        v += tau_v * std::round((le.uv.back()[1] - v) / tau_v);
                    le.uv.emplace_back(u, v, 0.0);
                }

                if (le.uv.size() > 1 && axial(pts[0]))
                    le.uv[0][0] = le.uv[1][0];

                lp.edges.push_back(std::move(le));
            }

        loops.push_back(std::move(lp));
    }

    const SupportView sv(s);
    chain_loops(loops, sv, tau_u, tau_v);
    join_seamless_swept(loops, s);
    pick_outer_loop(loops);
    split_seams(loops, tau_u, tau_v, &sv);
    center_inner_loops(loops, tau_u);

    double box[4] = {1e300, -1e300, 1e300, -1e300};
    std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

    for (const Loop& lp : loops)
        for (const LoopEdge& le : lp.edges)
            if (le.pc2d.is_valid())
                for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                    const Point q = le.pc2d.get_cv(i);
                    box[0] = std::min(box[0], q[0]);
                    box[1] = std::max(box[1], q[0]);
                    box[2] = std::min(box[2], q[1]);
                    box[3] = std::max(box[3], q[1]);
                }

    for (int d = 0; d < 2; ++d) {
        double lo = box[2 * d], hi = box[2 * d + 1];

        if (!(lo <= hi))
            throw std::runtime_error("swept face has empty loop bounds");

        if (s.profile().kind() == Curve::Kind::Nurbs && d == pdir) {
            std::tie(lo, hi) = s.profile().domain();
        } else if (s.period(d) > 0.0 && hi - lo >= 2.0 * PI - 1e-6) {
            const int q0 = (int)std::floor(lo / PI_2 + 1e-9);
            const int nq = std::max(4, (int)std::ceil(hi / PI_2 - 1e-9) - q0);
            lo = q0 * PI_2;
            hi = (q0 + nq) * PI_2;
        } else {
            const double pad = std::max(1e-6, 0.01 * std::max(1e-3, hi - lo));
            lo -= pad;
            hi += pad;
        }

        if (d == pdir && (s.profile().kind() == Curve::Kind::Parabola || s.profile().kind() == Curve::Kind::Hyperbola)) {
            Curve cp = s.profile();
            cp.set_domain(lo, hi);
            s = turned ? Surface::revolution(s.origin(), s.z(), Curve(cp.nurbs()), s.domain(0).first, s.domain(0).second)
                       : Surface::extrusion(Curve(cp.nurbs()), s.z(), s.domain(1).first, s.domain(1).second);
        } else {
            s.set_domain(d, lo, hi);
        }
    }

    const Preimage pre = [&](const Point& p, const Point& guess) {
        return local_swept_uv(s, p, guess, axial(p));
    };
    outer_first(loops);

    for (Loop& lp : loops) {
        for (LoopEdge& le : lp.edges) {
            if (!le.exact)
                le.pc2d = use_pcurve(le.edge_idx, false, s, pre, le.uv, le.pc2d, le.error);

            for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                const Point q = le.pc2d.get_cv(i);
                for (int d = 0; d < 2; ++d)
                    if (q[d] < s.domain(d).first || q[d] > s.domain(d).second)
                        s.set_domain(d, std::min(s.domain(d).first, q[d] - 1e-9), std::max(s.domain(d).second, q[d] + 1e-9));
            }
        }

        for (const PendingEdge& use : pending_of(lp))
            hold(use, s);
    }

    const double precision = face_precision(loops);
    const NurbsSurface ns = s.nurbs();
    const std::array<double, 2> bound = partial_bounds(ns);
    std::vector<std::vector<PendingEdge>> pending;

    for (const Loop& lp : loops) {
        const auto original = pending_of(lp);
        std::vector<PendingEdge> out;

        for (size_t i = 0; i < original.size(); ++i) {
            const auto& cur = original[i];
            const auto& nxt = original[(i + 1) % original.size()];
            out.push_back(cur);
            const BRepEdge& e1 = brep.m_edges.at(cur.edge);
            const BRepEdge& e2 = brep.m_edges.at(nxt.edge);
            const int v1 = cur.reversed ? e1.start_vertex : e1.end_vertex;
            const int v2 = nxt.reversed ? e2.end_vertex : e2.start_vertex;

            if (v1 != v2 || !cur.c2d.is_valid() || !nxt.c2d.is_valid())
                continue;

            const Point a2 = cur.c2d.point_at_end(), b2 = nxt.c2d.point_at_start();

            if (a2.distance(b2) <= 1e-9 * (1.0 + std::abs(a2[0]) + std::abs(a2[1])))
                continue;

            // ShapeFix_Wire::FixDegenerated with the tolerance the vertex takes to cover the gap (FixLacking): a degenerated edge where the gap lies at a pole
            // and its image spans under a tenth of the length the surface's partial bounds give it (ShapeAnalysis_Surface::IsDegenerated).
            const Point pa = s.point_at(a2[0], a2[1]), pb = s.point_at(b2[0], b2[1]), pm = s.point_at(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]));
            const double gap = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
            const double held = vertex_tolerance(v1), covered = gap > held && gap < std::max(1.0, r.uncertainty()) ? 1.001 * gap : held, lim = std::max(precision, 2.0 * covered);
            const bool pole = turned && s.point_at(a2[0] + 1.0, a2[1]).distance(pa) <= lim;

            if (pole && gap <= lim && std::hypot((b2[0] - a2[0]) * bound[0], (b2[1] - a2[1]) * bound[1]) > 10.0 * gap) {
                double off = 0.0;
                for (int k = 0; k <= 22; ++k)
                    off = std::max(off, s.point_at(a2[0] + (b2[0] - a2[0]) * k / 22, a2[1] + (b2[1] - a2[1]) * k / 22).distance(brep.m_vertices[v1].point));
                if (off > held)
                    brep.m_vertices[v1].tolerance = std::max(brep.m_vertices[v1].tolerance, off);
                out.push_back({brep.add_edge(-1, v1, v1), false, polyline_nurbs({a2, b2}, 2)});
            } else if (covered > held)
                held_tolerance[v1] = covered;
        }

        pending.push_back(std::move(out));
    }

    if (!ns.is_valid())
        throw std::runtime_error("swept surface is invalid");

    const int srf_idx = brep.add_surface(ns);
    if (turned || !(s.profile().kind() == Curve::Kind::Nurbs && s.profile().nurbs().is_closed()))
        forms[srf_idx] = s;
    finish_face(srf_idx, !same_sense, pending);
}

/// Face on a plane, with a padded patch over its loops, on a B-spline surface or on a swept surface; pcurves exact, certified from the file or fitted.
void BRepBuilder::add_face_projected(const std::vector<int>& bound_refs, int surface_ref, bool same_sense) {

    Point hint_pt;
    bool has_hint = false;
    for (int bid : bound_refs)
        if (const std::optional<Bound> b = bound_loop(r, bid); b && !b->oe_refs.empty())
            if (const auto refs = edge_refs(r, oriented_edge(r, b->oe_refs[0]).first); !refs.empty())
                if (const auto pt = r.get_vertex_point(refs[0])) {
                    hint_pt = *pt;
                    has_hint = true;
                    break;
                }

    if (const auto sw = r.swept_surface(surface_ref, has_hint ? &hint_pt : nullptr)) {
        add_face_swept(bound_refs, surface_ref, same_sense, std::get<0>(*sw), std::get<1>(*sw), std::get<2>(*sw));
        return;
    }

    const Proj proj = r.get_projector(surface_ref);
    const NurbsSurface proj_srf = proj.kind == 0 ? seam_off_pcurves(bound_refs, surface_ref, same_sense, r.fill_surface(surface_ref, 0, 1, 0, 1)) : NurbsSurface();

    if (proj.kind == 0 && !proj_srf.is_valid()) {
        const StepEntity* e = r.get(surface_ref);
        throw std::runtime_error("surface #" + std::to_string(surface_ref) + " " + (e && !e->parts.empty() ? e->parts[0].type : "") + " is not supported");
    }

    std::vector<Loop> loops;
    projected_loops(bound_refs, proj, proj_srf, surface_ref, same_sense, loops);

    double tau_u = 0.0;
    double tau_v = 0.0;
    std::tie(tau_u, tau_v) = surface_periods(proj_srf);
    const SupportView sv(proj_srf);
    chain_loops(loops, sv, tau_u, tau_v);
    split_seams(loops, tau_u, tau_v, &sv);
    center_inner_loops(loops, tau_u);
    domain_loops(loops, proj_srf, tau_u, tau_v);

    NurbsSurface srf = proj_srf;

    if (!srf.is_valid()) {
        double umin = 0.0;
        double umax = 0.0;
        double vmin = 0.0;
        double vmax = 0.0;
        std::tie(umin, umax, vmin, vmax) = loops_bounds(loops);
        srf = r.fill_surface(surface_ref, umin, umax, vmin, vmax);
    }

    const int srf_idx = brep.add_surface(srf);

    if (proj.kind == 1 && !proj_srf.is_valid())
        forms[srf_idx] = Surface::plane(proj.a.origin, proj.a.az, proj.a.ax, {srf.domain(0).first, srf.domain(0).second, srf.domain(1).first, srf.domain(1).second});

    const Preimage pre = [&](const Point& p, const Point& guess) { return newton_uv(srf, p, guess, tau_u, tau_v); };
    outer_first(loops);

    std::vector<std::vector<PendingEdge>> pending;

    for (Loop& lp : loops) {
        for (LoopEdge& le : lp.edges)
            if (!le.exact)
                le.pc2d = use_pcurve(le.edge_idx, false, srf, pre, le.uv, le.pc2d, le.error);

        for (const PendingEdge& use : pending_of(lp))
            hold(use, srf);
    }

    const double precision = face_precision(loops);

    for (const Loop& lp : loops)
        pending.push_back(projected_pending(lp, srf, precision));

    finish_face(srf_idx, !same_sense, pending);
}

/// The file's cylinder, cone, sphere or torus with its own placement, over the window a face was read in: the angle runs from the file's reference direction.
Surface BRepBuilder::form_of(const AnFace& an, int su0, int nsu, double t0, double t1, int sv0, int nsv) {

    const bool round = an.kind == 4 || an.kind == 5;
    const std::array<double, 4> window = {su0 * PI_2, (su0 + nsu) * PI_2, round ? sv0 * PI_2 : t0, round ? (sv0 + nsv) * PI_2 : t1};

    switch (an.kind) {
    case 2: return Surface::cylinder(an.a.origin, an.a.az, an.a.ax, an.radius, window);
    case 3: return Surface::cone(an.a.origin, an.a.az, an.a.ax, an.radius, an.r2, window);
    case 4: return Surface::sphere(an.a.origin, an.a.az, an.a.ax, an.radius, window);
    default: return Surface::torus(an.a.origin, an.a.az, an.a.ax, an.radius, an.r2, window);
    }
}

std::optional<Curve> BRepBuilder::curve_of(int curve_id) {
    return r.curve_of(curve_id);
}

/// ADVANCED_FACE or FACE_SURFACE: vertex-loop face, analytic face, or face on a plane or B-spline surface.
void BRepBuilder::add_face(int face_id) {

    const StepEntity* fent = r.get(face_id);
    const StepSubEntity* face = fent ? fent->find("ADVANCED_FACE") : nullptr;

    if (fent && !face)
        face = fent->find("FACE_SURFACE");

    if (!face)
        throw std::runtime_error("not an ADVANCED_FACE or FACE_SURFACE");

    const std::vector<int> bound_refs = list_refs(face->params);
    const int surface_ref = first_ref(face->params);
    const bool same_sense = last_flag(face->params, true);
    const std::vector<int> vl_ids = vertex_loop_ids(bound_refs);

    if (!vl_ids.empty()) {
        if (!add_face_vertex_loop(vl_ids, surface_ref, same_sense))
            throw std::runtime_error("vertex-loop face is not a closed sphere- or torus-like surface");

        return;
    }

    bool flip = false;
    AnFace an = r.get_analytic_srf(surface_ref, &flip);
    const bool face_sense = same_sense ^ (an.kind >= 2 && flip);

    if (an.kind == 3)
        cone_through_bounds(bound_refs, an);

    if (an.kind == 3 && (an.radius < 0.0 || !(std::abs(an.r2) < PI_2) || std::abs(an.r2) <= 1e-12))
        throw std::runtime_error("conical surface #" + std::to_string(surface_ref) + " is invalid");

    if (an.kind >= 2)
        add_face_analytic(bound_refs, face_sense, an);
    else
        add_face_projected(bound_refs, surface_ref, same_sense);

    same_parameter(bound_refs, surface_ref, face_sense, an);
}

/// BRep of faces of a CLOSED_SHELL (one solid, its faces oriented consistently) or OPEN_SHELL (one shell) with tolerances raised to the gaps between its curves and vertices; throws naming the first face that cannot be built.
BRep BRepBuilder::build_from_shell(int shell_id, const std::vector<int>& faces, StepIds& ids) {

    const StepEntity* sent = r.get(shell_id);
    brep.name = "step_brep";

    for (int f : faces) {
        try {
            add_face(f);
        } catch (const std::exception& e) {
            throw std::runtime_error("STEP face #" + std::to_string(f) + ": " + e.what());
        }

        ids.faces.resize(brep.m_faces.size(), f);
    }

    apply_splits();
    ids.edges.assign(brep.m_edges.size(), 0);

    for (const auto& [ec, edge] : emap)
        ids.edges[edge] = ec;

    for (const auto& [edge, cut] : splits)
        ids.edges[std::get<0>(cut)] = ids.edges[std::get<1>(cut)] = -std::abs(ids.edges[edge]);

    drop_split_edges(ids);

    if (sent->has("CLOSED_SHELL"))
        orient_shell(brep, face_refs);

    if (!face_refs.empty()) {
        const int sh = brep.add_shell(face_refs);

        if (sent->has("CLOSED_SHELL"))
            brep.add_solid({{sh, BRepOrientation::Forward}});
    }

    to_analytic(ids);
    brep.update_tolerances();

    // ShapeFix_Solid: a closed shell whose faces point into what it bounds is turned over.
    if (std::optional<BRep> turned = brep_measure::outward(brep))
        return std::move(*turned);

    return std::move(brep);
}


// ═══════════════════════════════════════════════════════════════════════════
// Public API
// ═══════════════════════════════════════════════════════════════════════════
std::vector<Point> read_file_step_points(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<Point> out;

    for (int id : sf.ids_of_type("CARTESIAN_POINT"))
        out.push_back(r.get_point(id));

    return out;
}

std::vector<NurbsCurve> read_file_step_nurbscurves(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsCurve> out;

    for (int id : sf.ids_of_type("B_SPLINE_CURVE_WITH_KNOTS")) {
        const NurbsCurve nc = r.get_nurbs_curve(id);

        if (nc.is_valid())
            out.push_back(nc);
    }

    return out;
}

std::vector<NurbsSurface> read_file_step_nurbssurfaces(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsSurface> out;

    for (int id : sf.ids_of_type("B_SPLINE_SURFACE_WITH_KNOTS")) {
        const NurbsSurface srf = r.get_nurbs_surface(id);

        if (srf.is_valid())
            out.push_back(srf);
    }

    return out;
}

/// Outer trim of a face as a dim-2 polyline of sampled 3D edge points (x, y), from the first bound with an EDGE_LOOP.
static NurbsCurve trimmed_outer_loop(StepReader& r, const std::vector<int>& bound_refs) {

    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);

        if (!b)
            continue;

        std::vector<Point> uv_pts;

        for (int oe_id : b->oe_refs) {
            const std::vector<int> ecr = edge_refs(r, oriented_edge(r, oe_id).first);

            if (ecr.size() < 3)
                continue;

            const Point vs = r.get_vertex_point(ecr[0]).value_or(Point(0, 0, 0));
            const Point ve = r.get_vertex_point(ecr[1]).value_or(Point(0, 0, 0));

            for (const Point& s : r.sample_curve(ecr[2], vs, ve, 8))
                uv_pts.emplace_back(s[0], s[1], 0.0);
        }

        return polyline_nurbs(uv_pts, 2);
    }

    return NurbsCurve();
}

std::vector<NurbsSurfaceTrimmed> read_file_step_nurbssurfaces_trimmed(const std::string& filepath) {

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsSurfaceTrimmed> out;

    for (int face_id : sf.ids_of_type("ADVANCED_FACE")) {
        const StepEntity* fent = r.get(face_id);
        const StepSubEntity* face = fent ? fent->find("ADVANCED_FACE") : nullptr;

        if (!face)
            continue;

        const int surface_ref = first_ref(face->params);
        const StepEntity* surf = r.get(surface_ref);

        if (!surf || !surf->has("B_SPLINE_SURFACE_WITH_KNOTS"))
            continue;

        NurbsSurfaceTrimmed nst;
        nst.m_surface = r.get_nurbs_surface(surface_ref);
        nst.m_outer_loop = trimmed_outer_loop(r, list_refs(face->params));

        if (nst.m_surface.is_valid() && nst.m_outer_loop.is_valid())
            out.push_back(nst);
    }

    return out;
}

/// The solid model of an entity: MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS or SHELL_BASED_SURFACE_MODEL; none otherwise.
static const StepSubEntity* model_of(const StepReader& r, int id) {

    const StepEntity* e = r.get(id);

    for (const char* type : {"MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "SHELL_BASED_SURFACE_MODEL"})
        if (const StepSubEntity* sub = e ? e->find(type) : nullptr)
            return sub;

    return nullptr;
}

/// Solid models with their placements, as STEPControl_ActorRead transfers them: from each product no
/// NEXT_ASSEMBLY_USAGE_OCCURRENCE uses down its tree, the models of its shape representations (and of those a
/// SHAPE_REPRESENTATION_RELATIONSHIP joins them to, and of those their MAPPED_ITEMs map into them), each child moved by the
/// ITEM_DEFINED_TRANSFORMATION of its CONTEXT_DEPENDENT_SHAPE_REPRESENTATION, from the axis in the child's representation to the axis
/// in the parent's, a root's own representation by the AXIS2_PLACEMENT_3D in it that no ITEM_DEFINED_TRANSFORMATION takes.
/// Without an assembly every model once per place, in file order, those no product reaches unmoved.
static std::vector<std::pair<int, std::optional<Xform>>> placed_models(StepReader& r, const std::vector<int>& order) {

    std::vector<std::pair<int, std::optional<Xform>>> out;
    std::map<int, int> shape_of; // PRODUCT_DEFINITION_SHAPE by the product definition or occurrence it defines.
    std::map<int, std::vector<int>> reps; // Representations by PRODUCT_DEFINITION_SHAPE.
    std::map<int, std::vector<int>> joined; // Representations a relationship without transformation joins.
    std::map<int, int> placement_of; // Representation relationship by the PRODUCT_DEFINITION_SHAPE of an occurrence.
    std::vector<std::array<int, 3>> uses; // Occurrence, parent and child product definitions.
    std::set<int> taken; // Axes of the ITEM_DEFINED_TRANSFORMATIONs.

    for (int id : order) {
        const StepEntity* e = r.get(id);
        const std::vector<int> refs = all_refs(e->parts.front().params);

        if (model_of(r, id))
            out.push_back({id, std::nullopt});
        else if (e->has("PRODUCT_DEFINITION_SHAPE") && !refs.empty())
            shape_of[refs[0]] = id;
        else if (e->has("SHAPE_DEFINITION_REPRESENTATION") && refs.size() >= 2)
            reps[refs[0]].push_back(refs[1]);
        else if (e->has("NEXT_ASSEMBLY_USAGE_OCCURRENCE") && refs.size() >= 2)
            uses.push_back({id, refs[0], refs[1]});
        else if (e->has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") && refs.size() >= 2)
            placement_of[refs[1]] = refs[0];
        else if (e->has("ITEM_DEFINED_TRANSFORMATION"))
            taken.insert(refs.begin(), refs.end());
        else if (e->has("SHAPE_REPRESENTATION_RELATIONSHIP") && !e->has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") && refs.size() >= 2) {
            joined[refs[0]].push_back(refs[1]);
            joined[refs[1]].push_back(refs[0]);
        }
    }

    // The representations of a product definition, closed under the joining relationships.
    const auto closure = [&](int pd) {
        std::vector<int> found = shape_of.count(pd) ? reps[shape_of[pd]] : std::vector<int>();

        for (size_t k = 0; k < found.size(); k++)
            for (int next : joined[found[k]])
                if (std::find(found.begin(), found.end(), next) == found.end())
                    found.push_back(next);

        return found;
    };
    const auto frame = [&](int axis) {
        const Axis2 a = r.get_axis2(axis);
        return std::pair<Xform, Xform>{Xform::frame_to_world(a.origin, a.ax, a.ay, a.az), Xform::world_to_frame(a.origin, a.ax, a.ay, a.az)};
    };
    const auto refs_of = [&](int id) { return r.get(id) ? all_refs(r.get(id)->parts.front().params) : std::vector<int>(); };
    const auto items = [&](int rep) { return r.get(rep) ? list_refs(r.get(rep)->parts.front().params) : std::vector<int>(); };

    // Where a MAPPED_ITEM puts what it maps: the origin axis onto the target axis, or as a CARTESIAN_TRANSFORMATION_OPERATOR_3D moves it.
    const auto mapping = [&](int origin, int target) {
        const StepSubEntity* to = r.get(target) ? r.get(target)->find("CARTESIAN_TRANSFORMATION_OPERATOR_3D") : nullptr;

        if (!to || to->params.size() < 8)
            return frame(target).first * frame(origin).second;

        const auto axis = [&](int k, const Vector& otherwise) { return to->params[k].tag == StepTag::Ref ? r.get_direction(to->params[k].ref_id) : otherwise; };
        const Vector x = axis(3, Vector(1, 0, 0)), z = axis(7, x.cross(axis(4, Vector(0, 1, 0)))), y = z.cross(x);
        const double scale = to->params[6].tag == StepTag::Num ? to->params[6].num : 1.0;
        return Xform::frame_to_world(r.get_point(to->params[5].ref_id), y.cross(z), y, z) * Xform::scale_xyz(scale, scale, scale);
    };
    std::function<void(int, const Xform&, int)> place = [&](int rep, const Xform& placement, int depth) {
        for (int item : depth < 64 ? items(rep) : std::vector<int>()) {
            const std::vector<int> ends = r.get(item) && r.get(item)->has("MAPPED_ITEM") ? refs_of(item) : std::vector<int>();
            const std::vector<int> source = ends.size() < 2 ? std::vector<int>() : refs_of(ends[0]);

            if (model_of(r, item))
                out.push_back({item, placement.is_identity() ? std::nullopt : std::optional(placement)});
            else if (source.size() >= 2)
                place(source[1], placement * mapping(source[0], ends[1]), depth + 1);
        }
    };
    const auto own_axis = [&](int rep) {
        Xform own = Xform::identity();

        for (int item : items(rep))
            if (r.get(item) && r.get(item)->has("AXIS2_PLACEMENT_3D") && !taken.count(item) && !frame(item).first.is_identity())
                own = frame(item).first;

        return own;
    };
    const std::vector<std::pair<int, std::optional<Xform>>> unplaced = out;
    out.clear();
    std::function<void(int, const Xform&, int)> visit = [&](int pd, const Xform& placement, int depth) {
        for (int rep : closure(pd))
            place(rep, depth == 0 ? own_axis(rep) : placement, 0);

        for (const auto& [occurrence, parent, child] : uses) {
            const auto relation = parent == pd && depth < 64 && shape_of.count(occurrence) ? placement_of.find(shape_of[occurrence]) : placement_of.end();
            const StepEntity* rel = relation != placement_of.end() ? r.get(relation->second) : nullptr;
            const StepSubEntity* related = rel ? rel->find("REPRESENTATION_RELATIONSHIP") : nullptr;
            const StepSubEntity* with = rel ? rel->find("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") : nullptr;
            const StepEntity* transform = with ? r.get(first_ref(with->params)) : nullptr;
            const std::vector<int> sides = related ? all_refs(related->params) : std::vector<int>();
            const std::vector<int> axes = transform && transform->has("ITEM_DEFINED_TRANSFORMATION") ? all_refs(transform->parts.front().params) : std::vector<int>();

            if (sides.size() < 2 || axes.size() < 2)
                continue;

            const std::vector<int> mine = closure(child);
            const bool first_is_child = std::find(mine.begin(), mine.end(), sides[0]) != mine.end();
            const int from = first_is_child ? axes[0] : axes[1];
            const int to = first_is_child ? axes[1] : axes[0];
            visit(child, placement * frame(to).first * frame(from).second, depth + 1);
        }
    };

    for (const auto& [pd, shape] : shape_of)
        if (std::none_of(uses.begin(), uses.end(), [&](const std::array<int, 3>& use) { return use[2] == pd; }) &&
            (reps.count(shape) || std::any_of(uses.begin(), uses.end(), [&](const std::array<int, 3>& use) { return use[1] == pd; })))
            visit(pd, Xform::identity(), 0);

    if (uses.empty()) {
        for (const auto& [model, placement] : unplaced)
            if (std::none_of(out.begin(), out.end(), [&](const auto& placed) { return placed.first == model; }))
                out.push_back({model, placement});

        std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        out.erase(std::unique(out.begin(), out.end()), out.end());
    }

    return out.empty() ? unplaced : out;
}

std::vector<BRep> read_file_step_breps(
    const std::string& filepath,
    double tolerance,
    std::vector<StepIds>* ids,
    std::vector<BRep>* parts,
    std::vector<std::pair<int, Xform>>* instances
) {

    if (!std::isfinite(tolerance) || tolerance <= 0)
        throw std::invalid_argument("STEP BRep tolerance must be finite and positive");

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<int> order;

    for (const std::pair<const int, StepEntity>& kv : sf.entities)
        order.push_back(kv.first);

    std::sort(order.begin(), order.end());

    std::map<int, std::vector<std::pair<BRep, StepIds>>> built;
    std::map<int, int> first_part; // Index in parts of a model's first BRep.
    int part_count = 0;
    std::vector<BRep> out;
    const auto record = [&](const BRep& part, int index, const Xform& placement) {
        if (parts && index == (int)parts->size())
            parts->push_back(part);

        if (instances)
            instances->push_back({index, placement});
    };

    for (const auto& [model, placement] : placed_models(r, order)) {
        if (!built.count(model)) {
            const StepSubEntity* root = model_of(r, model);
            const auto build_shells = [&](int shell_ref) {
                std::vector<std::pair<BRep, StepIds>> parts_out;
                const StepEntity* sh = r.get(shell_ref);
                const StepSubEntity* os = sh ? sh->find("ORIENTED_CLOSED_SHELL") : nullptr;
                const int inner = os ? first_ref(os->params) : -1;
                const int target = inner >= 0 ? inner : shell_ref;

                for (const std::vector<int>& faces : shell_parts(r, target)) {
                    BRepBuilder builder(r, tolerance);
                    StepIds part;
                    BRep b = builder.build_from_shell(target, faces, part);

                    if (builder.reread()) {
                        BRepBuilder again(r, tolerance, builder.reach);
                        part = {};
                        b = again.build_from_shell(target, faces, part);
                    }

                    if (!b.m_faces.empty())
                        parts_out.push_back({std::move(b), std::move(part)});
                }

                return parts_out;
            };

            if (root->type == "BREP_WITH_VOIDS") {
                for (int oref : all_refs(root->params))
                    for (auto& p : build_shells(oref))
                        built[model].push_back(std::move(p));

                for (int vref : list_refs(root->params))
                    for (auto& [vb, vids] : build_shells(vref)) {
                        if (built[model].empty() || built[model][0].first.m_solids.empty()) {
                            built[model].push_back({std::move(vb), std::move(vids)});
                            continue;
                        }
                        BRep& dst = built[model][0].first;
                        StepIds& dst_ids = built[model][0].second;
                        const int s_off = (int)dst.m_surfaces.size();
                        const int c3_off = (int)dst.m_curves_3d.size();
                        const int c2_off = (int)dst.m_curves_2d.size();
                        const int v_off = (int)dst.m_vertices.size();
                        const int e_off = (int)dst.m_edges.size();
                        const int w_off = (int)dst.m_wires.size();
                        const int f_off = (int)dst.m_faces.size();
                        dst.m_surfaces.insert(dst.m_surfaces.end(), vb.m_surfaces.begin(), vb.m_surfaces.end());
                        dst.m_curves_3d.insert(dst.m_curves_3d.end(), vb.m_curves_3d.begin(), vb.m_curves_3d.end());
                        dst.m_curves_2d.insert(dst.m_curves_2d.end(), vb.m_curves_2d.begin(), vb.m_curves_2d.end());
                        dst.m_vertices.insert(dst.m_vertices.end(), vb.m_vertices.begin(), vb.m_vertices.end());
                        for (BRepEdge e : vb.m_edges) {
                            if (e.curve_3d_index >= 0)
                                e.curve_3d_index += c3_off;
                            e.start_vertex += v_off;
                            e.end_vertex += v_off;
                            for (BRepCurveOnSurface& pc : e.pcurves) {
                                pc.surface_index += s_off;
                                if (pc.curve_2d_index >= 0)
                                    pc.curve_2d_index += c2_off;
                                if (pc.curve_2d_index_2 >= 0)
                                    pc.curve_2d_index_2 += c2_off;
                            }
                            dst.m_edges.push_back(std::move(e));
                        }
                        for (BRepWire w : vb.m_wires) {
                            for (BRepRef& er : w.edges)
                                er.index += e_off;
                            dst.m_wires.push_back(std::move(w));
                        }
                        for (BRepFace f : vb.m_faces) {
                            f.surface_index += s_off;
                            for (BRepRef& wr : f.wires)
                                wr.index += w_off;
                            dst.m_faces.push_back(std::move(f));
                        }
                        for (const BRepShell& sh : vb.m_shells) {
                            std::vector<BRepRef> void_faces = sh.faces;
                            for (BRepRef& fr : void_faces) {
                                fr.index += f_off;
                                fr.orientation = brep_reverse(fr.orientation);
                            }
                            dst.m_solids[0].shells.push_back({dst.add_shell(void_faces), BRepOrientation::Forward});
                        }
                        dst_ids.faces.insert(dst_ids.faces.end(), vids.faces.begin(), vids.faces.end());
                        dst_ids.edges.insert(dst_ids.edges.end(), vids.edges.begin(), vids.edges.end());
                    }
            } else {
                std::vector<int> shell_refs = all_refs(root->params);

                for (int sh : list_refs(root->params))
                    shell_refs.push_back(sh);

                for (int shell_ref : shell_refs)
                    for (auto& p : build_shells(shell_ref))
                        built[model].push_back(std::move(p));
            }

            first_part[model] = part_count;
            part_count += (int)built[model].size();
        }

        for (size_t k = 0; k < built[model].size(); k++) {
            const auto& [b, part] = built[model][k];
            out.push_back(placement ? b.transformed(*placement) : b);
            record(b, first_part[model] + (int)k, placement.value_or(Xform::identity()));

            if (ids)
                ids->push_back(part);
        }
    }

    // A GEOMETRIC_CURVE_SET or GEOMETRIC_SET as a BRep without faces: its points as vertices, its B-spline curves as edges (as
    // STEPControl_ActorRead transfers it to a compound of vertices and edges).
    for (int id : order) {
        const StepEntity* e = r.get(id);
        const StepSubEntity* set = e->find("GEOMETRIC_CURVE_SET");

        if (!set)
            set = e->find("GEOMETRIC_SET");

        if (!set)
            continue;

        BRep b;
        b.name = "step_curves";

        for (int element : list_refs(set->params)) {
            const StepEntity* item = r.get(element);
            const NurbsCurve curve = item && !item->has("CARTESIAN_POINT") ? r.get_nurbs_curve(element) : NurbsCurve();

            if (item && item->has("CARTESIAN_POINT"))
                b.add_vertex(r.get_point(element));
            else if (curve.is_valid())
                b.add_edge(b.add_curve_3d(curve), b.add_vertex(curve.point_at_start()), b.add_vertex(curve.point_at_end()));
        }

        record(b, part_count++, Xform::identity());
        out.push_back(std::move(b));

        if (ids)
            ids->push_back({});
    }

    return out;
}

}
