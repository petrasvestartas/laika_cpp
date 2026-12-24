#include "file_step_internal.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "closest.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "fmt/core.h"
#include "nurbs_coincidence.h"
#include "nurbs_hermite.h"
#include "nurbs_offset.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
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

// ═══════════════════════════════════════════════════════════════════════════
// Analytic chart helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Evaluate 3D point at local coordinates (lx, ly, lz) in axis frame a.
static Point axis_point(
    const Axis2& a,
    double lx,
    double ly,
    double lz
) {
    return a.origin + a.ax * lx + a.ay * ly + a.az * lz;
}

/// Return polar angle in radians of point pt in axis frame a.
static double angle_of(const Axis2& a, const Point& pt) {
    const Vector d = pt - a.origin;
    return std::atan2(d.dot(a.ay), d.dot(a.ax));
}

/// Solve rational quarter-arc parameter in [0, 1] matching angle theta.
static double arc_param_of_angle(double theta) {
    if (theta <= 0.0)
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

/// Convert analytic angle ang to rational quarter-arc chart coordinate U.
double chart_u_of_angle(double ang, int q0) {
    const double q = ang / PI_2 - q0;
    const double spanf = std::floor(q + 1e-12);
    return spanf + arc_param_of_angle((q - spanf) * PI_2);
}

/// Convert rational quarter-arc chart coordinate u back to angle in radians.
double angle_of_chart_u(double u, int q0) {
    const double spanf = std::floor(u);
    const double t = u - spanf;
    const double side = std::sqrt(2.0) * t * (1.0 - t);
    return (q0 + spanf) * PI_2 + std::atan2(t * t + side, (1.0 - t) * (1.0 - t) + side);
}

/// Build cosine, sine, and rational weight arrays for nspans quarter-arc spans from q0.
static std::tuple<std::vector<double>, std::vector<double>, std::vector<double>> arc_nodes(
    double q0,
    int nspans
) {
    const int n = 2 * nspans + 1;
    std::vector<double> ca(n);
    std::vector<double> sa(n);
    std::vector<double> cw(n);

    for (int i = 0; i < n; i++) {
        const bool mid = i % 2 == 1;
        const double a0 = (q0 + i / 2) * PI_2;
        const double a1 = (q0 + i / 2 + 1) * PI_2;
        if (mid) {
            ca[i] = std::cos(a0) + std::cos(a1);
            sa[i] = std::sin(a0) + std::sin(a1);
            cw[i] = std::sqrt(2.0) / 2.0;
        } else {
            ca[i] = std::cos(a0);
            sa[i] = std::sin(a0);
            cw[i] = 1.0;
        }
    }

    return {ca, sa, cw};
}

/// Build clamped quadratic knot vector for nspans integer quarter-arc spans.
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

/// Project 3D point p onto analytic surface parameters (s, t) with validity flag.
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

    if (an.kind == 3) {
        const double sa = std::sin(an.r2);
        const double ca = std::cos(an.r2);
        const double neg_dist = std::abs((-rho - an.radius) * ca - z * sa);
        const double pos_dist = std::abs((rho - an.radius) * ca - z * sa);
        const bool beyond = neg_dist < pos_dist;

        double s_out = s;
        double signed_rho = rho;
        if (beyond) {
            s_out = s + PI;
            signed_rho = -rho;
        }

        return {s_out, (signed_rho - an.radius) * sa + z * ca, radial_ok};
    }

    if (an.kind == 4)
        return {s, std::atan2(z, rho), radial_ok};

    const double outer = std::abs((rho - an.radius) * (rho - an.radius) + z * z - an.r2 * an.r2);
    const double inner = std::abs((rho + an.radius) * (rho + an.radius) + z * z - an.r2 * an.r2);
    if (inner < outer)
        return {s + PI, std::atan2(z, -rho - an.radius), radial_ok};

    return {s, std::atan2(z, rho - an.radius), radial_ok};
}

/// Evaluate 3D point on analytic surface an at parameters (s, t).
Point an_eval(const AnFace& an, double s, double t) {
    const double cs = std::cos(s);
    const double sn = std::sin(s);

    if (an.kind == 2) {
        return axis_point(
            an.a,
            an.radius * cs,
            an.radius * sn,
            t
        );
    }

    if (an.kind == 3) {
        const double r = an.radius + t * std::sin(an.r2);
        return axis_point(
            an.a,
            r * cs,
            r * sn,
            t * std::cos(an.r2)
        );
    }

    const double ct = std::cos(t);
    const double st = std::sin(t);
    if (an.kind == 4) {
        return axis_point(
            an.a,
            an.radius * ct * cs,
            an.radius * ct * sn,
            an.radius * st
        );
    }

    const double r = an.radius + an.r2 * ct;
    return axis_point(
        an.a,
        r * cs,
        r * sn,
        an.r2 * st
    );
}

/// Return true when point p lies within preci of a sphere pole or cone apex.
bool an_pole_near(const AnFace& an, const Point& p, double preci) {
    std::vector<double> ts;
    if (an.kind == 3 && std::sin(an.r2) != 0.0)
        ts = {-an.radius / std::sin(an.r2)};
    else if (an.kind == 4)
        ts = {-PI_2, PI_2};
    else if (an.kind == 5 && std::abs(an.radius) <= std::abs(an.r2))
        ts = {-std::acos(-an.radius / an.r2), std::acos(-an.radius / an.r2)};

    for (double t : ts) {
        if (an_eval(an, 0.0, t).distance(p) <= preci)
            return true;
    }

    return false;
}

/// Build rational NURBS chart window for cylinder or cone surface an.
static NurbsSurface build_ruled_analytic_nurbs(
    const AnFace& an,
    const std::vector<double>& ca,
    const std::vector<double>& sa,
    const std::vector<double>& cw,
    int nsu,
    double t0,
    double t1
) {
    const int nu = 2 * nsu + 1;
    NurbsSurface srf(
        3,
        true,
        3,
        2,
        nu,
        2
    );
    srf.m_nurbsknot[0] = quarter_knots(nsu);
    srf.m_nurbsknot[1] = {t0, t1};

    for (int j = 0; j < 2; j++) {
        double t = t1;
        if (j == 0)
            t = t0;

        double r = an.radius + t * std::sin(an.r2);
        double z = t * std::cos(an.r2);
        if (an.kind == 2) {
            r = an.radius;
            z = t;
        }

        for (int i = 0; i < nu; i++) {
            const Point p = axis_point(
                an.a,
                r * ca[i],
                r * sa[i],
                z
            );
            const bool set_ok = srf.set_cv_4d(
                i,
                j,
                cw[i] * p[0],
                cw[i] * p[1],
                cw[i] * p[2],
                cw[i]
            );
            if (!set_ok)
                return NurbsSurface();
        }
    }

    return srf;
}

/// Build rational NURBS chart window for elementary analytic surface an.
static NurbsSurface build_analytic_nurbs(
    const AnFace& an,
    int su0,
    int nsu,
    double t0,
    double t1,
    int sv0,
    int nsv
) {
    std::vector<double> ca;
    std::vector<double> sa;
    std::vector<double> cw;
    std::tie(ca, sa, cw) = arc_nodes(su0, nsu);

    if (an.kind == 2 || an.kind == 3) {
        return build_ruled_analytic_nurbs(
            an,
            ca,
            sa,
            cw,
            nsu,
            t0,
            t1
        );
    }

    std::vector<double> cb;
    std::vector<double> sb;
    std::vector<double> vw;
    std::tie(cb, sb, vw) = arc_nodes(sv0, nsv);

    const int nu = 2 * nsu + 1;
    const int nv = 2 * nsv + 1;
    NurbsSurface srf(
        3,
        true,
        3,
        3,
        nu,
        nv
    );
    srf.m_nurbsknot[0] = quarter_knots(nsu);
    srf.m_nurbsknot[1] = quarter_knots(nsv);

    for (int j = 0; j < nv; j++) {
        double r = an.radius + an.r2 * cb[j];
        double z = an.r2 * sb[j];
        if (an.kind == 4) {
            r = an.radius * cb[j];
            z = an.radius * sb[j];
        }

        for (int i = 0; i < nu; i++) {
            const Point p = axis_point(
                an.a,
                r * ca[i],
                r * sa[i],
                z
            );
            const double wij = cw[i] * vw[j];
            const bool set_ok = srf.set_cv_4d(
                i,
                j,
                wij * p[0],
                wij * p[1],
                wij * p[2],
                wij
            );
            if (!set_ok)
                return NurbsSurface();
        }
    }

    return srf;
}

/// Build bilinear planar NURBS patch over [u0, u1] x [v0, v1] in frame a.
static NurbsSurface plane_surface(
    const Axis2& a,
    double u0,
    double u1,
    double v0,
    double v1
) {
    NurbsSurface out(
        3,
        false,
        2,
        2,
        2,
        2
    );
    out.m_nurbsknot[0] = {u0, u1};
    out.m_nurbsknot[1] = {v0, v1};

    const Point p00 = axis_point(
        a,
        u0,
        v0,
        0.0
    );
    const Point p01 = axis_point(
        a,
        u0,
        v1,
        0.0
    );
    const Point p10 = axis_point(
        a,
        u1,
        v0,
        0.0
    );
    const Point p11 = axis_point(
        a,
        u1,
        v1,
        0.0
    );
    const bool ok =
        out.set_cv(0, 0, p00) &&
        out.set_cv(0, 1, p01) &&
        out.set_cv(1, 0, p10) &&
        out.set_cv(1, 1, p11);
    if (!ok)
        return NurbsSurface();

    return out;
}

/// Project 3D point pt onto planar affine UV coordinates.
std::pair<double, double> project(const Proj& pr, const Point& pt) {
    const Vector d = pt - pr.a.origin;
    return {pr.u0 + d.dot(pr.a.ax), pr.v0 + d.dot(pr.a.ay)};
}

/// Extract exact parallelogram frame of bilinear NURBS patch srf when affine.
static bool affine_patch_frame(
    const NurbsSurface& srf,
    Point& origin,
    Vector& eu,
    Vector& ev
) {
    if (!srf.is_valid() || srf.dimension() != 3 || srf.degree(0) != 1 || srf.degree(1) != 1 ||
        srf.cv_count(0) != 2 || srf.cv_count(1) != 2)
        return false;

    const double weight = srf.weight(0, 0);
    if (!(weight > 0.0) || !std::isfinite(weight))
        return false;

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            const bool got = srf.get_cv_4d(
                i,
                j,
                x,
                y,
                z,
                w
            );
            if (!got || w != weight)
                return false;

            const Point point = srf.get_cv(i, j);
            const double homogeneous[3] = {x, y, z};
            for (int d = 0; d < 3; ++d) {
                const bool eq = nurbs_coincidence::exact_products_equal(
                    point[d],
                    w,
                    homogeneous[d],
                    1.0
                );
                if (!eq)
                    return false;
            }
        }
    }

    origin = srf.get_cv(0, 0);
    const Point pu = srf.get_cv(1, 0);
    const Point pv = srf.get_cv(0, 1);
    const Point opposite = srf.get_cv(1, 1);
    for (int d = 0; d < 3; ++d) {
        double upper = 0.0;
        if (!nurbs_coincidence::exact_difference(pu[d], origin[d], eu[d]) ||
            !nurbs_coincidence::exact_difference(pv[d], origin[d], ev[d]) ||
            !nurbs_coincidence::exact_difference(opposite[d], pu[d], upper) ||
            upper != ev[d])
            return false;
    }

    return true;
}

/// Build affine UV Gram-dual projector for an exact parallelogram NURBS patch.
static Proj bilinear_projector(const NurbsSurface& srf) {
    Proj pr;
    Vector eu;
    Vector ev;
    const bool frame_ok = affine_patch_frame(
        srf,
        pr.a.origin,
        eu,
        ev
    );
    if (!frame_ok)
        return pr;

    const std::pair<double, double> u = srf.domain(0);
    const std::pair<double, double> v = srf.domain(1);
    const double du = u.second - u.first;
    const double dv = v.second - v.first;
    if (!std::isfinite(u.first) || !std::isfinite(v.first) || !std::isfinite(du) ||
        !std::isfinite(dv) || !(du > 0.0) || !(dv > 0.0))
        return pr;

    nurbs_interval::Interval uu;
    nurbs_interval::Interval vv;
    nurbs_interval::Interval uv;
    for (int d = 0; d < 3; ++d) {
        uu = uu + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(eu[d]);
        vv = vv + nurbs_interval::Interval(ev[d]) * nurbs_interval::Interval(ev[d]);
        uv = uv + nurbs_interval::Interval(eu[d]) * nurbs_interval::Interval(ev[d]);
    }

    const nurbs_interval::Interval determinant = uu * vv - uv * uv;
    const double eu2 = eu.dot(eu);
    const double ev2 = ev.dot(ev);
    const double cross = eu.dot(ev);
    const double det = std::fma(eu2, ev2, -cross * cross);
    if (!nurbs_interval::finite(determinant) || !(determinant.lo > 0.0) ||
        !std::isfinite(det) || !(det > 0.0))
        return pr;

    pr.a.ax = (eu * ev2 - ev * cross) * (du / det);
    pr.a.ay = (ev * eu2 - eu * cross) * (dv / det);
    for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(pr.a.ax[d]) || !std::isfinite(pr.a.ay[d]))
            return Proj();
    }

    pr.u0 = u.first;
    pr.v0 = v.first;
    pr.kind = 1;
    pr.a.ok = true;
    return pr;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curve helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Return eccentric angle of point p on ellipse with radii (rx, ry) in frame a.
static double ellipse_angle_of(
    const Axis2& a,
    double rx,
    double ry,
    const Point& p
) {
    const Vector d = p - a.origin;
    return std::atan2(d.dot(a.ay) / ry, d.dot(a.ax) / rx);
}

/// Construct rational NURBS circular or elliptical arc between vs and ve.
NurbsCurve circle_nurbs(
    const Axis2& a,
    double rad,
    const Point& vs,
    const Point& ve,
    int requested_spans,
    bool force_open,
    double rad2
) {
    double ry = rad;
    if (rad2 > 0.0)
        ry = rad2;

    const double sa = ellipse_angle_of(
        a,
        rad,
        ry,
        vs
    );
    double ea = ellipse_angle_of(
        a,
        rad,
        ry,
        ve
    );
    if (force_open && ea == sa)
        return NurbsCurve();

    if (!force_open && vs.distance(ve) < 1e-10)
        ea = sa + 2.0 * PI;
    else if (ea <= sa)
        ea += 2.0 * PI;

    const double span = ea - sa;
    int ns = std::max(1, static_cast<int>(std::ceil(std::abs(span) / PI_2)));
    if (requested_spans > 0)
        ns = requested_spans;
    if (ns < 1 || !(span > 0.0) || !(span / ns < PI))
        return NurbsCurve();

    const int n_cp = 2 * ns + 1;
    const double wm = std::cos(span / (2.0 * ns));
    NurbsCurve crv(
        3,
        true,
        3,
        n_cp
    );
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
        double half = 0.0;
        double w = 1.0;
        if (mid) {
            half = 0.5;
            w = wm;
        }

        const double ang = sa + (i / 2 + half) * span / ns;
        const Vector radial = a.ax * (rad * std::cos(ang)) + a.ay * (ry * std::sin(ang));
        const Point p = a.origin + radial * (1.0 / w);
        const bool set_ok = crv.set_cv_4d(
            i,
            w * p[0],
            w * p[1],
            w * p[2],
            w
        );
        if (!set_ok)
            return NurbsCurve();
    }

    return crv;
}

/// Construct quadratic polynomial NURBS arc on parabola in frame a from vs to ve.
static NurbsCurve parabola_nurbs(
    const Axis2& a,
    double focal,
    const Point& vs,
    const Point& ve
) {
    Curve p = Curve::parabola(
        a.origin,
        a.ax,
        a.ay,
        focal,
        -1.0,
        1.0
    );
    double t0 = p.closest_parameter(vs);
    double t1 = p.closest_parameter(ve);
    if (!std::isfinite(t0 + t1) || t0 == t1)
        return NurbsCurve();

    if (t0 > t1) {
        p.reverse();
        t0 = -t0;
        t1 = -t1;
    }

    if (!p.set_domain(t0, t1))
        return NurbsCurve();

    return p.nurbs();
}

/// Construct single-span rational NURBS arc on hyperbola in frame a from vs to ve.
static NurbsCurve hyperbola_nurbs(
    const Axis2& a,
    double ra,
    double rb,
    const Point& vs,
    const Point& ve
) {
    const double t0 = std::asinh((vs - a.origin).dot(a.ay) / rb);
    const double t1 = std::asinh((ve - a.origin).dot(a.ay) / rb);
    const double h = 0.5 * (t1 - t0);
    const double w = std::cosh(h);
    const Vector radial = a.ax * (ra * std::cosh(t0 + h)) + a.ay * (rb * std::sinh(t0 + h));
    const Point m = a.origin + radial * (1.0 / w);
    NurbsCurve crv(
        3,
        true,
        3,
        3
    );
    crv.m_nurbsknot = {0, 0, 1, 1};

    if (!(h != 0.0))
        return NurbsCurve();

    const bool c0 = crv.set_cv_4d(
        0,
        vs[0],
        vs[1],
        vs[2],
        1.0
    );
    const bool c1 = crv.set_cv_4d(
        1,
        w * m[0],
        w * m[1],
        w * m[2],
        w
    );
    const bool c2 = crv.set_cv_4d(
        2,
        ve[0],
        ve[1],
        ve[2],
        1.0
    );
    if (!c0 || !c1 || !c2)
        return NurbsCurve();

    return crv;
}

/// Construct degree-1 2D NURBS line segment from (u0, v0) to (u1, v1).
static NurbsCurve uv_line(
    double u0,
    double v0,
    double u1,
    double v1
) {
    return NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)});
}

/// Project 3D NURBS curve c3 onto planar UV frame as an exact 2D NURBS curve.
NurbsCurve exact_pcurve(const Proj& proj, const NurbsCurve& c3) {
    if (proj.kind != 1 || !c3.is_valid() || c3.cv_count() < 2)
        return NurbsCurve();

    NurbsCurve p2(
        3,
        c3.is_rational(),
        c3.order(),
        c3.cv_count()
    );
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
        const bool set_ok = p2.set_cv_4d(
            ci,
            u * w,
            v * w,
            0.0,
            w
        );
        if (!set_ok)
            return NurbsCurve();
    }

    if (!p2.is_valid())
        return NurbsCurve();

    return p2;
}

// ═══════════════════════════════════════════════════════════════════════════
// Surface grid helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Sample an ns-by-ns row-major grid of 3D points across NURBS surface srf.
static std::vector<Point> surface_grid(const NurbsSurface& srf, int ns) {
    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = srf.domain(0);
    std::tie(v0, v1) = srf.domain(1);

    std::vector<Point> grid;
    for (int i = 0; i < ns; i++) {
        const double u = u0 + (u1 - u0) * i / (ns - 1);
        for (int j = 0; j < ns; j++) {
            const double v = v0 + (v1 - v0) * j / (ns - 1);
            grid.push_back(Point(srf.point(u, v)));
        }
    }

    return grid;
}

/// Return maximum chord distance from grid[0] to any sampled grid point.
static double grid_scale(const std::vector<Point>& grid) {
    double scale = 0.0;
    for (const Point& p : grid)
        scale = std::max(scale, p.distance(grid[0]));

    return scale;
}

/// Return true when opposite sides of sampled surface grid coincide within tol.
static bool grid_closed(
    const std::vector<Point>& grid,
    int ns,
    double tol,
    bool along_u
) {
    for (int k = 0; k < ns; k++) {
        int ia = k * ns;
        int ib = k * ns + ns - 1;
        if (along_u) {
            ia = k;
            ib = (ns - 1) * ns + k;
        }

        if (grid[ia].distance(grid[ib]) > tol)
            return false;
    }

    return true;
}

/// Return true when column j of sampled surface grid collapses to a pole within tol.
static bool grid_degenerate(
    const std::vector<Point>& grid,
    int ns,
    double tol,
    int j
) {
    for (int k = 1; k < ns; k++) {
        if (grid[k * ns + j].distance(grid[j]) > tol)
            return false;
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Topology bound and shell helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Parse FACE_BOUND or FACE_OUTER_BOUND entity bid into a Bound record.
std::optional<Bound> bound_loop(const StepReader& r, int bid) {
    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = nullptr;
    if (bent != nullptr) {
        bsub = bent->find("FACE_OUTER_BOUND");
        if (bsub == nullptr)
            bsub = bent->find("FACE_BOUND");
    }

    if (bsub == nullptr)
        return std::nullopt;

    const StepEntity* lent = r.get(first_ref(bsub->params));
    const StepSubEntity* loop = nullptr;
    if (lent != nullptr)
        loop = lent->find("EDGE_LOOP");
    if (loop == nullptr)
        return std::nullopt;

    Bound b;
    b.is_outer = bent->has("FACE_OUTER_BOUND");
    b.orient = last_flag(bsub->params, true);
    b.oe_refs = list_refs(loop->params);
    return b;
}

/// Return VERTEX_POINT id of a VERTEX_LOOP bound bid, or -1 if not a vertex loop.
int vertex_loop_ref(const StepReader& r, int bid) {
    const StepEntity* bent = r.get(bid);
    const StepSubEntity* bsub = nullptr;
    if (bent != nullptr) {
        bsub = bent->find("FACE_OUTER_BOUND");
        if (bsub == nullptr)
            bsub = bent->find("FACE_BOUND");
    }

    const StepEntity* lent = nullptr;
    if (bsub != nullptr)
        lent = r.get(first_ref(bsub->params));

    const StepSubEntity* vl = nullptr;
    if (lent != nullptr)
        vl = lent->find("VERTEX_LOOP");
    if (vl == nullptr)
        return -1;

    return std::max(0, first_ref(vl->params));
}

/// Return (EDGE_CURVE id, orientation) of ORIENTED_EDGE entity oe_id.
std::pair<int, bool> oriented_edge(const StepReader& r, int oe_id) {
    const StepEntity* oent = r.get(oe_id);
    const StepSubEntity* oe = nullptr;
    if (oent != nullptr)
        oe = oent->find("ORIENTED_EDGE");
    if (oe == nullptr)
        return {-1, true};

    const std::vector<int> refs = all_refs(oe->params);
    int ec_id = -1;
    if (!refs.empty())
        ec_id = refs.back();

    return {ec_id, last_flag(oe->params, true)};
}

/// Return referenced child entity ids of EDGE_CURVE entity ec_ref.
std::vector<int> edge_refs(const StepReader& r, int ec_ref) {
    const StepEntity* ecent = r.get(ec_ref);
    const StepSubEntity* ec = nullptr;
    if (ecent != nullptr)
        ec = ecent->find("EDGE_CURVE");
    if (ec == nullptr)
        return {};

    return all_refs(ec->params);
}

/// Return 3D curve geometry entity id of EDGE_CURVE entity ec_ref.
int edge_geom_id(const StepReader& r, int ec_ref) {
    const std::vector<int> refs = edge_refs(r, ec_ref);
    if (refs.size() < 3)
        return -1;

    return refs[2];
}

/// Return oriented (EDGE_CURVE id, reversed) pairs around face bound b.
std::vector<std::pair<int, bool>> bound_uses(
    const StepReader& r,
    const Bound& b,
    bool same_sense
) {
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

/// Find union-find root index with path halving in part table.
static int find_shell_part_root(std::vector<int>& part, int i) {
    while (part[i] != i) {
        part[i] = part[part[i]];
        i = part[i];
    }

    return i;
}

/// Partition CLOSED_SHELL faces into edge-connected components or return OPEN_SHELL faces.
static std::vector<std::vector<int>> shell_parts(const StepReader& r, int shell_id) {
    const StepEntity* sent = r.get(shell_id);
    const StepSubEntity* shell = nullptr;
    if (sent != nullptr)
        shell = sent->find("CLOSED_SHELL");

    std::vector<int> faces;
    if (shell != nullptr)
        faces = list_refs(shell->params);
    else if (sent != nullptr && sent->find("OPEN_SHELL") != nullptr)
        faces = list_refs(sent->find("OPEN_SHELL")->params);

    if (shell == nullptr || faces.empty()) {
        if (faces.empty())
            return {};
        return {faces};
    }

    std::vector<int> part(faces.size());
    std::unordered_map<int, int> edge_part;
    for (size_t i = 0; i < faces.size(); i++)
        part[i] = static_cast<int>(i);

    for (size_t i = 0; i < faces.size(); i++) {
        const StepEntity* face = r.get(faces[i]);
        const StepSubEntity* sub = nullptr;
        if (face != nullptr) {
            sub = face->find("ADVANCED_FACE");
            if (sub == nullptr)
                sub = face->find("FACE_SURFACE");
        }

        std::vector<int> bound_ids;
        if (sub != nullptr)
            bound_ids = list_refs(sub->params);

        for (int bid : bound_ids) {
            const std::optional<Bound> b = bound_loop(r, bid);
            if (!b)
                continue;

            for (int oe : b->oe_refs) {
                const int ec = oriented_edge(r, oe).first;
                const int idx = static_cast<int>(i);
                const std::unordered_map<int, int>::iterator it = edge_part.emplace(ec, idx).first;
                const int ri = find_shell_part_root(part, idx);
                part[ri] = find_shell_part_root(part, it->second);
            }
        }
    }

    std::map<int, std::vector<int>> sets;
    for (size_t i = 0; i < faces.size(); i++) {
        const int root = find_shell_part_root(part, static_cast<int>(i));
        sets[root].push_back(faces[i]);
    }

    std::vector<std::vector<int>> out;
    for (const std::pair<const int, std::vector<int>>& kv : sets)
        out.push_back(kv.second);

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// StepReader primitives and B-spline geometry
// ═══════════════════════════════════════════════════════════════════════════

/// Extract numeric arguments from a measure sub-entity.
std::vector<double> StepReader::measure_nums(const StepSubEntity* sub) {
    if (sub == nullptr || sub->params.empty())
        return {};

    const std::vector<double> direct = nums(sub->params);
    if (direct.empty())
        return nums(sub->params[0].list);

    return direct;
}

/// Extract radians-per-unit conversion factor from PLANE_ANGLE_UNIT entity unit_id.
static std::optional<double> plane_angle_unit_factor(const StepReader& r, int unit_id) {
    const StepEntity* u = r.get(unit_id);
    if (u == nullptr || !u->has("PLANE_ANGLE_UNIT"))
        return std::nullopt;

    const StepSubEntity* conversion = u->find("CONVERSION_BASED_UNIT");
    const StepEntity* measure = nullptr;
    if (conversion != nullptr)
        measure = r.get(first_ref(conversion->params));

    const StepSubEntity* with_unit = nullptr;
    if (measure != nullptr)
        with_unit = measure->find("PLANE_ANGLE_MEASURE_WITH_UNIT");

    const std::vector<double> factor = StepReader::measure_nums(with_unit);
    if (factor.empty())
        return 1.0;

    return factor[0];
}

/// Return file plane-angle conversion factor to radians.
double StepReader::angle_unit() const {
    for (int id : sf.ids_of_type("GLOBAL_UNIT_ASSIGNED_CONTEXT")) {
        const StepSubEntity* ctx = get(id)->find("GLOBAL_UNIT_ASSIGNED_CONTEXT");
        for (int unit : list_refs(ctx->params)) {
            const std::optional<double> f = plane_angle_unit_factor(*this, unit);
            if (f)
                return *f;
        }
    }

    for (int unit : sf.ids_of_type("PLANE_ANGLE_UNIT")) {
        const std::optional<double> f = plane_angle_unit_factor(*this, unit);
        if (f)
            return *f;
    }

    for (int id : sf.ids_of_type("CONICAL_SURFACE")) {
        const StepSubEntity* cone = get(id)->find("CONICAL_SURFACE");
        std::vector<double> rr;
        if (cone != nullptr)
            rr = nums(cone->params);
        if (rr.size() > 1 && std::abs(rr[1]) >= PI_2 && std::abs(rr[1]) < 90.0)
            return PI / 180.0;
    }

    return 1.0;
}

/// Return file length uncertainty tolerance.
double StepReader::uncertainty() const {
    if (file_uncertainty)
        return *file_uncertainty;

    file_uncertainty = 0.0;
    for (int id : sf.ids_of_type("UNCERTAINTY_MEASURE_WITH_UNIT")) {
        const StepSubEntity* sub = get(id)->find("UNCERTAINTY_MEASURE_WITH_UNIT");
        const std::vector<double> value = measure_nums(sub);
        if (!value.empty()) {
            file_uncertainty = value[0];
            return *file_uncertainty;
        }
    }

    return 0.0;
}

/// Lookup parsed entity by id, or return nullptr if absent.
const StepEntity* StepReader::get(int id) const {
    const std::unordered_map<int, StepEntity>::const_iterator it = sf.entities.find(id);
    if (it == sf.entities.end())
        return nullptr;

    return &it->second;
}

/// Evaluate and cache 3D or 2D CARTESIAN_POINT entity id.
Point StepReader::get_point(int id) {
    const std::unordered_map<int, Point>::const_iterator it = pt_cache.find(id);
    if (it != pt_cache.end())
        return it->second;

    Point pt(0, 0, 0);
    const StepEntity* e = get(id);
    const StepSubEntity* sub = nullptr;
    if (e != nullptr)
        sub = e->find("CARTESIAN_POINT");

    std::vector<double> c;
    if (sub != nullptr)
        c = coords(sub->params);
    if (c.size() >= 3)
        pt = Point(c[0], c[1], c[2]);
    else if (c.size() == 2)
        pt = Point(c[0], c[1], 0.0);

    pt_cache[id] = pt;
    return pt;
}

/// Evaluate VERTEX_POINT coordinates for entity id, if valid.
std::optional<Point> StepReader::get_vertex_point(int id) {
    const StepEntity* e = get(id);
    const StepSubEntity* sub = nullptr;
    if (e != nullptr)
        sub = e->find("VERTEX_POINT");

    int ref = -1;
    if (sub != nullptr)
        ref = first_ref(sub->params);
    if (ref < 0)
        return std::nullopt;

    return get_point(ref);
}

/// Evaluate and cache normalized DIRECTION vector for entity id.
Vector StepReader::get_direction(int id) {
    const std::unordered_map<int, Vector>::const_iterator it = dir_cache.find(id);
    if (it != dir_cache.end())
        return it->second;

    Vector v(0, 0, 1);
    const StepEntity* e = get(id);
    const StepSubEntity* sub = nullptr;
    if (e != nullptr)
        sub = e->find("DIRECTION");

    std::vector<double> c;
    if (sub != nullptr)
        c = coords(sub->params);
    if (c.size() >= 3)
        v = Vector(c[0], c[1], c[2]);

    dir_cache[id] = v;
    return v;
}

/// Choose the default X direction orthogonal to normal az_vec: its smallest component dropped, the other two swapped.
static Vector default_ref_direction(const Vector& az_vec) {
    const double x = az_vec[0];
    const double y = az_vec[1];
    const double z = az_vec[2];
    const double ax = std::abs(x);
    const double ay = std::abs(y);
    const double az = std::abs(z);

    if (ay <= ax && ay <= az) {
        if (ax > az)
            return Vector(-z, 0, x);
        return Vector(z, 0, -x);
    }

    if (ax <= ay && ax <= az) {
        if (ay > az)
            return Vector(0, -z, y);
        return Vector(0, z, -y);
    }

    if (ax > ay)
        return Vector(-y, x, 0);
    return Vector(y, -x, 0);
}

/// Evaluate and cache AXIS2_PLACEMENT_3D or 2D placement frame for entity id.
Axis2 StepReader::get_axis2(int id) {
    const std::unordered_map<int, Axis2>::const_iterator it = ax_cache.find(id);
    if (it != ax_cache.end())
        return it->second;

    Axis2 a;
    const StepEntity* e = get(id);
    const StepSubEntity* sub = nullptr;
    if (e != nullptr)
        sub = e->find("AXIS2_PLACEMENT_3D");

    std::vector<int> refs;
    if (sub != nullptr)
        refs = all_refs(sub->params);
    if (refs.empty()) {
        ax_cache[id] = a;
        return a;
    }

    a.origin = get_point(refs[0]);
    a.az = Vector(0, 0, 1);
    if (refs.size() > 1)
        a.az = get_direction(refs[1]);

    const double ln = a.az.magnitude();
    if (ln > 1e-12)
        a.az = a.az * (1.0 / ln);

    if (refs.size() > 2)
        a.ax = get_direction(refs[2]);
    else
        a.ax = default_ref_direction(a.az);

    a.ax = a.ax - a.az * a.ax.dot(a.az);
    const double xn = a.ax.magnitude();
    if (xn > 1e-12)
        a.ax = a.ax * (1.0 / xn);

    a.ay = a.az.cross(a.ax);
    a.ok = true;
    ax_cache[id] = a;
    return a;
}

/// Build NURBS curve from B-spline curve entity id.
NurbsCurve StepReader::get_nurbs_curve(int id) {
    const StepEntity* e = get(id);
    std::optional<CurveParams> cp;
    if (e != nullptr)
        cp = curve_params(*e);
    if (!cp)
        return NurbsCurve();

    const int order = cp->degree + 1;
    std::vector<double> full = expand_knots(cp->knots, cp->mults);
    if (full.size() != cp->pt_refs.size() + order)
        return NurbsCurve();

    const int front_count = static_cast<int>(std::count(full.begin(), full.end(), full.front()));
    const int back_count = static_cast<int>(std::count(full.begin(), full.end(), full.back()));
    const int head = std::max(0, front_count - order);
    const int tail = std::max(0, back_count - order);
    const int cv_count = static_cast<int>(cp->pt_refs.size()) - head - tail;
    if (cv_count < order)
        return NurbsCurve();

    full = std::vector<double>(full.begin() + head, full.end() - tail);
    const std::vector<double> internal = internal_from_full(full);
    const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_CURVE");
    const bool is_rat = rat != nullptr;
    std::vector<double> weights;
    if (is_rat && !rat->params.empty())
        weights = dbl_list(rat->params[0]);

    NurbsCurve nc(
        3,
        is_rat,
        order,
        cv_count
    );
    if (nc.m_nurbsknot.size() != internal.size())
        return NurbsCurve();

    nc.m_nurbsknot = internal;
    for (int i = 0; i < cv_count; i++) {
        const Point pt = get_point(cp->pt_refs[head + i]);
        double w = 1.0;
        if (is_rat && head + i < static_cast<int>(weights.size()))
            w = weights[head + i];

        const bool set_ok = nc.set_cv_4d(
            i,
            w * pt[0],
            w * pt[1],
            w * pt[2],
            w
        );
        if (!set_ok)
            return NurbsCurve();
    }

    return nc;
}

/// Unwrap chain of OFFSET_SURFACE entities into (base surface id, total offset).
std::pair<int, double> StepReader::resolve_offset(int id) const {
    double distance = 0.0;
    for (int depth = 0; depth < MAX_DEPTH; ++depth) {
        const StepEntity* e = get(id);
        const StepSubEntity* off = nullptr;
        if (e != nullptr)
            off = e->find("OFFSET_SURFACE");
        if (off == nullptr)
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

/// Subdivide knot span boundaries into initial sampling parameters for offset fitting.
static std::vector<double> init_offset_span_params(const std::vector<double>& spans) {
    std::vector<double> p;
    for (size_t i = 0; i + 1 < spans.size(); ++i) {
        int sub = 4;
        if (spans.size() == 2)
            sub = 8;

        for (int j = 0; j < sub; ++j)
            p.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / sub);
    }

    if (!spans.empty())
        p.push_back(spans.back());

    return p;
}

/// Compute unit surface normal Sv x Su at (u, v) when partials are non-degenerate.
static bool raw_offset_normal(
    const NurbsSurface& basis,
    double u,
    double v,
    Vector& out
) {
    const std::vector<Vector> d = basis.evaluate(u, v, 1);
    const Vector area = d[2].cross(d[1]);
    const double lu = d[2].magnitude();
    const double lv = d[1].magnitude();
    const double la = area.magnitude();
    if (std::isfinite(la) && la > 1e-12 * lu * lv) {
        out = area / la;
        return true;
    }

    return false;
}

/// Evaluate offset point on basis surface at (u, v) with pole-safe normal fallback.
static Point eval_offset_surface_point(
    const NurbsSurface& basis,
    double distance,
    double u,
    double v
) {
    Vector n(0, 0, 1);
    const bool direct_ok = raw_offset_normal(
        basis,
        u,
        v,
        n
    );
    if (!direct_ok) {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1) = basis.domain(0);
        std::tie(v0, v1) = basis.domain(1);

        const double um = 0.5 * (u0 + u1);
        const double vm = 0.5 * (v0 + v1);
        const double du = (u1 - u0) * 1e-6;
        const double dv = (v1 - v0) * 1e-6;
        const std::array<std::pair<double, double>, 4> probes = {{
            {1.0, 0.0},
            {0.0, 1.0},
            {1.0, 1.0},
            {10.0, 10.0},
        }};

        for (const std::pair<double, double>& pr : probes) {
            double step_u = -pr.first * du;
            if (u <= um)
                step_u = pr.first * du;

            double step_v = -pr.second * dv;
            if (v <= vm)
                step_v = pr.second * dv;

            const double uu = std::clamp(u + step_u, u0, u1);
            const double vv = std::clamp(v + step_v, v0, v1);
            const bool probe_ok = raw_offset_normal(
                basis,
                uu,
                vv,
                n
            );
            if (probe_ok)
                break;
        }
    }

    return basis.point_at(u, v) + n * distance;
}

/// Insert midpoint parameters into p wherever sp[i] requests span refinement.
static void refine_offset_params(std::vector<double>& p, const std::vector<bool>& sp) {
    std::vector<double> next;
    for (size_t i = 0; i + 1 < p.size(); ++i) {
        next.push_back(p[i]);
        if (sp[i])
            next.push_back(0.5 * (p[i] + p[i + 1]));
    }

    next.push_back(p.back());
    p = std::move(next);
}

/// Interpolate tensor-product bicubic NURBS surface across offset sample grid (u, v).
static bool build_offset_grid_surface(
    const NurbsSurface& basis,
    double distance,
    const std::vector<double>& u,
    const std::vector<double>& v,
    NurbsSurface& srf_out
) {
    std::vector<NurbsCurve> rows;
    for (double a : u) {
        std::vector<Point> pts;
        for (double b : v) {
            pts.push_back(eval_offset_surface_point(
                basis,
                distance,
                a,
                b
            ));
        }

        rows.push_back(NurbsCurve::create_interpolated(pts, v));
        if (!rows.back().is_valid())
            return false;
    }

    std::vector<NurbsCurve> cols;
    for (int j = 0; j < rows[0].cv_count(); ++j) {
        std::vector<Point> pts;
        for (const NurbsCurve& row : rows)
            pts.push_back(row.get_cv(j));

        cols.push_back(NurbsCurve::create_interpolated(pts, u));
        if (!cols.back().is_valid())
            return false;
    }

    NurbsSurface srf(
        3,
        false,
        4,
        4,
        cols[0].cv_count(),
        rows[0].cv_count()
    );
    srf.m_nurbsknot[0] = cols[0].m_nurbsknot;
    srf.m_nurbsknot[1] = rows[0].m_nurbsknot;

    for (int i = 0; i < srf.cv_count(0); ++i) {
        for (int j = 0; j < srf.cv_count(1); ++j) {
            if (!srf.set_cv(i, j, cols[j].get_cv(i)))
                return false;
        }
    }

    srf_out = std::move(srf);
    return true;
}

/// Fit NURBS surface approximating an offset of basis by distance within tol.
NurbsSurface StepReader::fit_offset_nurbs_surface(
    const NurbsSurface& basis,
    double distance,
    double tol
) {
    std::vector<double> u = init_offset_span_params(basis.get_span_vector(0));
    std::vector<double> v = init_offset_span_params(basis.get_span_vector(1));
    NurbsSurface best;

    for (int iter = 0; iter < 8; ++iter) {
        NurbsSurface srf;
        const bool built = build_offset_grid_surface(
            basis,
            distance,
            u,
            v,
            srf
        );
        if (!built)
            return best;

        best = srf;
        std::vector<bool> split_u(u.size() - 1, false);
        std::vector<bool> split_v(v.size() - 1, false);
        bool ok = true;

        for (size_t i = 0; i + 1 < u.size(); ++i) {
            for (size_t j = 0; j + 1 < v.size(); ++j) {
                for (int a = 1; a < 4; ++a) {
                    const double uu = u[i] + (u[i + 1] - u[i]) * a / 4.0;
                    for (int b = 1; b < 4; ++b) {
                        const double vv = v[j] + (v[j + 1] - v[j]) * b / 4.0;
                        const Point target = eval_offset_surface_point(
                            basis,
                            distance,
                            uu,
                            vv
                        );
                        if (target.distance(srf.point_at(uu, vv)) > tol * 0.25) {
                            split_u[i] = true;
                            split_v[j] = true;
                            ok = false;
                        }
                    }
                }
            }
        }

        if (ok || u.size() > 129 || v.size() > 129)
            return best;

        refine_offset_params(u, split_u);
        refine_offset_params(v, split_v);
    }

    return best;
}

/// Build NURBS surface from B-spline or offset surface entity id.
NurbsSurface StepReader::get_nurbs_surface(int id) {
    int basis_id = -1;
    double offset = 0.0;
    std::tie(basis_id, offset) = resolve_offset(id);
    if (basis_id < 0)
        return NurbsSurface();

    if (basis_id != id && offset != 0.0) {
        const std::unordered_map<int, NurbsSurface>::const_iterator it = offset_srf_cache.find(id);
        if (it != offset_srf_cache.end())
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

        if (!off.is_valid())
            return NurbsSurface();

        offset_srf_cache[id] = off;
        return off;
    }

    const StepEntity* e = get(basis_id);
    std::optional<SurfaceParams> sp;
    if (e != nullptr)
        sp = surface_params(*e);
    if (!sp)
        return NurbsSurface();

    const int cv_u = static_cast<int>(sp->ctrl_pts.size());
    const int cv_v = static_cast<int>(sp->ctrl_pts[0].size());
    const std::vector<double> full_u = expand_knots(sp->u_knots, sp->u_mults);
    const std::vector<double> full_v = expand_knots(sp->v_knots, sp->v_mults);
    if (static_cast<int>(full_u.size()) != cv_u + sp->u_deg + 1 ||
        static_cast<int>(full_v.size()) != cv_v + sp->v_deg + 1)
        return NurbsSurface();

    const StepSubEntity* rat = e->find("RATIONAL_B_SPLINE_SURFACE");
    const bool is_rat = rat != nullptr;
    std::vector<std::vector<double>> weights;
    if (is_rat && !rat->params.empty())
        weights = dbl_list_list(rat->params[0]);

    NurbsSurface srf(
        3,
        is_rat,
        sp->u_deg + 1,
        sp->v_deg + 1,
        cv_u,
        cv_v
    );
    srf.m_nurbsknot[0] = internal_from_full(full_u);
    srf.m_nurbsknot[1] = internal_from_full(full_v);

    for (int u = 0; u < cv_u; u++) {
        const int max_v = std::min(cv_v, static_cast<int>(sp->ctrl_pts[u].size()));
        for (int v = 0; v < max_v; v++) {
            const Point pt = get_point(sp->ctrl_pts[u][v]);
            double w = 1.0;
            if (is_rat && u < static_cast<int>(weights.size()) &&
                v < static_cast<int>(weights[u].size()))
                w = weights[u][v];

            const bool set_ok = srf.set_cv_4d(
                u,
                v,
                w * pt[0],
                w * pt[1],
                w * pt[2],
                w
            );
            if (!set_ok)
                return NurbsSurface();
        }
    }

    if (!srf.is_valid())
        return NurbsSurface();

    return srf;
}

// ═══════════════════════════════════════════════════════════════════════════
// StepReader curves, analytic surfaces, and source pcurves
// ═══════════════════════════════════════════════════════════════════════════

/// Return SURFACE_CURVE or SEAM_CURVE sub-entity of curve_id, or nullptr.
const StepSubEntity* StepReader::surface_curve(int curve_id) const {
    const StepEntity* e = get(curve_id);
    if (e == nullptr)
        return nullptr;

    const std::array<std::string, 3> types = {
        "SURFACE_CURVE",
        "SEAM_CURVE",
        "INTERSECTION_CURVE",
    };
    for (const std::string& type : types) {
        const StepSubEntity* sc = e->find(type);
        if (sc != nullptr)
            return sc;
    }

    return nullptr;
}

/// Unwrap SURFACE_CURVE wrapper to its underlying 3D basis curve id.
int StepReader::basis_curve_of(int curve_id) const {
    const StepSubEntity* sc = surface_curve(curve_id);
    int ref = -1;
    if (sc != nullptr)
        ref = first_ref(sc->params);
    if (ref >= 0)
        return ref;

    return curve_id;
}

/// Sample n 3D points along STEP curve entity curve_id between v_start and v_end.
std::vector<Point> StepReader::sample_curve(
    int curve_id,
    const Point& v_start,
    const Point& v_end,
    int n
) {
    const std::vector<Point> ends = {v_start, v_end};
    int id = basis_curve_of(curve_id);

    for (int depth = 0; depth < MAX_DEPTH; depth++) {
        const StepEntity* e = get(id);
        const StepSubEntity* tc = nullptr;
        if (e != nullptr)
            tc = e->find("TRIMMED_CURVE");
        if (tc == nullptr)
            break;

        id = basis_curve_of(first_ref(tc->params));
    }

    const StepEntity* e = get(id);
    if (e == nullptr)
        return ends;

    if (e->has("B_SPLINE_CURVE_WITH_KNOTS")) {
        const NurbsCurve nc = get_nurbs_curve(id);
        if (nc.is_valid())
            return sample_nurbs(nc, n);
        return ends;
    }

    const StepSubEntity* circle = e->find("CIRCLE");
    if (circle == nullptr)
        return ends;

    const int ax_ref = first_ref(circle->params);
    const std::vector<double> rr = nums(circle->params);
    double rad = 0.0;
    if (!rr.empty())
        rad = rr[0];

    const Axis2 a = get_axis2(ax_ref);
    if (ax_ref < 0 || rad == 0.0 || !a.ok)
        return ends;

    const double sa = angle_of(a, v_start);
    double ea = angle_of(a, v_end);
    if (ea <= sa)
        ea += 2.0 * PI;

    std::vector<Point> pts;
    for (int i = 0; i < n; i++) {
        double ang = sa;
        if (n > 1)
            ang = sa + (ea - sa) * i / (n - 1);
        pts.push_back(a.origin + (a.ax * std::cos(ang) + a.ay * std::sin(ang)) * rad);
    }

    return pts;
}

/// Build planar UV projector for STEP surface entity surface_id.
Proj StepReader::get_projector(int surface_id) {
    Proj pr;
    int basis_id = -1;
    double offset = 0.0;
    std::tie(basis_id, offset) = resolve_offset(surface_id);

    const StepEntity* e = nullptr;
    if (basis_id >= 0)
        e = get(basis_id);

    const StepSubEntity* plane = nullptr;
    if (e != nullptr)
        plane = e->find("PLANE");

    int ref = -1;
    if (plane != nullptr)
        ref = first_ref(plane->params);
    if (ref < 0)
        return pr;

    pr.a = get_axis2(ref);
    pr.a.origin = pr.a.origin + pr.a.az * offset;
    pr.kind = 1;
    return pr;
}

/// Construct NURBS patch covering [u0, u1] x [v0, v1] of surface id.
NurbsSurface StepReader::fill_surface(
    int id,
    double u0,
    double u1,
    double v0,
    double v1
) {
    int basis_id = -1;
    double offset = 0.0;
    std::tie(basis_id, offset) = resolve_offset(id);

    const StepEntity* e = nullptr;
    if (basis_id >= 0)
        e = get(basis_id);
    if (e != nullptr && surface_params(*e))
        return get_nurbs_surface(id);

    const StepSubEntity* plane = nullptr;
    if (e != nullptr)
        plane = e->find("PLANE");

    int ax_ref = -1;
    if (plane != nullptr)
        ax_ref = first_ref(plane->params);

    Axis2 a = get_axis2(ax_ref);
    if (ax_ref < 0 || !a.ok)
        return NurbsSurface();

    a.origin = a.origin + a.az * offset;
    const double pad_u = std::max(1e-6, 0.01 * (u1 - u0));
    const double pad_v = std::max(1e-6, 0.01 * (v1 - v0));
    return plane_surface(
        a,
        u0 - pad_u,
        u1 + pad_u,
        v0 - pad_v,
        v1 + pad_v
    );
}

/// Convert STEP curve entity curve_id into native Curve representation.
std::optional<Curve> StepReader::curve_of(int curve_id, int depth) {
    const StepEntity* e = get(curve_id);
    if (e == nullptr || depth > MAX_DEPTH)
        return std::nullopt;

    const StepSubEntity* trim = e->find("TRIMMED_CURVE");
    if (trim != nullptr)
        return curve_of(basis_curve_of(first_ref(trim->params)), depth + 1);

    const std::optional<std::pair<Point, Vector>> line = line_of(curve_id);
    if (line) {
        if (!(line->second.magnitude() > 0.0))
            return std::nullopt;

        return Curve::line(
            line->first,
            line->second,
            0.0,
            1.0
        );
    }

    const std::array<std::string, 4> conic_types = {
        "CIRCLE",
        "ELLIPSE",
        "PARABOLA",
        "HYPERBOLA",
    };
    for (const std::string& type : conic_types) {
        const StepSubEntity* conic = e->find(type);
        if (conic == nullptr)
            continue;

        const Axis2 a = get_axis2(first_ref(conic->params));
        const std::vector<double> rr = nums(conic->params);
        const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");
        if (!a.ok || rr.empty() || !(rr[0] > 0.0) ||
            (two && (rr.size() < 2 || !(rr[1] > 0.0))))
            return std::nullopt;

        if (e->has("PARABOLA")) {
            return Curve::parabola(
                a.origin,
                a.ax,
                a.ay,
                rr[0],
                -1.0,
                1.0
            );
        }

        if (e->has("HYPERBOLA")) {
            return Curve::hyperbola(
                a.origin,
                a.ax,
                a.ay,
                rr[0],
                rr[1],
                -1.0,
                1.0
            );
        }

        if (two) {
            return Curve::ellipse(
                a.origin,
                a.ax,
                a.ay,
                rr[0],
                rr[1]
            );
        }

        return Curve::circle(
            a.origin,
            a.ax,
            a.ay,
            rr[0]
        );
    }

    return std::nullopt;
}

/// Convert profile or directrix STEP curve curve_id for a swept surface.
std::optional<Curve> StepReader::swept_curve_of(int curve_id, int depth) {
    const StepEntity* e = get(curve_id);
    if (e == nullptr || depth > MAX_DEPTH)
        return std::nullopt;

    const StepSubEntity* trim = e->find("TRIMMED_CURVE");
    if (trim != nullptr) {
        const int basis = basis_curve_of(first_ref(trim->params));
        std::optional<Curve> c = swept_curve_of(basis, depth + 1);
        if (!c || trim->params.size() < 4)
            return c;

        double t[2] = {NAN, NAN};
        for (int k = 0; k < 2; ++k) {
            for (const StepParam& item : trim->params[2 + k].list) {
                if (item.str == "PARAMETER_VALUE" && !item.list.empty())
                    t[k] = item.list[0].num;
            }
        }

        const std::optional<std::pair<Point, Vector>> line3 = line_of(basis);
        double scale = 1.0;
        if (c->period() > 0.0)
            scale = angle_unit();
        else if (line3)
            scale = line3->second.magnitude();

        if (std::isfinite(t[0] + t[1]) && t[0] != t[1] && scale > 0.0) {
            const double lo = std::min(t[0] * scale, t[1] * scale);
            const double hi = std::max(t[0] * scale, t[1] * scale);
            if (!c->set_domain(lo, hi))
                return std::nullopt;
        }

        return c;
    }

    if (curve_params(*e)) {
        const NurbsCurve nc = get_nurbs_curve(curve_id);
        if (!nc.is_valid())
            return std::nullopt;
        return Curve(nc);
    }

    return curve_of(curve_id, depth);
}

/// Evaluate raw swept surface normal along profile prof at parameter at.
static std::pair<Vector, bool> eval_swept_profile_normal(
    const Surface& s,
    const Curve& prof,
    bool turned,
    double at
) {
    const std::vector<Vector> c = prof.evaluate(at, 1);
    const Point pos(c[0][0], c[0][1], c[0][2]);
    Vector n = c[1].cross(s.z());
    if (turned)
        n = (s.z().cross(pos - s.origin())).cross(c[1]);

    const double m = n.magnitude();
    const bool ok = m > 1e-12 * (1.0 + c[1].magnitude());
    if (!ok)
        return {Vector(0, 0, 0), false};

    return {n / m, true};
}

/// Evaluate swept surface normal along profile prof at t with shifted pole fallback.
static Vector swept_profile_normal_at(
    const Surface& s,
    const Curve& prof,
    bool turned,
    double t
) {
    const std::pair<Vector, bool> direct = eval_swept_profile_normal(
        s,
        prof,
        turned,
        t
    );
    if (direct.second)
        return direct.first;

    double t0 = 0.0;
    double t1 = 0.0;
    std::tie(t0, t1) = prof.domain();
    const double dt = (t1 - t0) * 1e-6;
    double shifted = std::max(t0, t - dt);
    if (t <= 0.5 * (t0 + t1))
        shifted = std::min(t1, t + dt);

    return eval_swept_profile_normal(
        s,
        prof,
        turned,
        shifted
    ).first;
}

/// Build exact analytic offset of a line extrusion or aligned circle swept surface.
static std::optional<Surface> try_offset_swept_analytic(
    const Surface& s,
    const Curve& prof,
    bool turned,
    double distance,
    std::optional<double> p_hint
) {
    double t0 = 0.0;
    double t1 = 0.0;
    std::tie(t0, t1) = prof.domain();

    if (!turned && prof.kind() == Curve::Kind::Line) {
        const Vector n = swept_profile_normal_at(
            s,
            prof,
            turned,
            0.5 * (t0 + t1)
        );
        if (!(n.magnitude() > 0.5))
            return Surface();

        const Curve line = Curve::line(
            prof.origin() + n * distance,
            prof.x(),
            t0,
            t1
        );
        return Surface::extrusion(
            line,
            s.z(),
            0.0,
            1.0
        );
    }

    if (prof.kind() != Curve::Kind::Circle)
        return std::nullopt;

    bool aligned = prof.z().cross(s.z()).magnitude() <= 1e-12;
    if (turned) {
        const double axis_dot = std::abs(prof.z().dot(s.z()));
        const double plane_off = std::abs((prof.origin() - s.origin()).dot(prof.z()));
        const double plane_scale = 1e-12 * (1.0 + prof.origin().distance(s.origin()));
        aligned = axis_dot <= 1e-12 && plane_off <= plane_scale;
    }

    if (!aligned)
        return std::nullopt;

    double tm = t0 + 0.37 * (t1 - t0);
    if (p_hint)
        tm = *p_hint;

    const Vector n = swept_profile_normal_at(
        s,
        prof,
        turned,
        tm
    );
    const Vector rad = (prof.point_at(tm) - prof.origin()).normalized();
    const double r_off = prof.radius() + n.dot(rad) * distance;
    if (!(r_off > 1e-12) || !(std::abs(std::abs(n.dot(rad)) - 1.0) <= 1e-9))
        return std::nullopt;

    Curve c = Curve::circle(
        prof.origin(),
        prof.x(),
        prof.y(),
        r_off
    );
    if (!c.set_domain(t0, t1))
        return Surface();

    if (turned) {
        return Surface::revolution(
            s.origin(),
            s.z(),
            c,
            0.0,
            2.0 * PI
        );
    }

    return Surface::extrusion(
        c,
        s.z(),
        0.0,
        1.0
    );
}

/// Evaluate offset profile point on swept surface s at profile parameter t.
static Point eval_offset_swept_profile_point(
    const Surface& s,
    const Curve& prof,
    bool turned,
    double distance,
    double t
) {
    const Vector n = swept_profile_normal_at(
        s,
        prof,
        turned,
        t
    );
    return prof.point_at(t) + n * distance;
}

/// Offset an extrusion or revolution surface by distance within tolerance tol.
Surface StepReader::offset_swept(
    const Surface& s,
    double distance,
    double tol,
    std::optional<double> p_hint
) {
    if (distance == 0.0)
        return s;

    const bool turned = s.kind() == Surface::Kind::Revolution;
    const Curve prof = s.profile();
    const std::optional<Surface> exact = try_offset_swept_analytic(
        s,
        prof,
        turned,
        distance,
        p_hint
    );
    if (exact)
        return *exact;

    double t0 = 0.0;
    double t1 = 0.0;
    std::tie(t0, t1) = prof.domain();
    const bool periodic = prof.period() > 0.0;
    const double h = (t1 - t0) * 1e-5;
    Vector d0;
    if (periodic) {
        const Point p_hi = eval_offset_swept_profile_point(
            s,
            prof,
            turned,
            distance,
            t0 + h
        );
        const Point p_lo = eval_offset_swept_profile_point(
            s,
            prof,
            turned,
            distance,
            t1 - h
        );
        d0 = (p_hi - p_lo) * (0.5 / h);
    }

    std::vector<double> ts;
    if (prof.kind() == Curve::Kind::Nurbs) {
        const std::vector<double> spans = prof.nurbs().get_span_vector();
        for (size_t i = 0; i + 1 < spans.size(); ++i) {
            for (int j = 0; j < 4; ++j)
                ts.push_back(spans[i] + (spans[i + 1] - spans[i]) * j / 4.0);
        }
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
        for (double t : ts) {
            pts.push_back(eval_offset_swept_profile_point(
                s,
                prof,
                turned,
                distance,
                t
            ));
        }

        if (periodic && !pts.empty())
            pts.back() = pts.front();

        NurbsCurve c;
        if (periodic) {
            c = NurbsCurve::create_interpolated_with_end_derivatives(
                pts,
                ts,
                d0,
                d0
            );
        } else {
            c = NurbsCurve::create_interpolated(pts, ts);
        }

        if (!c.is_valid())
            break;

        best = c;
        std::vector<bool> split(ts.size() - 1, false);
        bool ok = true;
        for (size_t i = 0; i + 1 < ts.size(); ++i) {
            for (int k = 1; k < 4; ++k) {
                const double t = ts[i] + (ts[i + 1] - ts[i]) * k / 4.0;
                const Point target = eval_offset_swept_profile_point(
                    s,
                    prof,
                    turned,
                    distance,
                    t
                );
                if (target.distance(c.point_at(t)) > tol * 0.05) {
                    split[i] = true;
                    ok = false;
                    break;
                }
            }
        }

        if (ok || ts.size() > 513)
            break;

        refine_offset_params(ts, split);
    }

    if (!best.is_valid())
        return Surface();

    if (turned) {
        return Surface::revolution(
            s.origin(),
            s.z(),
            Curve(best),
            0.0,
            2.0 * PI
        );
    }

    return Surface::extrusion(
        Curve(best),
        s.z(),
        0.0,
        1.0
    );
}

/// Parse SURFACE_OF_LINEAR_EXTRUSION or SURFACE_OF_REVOLUTION with UV scales.
std::optional<std::tuple<Surface, double, double>> StepReader::swept_surface(
    int id,
    const Point* hint_pt
) {
    int basis_id = -1;
    double offset = 0.0;
    std::tie(basis_id, offset) = resolve_offset(id);

    const StepEntity* e = nullptr;
    if (basis_id >= 0)
        e = get(basis_id);
    if (e == nullptr)
        return std::nullopt;

    std::optional<std::tuple<Surface, double, double>> res;
    const StepSubEntity* rev = e->find("SURFACE_OF_REVOLUTION");
    const StepSubEntity* ext = e->find("SURFACE_OF_LINEAR_EXTRUSION");

    if (rev != nullptr) {
        const std::vector<int> refs = all_refs(rev->params);
        const StepSubEntity* axis = nullptr;
        if (refs.size() > 1 && get(refs[1]) != nullptr)
            axis = get(refs[1])->find("AXIS1_PLACEMENT");

        std::vector<int> ax_refs;
        if (axis != nullptr)
            ax_refs = all_refs(axis->params);

        std::optional<Curve> profile;
        if (!ax_refs.empty())
            profile = swept_curve_of(basis_curve_of(refs[0]));

        Vector z(0, 0, 1);
        if (ax_refs.size() > 1)
            z = get_direction(ax_refs[1]);

        if (!profile || !profile->is_valid() || !(z.magnitude() > 1e-12))
            return std::nullopt;

        const std::optional<std::pair<Point, Vector>> line3 = line_of(basis_curve_of(refs[0]));
        double vs = 1.0;
        if (profile->period() > 0.0)
            vs = angle_unit();
        else if (line3 && line3->second.magnitude() > 0.0)
            vs = line3->second.magnitude();

        const Surface srf = Surface::revolution(
            get_point(ax_refs[0]),
            z,
            *profile,
            0.0,
            2.0 * PI
        );
        res = std::make_tuple(srf, angle_unit(), vs);
    } else if (ext != nullptr) {
        const std::vector<int> refs = all_refs(ext->params);
        std::optional<Curve> profile;
        const StepEntity* ve = nullptr;
        if (refs.size() > 1) {
            profile = swept_curve_of(basis_curve_of(refs[0]));
            ve = get(refs[1]);
        }

        const StepSubEntity* vec = nullptr;
        if (ve != nullptr)
            vec = ve->find("VECTOR");

        std::vector<double> mag;
        Vector dir(0, 0, 0);
        if (vec != nullptr) {
            mag = nums(vec->params);
            dir = get_direction(first_ref(vec->params));
        }

        if (!profile || !profile->is_valid() || mag.empty() ||
            !(std::abs(mag[0]) > 0.0) || !(dir.magnitude() > 1e-12))
            return std::nullopt;

        const Vector axis = dir.normalized() * mag[0];
        if (profile->kind() == Curve::Kind::Line &&
            profile->x().cross(axis.normalized()).magnitude() <= 1e-12)
            return std::nullopt;

        const std::optional<std::pair<Point, Vector>> line3 = line_of(basis_curve_of(refs[0]));
        double us = 1.0;
        if (profile->period() > 0.0)
            us = angle_unit();
        else if (line3 && line3->second.magnitude() > 0.0)
            us = line3->second.magnitude();

        const Surface srf = Surface::extrusion(
            *profile,
            axis,
            0.0,
            1.0
        );
        res = std::make_tuple(srf, us, std::abs(mag[0]));
    }

    if (res && offset != 0.0) {
        const Surface& base = std::get<0>(*res);
        std::optional<double> p_hint;
        if (hint_pt != nullptr) {
            const std::pair<double, double> uv = base.closest_parameters(*hint_pt);
            if (base.kind() == Surface::Kind::Revolution)
                p_hint = uv.second;
            else
                p_hint = uv.first;
        }

        Surface off = offset_swept(
            base,
            offset,
            std::max(1e-7, uncertainty()),
            p_hint
        );
        if (!off.is_valid())
            return std::nullopt;

        std::get<0>(*res) = std::move(off);
    }

    return res;
}

/// Apply normal offset distance to elementary analytic surface parameters in place.
static bool apply_analytic_offset(
    int kind,
    double offset,
    AnFace& an,
    double& radius,
    double& r2,
    bool* flip_sense
) {
    if (kind == 2) {
        radius += offset;
        if (radius < 0.0) {
            radius = -radius;
            an.a.ax = an.a.ax * -1.0;
            an.a.ay = an.a.ay * -1.0;
            if (flip_sense != nullptr)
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
            if (flip_sense != nullptr)
                *flip_sense = !*flip_sense;
        }
    } else {
        r2 += offset;
        if (r2 < 0.0) {
            r2 = -r2;
            if (flip_sense != nullptr)
                *flip_sense = !*flip_sense;
        }
    }

    const bool bad_radius = (kind == 3 && radius < 0.0) || (kind != 3 && radius <= 0.0);
    if (bad_radius || (kind == 5 && r2 <= 0.0))
        return false;

    return true;
}

/// Parse elementary analytic surface entity id and optional orientation flip.
AnFace StepReader::get_analytic_srf(int id, bool* flip_sense) {
    AnFace an;
    int basis_id = -1;
    double offset = 0.0;
    std::tie(basis_id, offset) = resolve_offset(id);

    const StepEntity* e = nullptr;
    if (basis_id >= 0)
        e = get(basis_id);
    if (e == nullptr)
        return an;

    const std::array<std::string, 4> kinds = {
        "CYLINDRICAL_SURFACE",
        "CONICAL_SURFACE",
        "SPHERICAL_SURFACE",
        "TOROIDAL_SURFACE",
    };

    for (size_t i = 0; i < kinds.size(); i++) {
        const StepSubEntity* sub = e->find(kinds[i]);
        if (sub == nullptr)
            continue;

        const int ax_ref = first_ref(sub->params);
        if (ax_ref < 0)
            return an;

        an.a = get_axis2(ax_ref);
        if (!an.a.ok)
            return an;

        const std::vector<double> rr = nums(sub->params);
        int kind = static_cast<int>(i) + 2;
        double radius = 0.0;
        if (!rr.empty())
            radius = rr[0];

        double r2 = 0.0;
        if (rr.size() > 1) {
            r2 = rr[1];
            if (kind == 3)
                r2 *= angle_unit();
        }

        if (kind == 5 && radius == 0.0 && r2 > 0.0) {
            kind = 4;
            radius = r2;
            r2 = 0.0;
        }

        const bool bad_radius = (kind == 3 && radius < 0.0) || (kind != 3 && radius <= 0.0);
        if (!std::isfinite(radius) || !std::isfinite(r2) || bad_radius || (kind == 5 && r2 <= 0.0))
            return AnFace();

        if (offset != 0.0) {
            const bool offset_ok = apply_analytic_offset(
                kind,
                offset,
                an,
                radius,
                r2,
                flip_sense
            );
            if (!offset_ok)
                return AnFace();
        }

        an.kind = kind;
        an.radius = radius;
        an.r2 = r2;
        return an;
    }

    return an;
}

/// Read 2D circle placement frame inside DEFINITIONAL_REPRESENTATION id.
Axis2 StepReader::pcurve_circle_axis(int id) {
    const StepEntity* entity = get(id);
    const StepSubEntity* placement = nullptr;
    if (entity != nullptr)
        placement = entity->find("AXIS2_PLACEMENT_2D");
    if (placement == nullptr)
        return get_axis2(id);

    const std::vector<int> references = all_refs(placement->params);
    Axis2 axis;
    if (references.empty())
        return axis;

    const StepEntity* origin = get(references[0]);
    const StepSubEntity* point = nullptr;
    if (origin != nullptr)
        point = origin->find("CARTESIAN_POINT");

    std::vector<double> xy;
    if (point != nullptr)
        xy = coords(point->params);
    if (xy.size() != 2 || !std::isfinite(xy[0]) || !std::isfinite(xy[1]))
        return axis;

    axis.origin = Point(xy[0], xy[1], 0);
    if (references.size() > 1) {
        const StepEntity* direction = get(references[1]);
        const StepSubEntity* item = nullptr;
        if (direction != nullptr)
            item = direction->find("DIRECTION");

        std::vector<double> values;
        if (item != nullptr)
            values = coords(item->params);
        if (values.size() != 2 || !std::isfinite(values[0]) || !std::isfinite(values[1]))
            return axis;

        const double norm = std::hypot(values[0], values[1]);
        if (!(norm > 0.0) || !std::isfinite(norm))
            return axis;

        axis.ax = Vector(values[0] / norm, values[1] / norm, 0);
    }

    axis.ay = Vector(-axis.ax[1], axis.ax[0], 0);
    axis.ok = true;
    return axis;
}

/// Extract 2D circular pcurve matching 3D world curve from STEP pcurve_id.
NurbsCurve StepReader::source_circle_pcurve(
    int geometry_id,
    int pcurve_id,
    const NurbsCurve& world
) {
    const StepEntity* source = get(basis_curve_of(geometry_id));
    const StepSubEntity* circle = nullptr;
    if (source != nullptr)
        circle = source->find("CIRCLE");

    const StepEntity* image = get(pcurve_id);
    const StepSubEntity* pcircle = nullptr;
    if (image != nullptr)
        pcircle = image->find("CIRCLE");
    if (circle == nullptr || pcircle == nullptr || !world.is_valid() || world.dimension() != 3)
        return NurbsCurve();

    const Axis2 from = get_axis2(first_ref(circle->params));
    const Axis2 to = pcurve_circle_axis(first_ref(pcircle->params));
    const std::vector<double> radii = nums(circle->params);
    const std::vector<double> pradii = nums(pcircle->params);
    if (!from.ok || !to.ok || radii.empty() || pradii.empty() || !(radii[0] > 0.0) ||
        !(pradii[0] > 0.0) || !std::isfinite(radii[0]) || !std::isfinite(pradii[0]) ||
        to.origin[2] != 0.0 || to.ax[2] != 0.0 || to.ay[2] != 0.0)
        return NurbsCurve();

    const double ratio = pradii[0] / radii[0];
    if (!std::isfinite(ratio))
        return NurbsCurve();

    NurbsCurve result(
        3,
        world.is_rational(),
        world.order(),
        world.cv_count()
    );
    result.m_nurbsknot = world.m_nurbsknot;

    for (int i = 0; i < world.cv_count(); ++i) {
        const double weight = world.weight(i);
        if (!(weight > 0.0) || !std::isfinite(weight))
            return NurbsCurve();

        const Vector radial = world.get_cv(i) - from.origin;
        const Point uv =
            to.origin +
            to.ax * (ratio * radial.dot(from.ax)) +
            to.ay * (ratio * radial.dot(from.ay));
        if (!std::isfinite(uv[0]) || !std::isfinite(uv[1]))
            return NurbsCurve();

        const bool set_ok = result.set_cv_4d(
            i,
            uv[0] * weight,
            uv[1] * weight,
            0.0,
            weight
        );
        if (!set_ok)
            return NurbsCurve();
    }

    if (!result.is_valid())
        return NurbsCurve();

    return result;
}

/// Read 2D line origin and scaled direction from STEP LINE entity id.
std::optional<std::pair<Point, Vector>> StepReader::line_of(int id) {
    const StepEntity* e = get(id);
    const StepSubEntity* line = nullptr;
    if (e != nullptr)
        line = e->find("LINE");

    std::vector<int> refs;
    if (line != nullptr)
        refs = all_refs(line->params);

    const StepEntity* v = nullptr;
    if (refs.size() > 1)
        v = get(refs[1]);

    const StepSubEntity* vector = nullptr;
    if (v != nullptr)
        vector = v->find("VECTOR");

    std::vector<double> magnitude;
    if (vector != nullptr)
        magnitude = nums(vector->params);
    if (vector == nullptr || magnitude.empty())
        return std::nullopt;

    const StepEntity* d = get(first_ref(vector->params));
    std::vector<double> coords_vec;
    if (d != nullptr && d->find("DIRECTION") != nullptr)
        coords_vec = coords(d->find("DIRECTION")->params);
    if (coords_vec.size() < 2)
        return std::nullopt;

    double z = 0.0;
    if (coords_vec.size() > 2)
        z = coords_vec[2];

    const Vector dir(coords_vec[0], coords_vec[1], z);
    if (!(dir.magnitude() > 0.0))
        return std::nullopt;

    return std::make_pair(get_point(refs[0]), dir.normalized() * magnitude[0]);
}

/// Unwrap periodic basis-curve endpoint parameters (a, b) for a 2D LINE pcurve.
static void unwrap_periodic_line_pcurve_params(
    double& a,
    double& b,
    double origin,
    double period,
    double tm_raw,
    bool fwd_tan,
    bool closed_world,
    bool snap_end
) {
    if (!(period > 0.0))
        return;

    if (snap_end && std::abs(a - (origin + period)) <= 1e-7)
        a = origin;

    if (closed_world) {
        if (fwd_tan)
            b = a + period;
        else
            b = a - period;
        return;
    }

    const double tm = Curve::wrapped(tm_raw, a, period);
    const double fwd = Curve::wrapped(b, a, period);
    if (a < tm && tm < fwd)
        b = fwd;
    else
        b = fwd - period;
}

/// Extract 2D linear pcurve matching 3D world curve from STEP pcurve_id.
NurbsCurve StepReader::source_line_pcurve(
    int geometry_id,
    int pcurve_id,
    const NurbsCurve& world
) {
    const int basis = basis_curve_of(geometry_id);
    const std::optional<std::pair<Point, Vector>> image = line_of(pcurve_id);
    if (!image || !world.is_valid())
        return NurbsCurve();

    double t0 = NAN;
    double t1 = NAN;
    const bool closed_world =
        world.point_at_start().distance(world.point_at_end()) <= 1e-7 &&
        world.is_closed();
    const Vector wtan = world.tangent_at(world.domain_start());
    const std::optional<std::pair<Point, Vector>> line3 = line_of(basis);

    if (line3 && line3->second.dot(line3->second) > 0.0) {
        const double denom = line3->second.dot(line3->second);
        t0 = (world.point_at_start() - line3->first).dot(line3->second) / denom;
        t1 = (world.point_at_end() - line3->first).dot(line3->second) / denom;
    } else {
        const NurbsCurve nc = get_nurbs_curve(basis);
        if (nc.is_valid()) {
            t0 = nc.closest_parameter(world.point_at_start());
            t1 = nc.closest_parameter(world.point_at_end());
            if (nc.is_closed()) {
                const double period = nc.domain_end() - nc.domain_start();
                const double tm_raw = nc.closest_parameter(world.point_at(world.domain_middle()));
                const bool snap = closed_world || tm_raw - nc.domain_start() < 0.5 * period;
                const bool fwd_tan = nc.tangent_at(t0).dot(wtan) >= 0.0;
                unwrap_periodic_line_pcurve_params(
                    t0,
                    t1,
                    nc.domain_start(),
                    period,
                    tm_raw,
                    fwd_tan,
                    closed_world,
                    snap
                );
            }
        } else {
            const std::optional<Curve> c = curve_of(basis);
            if (c) {
                t0 = c->closest_parameter(world.point_at_start());
                t1 = c->closest_parameter(world.point_at_end());
                if (c->period() > 0.0) {
                    const Point mid_pt = world.point_at(world.domain_middle());
                    const double tm_raw = c->closest_parameter(mid_pt);
                    double t_eval = t0;
                    if (std::abs(t0 - c->period()) <= 1e-7)
                        t_eval = 0.0;
                    const bool fwd_tan = c->tangent_at(t_eval).dot(wtan) >= 0.0;
                    unwrap_periodic_line_pcurve_params(
                        t0,
                        t1,
                        0.0,
                        c->period(),
                        tm_raw,
                        fwd_tan,
                        closed_world,
                        true
                    );
                    if (angle_unit() > 0.0) {
                        t0 /= angle_unit();
                        t1 /= angle_unit();
                    }
                }
            }
        }
    }

    if (!std::isfinite(t0) || !std::isfinite(t1) || t0 == t1)
        return NurbsCurve();

    const Point p0 = image->first + image->second * t0;
    const Point p1 = image->first + image->second * t1;
    return NurbsCurve::create(false, 1, {p0, p1});
}

/// Build trimmed 2D NURBS pcurve from TRIMMED_CURVE entity id.
NurbsCurve StepReader::trimmed_pcurve(int id) {
    const StepEntity* e = get(id);
    const StepSubEntity* trim = nullptr;
    if (e != nullptr)
        trim = e->find("TRIMMED_CURVE");
    if (trim == nullptr || trim->params.size() < 4)
        return NurbsCurve();

    double t[2] = {NAN, NAN};
    for (int k = 0; k < 2; ++k) {
        for (const StepParam& item : trim->params[2 + k].list) {
            if (item.str == "PARAMETER_VALUE" && !item.list.empty())
                t[k] = item.list[0].num;
        }
    }

    const int basis = first_ref(trim->params);
    NurbsCurve c = get_nurbs_curve(basis);
    const std::optional<std::pair<Point, Vector>> line = line_of(basis);
    if (line) {
        const Point p0 = line->first + line->second * t[0];
        const Point p1 = line->first + line->second * t[1];
        c = NurbsCurve::create(false, 1, {p0, p1});
    } else {
        if (!c.is_valid() || !std::isfinite(t[0] + t[1]))
            return NurbsCurve();
        if (!c.trim(std::min(t[0], t[1]), std::max(t[0], t[1])))
            return NurbsCurve();
        if (t[0] > t[1] && !c.reverse())
            return NurbsCurve();
    }

    return c;
}

/// Collect all 2D pcurves associated with geometry_id on surface_id.
std::vector<NurbsCurve> StepReader::original_pcurves(
    int geometry_id,
    int surface_id,
    const NurbsCurve& world
) {
    const StepSubEntity* source = surface_curve(geometry_id);
    std::vector<NurbsCurve> curves;
    if (source == nullptr)
        return curves;

    for (int associated : list_refs(source->params)) {
        const StepEntity* item = get(associated);
        const StepSubEntity* pc = nullptr;
        if (item != nullptr)
            pc = item->find("PCURVE");

        std::vector<int> references;
        if (pc != nullptr)
            references = all_refs(pc->params);
        if (references.size() < 2 || references[0] != surface_id)
            continue;

        const StepEntity* representation = get(references[1]);
        const StepSubEntity* definition = nullptr;
        if (representation != nullptr)
            definition = representation->find("DEFINITIONAL_REPRESENTATION");
        if (definition != nullptr && definition->params.empty())
            definition = representation->find("REPRESENTATION");

        std::vector<int> items;
        if (definition != nullptr)
            items = list_refs(definition->params);
        if (items.empty())
            continue;

        NurbsCurve curve = get_nurbs_curve(items.front());
        if (!curve.is_valid())
            curve = trimmed_pcurve(items.front());
        if (!curve.is_valid())
            curve = source_circle_pcurve(geometry_id, items.front(), world);
        if (!curve.is_valid())
            curve = source_line_pcurve(geometry_id, items.front(), world);
        if (curve.is_valid())
            curves.push_back(std::move(curve));
    }

    return curves;
}


// ═══════════════════════════════════════════════════════════════════════════
// BRepBuilder vertices, 3D edge curves, and analytic faces
// ═══════════════════════════════════════════════════════════════════════════

/// Return true when degenerate B-spline vertex tolerances require a second pass.
bool BRepBuilder::reread() const {
    for (const std::pair<int, double>& item : lacking) {
        if (reach.at(item.first) > item.second)
            return true;
    }

    return false;
}

/// Get or create BRep vertex for STEP VERTEX_POINT id vp_id.
int BRepBuilder::get_vertex(int vp_id) {
    const std::unordered_map<int, int>::const_iterator it = vmap.find(vp_id);
    if (it != vmap.end())
        return it->second;

    const std::optional<Point> p = r.get_vertex_point(vp_id);
    if (!p)
        throw std::runtime_error("vertex #" + std::to_string(vp_id) + " is not a VERTEX_POINT");

    const int vid = brep.add_vertex(*p);
    vmap[vp_id] = vid;
    return vid;
}

/// Extract 3D trim point from a TRIMMED_CURVE trim selector parameter.
std::optional<Point> BRepBuilder::cartesian_trim(const StepParam& selector) {
    for (int id : all_refs(selector.list)) {
        const StepEntity* point = r.get(id);
        if (point != nullptr && point->has("CARTESIAN_POINT"))
            return r.get_point(id);
    }

    return std::nullopt;
}

/// Return exact quarter-circle span count when endpoints match a quarter multiple.
int BRepBuilder::trimmed_circle_quarter_count(
    const Axis2& axis,
    double radius,
    const Point& start,
    const Point& end
) const {
    const double first = angle_of(axis, start);
    double last = angle_of(axis, end);
    if (last == first)
        return 0;
    if (last < first)
        last += 2.0 * PI;

    const double span = last - first;
    const int quarters = static_cast<int>(std::floor(span / PI_2 + 0.5));
    if (quarters < 1 || quarters > 4 || !(span / quarters < PI))
        return 0;

    const double endpoint_gap = 2.0 * radius * std::abs(std::sin((span - quarters * PI_2) * 0.5));
    if (!std::isfinite(endpoint_gap) || !(endpoint_gap <= tolerance))
        return 0;

    return quarters;
}

/// Build trimmed circular or elliptical NURBS arc from TRIMMED_CURVE sub-entity.
NurbsCurve BRepBuilder::trimmed_circle(
    const StepSubEntity& trim,
    const Point& start,
    const Point& end,
    bool edge_sense
) {
    if (trim.params.size() < 6 || trim.params[4].tag != StepTag::Enum ||
        (trim.params[4].str != "T" && trim.params[4].str != "F") ||
        trim.params[5].tag != StepTag::Enum || trim.params[5].str != "CARTESIAN")
        return NurbsCurve();

    const int basis_id = first_ref(trim.params);
    const StepEntity* basis = r.get(basis_id);
    const StepSubEntity* circle = nullptr;
    if (basis != nullptr)
        circle = basis->find("CIRCLE");

    const std::optional<Point> first = cartesian_trim(trim.params[2]);
    const std::optional<Point> last = cartesian_trim(trim.params[3]);
    if (circle == nullptr || !first || !last || first->distance(*last) == 0.0)
        return NurbsCurve();

    Point expected_start = *last;
    Point expected_end = *first;
    if (edge_sense) {
        expected_start = *first;
        expected_end = *last;
    }

    if (!(start.distance(expected_start) <= tolerance) ||
        !(end.distance(expected_end) <= tolerance))
        return NurbsCurve();

    const int axis_id = first_ref(circle->params);
    const std::vector<double> radii = nums(circle->params);
    const Axis2 axis = r.get_axis2(axis_id);
    if (!axis.ok || radii.empty() || !std::isfinite(radii[0]) || !(radii[0] > 0.0))
        return NurbsCurve();

    const std::array<Point, 2> endpoints = {start, end};
    for (const Point& endpoint : endpoints) {
        const double angle = angle_of(axis, endpoint);
        const Vector radial = axis.ax * std::cos(angle) + axis.ay * std::sin(angle);
        const Point on_circle = axis.origin + radial * radii[0];
        if (!(on_circle.distance(endpoint) <= tolerance))
            return NurbsCurve();
    }

    const bool forward = (trim.params[4].str == "T") == edge_sense;
    Point arc_start = end;
    Point arc_end = start;
    if (forward) {
        arc_start = start;
        arc_end = end;
    }

    const int quarters = trimmed_circle_quarter_count(
        axis,
        radii[0],
        arc_start,
        arc_end
    );
    NurbsCurve result = circle_nurbs(
        axis,
        radii[0],
        arc_start,
        arc_end,
        quarters,
        true
    );
    if (!forward && !result.reverse())
        return NurbsCurve();

    return result;
}

/// Trim NURBS curve c to segment between endpoints vs and ve.
NurbsCurve BRepBuilder::trimmed_to(
    NurbsCurve c,
    const Point& vs,
    const Point& ve
) const {
    const double tol = std::max(tolerance, r.uncertainty());
    const double t0 = c.closest_parameter(vs);
    const double t1 = c.closest_parameter(ve);
    const double span = c.domain_end() - c.domain_start();
    double extent = 0.0;
    for (int k = 1; k <= 8; ++k) {
        const Point sample = c.point_at(c.domain_start() + span * k / 8.0);
        extent = std::max(extent, sample.distance(c.point_at_start()));
    }

    double loop_tol = tol;
    if (extent > 0.0)
        loop_tol = std::max(tol, 1e-2 * extent);

    if (vs.distance(ve) <= tol && c.point_at_start().distance(c.point_at_end()) <= loop_tol) {
        const double end_dist = std::min(
            c.point_at_start().distance(vs),
            c.point_at_end().distance(vs)
        );
        if (t0 > c.domain_start() + 1e-9 * span && t0 < c.domain_end() - 1e-9 * span &&
            c.point_at(t0).distance(vs) + tol < end_dist) {
            NurbsCurve head = c;
            NurbsCurve tail = c;
            if (head.trim(t0, c.domain_end()) && tail.trim(c.domain_start(), t0)) {
                const NurbsCurve reamed = joined(head, tail);
                if (reamed.is_valid())
                    return reamed;
            }
        }

        return c;
    }

    if (std::abs(t0 - c.domain_start()) <= 1e-9 * span &&
        std::abs(t1 - c.domain_end()) <= 1e-9 * span)
        return c;

    double first = t0;
    if (!(t0 < t1) && c.point_at_start().distance(vs) <= tol)
        first = c.domain_start();

    double last = t1;
    if (!(first < t1) && c.point_at_end().distance(ve) <= tol)
        last = c.domain_end();

    NurbsCurve head = c;
    NurbsCurve tail = c;
    if (!(first < last) && c.point_at_start().distance(c.point_at_end()) <= loop_tol &&
        head.trim(t0, c.domain_end()) && tail.trim(c.domain_start(), t1)) {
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
        const double rev_err = c.point_at_end().distance(vs) + c.point_at_start().distance(ve);
        const double fwd_err = c.point_at_start().distance(vs) + c.point_at_end().distance(ve);
        if (rev_err < fwd_err && !c.reverse())
            return NurbsCurve();

        return c;
    }

    if (!(first < last) || !c.trim(first, last))
        throw std::runtime_error("edge vertices do not bound a part of its B-spline curve");

    return c;
}

/// Build oriented 3D NURBS curve for STEP edge geometry between vs and ve.
NurbsCurve BRepBuilder::edge_curve(
    int curve_id,
    const Point& vs,
    const Point& ve,
    bool edge_sense,
    int depth
) {
    const StepEntity* e = r.get(curve_id);
    if (e == nullptr || depth > MAX_DEPTH)
        throw std::runtime_error("edge curve #" + std::to_string(curve_id) + " is missing");

    const StepSubEntity* trim = e->find("TRIMMED_CURVE");
    if (trim != nullptr) {
        const NurbsCurve arc = trimmed_circle(
            *trim,
            vs,
            ve,
            edge_sense
        );
        if (arc.is_valid())
            return arc;

        return edge_curve(
            r.basis_curve_of(first_ref(trim->params)),
            vs,
            ve,
            edge_sense,
            depth + 1
        );
    }

    if (e->has("LINE")) {
        const std::optional<Curve> line = r.curve_of(curve_id);
        const double precision = std::max(tolerance, r.uncertainty());
        Point a = vs;
        Point b = ve;
        if (line) {
            a = line->closest_point(vs);
            b = line->closest_point(ve);
        }

        const double off_a = a.distance(vs);
        const double off_b = b.distance(ve);
        if (std::max(off_a, off_b) > precision && std::abs(off_a - off_b) < precision &&
            std::abs(a.distance(b) - vs.distance(ve)) < tolerance) {
            b = vs + (b - a);
            a = vs;
        }

        Point p0 = vs;
        if (a.distance(vs) > tolerance)
            p0 = a;

        Point p1 = ve;
        if (b.distance(ve) > tolerance)
            p1 = b;

        return NurbsCurve::create(false, 1, {p0, p1});
    }

    const StepSubEntity* polyline = e->find("POLYLINE");
    if (polyline != nullptr) {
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

    const std::array<std::string, 4> conic_types = {
        "CIRCLE",
        "ELLIPSE",
        "PARABOLA",
        "HYPERBOLA",
    };
    for (const std::string& type : conic_types) {
        const StepSubEntity* conic = e->find(type);
        if (conic == nullptr)
            continue;

        const Axis2 a = r.get_axis2(first_ref(conic->params));
        const std::vector<double> rr = nums(conic->params);
        const bool two = e->has("ELLIPSE") || e->has("HYPERBOLA");
        if (!a.ok || rr.empty() || !(rr[0] > 0.0) ||
            (two && (rr.size() < 2 || !(rr[1] > 0.0))))
            throw std::runtime_error(type + " #" + std::to_string(curve_id) + " is invalid");

        if (e->has("PARABOLA")) {
            return parabola_nurbs(
                a,
                rr[0],
                vs,
                ve
            );
        }

        if (e->has("HYPERBOLA")) {
            return hyperbola_nurbs(
                a,
                rr[0],
                rr[1],
                vs,
                ve
            );
        }

        double r2 = 0.0;
        if (e->has("ELLIPSE"))
            r2 = rr[1];

        Point arc_start = ve;
        Point arc_end = vs;
        if (edge_sense) {
            arc_start = vs;
            arc_end = ve;
        }

        NurbsCurve arc = circle_nurbs(
            a,
            rr[0],
            arc_start,
            arc_end,
            0,
            false,
            r2
        );
        if (!edge_sense && !arc.reverse())
            return NurbsCurve();

        return arc;
    }

    std::string part_type;
    if (!e->parts.empty())
        part_type = e->parts[0].type;

    throw std::runtime_error(
        "curve #" + std::to_string(curve_id) + " " + part_type + " is not supported"
    );
}

/// Get or create BRep edge for STEP EDGE_CURVE id ec_id.
int BRepBuilder::get_edge(int ec_id) {
    const std::unordered_map<int, int>::const_iterator it = emap.find(ec_id);
    if (it != emap.end())
        return it->second;

    const std::vector<int> refs = edge_refs(r, ec_id);
    if (refs.size() < 3)
        throw std::runtime_error("edge #" + std::to_string(ec_id) + " is not an EDGE_CURVE");

    const int sv = get_vertex(refs[0]);
    const int ev = get_vertex(refs[1]);
    const bool edge_sense = last_flag(r.get(ec_id)->find("EDGE_CURVE")->params, true);
    const NurbsCurve crv3d = edge_curve(
        r.basis_curve_of(refs[2]),
        brep.m_vertices[sv].point,
        brep.m_vertices[ev].point,
        edge_sense
    );
    if (!crv3d.is_valid())
        throw std::runtime_error("edge #" + std::to_string(ec_id) + " has no valid curve");

    reach[sv] = std::max(reach[sv], crv3d.point_at_start().distance(brep.m_vertices[sv].point));
    reach[ev] = std::max(reach[ev], crv3d.point_at_end().distance(brep.m_vertices[ev].point));
    const int ei = brep.add_edge(brep.add_curve_3d(crv3d), sv, ev);
    emap[ec_id] = ei;
    return ei;
}

/// Predicate testing whether a LoopEdge leaves a polar singularity of analytic face an.
struct LeavesPolePred {
    const BRepBuilder* builder = nullptr; // Owning BRepBuilder instance.
    const AnFace* an = nullptr; // Analytic surface descriptor.
    double precision = 0.0; // Active face working tolerance.

    /// Return true when loop edge le departs from a pole or apex of *an.
    bool operator()(const LoopEdge& le) const {
        return builder->leaves_pole(*an, le, precision);
    }
};

/// Functor computing rational quarter-arc chart UV preimages on analytic surface *an.
struct AnalyticPreimage {
    const AnFace* an = nullptr; // Analytic surface descriptor.
    const Window* w = nullptr; // Active chart window.

    /// Return rational chart UV preimage of 3D point p seeded from guess.
    Point operator()(const Point& p, const Point& guess) const {
        return analytic_uv(
            *an,
            *w,
            p,
            guess
        );
    }
};

/// Build unwrapped UV loops and working precision for an elementary analytic face.
std::vector<Loop> BRepBuilder::analytic_loops(
    const std::vector<int>& bound_refs,
    bool same_sense,
    const AnFace& an,
    double& precision
) {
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
                le.uv = use_st(
                    an,
                    lp,
                    le.edge_idx,
                    le.reversed
                );
                lp.edges.push_back(le);
            }
        }

        loops.push_back(lp);
    }

    bool none_outer = true;
    for (const Loop& lp : loops) {
        if (lp.is_outer)
            none_outer = false;
    }

    precision = face_precision(loops);
    const std::function<bool(const LoopEdge&)> leaves_fn = LeavesPolePred{this, &an, precision};
    for (Loop& lp : loops) {
        align_at_poles(
            lp,
            an,
            lp.is_outer || bound_refs.size() == 1,
            none_outer,
            leaves_fn
        );
    }

    join_seamless(loops, an, bound_refs);
    add_natural_bound(loops, an, bound_refs);
    pick_outer_loop(loops);

    double tau_v = 0.0;
    if (an.kind == 5)
        tau_v = 2.0 * PI;
    split_seams(loops, 2.0 * PI, tau_v);
    center_inner_loops(loops, 2.0 * PI);
    return loops;
}

/// Build certified 2D pcurves on rational NURBS chart srf for analytic loop lp.
std::vector<PendingEdge> BRepBuilder::analytic_pending(
    const Loop& lp,
    const AnFace& an,
    const Window& w,
    const NurbsSurface& srf,
    double precision
) {
    const std::function<bool(const LoopEdge&)> leaves_fn = LeavesPolePred{this, &an, precision};
    const std::vector<std::vector<Point>> chains = analytic_chains(
        lp,
        an,
        w,
        leaves_fn
    );
    const std::function<Point(const Point&, const Point&)> pre = AnalyticPreimage{&an, &w};

    std::vector<PendingEdge> pl;
    for (size_t k = 0; k < lp.edges.size(); k++) {
        std::vector<Point> seeds = chains[k];
        if (lp.edges[k].reversed)
            std::reverse(seeds.begin(), seeds.end());

        const NurbsCurve pc = use_pcurve(
            lp.edges[k].edge_idx,
            lp.edges[k].reversed,
            srf,
            pre,
            seeds
        );
        pl.push_back({lp.edges[k].edge_idx, lp.edges[k].reversed, pc});
    }

    std::vector<PendingEdge> out;
    for (size_t k = 0; k < pl.size(); k++) {
        out.push_back(pl[k]);

        const PendingEdge& next = pl[(k + 1) % pl.size()];
        const Point a2 = pl[k].c2d.point_at_end();
        const Point b2 = next.c2d.point_at_start();
        const BRepEdge& be = brep.m_edges[pl[k].edge];
        int vertex = be.end_vertex;
        if (pl[k].reversed)
            vertex = be.start_vertex;

        const Point pa = chart_eval(an, w, a2);
        const Point pb = chart_eval(an, w, b2);
        const Point mid_uv(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]), 0.0);
        const Point pm = chart_eval(an, w, mid_uv);
        const double held = vertex_tolerance(vertex);
        double v_reach = precision;
        if (precision < held)
            v_reach = 2.0 * held;

        const double uv_gap = std::abs(a2[0] - b2[0]) + std::abs(a2[1] - b2[1]);
        const double uv_tol = 1e-12 * (1.0 + std::abs(a2[0]) + std::abs(a2[1]));
        const double span_3d = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
        if (uv_gap <= uv_tol || span_3d > v_reach ||
            !an_pole_near(an, brep.m_vertices[vertex].point, v_reach))
            continue;

        double off = 0.0;
        for (int s = 0; s <= 22; ++s) {
            const Point q(
                a2[0] + (b2[0] - a2[0]) * s / 22,
                a2[1] + (b2[1] - a2[1]) * s / 22,
                0.0
            );
            off = std::max(off, chart_eval(an, w, q).distance(brep.m_vertices[vertex].point));
        }

        double edge_tol = 0.0;
        if (off > held)
            edge_tol = off;

        const int degen_edge = brep.add_edge(
            -1,
            vertex,
            vertex,
            edge_tol
        );
        out.push_back({degen_edge, false, polyline_nurbs({a2, b2}, 2)});
    }

    return out;
}

/// Assemble and append a face backed by elementary analytic surface an.
void BRepBuilder::add_face_analytic(
    const std::vector<int>& bound_refs,
    bool same_sense,
    const AnFace& an
) {
    double precision = 0.0;
    std::vector<Loop> loops = analytic_loops(
        bound_refs,
        same_sense,
        an,
        precision
    );
    const std::optional<Window> w = analytic_window(loops, an);
    if (!w)
        throw std::runtime_error("analytic face has no chart window");

    const NurbsSurface srf = build_analytic_nurbs(
        an,
        w->su0,
        w->nsu,
        w->t0,
        w->t1,
        w->sv0,
        w->nsv
    );
    if (!srf.is_valid())
        throw std::runtime_error("analytic surface is invalid");

    const int srf_idx = brep.add_surface(srf);
    forms[srf_idx] = form_of(
        an,
        w->su0,
        w->nsu,
        w->t0,
        w->t1,
        w->sv0,
        w->nsv
    );
    outer_first(loops);

    std::vector<std::vector<PendingEdge>> pending;
    for (const Loop& lp : loops) {
        pending.push_back(analytic_pending(
            lp,
            an,
            *w,
            srf,
            precision
        ));
        for (const PendingEdge& use : pending.back())
            hold(use, srf);
    }

    finish_face(srf_idx, !same_sense, pending);
}

/// Lookup 3D point of STEP VERTEX_POINT entity vp_id.
Point BRepBuilder::step_point_of(int vp_id) {
    return r.get_vertex_point(vp_id).value_or(Point(1e300, 1e300, 1e300));
}

/// Match point q to a vertex among vl_vertex_ids within tol, or create new vertex.
int BRepBuilder::topo_vertex_at(
    const std::vector<int>& vl_vertex_ids,
    const Point& q,
    double tol
) {
    for (int vid : vl_vertex_ids) {
        if (step_point_of(vid).distance(q) <= tol)
            return get_vertex(vid);
    }

    return brep.add_vertex(q);
}

/// Build full-domain NURBS surface for a face bounded solely by VERTEX_LOOPs.
NurbsSurface BRepBuilder::vertex_loop_surface(int surface_ref) {
    const AnFace an = r.get_analytic_srf(surface_ref);
    if (an.kind == 4) {
        return build_analytic_nurbs(
            an,
            0,
            4,
            0,
            0,
            -1,
            2
        );
    }

    if (an.kind == 5) {
        return build_analytic_nurbs(
            an,
            0,
            4,
            0,
            0,
            0,
            4
        );
    }

    if (an.kind == 0) {
        const NurbsSurface ns = r.get_nurbs_surface(surface_ref);
        if (ns.is_valid())
            return ns;

        const std::optional<std::tuple<Surface, double, double>> sw = r.swept_surface(surface_ref);
        if (sw)
            return std::get<0>(*sw).nurbs();
    }

    return NurbsSurface();
}

/// Build closed seam-and-pole wire for a doubly closed or polar VERTEX_LOOP face.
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
    const NurbsCurve c_lo = uv_line(
        u0,
        v0,
        u1,
        v0
    );
    const NurbsCurve c_fwd = uv_line(
        u1,
        v0,
        u1,
        v1
    );
    const NurbsCurve c_hi = uv_line(
        u1,
        v1,
        u0,
        v1
    );
    const NurbsCurve c_rev = uv_line(
        u0,
        v1,
        u0,
        v0
    );

    return {
        {ei_lo, false, c_lo},
        {ei_seam, false, c_fwd},
        {ei_hi, false, c_hi},
        {ei_seam, true, c_rev},
    };
}

/// Build boundary wire along natural UV borders of a closed VERTEX_LOOP surface.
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
    const NurbsCurve l0 = uv_line(
        u0,
        v0,
        u1,
        v0
    );
    const NurbsCurve l1 = uv_line(
        u1,
        v0,
        u1,
        v1
    );
    const NurbsCurve l2 = uv_line(
        u1,
        v1,
        u0,
        v1
    );
    const NurbsCurve l3 = uv_line(
        u0,
        v1,
        u0,
        v0
    );

    return {
        {ei_v, false, l0},
        {ei_u, false, l1},
        {ei_v, true, l2},
        {ei_u, true, l3},
    };
}

/// Assemble a face whose bounds are exclusively VERTEX_LOOP entities.
bool BRepBuilder::add_face_vertex_loop(
    const std::vector<int>& vl_vertex_ids,
    int surface_ref,
    bool same_sense
) {
    const NurbsSurface srf = vertex_loop_surface(surface_ref);
    if (!srf.is_valid())
        return false;

    const std::vector<Point> grid = surface_grid(srf, NS);
    const double tol = grid_scale(grid) * 1e-7;
    if (!(tol > 0.0))
        return false;

    const bool closed_u = grid_closed(
        grid,
        NS,
        tol,
        true
    );
    const bool closed_v = grid_closed(
        grid,
        NS,
        tol,
        false
    );
    const bool degen_v0 = grid_degenerate(
        grid,
        NS,
        tol,
        0
    );
    const bool degen_v1 = grid_degenerate(
        grid,
        NS,
        tol,
        NS - 1
    );
    if (!closed_u || !((degen_v0 && degen_v1) || closed_v))
        return false;

    const int si = brep.add_surface(srf);
    bool flip = false;
    const AnFace whole = r.get_analytic_srf(surface_ref, &flip);
    if (whole.kind == 4 || whole.kind == 5) {
        int sv0 = 0;
        int nsv = 4;
        if (whole.kind == 4) {
            sv0 = -1;
            nsv = 2;
        }
        forms[si] = form_of(
            whole,
            0,
            4,
            0.0,
            0.0,
            sv0,
            nsv
        );
    }

    std::vector<PendingEdge> wire;
    if (degen_v0 && degen_v1) {
        wire = pole_wire(
            srf,
            grid,
            vl_vertex_ids,
            tol
        );
    } else {
        wire = seam_wire(
            srf,
            grid,
            vl_vertex_ids,
            tol
        );
    }

    if (wire.empty())
        return false;

    const bool face_sense = same_sense ^ (whole.kind >= 2 && flip);
    finish_face(si, !face_sense, {wire});
    return true;
}

/// Collect VERTEX_POINT ids from all VERTEX_LOOP bounds in bound_refs.
std::vector<int> BRepBuilder::vertex_loop_ids(const std::vector<int>& bound_refs) const {
    std::vector<int> ids;
    for (int bid : bound_refs) {
        const StepEntity* bent = r.get(bid);
        const StepSubEntity* bsub = nullptr;
        if (bent != nullptr) {
            bsub = bent->find("FACE_OUTER_BOUND");
            if (bsub == nullptr)
                bsub = bent->find("FACE_BOUND");
        }

        const StepEntity* lent = nullptr;
        if (bsub != nullptr)
            lent = r.get(first_ref(bsub->params));
        if (lent == nullptr)
            continue;

        if (lent->has("EDGE_LOOP"))
            return {};

        const StepSubEntity* vl = lent->find("VERTEX_LOOP");
        int ref = -1;
        if (vl != nullptr)
            ref = first_ref(vl->params);
        if (ref >= 0)
            ids.push_back(ref);
    }

    return ids;
}

// ═══════════════════════════════════════════════════════════════════════════
// BRepBuilder pcurve certification, swept faces, and projected faces
// ═══════════════════════════════════════════════════════════════════════════

/// Estimate 3D control deviation of 2D pcurve pc lifted onto SupportView support.
static double pcurve_support_deviation(
    const NurbsCurve& world,
    const NurbsCurve& pc,
    const SupportView& support
) {
    return control_deviation(world, pc, SupportLift(support));
}

/// Return true when list already contains a NURBS curve with identical JSON serialization.
static bool contains_curve_json(
    const std::vector<NurbsCurve>& list,
    const NurbsCurve& candidate
) {
    const nlohmann::ordered_json dump = candidate.jsondump();
    for (const NurbsCurve& item : list) {
        if (item.jsondump() == dump)
            return true;
    }

    return false;
}

/// Return true when 2D pcurve pc lies along constant coordinate bound on axis d.
static bool pcurve_along_bound(
    const NurbsCurve& pc,
    int d,
    double bound,
    double period
) {
    const std::array<double, 3> fracs = {0.0, 0.5, 1.0};
    const double t0 = pc.domain_start();
    const double span = pc.domain_end() - t0;
    for (double f : fracs) {
        if (std::abs(pc.point_at(t0 + f * span)[d] - bound) > 1e-9 * period)
            return false;
    }

    return true;
}

/// Shift duplicate boundary seam pcurve alias in pick[1] across periodic NURBS domain.
static void shift_second_nurbs_seam_alias(
    std::vector<NurbsCurve>& pick,
    const NurbsSurface& support,
    const std::pair<double, double>& periods
) {
    for (int d = 0; d < 2 && pick.size() == 2; ++d) {
        double period = periods.second;
        if (d == 0)
            period = periods.first;
        if (!(period > 0.0))
            continue;

        const std::pair<double, double> domain = support.domain(d);
        const bool low =
            pcurve_along_bound(pick[0], d, domain.first, period) &&
            pcurve_along_bound(pick[1], d, domain.first, period);
        const bool high =
            pcurve_along_bound(pick[0], d, domain.second, period) &&
            pcurve_along_bound(pick[1], d, domain.second, period);
        if (!low && !high)
            continue;

        for (int i = 0; i < pick[1].cv_count(); ++i) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            std::tie(x, y, z, w) = pick[1].get_cv_4d(i);

            double shift = -period * w;
            if (low)
                shift = period * w;

            double nx = x;
            double ny = y;
            if (d == 0)
                nx += shift;
            else
                ny += shift;

            if (!pick[1].set_cv_4d(i, nx, ny, z, w))
                return;
        }
    }
}

/// Normalize one source pcurve candidate pc onto periodic NURBS surface support.
static bool normalize_source_nurbs_pcurve(
    NurbsCurve& pc,
    const NurbsCurve& world,
    const NurbsSurface& support,
    const std::pair<double, double>& periods,
    double tolerance,
    bool whole_loop,
    int edge,
    const BRepBuilder& builder,
    bool& is_accepted
) {
    const SupportView sv(support);
    const Point middle = pc.point_at(pc.domain_middle());
    double shift[2] = {0.0, 0.0};
    for (int d = 0; d < 2; ++d) {
        double period = periods.second;
        if (d == 0)
            period = periods.first;
        const std::pair<double, double> domain = support.domain(d);
        if (period > 0.0 &&
            (middle[d] < domain.first - 1e-9 * period ||
             middle[d] > domain.second + 1e-9 * period))
            shift[d] = -period * std::floor((middle[d] - domain.first) / period);
    }

    if (shift[0] != 0.0 || shift[1] != 0.0) {
        for (int i = 0; i < pc.cv_count(); ++i) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            std::tie(x, y, z, w) = pc.get_cv_4d(i);
            const bool set_ok = pc.set_cv_4d(
                i,
                x + shift[0] * w,
                y + shift[1] * w,
                z,
                w
            );
            if (!set_ok)
                return false;
        }
    }

    NurbsCurve part = pc;
    if (pc.domain_start() <= world.domain_start() &&
        world.domain_end() <= pc.domain_end() &&
        world.domain_end() - world.domain_start() < pc.domain_end() - pc.domain_start() &&
        part.trim(world.domain_start(), world.domain_end()) &&
        pcurve_support_deviation(world, part, sv) < pcurve_support_deviation(world, pc, sv))
        pc = std::move(part);

    NurbsCurve flipped = pc;
    if (!flipped.reverse())
        return false;

    is_accepted = false;
    const curve_surface_intersection::ParameterMatch match_pc =
        curve_surface_intersection::same_parameter(
            world,
            pc,
            support,
            tolerance
        );
    const curve_surface_intersection::ParameterMatch match_flip =
        curve_surface_intersection::same_parameter(
            world,
            flipped,
            support,
            tolerance
        );

    if (match_pc == curve_surface_intersection::ParameterMatch::Matched) {
        is_accepted = true;
        return true;
    }

    if (match_flip == curve_surface_intersection::ParameterMatch::Matched) {
        pc = std::move(flipped);
        is_accepted = true;
        return true;
    }

    const NurbsCurve cut_pc = builder.trim_loose_pcurve(
        pc,
        world,
        sv,
        whole_loop,
        edge
    );
    const NurbsCurve cut_flip = builder.trim_loose_pcurve(
        flipped,
        world,
        sv,
        whole_loop,
        edge
    );
    NurbsCurve cut = cut_pc;
    if (pcurve_support_deviation(world, cut_flip, sv) < pcurve_support_deviation(world, cut_pc, sv))
        cut = cut_flip;

    const curve_surface_intersection::ParameterMatch match_cut =
        curve_surface_intersection::same_parameter(
            world,
            cut,
            support,
            tolerance
        );
    if (match_cut == curve_surface_intersection::ParameterMatch::Matched)
        is_accepted = true;

    pc = std::move(cut);
    return true;
}

/// Retrieve and validate original STEP 2D pcurve on NURBS surface support.
std::optional<NurbsCurve> BRepBuilder::source_pcurve(
    int edge,
    int geometry_id,
    int surface_id,
    const NurbsSurface& support,
    bool forward,
    bool seam,
    bool whole_loop,
    double& error
) {
    const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    const int basis_srf = r.resolve_offset(surface_id).first;
    const StepEntity* source = nullptr;
    if (basis_srf >= 0)
        source = r.get(basis_srf);
    if (!support.is_valid() || source == nullptr || !surface_params(*source))
        return std::nullopt;

    const SupportView sv(support);
    std::vector<NurbsCurve> accepted;
    std::vector<NurbsCurve> loose;
    const std::pair<double, double> periods = surface_periods(support);

    for (NurbsCurve pc : r.original_pcurves(geometry_id, surface_id, world)) {
        bool is_accepted = false;
        const bool norm_ok = normalize_source_nurbs_pcurve(
            pc,
            world,
            support,
            periods,
            tolerance,
            whole_loop,
            edge,
            *this,
            is_accepted
        );
        if (!norm_ok || contains_curve_json(accepted, pc))
            continue;

        if (is_accepted)
            accepted.push_back(std::move(pc));
        else
            loose.push_back(std::move(pc));
    }

    std::vector<NurbsCurve>* pick_ptr = &accepted;
    if (accepted.empty())
        pick_ptr = &loose;
    std::vector<NurbsCurve>& pick = *pick_ptr;
    if (pick.empty())
        return std::nullopt;

    if (seam && pick.size() == 1)
        pick.push_back(pick[0]);

    shift_second_nurbs_seam_alias(pick, support, periods);
    if (pick.size() > 1 &&
        pcurve_support_deviation(world, pick[1], sv) < pcurve_support_deviation(world, pick[0], sv))
        std::swap(pick[0], pick[1]);

    int selected = -1;
    if (pick.size() == 2) {
        const double d0 = pcurve_support_deviation(world, pick[0], sv);
        const double d1 = pcurve_support_deviation(world, pick[1], sv);
        if (d1 <= 2.0 * d0 + tolerance)
            selected = forward_seam(pick);
    }

    NurbsCurve pc = pick.front();
    if (selected >= 0) {
        int alias_idx = 1 - selected;
        if (forward)
            alias_idx = selected;
        pc = pick[alias_idx];
    }

    error = 0.0;
    if (!accepted.empty())
        return pc;

    BRepEdge& be = brep.m_edges[edge];
    const double precision = r.uncertainty();
    const Point uv_start = pc.point_at_start();
    const Point uv_end = pc.point_at_end();
    const Point lifted_start(support.point(uv_start[0], uv_start[1]));
    const Point lifted_end(support.point(uv_end[0], uv_end[1]));
    const double off_start = lifted_start.distance(world.point_at_start());
    const double off_end = lifted_end.distance(world.point_at_end());
    error = pcurve_support_deviation(world, pc, sv);
    if (off_start <= precision && off_end <= precision && error <= std::min(1.0, 2.0 * precision)) {
        be.tolerance = std::max(be.tolerance, error);
        reach[be.start_vertex] = std::max(reach[be.start_vertex], error);
        reach[be.end_vertex] = std::max(reach[be.end_vertex], error);
        error = 0.0;
    }

    return pc;
}

/// Build projected and source-pcurve UV loops for a B-spline or planar face.
void BRepBuilder::projected_loops(
    const std::vector<int>& bound_refs,
    const Proj& proj,
    const NurbsSurface& proj_srf,
    int surface_ref,
    bool same_sense,
    std::vector<Loop>& loops
) {
    Proj exact = bilinear_projector(proj_srf);
    if (proj.kind == 1)
        exact = proj;

    std::map<int, int> uses;
    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b)
            continue;

        for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense))
            ++uses[use.first];
    }

    for (int bid : bound_refs) {
        if (vertex_loop_ref(r, bid) >= 0)
            continue;

        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b)
            throw std::runtime_error("bound #" + std::to_string(bid) + " is not an edge loop");

        Loop lp;
        lp.is_outer = b->is_outer;
        const std::vector<std::pair<int, bool>> chain = bound_uses(r, *b, same_sense);
        bool whole_loop = proj.kind == 0;
        for (const std::pair<int, bool>& use : chain) {
            if (!whole_loop)
                break;

            const int ei = get_edge(use.first);
            const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[ei].curve_3d_index].nurbs();
            const std::vector<NurbsCurve> orig = r.original_pcurves(
                edge_geom_id(r, use.first),
                surface_ref,
                w
            );
            if (orig.empty())
                whole_loop = false;
        }

        for (const std::pair<int, bool>& use : chain) {
            LoopEdge le;
            le.edge_idx = get_edge(use.first);
            le.reversed = use.second;
            const BRepEdge& edge = brep.m_edges[le.edge_idx];

            if (proj.kind == 1 && edge.pcurves.empty() &&
                brep.m_curves_3d[edge.curve_3d_index].kind() == Curve::Kind::Nurbs) {
                NurbsCurve c = brep.m_curves_3d[edge.curve_3d_index].nurbs();
                bool cut = false;
                for (int k = 0; k < 30; k++) {
                    const bool trimmed_loop = remove_loop(
                        c,
                        proj,
                        brep.m_vertices[edge.start_vertex].point,
                        brep.m_vertices[edge.end_vertex].point,
                        tolerance
                    );
                    if (!trimmed_loop)
                        break;
                    cut = true;
                }

                if (cut)
                    brep.m_curves_3d[edge.curve_3d_index] = Curve(c);
            }

            const NurbsCurve& world = brep.m_curves_3d[edge.curve_3d_index].nurbs();
            const std::optional<NurbsCurve> pc = source_pcurve(
                le.edge_idx,
                edge_geom_id(r, use.first),
                surface_ref,
                proj_srf,
                !le.reversed,
                uses[use.first] == 2,
                whole_loop,
                le.error
            );

            if (pc) {
                le.pc2d = *pc;
                le.exact = le.error == 0.0;
                le.source_pcurve = true;
                le.uv = sample_nurbs(le.pc2d, 48);
                if (!le.exact && le.error > std::max(tolerance, r.uncertainty()) &&
                    proj_srf.is_valid()) {
                    const std::vector<Point> pts = sample_nurbs(world, 48);
                    const std::vector<Point> alt = uv_of_samples(proj, proj_srf, pts);
                    double alt_err = 0.0;
                    for (size_t k = 0; k < pts.size() && k < alt.size(); ++k) {
                        const Point lifted(proj_srf.point(alt[k][0], alt[k][1]));
                        alt_err = std::max(alt_err, lifted.distance(pts[k]));
                    }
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
            bool exact_match = proj.kind == 1;
            if (!exact_match && le.pc2d.is_valid()) {
                const curve_surface_intersection::ParameterMatch match =
                    curve_surface_intersection::same_parameter(
                        world,
                        le.pc2d,
                        proj_srf,
                        tolerance
                    );
                exact_match = match == curve_surface_intersection::ParameterMatch::Matched;
            }
            le.exact = le.pc2d.is_valid() && exact_match;
            lp.edges.push_back(le);
        }

        loops.push_back(lp);
    }

    pick_outer_loop(loops);
}

/// Build certified 2D pcurves for projected loop on NURBS surface support.
std::vector<PendingEdge> BRepBuilder::projected_pending(
    const Loop& loop,
    const NurbsSurface& support,
    double precision
) {
    const std::vector<PendingEdge> original = pending_of(loop);
    const std::array<double, 2> bound = partial_bounds(support);
    double inv_u = 0.0;
    if (bound[0] > 0.0)
        inv_u = 1.0 / bound[0];

    double inv_v = 0.0;
    if (bound[1] > 0.0)
        inv_v = 1.0 / bound[1];

    const double inverse = std::max(inv_u, inv_v);
    const double max_tolerance = std::max(1.0, r.uncertainty());
    std::vector<PendingEdge> result;

    for (size_t i = 0; i < original.size(); ++i) {
        const PendingEdge& current = original[i];
        const PendingEdge& next = original[(i + 1) % original.size()];
        result.push_back(current);
        if (!support.is_valid() || !current.c2d.is_valid() || !next.c2d.is_valid())
            continue;

        const BRepEdge& first_edge = brep.m_edges.at(current.edge);
        const BRepEdge& second_edge = brep.m_edges.at(next.edge);
        int vertex = first_edge.end_vertex;
        if (current.reversed)
            vertex = first_edge.start_vertex;

        int next_vertex = second_edge.start_vertex;
        if (next.reversed)
            next_vertex = second_edge.end_vertex;
        if (vertex != next_vertex)
            continue;

        const Point a = current.c2d.point_at_end();
        const Point b = next.c2d.point_at_start();
        if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
            continue;

        const Point& point = brep.m_vertices.at(vertex).point;
        const Point pa(support.point(a[0], a[1]));
        const Point pb(support.point(b[0], b[1]));
        const Point pm(support.point(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])));
        const double held = vertex_tolerance(vertex);
        double v_reach = precision;
        if (precision < held)
            v_reach = 2.0 * held;

        const double span = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
        const double uv_stretch = std::hypot((b[0] - a[0]) * bound[0], (b[1] - a[1]) * bound[1]);
        const bool collapsed = uv_stretch > 10.0 * span;
        const double needed = a.distance(b) / (2.0 * inverse);
        const bool pole =
            collapsed &&
            span <= v_reach &&
            2.0 * needed > precision &&
            at_pole(support, point, v_reach);

        if (!pole && needed < held)
            continue;

        const bool lacking_gap =
            needed >= precision &&
            (needed >= max_tolerance || (collapsed && span <= 2.0 * held)) &&
            point.distance(pm) <= held;
        if (pole || lacking_gap) {
            result.push_back({brep.add_edge(-1, vertex, vertex), false, polyline_nurbs({a, b}, 2)});
            if (!pole)
                lacking.push_back({vertex, needed});
        } else if (needed < max_tolerance) {
            held_tolerance[vertex] = std::max(held, 1.001 * needed);
        }
    }

    return result;
}

/// Shift duplicate seam pcurve alias in pick[1] across periodic swept surface domain.
static void shift_second_swept_seam_alias(
    std::vector<NurbsCurve>& pick,
    double tau_u,
    double tau_v
) {
    if (pick.size() != 2)
        return;

    const Point mid0 = pick[0].point_at(pick[0].domain_middle());
    const Point mid1 = pick[1].point_at(pick[1].domain_middle());
    if (mid0.distance(mid1) > 1e-7)
        return;

    for (int d = 0; d < 2; ++d) {
        double period = tau_v;
        if (d == 0)
            period = tau_u;
        if (!(period > 0.0) ||
            std::abs(pick[0].point_at_end()[d] - pick[0].point_at_start()[d]) > 1e-7 * period)
            continue;

        const double m = mid0[d];
        double shift = -period;
        if (m <= 0.5 * period)
            shift = period;

        for (int i = 0; i < pick[1].cv_count(); ++i) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            std::tie(x, y, z, w) = pick[1].get_cv_4d(i);

            double nx = x;
            double ny = y;
            if (d == 0)
                nx += shift * w;
            else
                ny += shift * w;

            if (!pick[1].set_cv_4d(i, nx, ny, z, w))
                return;
        }
        break;
    }
}

/// Retrieve and scale original STEP 2D pcurve on swept surface support.
std::optional<NurbsCurve> BRepBuilder::swept_source_pcurve(
    int edge,
    int geometry_id,
    int surface_id,
    const Surface& support,
    double tau_u,
    double tau_v,
    double us,
    double vs,
    bool forward,
    bool seam,
    bool whole_loop,
    double& error
) {
    const NurbsCurve& world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    const SupportView sv(support);
    std::vector<NurbsCurve> accepted;
    std::vector<NurbsCurve> loose;
    const std::array<std::pair<double, double>, 4> scales = {{
        {us, vs},
        {us, 1.0},
        {1.0, vs},
        {1.0, 1.0},
    }};

    for (const NurbsCurve& raw : r.original_pcurves(geometry_id, surface_id, world)) {
        NurbsCurve best;
        double best_dev = INFINITY;

        for (const std::pair<double, double>& sc : scales) {
            NurbsCurve pc = raw;
            bool ok_cvs = true;
            for (int i = 0; i < pc.cv_count(); ++i) {
                double x = 0.0;
                double y = 0.0;
                double z = 0.0;
                double w = 0.0;
                std::tie(x, y, z, w) = pc.get_cv_4d(i);
                const bool set_ok = pc.set_cv_4d(
                    i,
                    x * sc.first,
                    y * sc.second,
                    z,
                    w
                );
                if (!set_ok)
                    ok_cvs = false;
            }
            if (!ok_cvs)
                continue;

            NurbsCurve flipped = pc;
            if (flipped.reverse() &&
                pcurve_support_deviation(world, flipped, sv) <
                    pcurve_support_deviation(world, pc, sv))
                std::swap(pc, flipped);

            const double d = pcurve_support_deviation(world, pc, sv);
            if (d < best_dev) {
                best_dev = d;
                best = std::move(pc);
            }
        }

        if (!best.is_valid())
            continue;
        if (contains_curve_json(accepted, best) || contains_curve_json(loose, best))
            continue;

        if (best_dev <= tolerance) {
            accepted.push_back(std::move(best));
        } else {
            loose.push_back(trim_loose_pcurve(
                std::move(best),
                world,
                sv,
                whole_loop,
                edge
            ));
        }
    }

    std::vector<NurbsCurve>* pick_ptr = &accepted;
    if (accepted.empty())
        pick_ptr = &loose;
    std::vector<NurbsCurve>& pick = *pick_ptr;
    if (pick.empty())
        return std::nullopt;

    if (seam && pick.size() == 1)
        pick.push_back(pick[0]);

    shift_second_swept_seam_alias(pick, tau_u, tau_v);
    if (pick.size() > 1 &&
        pcurve_support_deviation(world, pick[1], sv) < pcurve_support_deviation(world, pick[0], sv))
        std::swap(pick[0], pick[1]);

    int selected = -1;
    if (pick.size() == 2) {
        const double d0 = pcurve_support_deviation(world, pick[0], sv);
        const double d1 = pcurve_support_deviation(world, pick[1], sv);
        if (d1 <= 2.0 * d0 + tolerance)
            selected = forward_seam(pick);
    }

    NurbsCurve pc = pick.front();
    if (selected >= 0) {
        int alias_idx = 1 - selected;
        if (forward)
            alias_idx = selected;
        pc = pick[alias_idx];
    }

    error = 0.0;
    if (!accepted.empty())
        return pc;

    BRepEdge& be = brep.m_edges[edge];
    const double precision = r.uncertainty();
    const Point uv_start = pc.point_at_start();
    const Point uv_end = pc.point_at_end();
    const Point lifted_start = support.point_at(uv_start[0], uv_start[1]);
    const double off_start = lifted_start.distance(world.point_at_start());
    const double off_end = support.point_at(uv_end[0], uv_end[1]).distance(world.point_at_end());
    error = pcurve_support_deviation(world, pc, sv);
    if (off_start <= precision && off_end <= precision && error <= std::min(1.0, 2.0 * precision)) {
        be.tolerance = std::max(be.tolerance, error);
        reach[be.start_vertex] = std::max(reach[be.start_vertex], error);
        reach[be.end_vertex] = std::max(reach[be.end_vertex], error);
        error = 0.0;
    }

    return pc;
}

/// Return true when 3D point p lies on the axis of revolution surface s.
static bool is_swept_axial_point(
    const Surface& s,
    bool turned,
    const Point& p
) {
    if (!turned)
        return false;

    const Vector rel = p - s.origin();
    return rel.cross(s.z()).magnitude() <= 1e-9 * (1.0 + rel.magnitude());
}

/// Return UV period of swept surface s along parameter axis d.
static double swept_axis_period(
    const Surface& s,
    int pdir,
    int d
) {
    if (s.period(d) > 0.0)
        return s.period(d);

    if (d == pdir && s.profile().kind() == Curve::Kind::Nurbs && s.profile().nurbs().is_closed()) {
        const std::pair<double, double> dom = s.profile().domain();
        return dom.second - dom.first;
    }

    return 0.0;
}

/// Functor refining UV preimages of 3D points on swept surface *s.
struct SweptPreimage {
    const Surface* s = nullptr; // Bound swept surface.
    bool turned = false; // True when *s is a surface of revolution.

    /// Refine UV preimage of 3D point p near guess on swept surface *s.
    Point operator()(const Point& p, const Point& guess) const {
        const bool axial_p = is_swept_axial_point(*s, turned, p);
        return BRepBuilder::local_swept_uv(
            *s,
            p,
            guess,
            axial_p
        );
    }
};

/// Expand initial swept profile domain to cover 3D reach of face boundary curves.
static void init_swept_profile_domain(
    Surface& s,
    bool turned,
    int pdir,
    double reach_3d,
    double tolerance
) {
    const Curve prof = s.profile();
    if (prof.kind() == Curve::Kind::Line ||
        prof.kind() == Curve::Kind::Parabola ||
        prof.kind() == Curve::Kind::Hyperbola) {
        double bound = reach_3d * 4.0 + 10.0;
        if (prof.kind() == Curve::Kind::Line) {
            double sin_angle = 1.0;
            if (!turned)
                sin_angle = prof.x().cross(s.z()).magnitude();
            bound = reach_3d / std::max(1e-3, sin_angle) + 10.0;
        }
        if (prof.kind() == Curve::Kind::Hyperbola)
            bound = std::asinh(bound / prof.minor()) + 2.0;

        if (!s.set_domain(pdir, -bound, bound))
            return;
        return;
    }

    if (turned && (prof.kind() == Curve::Kind::Circle || prof.kind() == Curve::Kind::Ellipse) &&
        (prof.origin() - s.origin()).cross(s.z()).magnitude() <= tolerance &&
        std::abs(prof.z().dot(s.z())) <= 1e-7) {
        const double v0 = prof.closest_parameter(prof.origin() - s.z() * prof.radius());
        if (!s.set_domain(1, v0, v0 + PI))
            return;
    }
}

/// Tighten swept surface UV domain around assembled loop and pcurve control-point bounds.
static void tighten_swept_domain_to_loops(
    Surface& s,
    bool turned,
    int pdir,
    const std::vector<Loop>& loops
) {
    double box[4] = {1e300, -1e300, 1e300, -1e300};
    std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

    for (const Loop& lp : loops) {
        for (const LoopEdge& le : lp.edges) {
            if (!le.pc2d.is_valid())
                continue;

            for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                const Point q = le.pc2d.get_cv(i);
                box[0] = std::min(box[0], q[0]);
                box[1] = std::max(box[1], q[0]);
                box[2] = std::min(box[2], q[1]);
                box[3] = std::max(box[3], q[1]);
            }
        }
    }

    for (int d = 0; d < 2; ++d) {
        double lo = box[2 * d];
        double hi = box[2 * d + 1];
        if (!(lo <= hi))
            throw std::runtime_error("swept face has empty loop bounds");

        if (s.profile().kind() == Curve::Kind::Nurbs && d == pdir) {
            std::tie(lo, hi) = s.profile().domain();
        } else if (s.period(d) > 0.0 && hi - lo >= 2.0 * PI - 1e-6) {
            const int q0 = static_cast<int>(std::floor(lo / PI_2 + 1e-9));
            const int nq = std::max(4, static_cast<int>(std::ceil(hi / PI_2 - 1e-9)) - q0);
            lo = q0 * PI_2;
            hi = (q0 + nq) * PI_2;
        } else {
            const double pad = std::max(1e-6, 0.01 * std::max(1e-3, hi - lo));
            lo -= pad;
            hi += pad;
        }

        const Curve::Kind pk = s.profile().kind();
        if (d == pdir && (pk == Curve::Kind::Parabola || pk == Curve::Kind::Hyperbola)) {
            Curve cp = s.profile();
            if (!cp.set_domain(lo, hi))
                continue;

            if (turned) {
                s = Surface::revolution(
                    s.origin(),
                    s.z(),
                    Curve(cp.nurbs()),
                    s.domain(0).first,
                    s.domain(0).second
                );
            } else {
                s = Surface::extrusion(
                    Curve(cp.nurbs()),
                    s.z(),
                    s.domain(1).first,
                    s.domain(1).second
                );
            }
        } else {
            if (!s.set_domain(d, lo, hi))
                continue;
        }
    }
}

/// Assemble and append a face backed by extrusion or revolution surface s.
void BRepBuilder::add_face_swept(
    const std::vector<int>& bound_refs,
    int surface_ref,
    bool same_sense,
    Surface s,
    double u_scale,
    double v_scale
) {
    const bool turned = s.kind() == Surface::Kind::Revolution;
    int pdir = 0;
    if (turned)
        pdir = 1;

    const Curve prof = s.profile();
    double reach_3d = 1.0;
    std::map<int, int> uses;
    const std::array<double, 3> fracs = {0.0, 0.5, 1.0};

    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b)
            continue;

        for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
            ++uses[use.first];
            const int ei = get_edge(use.first);
            const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[ei].curve_3d_index].nurbs();
            for (double f : fracs) {
                const double t = w.domain_start() + f * (w.domain_end() - w.domain_start());
                reach_3d = std::max(reach_3d, w.point_at(t).distance(prof.origin()));
            }
        }
    }

    if (turned)
        reach_3d += s.origin().distance(prof.origin());

    init_swept_profile_domain(
        s,
        turned,
        pdir,
        reach_3d,
        tolerance
    );

    const double tau_u = swept_axis_period(s, pdir, 0);
    const double tau_v = swept_axis_period(s, pdir, 1);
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
        bool whole_loop = true;
        for (const std::pair<int, bool>& use : chain) {
            const int ei = get_edge(use.first);
            const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[ei].curve_3d_index].nurbs();
            if (r.original_pcurves(edge_geom_id(r, use.first), surface_ref, w).empty()) {
                whole_loop = false;
                break;
            }
        }

        for (const std::pair<int, bool>& use : chain) {
            for (int edge_idx : pieces(get_edge(use.first), use.second)) {
                LoopEdge le;
                le.edge_idx = edge_idx;
                le.reversed = use.second;
                const int c3_idx = brep.m_edges[le.edge_idx].curve_3d_index;
                const NurbsCurve& world = brep.m_curves_3d[c3_idx].nurbs();
                const std::optional<NurbsCurve> pc = swept_source_pcurve(
                    le.edge_idx,
                    edge_geom_id(r, use.first),
                    surface_ref,
                    s,
                    tau_u,
                    tau_v,
                    u_scale,
                    v_scale,
                    !le.reversed,
                    uses[use.first] == 2,
                    whole_loop,
                    le.error
                );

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
                    double u = 0.0;
                    double v = 0.0;
                    std::tie(u, v) = s.closest_parameters(pts[k]);
                    if (is_swept_axial_point(s, turned, pts[k]) && k > 0)
                        u = le.uv.back()[0];
                    if (k > 0 && tau_u > 0.0)
                        u += tau_u * std::round((le.uv.back()[0] - u) / tau_u);
                    if (k > 0 && tau_v > 0.0)
                        v += tau_v * std::round((le.uv.back()[1] - v) / tau_v);
                    le.uv.emplace_back(u, v, 0.0);
                }

                if (le.uv.size() > 1 && is_swept_axial_point(s, turned, pts[0]))
                    le.uv[0][0] = le.uv[1][0];

                lp.edges.push_back(std::move(le));
            }
        }

        loops.push_back(std::move(lp));
    }

    const SupportView sv(s);
    chain_loops(
        loops,
        sv,
        tau_u,
        tau_v
    );
    join_seamless_swept(loops, s);
    pick_outer_loop(loops);
    split_seams(
        loops,
        tau_u,
        tau_v,
        &sv
    );
    center_inner_loops(loops, tau_u);
    tighten_swept_domain_to_loops(
        s,
        turned,
        pdir,
        loops
    );

    const std::function<Point(const Point&, const Point&)> pre = SweptPreimage{&s, turned};
    outer_first(loops);

    for (Loop& lp : loops) {
        for (LoopEdge& le : lp.edges) {
            if (!le.exact) {
                le.pc2d = use_pcurve(
                    le.edge_idx,
                    false,
                    s,
                    pre,
                    le.uv,
                    le.pc2d,
                    le.error
                );
            }

            for (int i = 0; i < le.pc2d.cv_count(); ++i) {
                const Point q = le.pc2d.get_cv(i);
                for (int d = 0; d < 2; ++d) {
                    const std::pair<double, double> dom = s.domain(d);
                    if (q[d] < dom.first || q[d] > dom.second) {
                        const double nlo = std::min(dom.first, q[d] - 1e-9);
                        const double nhi = std::max(dom.second, q[d] + 1e-9);
                        if (!s.set_domain(d, nlo, nhi))
                            continue;
                    }
                }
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
        const std::vector<PendingEdge> original = pending_of(lp);
        std::vector<PendingEdge> out;

        for (size_t i = 0; i < original.size(); ++i) {
            const PendingEdge& cur = original[i];
            const PendingEdge& nxt = original[(i + 1) % original.size()];
            out.push_back(cur);

            const BRepEdge& e1 = brep.m_edges.at(cur.edge);
            const BRepEdge& e2 = brep.m_edges.at(nxt.edge);
            int v1 = e1.end_vertex;
            if (cur.reversed)
                v1 = e1.start_vertex;

            int v2 = e2.start_vertex;
            if (nxt.reversed)
                v2 = e2.end_vertex;

            if (v1 != v2 || !cur.c2d.is_valid() || !nxt.c2d.is_valid())
                continue;

            const Point a2 = cur.c2d.point_at_end();
            const Point b2 = nxt.c2d.point_at_start();
            if (a2.distance(b2) <= 1e-9 * (1.0 + std::abs(a2[0]) + std::abs(a2[1])))
                continue;

            const Point pa = s.point_at(a2[0], a2[1]);
            const Point pb = s.point_at(b2[0], b2[1]);
            const Point pm = s.point_at(0.5 * (a2[0] + b2[0]), 0.5 * (a2[1] + b2[1]));
            const double gap = std::max({pa.distance(pb), pm.distance(pa), pm.distance(pb)});
            const double held = vertex_tolerance(v1);
            double covered = held;
            if (gap > held && gap < std::max(1.0, r.uncertainty()))
                covered = 1.001 * gap;

            const double lim = std::max(precision, 2.0 * covered);
            const bool pole = turned && s.point_at(a2[0] + 1.0, a2[1]).distance(pa) <= lim;
            const double du_b = (b2[0] - a2[0]) * bound[0];
            const double dv_b = (b2[1] - a2[1]) * bound[1];
            const double uv_stretch = std::hypot(du_b, dv_b);

            if (pole && gap <= lim && uv_stretch > 10.0 * gap) {
                double off = 0.0;
                for (int k = 0; k <= 22; ++k) {
                    const double uk = a2[0] + (b2[0] - a2[0]) * k / 22;
                    const double vk = a2[1] + (b2[1] - a2[1]) * k / 22;
                    off = std::max(off, s.point_at(uk, vk).distance(brep.m_vertices[v1].point));
                }
                if (off > held)
                    brep.m_vertices[v1].tolerance = std::max(brep.m_vertices[v1].tolerance, off);
                out.push_back({brep.add_edge(-1, v1, v1), false, polyline_nurbs({a2, b2}, 2)});
            } else if (covered > held) {
                held_tolerance[v1] = covered;
            }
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

/// Functor refining UV preimages on NURBS surface *srf by damped Newton iteration.
struct NewtonPreimage {
    const NurbsSurface* srf = nullptr; // Bound NURBS surface.
    double tau_u = 0.0; // U period (0 when non-periodic).
    double tau_v = 0.0; // V period (0 when non-periodic).

    /// Refine UV preimage of 3D point p from initial guess on *srf.
    Point operator()(const Point& p, const Point& guess) const {
        return newton_uv(
            *srf,
            p,
            guess,
            tau_u,
            tau_v
        );
    }
};

/// Assemble and append a planar or B-spline face by UV projection.
void BRepBuilder::add_face_projected(
    const std::vector<int>& bound_refs,
    int surface_ref,
    bool same_sense
) {
    Point hint_pt;
    bool has_hint = false;
    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b || b->oe_refs.empty())
            continue;

        const std::vector<int> refs = edge_refs(r, oriented_edge(r, b->oe_refs[0]).first);
        if (refs.empty())
            continue;

        const std::optional<Point> pt = r.get_vertex_point(refs[0]);
        if (pt) {
            hint_pt = *pt;
            has_hint = true;
            break;
        }
    }

    const Point* hint_ptr = nullptr;
    if (has_hint)
        hint_ptr = &hint_pt;

    const std::optional<std::tuple<Surface, double, double>> sw = r.swept_surface(
        surface_ref,
        hint_ptr
    );
    if (sw) {
        add_face_swept(
            bound_refs,
            surface_ref,
            same_sense,
            std::get<0>(*sw),
            std::get<1>(*sw),
            std::get<2>(*sw)
        );
        return;
    }

    const Proj proj = r.get_projector(surface_ref);
    NurbsSurface proj_srf;
    if (proj.kind == 0) {
        const NurbsSurface raw_srf = r.fill_surface(
            surface_ref,
            0,
            1,
            0,
            1
        );
        proj_srf = seam_off_pcurves(
            bound_refs,
            surface_ref,
            same_sense,
            raw_srf
        );
    }

    if (proj.kind == 0 && !proj_srf.is_valid()) {
        const StepEntity* e = r.get(surface_ref);
        std::string part_type;
        if (e != nullptr && !e->parts.empty())
            part_type = e->parts[0].type;

        throw std::runtime_error(
            "surface #" + std::to_string(surface_ref) + " " + part_type + " is not supported"
        );
    }

    std::vector<Loop> loops;
    projected_loops(
        bound_refs,
        proj,
        proj_srf,
        surface_ref,
        same_sense,
        loops
    );

    double tau_u = 0.0;
    double tau_v = 0.0;
    std::tie(tau_u, tau_v) = surface_periods(proj_srf);
    const SupportView sv(proj_srf);
    chain_loops(
        loops,
        sv,
        tau_u,
        tau_v
    );
    split_seams(
        loops,
        tau_u,
        tau_v,
        &sv
    );
    center_inner_loops(loops, tau_u);
    domain_loops(
        loops,
        proj_srf,
        tau_u,
        tau_v
    );

    NurbsSurface srf = proj_srf;
    if (!srf.is_valid()) {
        double umin = 0.0;
        double umax = 0.0;
        double vmin = 0.0;
        double vmax = 0.0;
        std::tie(umin, umax, vmin, vmax) = loops_bounds(loops);
        srf = r.fill_surface(
            surface_ref,
            umin,
            umax,
            vmin,
            vmax
        );
    }

    const int srf_idx = brep.add_surface(srf);
    if (proj.kind == 1 && !proj_srf.is_valid()) {
        const std::array<double, 4> dom = {
            srf.domain(0).first,
            srf.domain(0).second,
            srf.domain(1).first,
            srf.domain(1).second,
        };
        forms[srf_idx] = Surface::plane(
            proj.a.origin,
            proj.a.az,
            proj.a.ax,
            dom
        );
    }

    const std::function<Point(const Point&, const Point&)> pre = NewtonPreimage{&srf, tau_u, tau_v};
    outer_first(loops);

    for (Loop& lp : loops) {
        for (LoopEdge& le : lp.edges) {
            if (!le.exact) {
                le.pc2d = use_pcurve(
                    le.edge_idx,
                    false,
                    srf,
                    pre,
                    le.uv,
                    le.pc2d,
                    le.error
                );
            }
        }

        for (const PendingEdge& use : pending_of(lp))
            hold(use, srf);
    }

    const double precision = face_precision(loops);
    std::vector<std::vector<PendingEdge>> pending;
    for (const Loop& lp : loops)
        pending.push_back(projected_pending(lp, srf, precision));

    finish_face(srf_idx, !same_sense, pending);
}

/// Build native analytic Surface over rational quarter-arc chart window.
Surface BRepBuilder::form_of(
    const AnFace& an,
    int su0,
    int nsu,
    double t0,
    double t1,
    int sv0,
    int nsv
) {
    const bool round = an.kind == 4 || an.kind == 5;
    double v0 = t0;
    double v1 = t1;
    if (round) {
        v0 = sv0 * PI_2;
        v1 = (sv0 + nsv) * PI_2;
    }

    const std::array<double, 4> window = {su0 * PI_2, (su0 + nsu) * PI_2, v0, v1};
    switch (an.kind) {
        case 2:
            return Surface::cylinder(
                an.a.origin,
                an.a.az,
                an.a.ax,
                an.radius,
                window
            );
        case 3:
            return Surface::cone(
                an.a.origin,
                an.a.az,
                an.a.ax,
                an.radius,
                an.r2,
                window
            );
        case 4:
            return Surface::sphere(
                an.a.origin,
                an.a.az,
                an.a.ax,
                an.radius,
                window
            );
        default:
            return Surface::torus(
                an.a.origin,
                an.a.az,
                an.a.ax,
                an.radius,
                an.r2,
                window
            );
    }
}

/// Convert STEP curve curve_id using current builder tolerance.
std::optional<Curve> BRepBuilder::curve_of(int curve_id) {
    return r.curve_of(curve_id);
}

/// Parse and append STEP ADVANCED_FACE or FACE_SURFACE entity face_id.
void BRepBuilder::add_face(int face_id) {
    const StepEntity* fent = r.get(face_id);
    const StepSubEntity* face = nullptr;
    if (fent != nullptr) {
        face = fent->find("ADVANCED_FACE");
        if (face == nullptr)
            face = fent->find("FACE_SURFACE");
    }

    if (face == nullptr)
        throw std::runtime_error("not an ADVANCED_FACE or FACE_SURFACE");

    const std::vector<int> bound_refs = list_refs(face->params);
    const int surface_ref = first_ref(face->params);
    const bool same_sense = last_flag(face->params, true);
    const std::vector<int> vl_ids = vertex_loop_ids(bound_refs);

    if (!vl_ids.empty()) {
        if (!add_face_vertex_loop(vl_ids, surface_ref, same_sense))
            throw std::runtime_error(
                "vertex-loop face is not a closed sphere- or torus-like surface"
            );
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

    same_parameter(
        bound_refs,
        surface_ref,
        face_sense,
        an
    );
}

/// Build oriented solid or shell BRep from STEP shell_id and face ids.
BRep BRepBuilder::build_from_shell(
    int shell_id,
    const std::vector<int>& faces,
    StepIds& ids
) {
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
    for (const std::pair<const int, int>& kv : emap)
        ids.edges[kv.second] = kv.first;

    for (const std::pair<const int, std::tuple<int, int, double>>& kv : splits) {
        const int neg_id = -std::abs(ids.edges[kv.first]);
        ids.edges[std::get<0>(kv.second)] = neg_id;
        ids.edges[std::get<1>(kv.second)] = neg_id;
    }

    if (sent->has("CLOSED_SHELL")) {
        weld_digon_sliver_faces(ids);
        collapse_spot_micro_edges();
    }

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

    std::optional<BRep> turned = brep_measure::outward(brep);
    if (turned)
        return std::move(*turned);

    return std::move(brep);
}

// ═══════════════════════════════════════════════════════════════════════════
// Public STEP reader API
// ═══════════════════════════════════════════════════════════════════════════

/// Read every CARTESIAN_POINT entity of a STEP file in entity-id order.
std::vector<Point> read_file_step_points(const std::string& filepath) {
    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<Point> out;
    for (int id : sf.ids_of_type("CARTESIAN_POINT"))
        out.push_back(r.get_point(id));

    return out;
}

/// Read every valid B-spline curve entity from a STEP file.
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

/// Read every valid B-spline surface entity from a STEP file.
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

/// Sample outer EDGE_LOOP of a face into a 2D polyline trim curve.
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
            const std::vector<Point> samples = r.sample_curve(
                ecr[2],
                vs,
                ve,
                8
            );
            for (const Point& s : samples)
                uv_pts.emplace_back(s[0], s[1], 0.0);
        }

        return polyline_nurbs(uv_pts, 2);
    }

    return NurbsCurve();
}

/// Read B-spline ADVANCED_FACE entities with sampled outer trim loops.
std::vector<NurbsSurfaceTrimmed> read_file_step_nurbssurfaces_trimmed(
    const std::string& filepath
) {
    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<NurbsSurfaceTrimmed> out;

    for (int face_id : sf.ids_of_type("ADVANCED_FACE")) {
        const StepEntity* fent = r.get(face_id);
        const StepSubEntity* face = nullptr;
        if (fent != nullptr)
            face = fent->find("ADVANCED_FACE");
        if (face == nullptr)
            continue;

        const int surface_ref = first_ref(face->params);
        const StepEntity* surf = r.get(surface_ref);
        if (surf == nullptr || !surf->has("B_SPLINE_SURFACE_WITH_KNOTS"))
            continue;

        NurbsSurfaceTrimmed nst;
        nst.m_surface = r.get_nurbs_surface(surface_ref);
        nst.m_outer_loop = trimmed_outer_loop(r, list_refs(face->params));
        if (nst.m_surface.is_valid() && nst.m_outer_loop.is_valid())
            out.push_back(nst);
    }

    return out;
}

/// Return solid or shell model sub-entity of id, or nullptr if not a model root.
static const StepSubEntity* model_of(const StepReader& r, int id) {
    const StepEntity* e = r.get(id);
    if (e == nullptr)
        return nullptr;

    const std::array<std::string, 3> types = {
        "MANIFOLD_SOLID_BREP",
        "BREP_WITH_VOIDS",
        "SHELL_BASED_SURFACE_MODEL",
    };
    for (const std::string& type : types) {
        const StepSubEntity* sub = e->find(type);
        if (sub != nullptr)
            return sub;
    }

    return nullptr;
}

/// Ordering comparator sorting placed model pairs by ascending STEP entity id.
struct PlacedModelLess {

    /// Return true when model id of a precedes model id of b.
    bool operator()(
        const std::pair<int, std::optional<Xform>>& a,
        const std::pair<int, std::optional<Xform>>& b
    ) const {
        return a.first < b.first;
    }
};

/// Recursive STEP product-definition and MAPPED_ITEM assembly traversal state.
struct AssemblyPlacer {
    StepReader& r; // Underlying STEP entity reader.
    std::vector<std::pair<int, std::optional<Xform>>> out; // Collected placed model pairs.
    std::map<int, int> shape_of; // PRODUCT_DEFINITION_SHAPE id by product or occurrence id.
    std::map<int, std::vector<int>> reps; // Representation ids by PRODUCT_DEFINITION_SHAPE id.
    std::map<int, std::vector<int>> joined; // Equivalence graph of joined representations.
    std::map<int, int> placement_of; // Relationship id by occurrence shape id.
    std::vector<std::array<int, 3>> uses; // NAUO triples (occurrence, parent, child).
    std::set<int> taken; // Axis ids consumed by ITEM_DEFINED_TRANSFORMATION.

    /// Construct assembly placer bound to reader.
    explicit AssemblyPlacer(StepReader& reader) : r(reader) {
    }

    /// Return representation ids of product definition pd closed under joining relationships.
    std::vector<int> closure(int pd) {
        std::vector<int> found;
        if (shape_of.count(pd) > 0)
            found = reps[shape_of[pd]];

        for (size_t k = 0; k < found.size(); k++) {
            for (int next : joined[found[k]]) {
                if (std::find(found.begin(), found.end(), next) == found.end())
                    found.push_back(next);
            }
        }

        return found;
    }

    /// Return (frame_to_world, world_to_frame) transform pair for axis placement id.
    std::pair<Xform, Xform> frame(int axis) {
        const Axis2 a = r.get_axis2(axis);
        const Xform to_world = Xform::frame_to_world(
            a.origin,
            a.ax,
            a.ay,
            a.az
        );
        const Xform to_frame = Xform::world_to_frame(
            a.origin,
            a.ax,
            a.ay,
            a.az
        );
        return {to_world, to_frame};
    }

    /// Return top-level entity references of the first sub-entity of id.
    std::vector<int> refs_of(int id) const {
        const StepEntity* e = r.get(id);
        if (e == nullptr || e->parts.empty())
            return {};

        return all_refs(e->parts.front().params);
    }

    /// Return list entity references of representation entity rep.
    std::vector<int> items(int rep) const {
        const StepEntity* e = r.get(rep);
        if (e == nullptr || e->parts.empty())
            return {};

        return list_refs(e->parts.front().params);
    }

    /// Compute MAPPED_ITEM rigid or uniform-scale transform from origin to target.
    Xform mapping(int origin, int target) {
        const StepEntity* target_ent = r.get(target);
        const StepSubEntity* to = nullptr;
        if (target_ent != nullptr)
            to = target_ent->find("CARTESIAN_TRANSFORMATION_OPERATOR_3D");
        if (to == nullptr || to->params.size() < 8)
            return frame(target).first * frame(origin).second;

        Vector x(1, 0, 0);
        if (to->params[3].tag == StepTag::Ref)
            x = r.get_direction(to->params[3].ref_id);

        Vector y_hint(0, 1, 0);
        if (to->params[4].tag == StepTag::Ref)
            y_hint = r.get_direction(to->params[4].ref_id);

        Vector z = x.cross(y_hint);
        if (to->params[7].tag == StepTag::Ref)
            z = r.get_direction(to->params[7].ref_id);

        const Vector y = z.cross(x);
        double scale = 1.0;
        if (to->params[6].tag == StepTag::Num)
            scale = to->params[6].num;

        const Xform basis = Xform::frame_to_world(
            r.get_point(to->params[5].ref_id),
            y.cross(z),
            y,
            z
        );
        return basis * Xform::scale_xyz(scale, scale, scale);
    }

    /// Collect models directly inside rep and recursively across MAPPED_ITEM links.
    void place(
        int rep,
        const Xform& placement,
        int depth
    ) {
        if (depth >= 64)
            return;

        for (int item : items(rep)) {
            const StepEntity* ent = r.get(item);
            std::vector<int> ends;
            if (ent != nullptr && ent->has("MAPPED_ITEM"))
                ends = refs_of(item);

            std::vector<int> source;
            if (ends.size() >= 2)
                source = refs_of(ends[0]);

            if (model_of(r, item) != nullptr) {
                std::optional<Xform> xf;
                if (!placement.is_identity())
                    xf = placement;
                out.push_back({item, xf});
            } else if (source.size() >= 2) {
                place(source[1], placement * mapping(source[0], ends[1]), depth + 1);
            }
        }
    }

    /// Return unclaimed AXIS2_PLACEMENT_3D transform owned directly by root representation rep.
    Xform own_axis(int rep) {
        Xform own = Xform::identity();
        for (int item : items(rep)) {
            const StepEntity* ent = r.get(item);
            if (ent != nullptr && ent->has("AXIS2_PLACEMENT_3D") && taken.count(item) == 0) {
                const Xform xf = frame(item).first;
                if (!xf.is_identity())
                    own = xf;
            }
        }

        return own;
    }

    /// Traverse product assembly tree rooted at pd with accumulated transform placement.
    void visit(
        int pd,
        const Xform& placement,
        int depth
    ) {
        for (int rep : closure(pd)) {
            Xform rep_xf = placement;
            if (depth == 0)
                rep_xf = own_axis(rep);
            place(rep, rep_xf, 0);
        }

        if (depth >= 64)
            return;

        for (const std::array<int, 3>& use : uses) {
            const int occurrence = use[0];
            const int parent = use[1];
            const int child = use[2];
            if (parent != pd || shape_of.count(occurrence) == 0)
                continue;

            const std::map<int, int>::const_iterator relation =
                placement_of.find(shape_of[occurrence]);
            if (relation == placement_of.end())
                continue;

            const StepEntity* rel = r.get(relation->second);
            const StepSubEntity* related = nullptr;
            const StepSubEntity* with = nullptr;
            if (rel != nullptr) {
                related = rel->find("REPRESENTATION_RELATIONSHIP");
                with = rel->find("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
            }

            const StepEntity* transform = nullptr;
            if (with != nullptr)
                transform = r.get(first_ref(with->params));

            std::vector<int> sides;
            if (related != nullptr)
                sides = all_refs(related->params);

            std::vector<int> axes;
            if (transform != nullptr && transform->has("ITEM_DEFINED_TRANSFORMATION"))
                axes = all_refs(transform->parts.front().params);
            if (sides.size() < 2 || axes.size() < 2)
                continue;

            const std::vector<int> mine = closure(child);
            const bool first_is_child = std::find(mine.begin(), mine.end(), sides[0]) != mine.end();
            int from = axes[1];
            int to = axes[0];
            if (first_is_child) {
                from = axes[0];
                to = axes[1];
            }

            visit(child, placement * frame(to).first * frame(from).second, depth + 1);
        }
    }
};

/// Collect all solid and shell STEP model entity ids paired with assembly placements.
static std::vector<std::pair<int, std::optional<Xform>>> placed_models(
    StepReader& r,
    const std::vector<int>& order
) {
    AssemblyPlacer ap(r);
    for (int id : order) {
        const StepEntity* e = r.get(id);
        const std::vector<int> refs = all_refs(e->parts.front().params);

        if (model_of(r, id) != nullptr) {
            ap.out.push_back({id, std::nullopt});
        } else if (e->has("PRODUCT_DEFINITION_SHAPE") && !refs.empty()) {
            ap.shape_of[refs[0]] = id;
        } else if (e->has("SHAPE_DEFINITION_REPRESENTATION") && refs.size() >= 2) {
            ap.reps[refs[0]].push_back(refs[1]);
        } else if (e->has("NEXT_ASSEMBLY_USAGE_OCCURRENCE") && refs.size() >= 2) {
            ap.uses.push_back({id, refs[0], refs[1]});
        } else if (e->has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") && refs.size() >= 2) {
            ap.placement_of[refs[1]] = refs[0];
        } else if (e->has("ITEM_DEFINED_TRANSFORMATION")) {
            ap.taken.insert(refs.begin(), refs.end());
        } else if (e->has("SHAPE_REPRESENTATION_RELATIONSHIP") &&
                   !e->has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") &&
                   refs.size() >= 2) {
            ap.joined[refs[0]].push_back(refs[1]);
            ap.joined[refs[1]].push_back(refs[0]);
        }
    }

    const std::vector<std::pair<int, std::optional<Xform>>> unplaced = ap.out;
    ap.out.clear();

    for (const std::pair<const int, int>& kv : ap.shape_of) {
        const int pd = kv.first;
        const int shape = kv.second;
        bool is_child = false;
        bool is_parent = false;
        for (const std::array<int, 3>& use : ap.uses) {
            if (use[2] == pd)
                is_child = true;
            if (use[1] == pd)
                is_parent = true;
        }

        if (!is_child && (ap.reps.count(shape) > 0 || is_parent))
            ap.visit(pd, Xform::identity(), 0);
    }

    if (ap.uses.empty()) {
        for (const std::pair<int, std::optional<Xform>>& item : unplaced) {
            bool already_placed = false;
            for (const std::pair<int, std::optional<Xform>>& placed : ap.out) {
                if (placed.first == item.first) {
                    already_placed = true;
                    break;
                }
            }
            if (!already_placed)
                ap.out.push_back(item);
        }

        std::stable_sort(ap.out.begin(), ap.out.end(), PlacedModelLess{});
        ap.out.erase(std::unique(ap.out.begin(), ap.out.end()), ap.out.end());
    }

    if (ap.out.empty())
        return unplaced;

    return ap.out;
}

/// Compact vertices unreferenced by any edge when wires are present.
static void drop_unused_vertices(BRep& b) {
    if (b.m_wires.empty() || b.m_edges.empty())
        return;

    std::vector<int> remap(b.m_vertices.size(), -1);
    for (const BRepEdge& e : b.m_edges) {
        if (e.start_vertex >= 0)
            remap[e.start_vertex] = 0;
        if (e.end_vertex >= 0)
            remap[e.end_vertex] = 0;
    }

    int count = 0;
    for (size_t v = 0; v < remap.size(); ++v) {
        if (remap[v] == 0) {
            remap[v] = count;
            if (static_cast<int>(v) != count)
                b.m_vertices[count] = b.m_vertices[v];
            ++count;
        }
    }

    if (count == static_cast<int>(b.m_vertices.size()))
        return;

    b.m_vertices.resize(count);
    for (BRepEdge& e : b.m_edges) {
        if (e.start_vertex >= 0)
            e.start_vertex = remap[e.start_vertex];
        if (e.end_vertex >= 0)
            e.end_vertex = remap[e.end_vertex];
    }
}

/// Build BRep parts and provenance StepIds for all connected face components of shell_ref.
static std::vector<std::pair<BRep, StepIds>> build_model_shells(
    StepReader& r,
    double tolerance,
    int shell_ref
) {
    std::vector<std::pair<BRep, StepIds>> parts_out;
    const StepEntity* sh = r.get(shell_ref);
    const StepSubEntity* os = nullptr;
    if (sh != nullptr)
        os = sh->find("ORIENTED_CLOSED_SHELL");

    int inner = -1;
    if (os != nullptr)
        inner = first_ref(os->params);

    int target = shell_ref;
    if (inner >= 0)
        target = inner;

    for (const std::vector<int>& faces : shell_parts(r, target)) {
        BRepBuilder builder(r, tolerance);
        StepIds part;
        BRep b = builder.build_from_shell(target, faces, part);

        if (builder.reread()) {
            BRepBuilder again(r, tolerance, builder.reach);
            part = {};
            b = again.build_from_shell(target, faces, part);
        }

        drop_unused_vertices(b);
        if (!b.m_faces.empty())
            parts_out.push_back({std::move(b), std::move(part)});
    }

    return parts_out;
}

/// Append inner cavity void shell BRep vb with reversed face orientations into solid dst.
static void merge_void_brep_into_solid(
    BRep& dst,
    StepIds& dst_ids,
    const BRep& vb,
    const StepIds& vids
) {
    const int s_off = static_cast<int>(dst.m_surfaces.size());
    const int c3_off = static_cast<int>(dst.m_curves_3d.size());
    const int c2_off = static_cast<int>(dst.m_curves_2d.size());
    const int v_off = static_cast<int>(dst.m_vertices.size());
    const int e_off = static_cast<int>(dst.m_edges.size());
    const int w_off = static_cast<int>(dst.m_wires.size());
    const int f_off = static_cast<int>(dst.m_faces.size());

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

/// Record unique BRep part and assembly occurrence transform into optional output vectors.
static void record_step_part_instance(
    std::vector<BRep>* parts,
    std::vector<std::pair<int, Xform>>* instances,
    const BRep& part,
    int index,
    const Xform& placement
) {
    if (parts != nullptr && index == static_cast<int>(parts->size()))
        parts->push_back(part);

    if (instances != nullptr)
        instances->push_back({index, placement});
}

/// Append standalone GEOMETRIC_CURVE_SET and GEOMETRIC_SET entities as faceless BReps.
static void append_geometric_curve_sets(
    StepReader& r,
    const std::vector<int>& order,
    int& part_count,
    std::vector<BRep>& out,
    std::vector<StepIds>* ids,
    std::vector<BRep>* parts,
    std::vector<std::pair<int, Xform>>* instances
) {
    for (int id : order) {
        const StepEntity* e = r.get(id);
        const StepSubEntity* set = e->find("GEOMETRIC_CURVE_SET");
        if (set == nullptr)
            set = e->find("GEOMETRIC_SET");
        if (set == nullptr)
            continue;

        BRep b;
        b.name = "step_curves";
        for (int element : list_refs(set->params)) {
            const StepEntity* item = r.get(element);
            NurbsCurve curve;
            if (item != nullptr && !item->has("CARTESIAN_POINT"))
                curve = r.get_nurbs_curve(element);

            if (item != nullptr && item->has("CARTESIAN_POINT")) {
                b.add_vertex(r.get_point(element));
            } else if (curve.is_valid()) {
                const int v0 = b.add_vertex(curve.point_at_start());
                const int v1 = b.add_vertex(curve.point_at_end());
                b.add_edge(b.add_curve_3d(curve), v0, v1);
            }
        }

        record_step_part_instance(
            parts,
            instances,
            b,
            part_count++,
            Xform::identity()
        );
        out.push_back(std::move(b));
        if (ids != nullptr)
            ids->push_back({});
    }
}

/// Read placed solid, shell, and curve-set BReps with optional assembly provenance.
std::vector<BRep> read_file_step_breps(
    const std::string& filepath,
    double tolerance,
    std::vector<StepIds>* ids,
    std::vector<BRep>* parts,
    std::vector<std::pair<int, Xform>>* instances
) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("STEP BRep tolerance must be finite and positive");

    const StepFile sf = parse_step_file(filepath);
    StepReader r(sf);
    std::vector<int> order;
    for (const std::pair<const int, StepEntity>& kv : sf.entities)
        order.push_back(kv.first);

    std::sort(order.begin(), order.end());

    std::map<int, std::vector<std::pair<BRep, StepIds>>> built;
    std::map<int, int> first_part;
    int part_count = 0;
    std::vector<BRep> out;

    for (const std::pair<int, std::optional<Xform>>& mp : placed_models(r, order)) {
        const int model = mp.first;
        const std::optional<Xform>& placement = mp.second;

        if (built.count(model) == 0) {
            const StepSubEntity* root = model_of(r, model);
            if (root->type == "BREP_WITH_VOIDS") {
                for (int oref : all_refs(root->params)) {
                    for (std::pair<BRep, StepIds>& p : build_model_shells(r, tolerance, oref))
                        built[model].push_back(std::move(p));
                }

                for (int vref : list_refs(root->params)) {
                    for (std::pair<BRep, StepIds>& vp : build_model_shells(r, tolerance, vref)) {
                        if (built[model].empty() || built[model][0].first.m_solids.empty()) {
                            built[model].push_back(std::move(vp));
                            continue;
                        }
                        merge_void_brep_into_solid(
                            built[model][0].first,
                            built[model][0].second,
                            vp.first,
                            vp.second
                        );
                    }
                }
            } else {
                std::vector<int> shell_refs = all_refs(root->params);
                for (int sh : list_refs(root->params))
                    shell_refs.push_back(sh);

                for (int shell_ref : shell_refs) {
                    for (std::pair<BRep, StepIds>& p : build_model_shells(r, tolerance, shell_ref))
                        built[model].push_back(std::move(p));
                }
            }

            first_part[model] = part_count;
            part_count += static_cast<int>(built[model].size());
        }

        for (size_t k = 0; k < built[model].size(); k++) {
            const BRep& b = built[model][k].first;
            const StepIds& part = built[model][k].second;
            if (placement)
                out.push_back(b.transformed(*placement));
            else
                out.push_back(b);

            record_step_part_instance(
                parts,
                instances,
                b,
                first_part[model] + static_cast<int>(k),
                placement.value_or(Xform::identity())
            );
            if (ids != nullptr)
                ids->push_back(part);
        }
    }

    append_geometric_curve_sets(
        r,
        order,
        part_count,
        out,
        ids,
        parts,
        instances
    );
    return out;
}

}
