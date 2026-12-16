#include "brep_sweep.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_make.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace laika_cpp::brep_sweep::tumble_impl {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
constexpr double PI = 3.14159265358979323846;

void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

using V3 = std::array<double, 3>;
using M3 = std::array<V3, 3>;
V3 operator+(const V3& a, const V3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
V3 operator-(const V3& a, const V3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V3 operator*(const V3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V3 cross(const V3& a, const V3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double norm(const V3& a) { return std::sqrt(dot(a, a)); }
V3 mul(const M3& m, const V3& v) { return {dot(m[0], v), dot(m[1], v), dot(m[2], v)}; }
M3 mul(const M3& a, const M3& b) {
    M3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                r[i][j] += a[i][k] * b[k][j];
    return r;
}
M3 hat(const V3& w) { return {{{0, -w[2], w[1]}, {w[2], 0, -w[0]}, {-w[1], w[0], 0}}}; }
M3 rotation(const V3& axis, double angle) {
    const M3 k = hat(axis), kk = mul(k, k);
    M3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = (i == j) + std::sin(angle) * k[i][j] + (1 - std::cos(angle)) * kk[i][j];
    return r;
}

constexpr int N = 4; // Taylor terms kept each way

/// Taylor coefficients in (theta, t) about one point: c[i][j] multiplies dtheta^i dt^j.
struct Jet {
    double c[N][N]{};
};
Jet operator+(Jet a, const Jet& b) {
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            a.c[i][j] += b.c[i][j];
    return a;
}
Jet operator-(Jet a, const Jet& b) {
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            a.c[i][j] -= b.c[i][j];
    return a;
}
Jet operator*(const Jet& a, const Jet& b) {
    Jet r;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k <= i; ++k)
                for (int l = 0; l <= j; ++l)
                    r.c[i][j] += a.c[k][l] * b.c[i - k][j - l];
    return r;
}
Jet operator*(Jet a, double s) {
    for (auto& row : a.c)
        for (double& x : row)
            x *= s;
    return a;
}
using JV = std::array<Jet, 3>;
JV cross(const JV& a, const JV& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
Jet dot(const JV& a, const JV& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
/// g^(-1/2) by Newton's iteration, which doubles the order it has right at every step.
Jet rsqrt(const Jet& g) {
    Jet f;
    f.c[0][0] = 1.0 / std::sqrt(g.c[0][0]);
    Jet three;
    three.c[0][0] = 3.0;
    for (int it = 0; it < 4; ++it)
        f = f * (three - g * f * f) * 0.5;
    return f;
}
/// One turn: about the line through `origin` along the unit `axis`, by `rate` times the roll.
struct Turn {
    V3 origin, axis;
    double rate;
};

/// A circle carried by two turns at once, the first applied first: the surface S(theta, t) the centers of a torus's tube sweep.
struct Carried {
    V3 center, x, y; // the circle center + radius (cos theta x + sin theta y)
    double radius;
    Turn a, b;

    V3 at(double theta, double t) const {
        const V3 p = center + (x * std::cos(theta) + y * std::sin(theta)) * radius;
        const V3 q = a.origin + mul(rotation(a.axis, a.rate * t), p - a.origin);
        return b.origin + mul(rotation(b.axis, b.rate * t), q - b.origin);
    }


    /// S, S_theta, S_t and the unit radius of the circle at theta, carried to t.
    std::array<V3, 4> derivatives(double theta, double t) const {
        const V3 e = x * std::cos(theta) + y * std::sin(theta), de = y * std::cos(theta) - x * std::sin(theta);
        const M3 ma = rotation(a.axis, a.rate * t), mb = rotation(b.axis, b.rate * t);
        const V3 q = a.origin + mul(ma, center + e * radius - a.origin), s = b.origin + mul(mb, q - b.origin);
        const V3 st = cross(b.axis * b.rate, s - b.origin) + mul(mb, cross(a.axis * a.rate, q - a.origin));
        return {s, mul(mb, mul(ma, de)) * radius, st, mul(mb, mul(ma, e))};
    }

    V3 at_center(double t) const { return b.origin + mul(rotation(b.axis, b.rate * t), a.origin + mul(rotation(a.axis, a.rate * t), center - a.origin) - b.origin); }

    /// S to order N each way (one more than the jets of its derivatives need).
    std::array<std::array<V3, N + 1>, N + 1> series(double theta, double t) const {
        std::array<M3, N + 1> ra, rb, l{};
        std::array<V3, N + 1> g{};
        const auto powers = [](const Turn& w, double t, std::array<M3, N + 1>& out) {
            out[0] = rotation(w.axis, w.rate * t);
            const M3 k = hat(w.axis * w.rate);
            for (int n = 1; n <= N; ++n) {
                out[n] = mul(out[n - 1], k);
                for (auto& row : out[n])
                    for (double& v : row)
                        v /= n;
            }
        };
        powers(a, t, ra);
        powers(b, t, rb);
        for (int n = 0; n <= N; ++n) {
            for (int k = 0; k <= n; ++k) {
                const M3 m = mul(rb[k], ra[n - k]);
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        l[n][i][j] += m[i][j];
            }
            g[n] = mul(rb[n], a.origin - b.origin) - mul(l[n], a.origin);
            if (n == 0)
                g[n] = g[n] + b.origin;
        }
        std::array<std::array<V3, N + 1>, N + 1> s;
        double fact = 1.0;
        for (int i = 0; i <= N; ++i) {
            if (i)
                fact *= i;
            const double c = std::cos(theta + i * 1.5707963267948966), sn = std::sin(theta + i * 1.5707963267948966);
            V3 p = (x * c + y * sn) * (radius / fact);
            if (i == 0)
                p = p + center;
            for (int j = 0; j <= N; ++j) {
                s[i][j] = mul(l[j], p);
                if (i == 0)
                    s[i][j] = s[i][j] + g[j];
            }
        }
        return s;
    }

    struct Curv {
        double area, k1, k2;
    };

    Curv curvatures(double theta, const M3& ma, const M3& mb, const V3& wa, const V3& wb) const {
        const V3 e = x * std::cos(theta) + y * std::sin(theta), de = y * std::cos(theta) - x * std::sin(theta);
        const V3 q = a.origin + mul(ma, center + e * radius - a.origin), s = b.origin + mul(mb, q - b.origin);
        const V3 qv = cross(wa, q - a.origin), mb_qv = mul(mb, qv), ma_de = mul(ma, de);
        const V3 sth = mul(mb, ma_de) * radius, st = cross(wb, s - b.origin) + mb_qv;
        const V3 nn = cross(sth, st);
        const double area2 = dot(nn, nn);
        if (!(area2 > 1e-24))
            return {0.0, 1e300, 1e300};
        const double area = std::sqrt(area2);
        const V3 n0 = nn * (1.0 / area);
        const V3 s20 = mul(mb, mul(ma, e)) * (-radius);
        const V3 s11 = cross(wb, sth) + mul(mb, cross(wa, ma_de)) * radius;
        const V3 s02 = cross(wb, st) + cross(wb, mb_qv) + mul(mb, cross(wa, qv));
        const double E = dot(sth, sth), Fv = dot(sth, st), G = dot(st, st);
        const double L = dot(s20, n0), M = dot(s11, n0), Nn = dot(s02, n0);
        const double den = E * G - Fv * Fv, K = (L * Nn - M * M) / den, H = (E * Nn - 2 * Fv * M + G * L) / (2 * den);
        const double disc = std::sqrt(std::max(0.0, H * H - K));
        return {area, H + disc, H - disc};
    }

    Curv curvatures(double theta, double t) const {
        return curvatures(theta, rotation(a.axis, a.rate * t), rotation(b.axis, b.rate * t), a.axis * a.rate, b.axis * b.rate);
    }

    struct Frame {
        JV s, n;        // the surface and its unit normal S_theta x S_t
        double area;    // |S_theta x S_t|
        double k1, k2;  // principal curvatures toward n
    };

    Frame frame(double theta, double t) const {
        const auto s = series(theta, t);
        Frame f;
        JV st, sth;
        for (int d = 0; d < 3; ++d)
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    f.s[d].c[i][j] = s[i][j][d];
                    sth[d].c[i][j] = (i + 1) * s[i + 1][j][d];
                    st[d].c[i][j] = (j + 1) * s[i][j + 1][d];
                }
        const JV nn = cross(sth, st);
        const Jet g = dot(nn, nn);
        f.area = std::sqrt(g.c[0][0]);
        if (!(f.area > 1e-12)) {
            f.k1 = f.k2 = 1e300;
            return f;
        }
        const Jet inv = rsqrt(g);
        for (int d = 0; d < 3; ++d)
            f.n[d] = nn[d] * inv;
        const V3 n0{f.n[0].c[0][0], f.n[1].c[0][0], f.n[2].c[0][0]};
        const double E = dot(s[1][0], s[1][0]), F = dot(s[1][0], s[0][1]), G = dot(s[0][1], s[0][1]);
        const double L = 2 * dot(s[2][0], n0), M = dot(s[1][1], n0), Nn = 2 * dot(s[0][2], n0);
        const double den = E * G - F * F, K = (L * Nn - M * M) / den, H = (E * Nn - 2 * F * M + G * L) / (2 * den);
        const double disc = std::sqrt(std::max(0.0, H * H - K));
        f.k1 = H + disc;
        f.k2 = H - disc;
        return f;
    }
};

V3 v3(const Point& p) { return {p[0], p[1], p[2]}; }
V3 v3(const Vector& p) { return {p[0], p[1], p[2]}; }
Point pt(const V3& p) { return Point(p[0], p[1], p[2]); }
Vector vec(const V3& p) { return Vector(p[0], p[1], p[2]); }
V3 value(const JV& j) { return {j[0].c[0][0], j[1].c[0][0], j[2].c[0][0]}; }


/// A fold of an offset that runs out through an end of the roll. The surface of tube centers bends tighter than the tube there, so the offset turns back on itself along two cuspidal edges that start at a swallowtail point and leave through the rim. The solid's boundary keeps neither: the offset passes through itself along a crease from the swallowtail point to a point Q of the rim, and from Q the end torus cuts the offset along a curve back to the rim at W, the far end of the folded stretch of the rim.
struct Notch {
    int end = 0, side = 0;
    double ua = 0.0, uw = 0.0;                  // the rim's angles at Q and at W
    std::vector<std::array<double, 2>> a, b, k; // (theta, t) along the crease from the swallowtail point to Q on its two sides, and along the cut from Q to W
    std::vector<double> lift;                   // along the cut, evenly in the torus's angle from ua to uw: the angle round the tube from the + offset
    std::vector<std::array<double, 2>> outline; // the part of the offset's (theta, t) taken away
    int crease = -1, cut = -1, vq = -1, vs = -1, vw = -1;
    NurbsCurve world_c, world_k;                // the crease by rho, the cut by the torus's angle past Q
    Curve2d flat_a, flat_b, flat_k;
    int slit = -1, vf = -1;                     // the patch is parted along its line of the swallowtail point's angle, from the far end to that point: either part is met once by the crease
    bool crossed = false;                       // where the cut crosses that line on its way to W, it is parted there too
    double tk = 0.0, uk_cap = 0.0, wk = 0.0;
    int cut2 = -1, slit2 = -1, vk = -1, vr = -1;
    NurbsCurve world_k0, world_k1;
    Curve2d flat_k0, flat_k1;
    NurbsCurve line;
    std::array<NurbsSurface, 2> half;

    bool inside(double theta, double t) const {
        bool in = false;
        for (size_t i = 0, j = outline.size() - 1; i < outline.size(); j = i++)
            if ((outline[i][1] > t) != (outline[j][1] > t) && theta < outline[i][0] + (outline[j][0] - outline[i][0]) * (t - outline[i][1]) / (outline[j][1] - outline[i][1]))
                in = !in;
        return in;
    }
};

/// The least of 1 - sigma k over the two principal curvatures: positive where the offset S + sigma n is regular.
double regular(const Carried::Frame& f, double sigma) { return std::min(1.0 - sigma * f.k1, 1.0 - sigma * f.k2); }
double regular(const Carried::Curv& f, double sigma) { return std::min(1.0 - sigma * f.k1, 1.0 - sigma * f.k2); }

V3 part(const JV& j, int a, int b) { return {j[0].c[a][b], j[1].c[a][b], j[2].c[a][b]}; }

bool solve(double m[3][4], double x[3], int n = 3) {
    for (int i = 0; i < n; ++i) {
        int p = i;
        for (int q = i + 1; q < n; ++q)
            if (std::abs(m[q][i]) > std::abs(m[p][i]))
                p = q;
        std::swap(m[i], m[p]);
        if (!(std::abs(m[i][i]) > 1e-300))
            return false;
        for (int q = i + 1; q < n; ++q)
            for (int z = n; z >= i; --z)
                m[q][z] -= m[q][i] / m[i][i] * m[i][z];
    }
    for (int i = n - 1; i >= 0; --i) {
        x[i] = m[i][n];
        for (int q = i + 1; q < n; ++q)
            x[i] -= m[i][q] * x[q];
        x[i] /= m[i][i];
    }
    return true;
}

const char* const FOLDED = "not built: brep_sweep::tumble: the envelope folds over itself (the surface of tube centers bends tighter than the tube radius) in a way whose trimming is not built";
const char* const THROUGH = "not built: brep_sweep::tumble: the swept envelope passes through itself and trimming it is not built";

/// One offset S + sigma n against the torus about the circle at roll `at`.
struct Fold {
    const Carried& c;
    double sigma, at, inward;

    V3 offset(double theta, double t, V3 d[5] = nullptr) const {
        const Carried::Frame f = c.frame(theta, t);
        if (d) {
            d[0] = part(f.s, 1, 0) + part(f.n, 1, 0) * sigma, d[1] = part(f.s, 0, 1) + part(f.n, 0, 1) * sigma;
            d[2] = (part(f.s, 2, 0) + part(f.n, 2, 0) * sigma) * 2.0, d[3] = part(f.s, 1, 1) + part(f.n, 1, 1) * sigma, d[4] = (part(f.s, 0, 2) + part(f.n, 0, 2) * sigma) * 2.0;
        }
        return value(f.s) + value(f.n) * sigma;
    }

    /// The two equations of a point (theta, t) of the offset on the torus at the torus's angle phi, and their derivatives by theta, t and phi.
    void on_torus(const double x[3], double f[2], double j[2][3]) const {
        const Carried::Frame fr = c.frame(x[0], x[1]);
        const auto y = c.derivatives(x[2], at);
        const V3 n = value(fr.n), w = y[0] - value(fr.s), st = part(fr.s, 0, 1), nt = part(fr.n, 0, 1), sth = part(fr.s, 1, 0), nth = part(fr.n, 1, 0);
        f[0] = dot(w, w) - 2 * sigma * dot(w, n), f[1] = dot(w - n * sigma, y[1]);
        j[0][0] = -2 * dot(w, sth) - 2 * sigma * dot(w, nth), j[1][0] = -dot(sth + nth * sigma, y[1]);
        j[0][1] = -2 * dot(w, st) - 2 * sigma * dot(w, nt), j[1][1] = -dot(st + nt * sigma, y[1]);
        j[0][2] = 2 * dot(w, y[1]) - 2 * sigma * dot(y[1], n), j[1][2] = dot(y[1], y[1]) - dot(w - n * sigma, y[3]) * c.radius;
    }

    /// Newton on two of theta, t, phi with the third held; `slope` takes the two's derivatives by the held one.
    bool cut(double x[3], int held, double slope[2] = nullptr) const {
        const int p = held == 0 ? 1 : 0, q = held == 2 ? 1 : 2;
        double last = 1.0;
        for (int it = 0; it < 40; ++it) {
            double f[2], j[2][3];
            on_torus(x, f, j);
            const double det = j[0][p] * j[1][q] - j[0][q] * j[1][p];
            if (!(std::abs(det) > 1e-300))
                return false;
            const double dp = -(f[0] * j[1][q] - j[0][q] * f[1]) / det, dq = -(j[0][p] * f[1] - j[1][p] * f[0]) / det;
            if (slope)
                slope[0] = -(j[0][held] * j[1][q] - j[0][q] * j[1][held]) / det, slope[1] = -(j[0][p] * j[1][held] - j[1][p] * j[0][held]) / det;
            last = std::abs(dp) + std::abs(dq);
            if (last < 1e-11)
                return true;
            if (!(std::abs(dp) < 1.0 && std::abs(dq) < 1.0))
                return false;
            x[p] += dp, x[q] += dq;
        }
        double f[2], j[2][3];
        on_torus(x, f, j);
        return last < 1e-8 && std::abs(f[0]) + std::abs(f[1]) < 1e-12;
    }

    /// The angle round the tube, from the + offset through the outside of the end, of the offset's point (theta, t) seen from the torus's circle at phi; less the angle of this offset's own rim.
    double beyond_rim(const double x[3]) const {
        const auto y = c.derivatives(x[2], at);
        const V3 ny = cross(y[1], y[2]), n = ny * (1.0 / norm(ny)), away = cross(n, y[1]) * (-inward / norm(y[1])), w = offset(x[0], x[1]) - y[0];
        return std::remainder(std::atan2(dot(w, away), dot(w, n)) - (sigma > 0 ? 0.0 : PI), 2 * PI);
    }

    /// The crease at half the parameter distance rho between its two sides m - rho e and m + rho e, e the unit vector at angle psi: Newton on m and psi. The equations are the offset's two points' difference along S's tangents over rho and along its normal over rho cubed, which stay regular down to the swallowtail point. `slope` takes the derivatives of m and psi by rho.
    bool crease(double rho, double x[3], double slope[3] = nullptr) const {
        for (int it = 0; it < 40; ++it) {
            const double e[2] = {std::cos(x[2]), std::sin(x[2])};
            const Carried::Frame fm = c.frame(x[0], x[1]);
            V3 da[5], db[5];
            const V3 gap = offset(x[0] + rho * e[0], x[1] + rho * e[1], db) - offset(x[0] - rho * e[0], x[1] - rho * e[1], da);
            const V3 rows[3] = {part(fm.s, 1, 0) * (1.0 / rho), part(fm.s, 0, 1) * (1.0 / rho), value(fm.n) * (1.0 / (rho * rho * rho))};
            const V3 cols[4] = {db[0] - da[0], db[1] - da[1], (db[1] + da[1]) * (rho * e[0]) - (db[0] + da[0]) * (rho * e[1]), (db[0] + da[0]) * e[0] + (db[1] + da[1]) * e[1]};
            double m[3][4], step[3];
            for (int i = 0; i < 3; ++i)
                for (int k = 0; k < 4; ++k)
                    m[i][k] = dot(rows[i], k == 3 ? gap * -1.0 : cols[k]);
            if (slope) {
                double ms[3][4];
                for (int i = 0; i < 3; ++i)
                    for (int k = 0; k < 4; ++k)
                        ms[i][k] = dot(rows[i], k == 3 ? cols[3] * -1.0 : cols[k]);
                if (!solve(ms, slope))
                    return false;
            }
            if (!solve(m, step))
                return false;
            if (std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1e-10)
                return true;
            if (!(std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1.0))
                return false;
            for (int i = 0; i < 3; ++i)
                x[i] += step[i];
        }
        return norm(offset(x[0] + rho * std::cos(x[2]), x[1] + rho * std::sin(x[2])) - offset(x[0] - rho * std::cos(x[2]), x[1] - rho * std::sin(x[2]))) < 1e-13;
    }

    /// The swallowtail point: the offset's derivative along e vanishes and so does its third derivative along e toward the normal.
    bool swallowtail(double x[3]) const {
        const auto g = [&](const double y[3], double out[3]) {
            const Carried::Frame f = c.frame(y[0], y[1]);
            const double e[2] = {std::cos(y[2]), std::sin(y[2])};
            V3 first{0, 0, 0}, third{0, 0, 0};
            for (int i = 0; i <= 3; ++i)
                for (int k = 0; i + k <= 3; ++k)
                    if ((i + k) % 2)
                        (i + k == 1 ? first : third) = (i + k == 1 ? first : third) + (part(f.s, i, k) + part(f.n, i, k) * sigma) * (std::pow(e[0], i) * std::pow(e[1], k));
            out[0] = dot(first, part(f.s, 1, 0)), out[1] = dot(first, part(f.s, 0, 1)), out[2] = dot(third, value(f.n));
        };
        double last = 1.0;
        for (int it = 0; it < 30; ++it) {
            double base[3], m[3][4], step[3];
            g(x, base);
            for (int k = 0; k < 3; ++k) {
                double y[3] = {x[0], x[1], x[2]}, moved[3];
                y[k] += 1e-6;
                g(y, moved);
                for (int i = 0; i < 3; ++i)
                    m[i][k] = (moved[i] - base[i]) / 1e-6;
            }
            for (int i = 0; i < 3; ++i)
                m[i][3] = -base[i];
            if (!solve(m, step))
                return false;
            last = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
            if (!(last < 0.1))
                return false;
            for (int i = 0; i < 3; ++i)
                x[i] += step[i];
            if (last < 1e-12)
                return true;
        }
        double base[3];
        g(x, base);
        return last < 1e-9 && std::abs(base[0]) + std::abs(base[1]) + std::abs(base[2]) < 1e-11;
    }
};

/// The quintic through values and first derivatives at evenly spaced parameters, its second derivatives the five point differences of the first.
template <class Value>
std::vector<Value> second(const std::vector<Value>& d, double h, const Value* before = nullptr) {
    const int n = int(d.size()) - 1;
    std::vector<Value> out(n + 1);
    const auto at = [&](int i) { return i < 0 ? before[-i - 1] : d[i]; };
    for (int i = 0; i <= n; ++i) {
        const int lo = before ? std::min(i - 2, n - 4) : std::clamp(i - 2, 0, n - 4), k = i - lo;
        static const double w[5][5] = {{-25, 48, -36, 16, -3}, {-3, -10, 18, -6, 1}, {1, -8, 0, 8, -1}, {-1, 6, -18, 10, 3}, {3, -16, 36, -48, 25}};
        out[i] = at(lo) * (w[k][0] / (12 * h));
        for (int z = 1; z < 5; ++z)
            out[i] = out[i] + at(lo + z) * (w[k][z] / (12 * h));
    }
    return out;
}

/// The folds of one side's offset at one end, or a throw where one is not of the kind a Notch describes.
std::vector<Notch> notches(const Carried& c, double r, int end, int side, double from, double to, double fit) {
    const Fold fold{c, side == 0 ? r : -r, end == 0 ? from : to, end == 0 ? 1.0 : -1.0};
    const double at = fold.at, inward = fold.inward, sigma = fold.sigma;
    const int steps = 1440;
    const auto g = [&](double theta) { return regular(c.frame(theta, at), sigma); };
    std::vector<double> roots;
    double before = g(0.0);
    for (int i = 1; i <= steps; ++i) {
        const double now = g(2 * PI * i / steps);
        if ((before > 0) != (now > 0)) {
            double lo = 2 * PI * (i - 1) / steps, hi = 2 * PI * i / steps;
            for (int k = 0; k < 60; ++k)
                ((g(0.5 * (lo + hi)) > 0) == (before > 0) ? lo : hi) = 0.5 * (lo + hi);
            roots.push_back(0.5 * (lo + hi));
        }
        before = now;
    }
    require(roots.size() % 2 == 0 && (!roots.empty() || g(0.0) > 0), FOLDED);
    std::vector<Notch> out;
    if (g(0.0) <= 0 && !roots.empty()) {
        roots.push_back(roots.front() + 2 * PI);
        roots.erase(roots.begin());
    }
    for (size_t stretch = 0; stretch + 1 < roots.size(); stretch += 2) {
        const double u1 = roots[stretch], u2 = roots[stretch + 1], middle = 0.5 * (u1 + u2);
        require(u2 - u1 < 1.0, FOLDED);
        // At the middle of the stretch the offset dips inside the torus from its rim and comes out where the torus cuts it.
        const auto depth = [&](double t, double& phi) {
            for (int it = 0; it < 30; ++it) {
                const auto y = c.derivatives(phi, at);
                const V3 w = y[0] - fold.offset(middle, t);
                const double step = -dot(w, y[1]) / (dot(y[1], y[1]) - dot(w, y[3]) * c.radius);
                phi += step;
                if (std::abs(step) < 1e-15)
                    break;
            }
            const Carried::Frame f = c.frame(middle, t);
            const V3 w = c.derivatives(phi, at)[0] - value(f.s);
            return dot(w, w) - 2 * sigma * dot(w, value(f.n));
        };
        double in = 0.0, outside = 0.0;
        for (double h = 1e-4 * (to - from); h < to - from && outside == 0.0; h *= 1.25) {
            double p = middle;
            (depth(at + inward * h, p) < 0 ? in : outside) = h;
        }
        require(in > 0.0 && outside > in, FOLDED);
        for (int k = 0; k < 60; ++k) {
            double p = middle;
            (depth(at + inward * 0.5 * (in + outside), p) < 0 ? in : outside) = 0.5 * (in + outside);
        }
        double start[3] = {middle, at + inward * 0.5 * (in + outside), middle};
        depth(start[1], start[2]);
        require(fold.cut(start, 0), FOLDED);
        // The whole cut, both ways from there to the rim: by steps along its tangent in (theta, t, phi), each brought back onto it square to the step.
        const double ds = (u2 - u1) / 400;
        std::array<std::vector<std::array<double, 3>>, 2> way;
        for (int dir = 0; dir < 2; ++dir) {
            double x[3] = {start[0], start[1], start[2]}, tangent[3] = {dir == 0 ? 1.0 : -1.0, 0.0, 0.0};
            for (int k = 0; k < 4000 && (x[1] - at) * inward > 0; ++k) {
                way[dir].push_back({x[0], x[1], x[2]});
                double f[2], j[2][3];
                fold.on_torus(x, f, j);
                double t3[3] = {j[0][1] * j[1][2] - j[0][2] * j[1][1], j[0][2] * j[1][0] - j[0][0] * j[1][2], j[0][0] * j[1][1] - j[0][1] * j[1][0]};
                const double size = std::sqrt(t3[0] * t3[0] + t3[1] * t3[1] + t3[2] * t3[2]) * (t3[0] * tangent[0] + t3[1] * tangent[1] + t3[2] * tangent[2] < 0 ? -1.0 : 1.0);
                require(std::abs(size) > 1e-300, FOLDED);
                for (int i = 0; i < 3; ++i)
                    tangent[i] = t3[i] / size, x[i] += ds * tangent[i];
                for (int it = 0; it < 20; ++it) {
                    fold.on_torus(x, f, j);
                    double m[3][4] = {{j[0][0], j[0][1], j[0][2], -f[0]}, {j[1][0], j[1][1], j[1][2], -f[1]}, {tangent[0], tangent[1], tangent[2], 0.0}}, step[3];
                    require(solve(m, step), FOLDED);
                    for (int i = 0; i < 3; ++i)
                        x[i] += step[i];
                    if (std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1e-12)
                        break;
                }
            }
            require((way[dir].back()[1] - at) * inward < 4 * ds && way[dir].size() > 8, FOLDED);
        }
        std::vector<std::array<double, 3>> loop(way[1].rbegin(), way[1].rend());
        loop.insert(loop.end(), way[0].begin() + 1, way[0].end());
        if (std::abs(loop.front()[0] - u2) < std::abs(loop.front()[0] - u1))
            std::reverse(loop.begin(), loop.end());
        require(std::abs(loop.front()[0] - u1) < 8 * ds && std::abs(loop.back()[0] - u2) < 8 * ds, FOLDED);
        // Q, where the cut passes through the offset's own rim: the offset meets itself there, a point of the rim and a point inside.
        std::vector<double> beyond(loop.size());
        for (size_t i = 0; i < loop.size(); ++i)
            beyond[i] = fold.beyond_rim(loop[i].data());
        std::vector<size_t> through;
        for (size_t i = 8; i + 9 < loop.size(); ++i)
            if ((beyond[i] > 0) != (beyond[i + 1] > 0) && std::abs(beyond[i]) < 1.0)
                through.push_back(i);
        require(through.size() == 1, FOLDED);
        const size_t iq = through[0];
        Notch notch;
        notch.end = end, notch.side = side;
        double q[3] = {loop[iq][2], loop[iq][0], loop[iq][1]}; // the rim's angle, then the inside point
        for (int it = 0;; ++it) {
            require(it < 30, FOLDED);
            V3 da[5], db[5];
            const V3 gap = fold.offset(q[1], q[2], db) - fold.offset(q[0], at, da);
            double m[3][4], step[3];
            for (int i = 0; i < 3; ++i)
                m[i][0] = -da[0][i], m[i][1] = db[0][i], m[i][2] = db[1][i], m[i][3] = -gap[i];
            const bool solve_ok = solve(m, step);
            const double sn = solve_ok ? std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) : 1.0;
            require(solve_ok && sn < 0.1, FOLDED);
            for (int i = 0; i < 3; ++i)
                q[i] += step[i];
            if (sn < 1e-13 || (it == 29 && sn < 1e-10 && norm(gap) < 1e-12))
                break;
        }
        // The kept part of the cut lies on the half of the tube that closes the end: from Q to the end W of the loop on that side.
        const bool onward = (beyond[iq + 1] > 0) == (sigma > 0);
        for (size_t i = 8; i + 9 < loop.size(); ++i)
            require(i == iq || ((beyond[i + 1] > 0) == (sigma > 0)) == (onward == (i > iq)), FOLDED);
        notch.ua = q[0], notch.uw = onward ? u2 : u1;
        require(std::abs(notch.uw - notch.ua) > 16 * ds && (notch.ua < u1) == onward && (notch.ua > u2) == !onward, FOLDED);
        // The cut from Q to W at adaptive steps of the torus's angle (keeping the last 4 spans at W uniform for its 6-point derivative), and three steps on past W.
        const std::vector<std::array<double, 3>> kept = onward ? std::vector<std::array<double, 3>>(loop.begin() + iq, loop.end()) : std::vector<std::array<double, 3>>(loop.rbegin() + (loop.size() - 1 - iq), loop.rend());
        for (size_t i = 0; i + 1 < kept.size(); ++i)
            require((kept[i + 1][2] > kept[i][2]) == (notch.uw > notch.ua), FOLDED);
        std::vector<NurbsCurve> made;
        std::vector<double> phis;
        for (int i = 0; i <= 64; ++i)
            phis.push_back(i == 64 ? notch.uw : notch.ua + (notch.uw - notch.ua) * i / 64);
        for (int round = 0;; ++round) {
            require(round < 18 && phis.size() <= 1024, FOLDED);
            const int n = int(phis.size()) - 1;
            const double sgn = notch.uw > notch.ua ? 1.0 : -1.0, h_end = phis[n] - phis[n - 1];
            std::vector<std::array<double, 2>> p(n + 4), d(n + 4), d2(n + 1);
            bool ok = true;
            size_t z = 0;
            for (int i = 0; i <= n + 3 && ok; ++i) {
                const double phi_i = i <= n ? phis[i] : notch.uw + h_end * (i - n);
                double x[3] = {0.0, 0.0, phi_i}, slope[2] = {0.0, 0.0};
                if (i == 0)
                    x[0] = q[1], x[1] = q[2];
                else if (i == n) {
                    p[i] = {notch.uw, at};
                    continue;
                } else if (i > n) {
                    const double step_p = i == n + 1 ? h_end : h_end;
                    x[0] = p[i - 1][0] + step_p * d[i == n + 1 ? n - 1 : i - 1][0];
                    x[1] = p[i - 1][1] + step_p * d[i == n + 1 ? n - 1 : i - 1][1];
                } else {
                    while (z + 2 < kept.size() && (kept[z + 1][2] - x[2]) * sgn < 0)
                        ++z;
                    const double f = (x[2] - kept[z][2]) / (kept[z + 1][2] - kept[z][2]);
                    x[0] = kept[z][0] + (kept[z + 1][0] - kept[z][0]) * f, x[1] = kept[z][1] + (kept[z + 1][1] - kept[z][1]) * f;
                }
                ok = fold.cut(x, 2, slope) && ((x[1] - at) * inward > 0) == (i < n) && std::abs(x[1] - at) > 1e-9;
                p[i] = {x[0], x[1]}, d[i] = {slope[0], slope[1]};
                if (ok && i < n) {
                    const double eps = 1e-6 * sgn;
                    double xm[3] = {x[0] - eps * slope[0], x[1] - eps * slope[1], phi_i - eps}, xp[3] = {x[0] + eps * slope[0], x[1] + eps * slope[1], phi_i + eps};
                    double sm[2] = {}, sp[2] = {};
                    ok = fold.cut(xm, 2, sm) && fold.cut(xp, 2, sp);
                    d2[i] = {(sp[0] - sm[0]) / (2 * eps), (sp[1] - sm[1]) / (2 * eps)};
                }
            }
            require(ok, FOLDED);
            for (int zc = 0; zc < 2; ++zc) {
                d[n][zc] = (d[n - 3][zc] - 6 * d[n - 2][zc] + 15 * d[n - 1][zc] + 15 * d[n + 1][zc] - 6 * d[n + 2][zc] + d[n + 3][zc]) / 20;
                d2[n][zc] = (d[n - 2][zc] - 8 * d[n - 1][zc] + 8 * d[n + 1][zc] - d[n + 2][zc]) / (12 * h_end);
            }
            std::vector<nurbs_hermite::QuinticSpan> world(n), flat(n);
            const auto jet = [&](int i, Point& uv, Vector& uv1, Vector& uv2, Point& x, Vector& x1, Vector& x2) {
                V3 dd[5];
                x = pt(fold.offset(p[i][0], p[i][1], dd));
                const double a = d[i][0] * sgn, bq = d[i][1] * sgn, a2 = d2[i][0], b2 = d2[i][1];
                x1 = vec(dd[0] * a + dd[1] * bq);
                x2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2);
                uv = Point(p[i][0], p[i][1], 0), uv1 = Vector(a, bq, 0), uv2 = Vector(a2, b2, 0);
            };
            std::vector<char> split(n, 0);
            for (int i = 0; i < n; ++i) {
                const double hi = phis[i + 1] - phis[i], ds_i = std::abs(hi);
                nurbs_hermite::QuinticSpan &w = world[i], &f = flat[i];
                w.first = f.first = std::abs(phis[i] - notch.ua), w.last = f.last = i + 1 == n ? std::abs(notch.uw - notch.ua) : std::abs(phis[i + 1] - notch.ua);
                jet(i, f.start, f.start_derivative, f.start_second, w.start, w.start_derivative, w.start_second);
                jet(i + 1, f.end, f.end_derivative, f.end_second, w.end, w.end_derivative, w.end_second);
                double x[3] = {0.5 * (p[i][0] + p[i + 1][0]) + (d[i][0] - d[i + 1][0]) * (5 * hi / 32) + (d2[i][0] + d2[i + 1][0]) * (hi * hi / 64),
                               0.5 * (p[i][1] + p[i + 1][1]) + (d[i][1] - d[i + 1][1]) * (5 * hi / 32) + (d2[i][1] + d2[i + 1][1]) * (hi * hi / 64),
                               0.5 * (phis[i] + phis[i + 1])};
                const V3 guess = fold.offset(x[0], x[1]);
                const double err = fold.cut(x, 2) ? norm(fold.offset(x[0], x[1]) - guess) : 1.0;
                if (err > fit && ds_i > 1e-7)
                    split[i] = 1;
                else
                    require(err <= 10 * fit, FOLDED);
            }
            if (std::find(split.begin(), split.end(), 1) != split.end()) {
                // If any of the last 4 uniform end spans splits, split all 4 so the 6-point stencil at W stays uniform.
                if (split[n - 1] || split[n - 2] || split[n - 3] || split[n - 4])
                    split[n - 1] = split[n - 2] = split[n - 3] = split[n - 4] = 1;
                std::vector<double> next_phis;
                for (int i = 0; i < n; ++i) {
                    next_phis.push_back(phis[i]);
                    if (split[i])
                        next_phis.push_back(0.5 * (phis[i] + phis[i + 1]));
                }
                next_phis.push_back(phis[n]);
                phis = std::move(next_phis);
                continue;
            }
            made = {nurbs_hermite::quintic(world), nurbs_hermite::quintic(flat)};
            notch.k.assign(p.begin(), p.begin() + n + 1);
            const int nlift = std::max(64, n);
            for (int i = 0; i <= nlift; ++i) {
                const double s_val = std::abs(notch.uw - notch.ua) * i / nlift;
                const Point uv = made[1].point_at(s_val);
                const double x[3] = {uv[0], uv[1], notch.ua + sgn * s_val};
                notch.lift.push_back(i == nlift ? (sigma > 0 ? 0.0 : PI) : fold.beyond_rim(x) + (sigma > 0 ? 0.0 : PI));
            }
            break;
        }
        // The crease from Q down to the swallowtail point at even steps of rho.
        const double rho_q = 0.5 * std::hypot(q[1] - q[0], q[2] - at);
        for (int n = 16;; n *= 2) {
            require(rho_q / n > 1e-3, FOLDED);
            const double h = rho_q / n;
            std::vector<std::array<double, 3>> x(n + 1), d(n + 1);
            x[n] = {0.5 * (q[0] + q[1]), 0.5 * (at + q[2]), std::atan2(q[2] - at, q[1] - q[0])};
            bool ok = true;
            for (int i = n; i >= 1 && ok; --i) {
                if (i < n)
                    for (int z = 0; z < 3; ++z)
                        x[i][z] = x[i + 1][z] - h * d[i + 1][z];
                ok = fold.crease(h * i, x[i].data(), d[i].data());
            }
            require(ok, FOLDED);
            for (int z = 0; z < 3; ++z)
                x[0][z] = (4 * x[1][z] - x[2][z]) / 3;
            require(fold.swallowtail(x[0].data()) && std::hypot(x[0][0] - x[1][0], x[0][1] - x[1][1]) < h, FOLDED);
            d[0] = {0.0, 0.0, 0.0};
            struct Three {
                std::array<double, 3> v;
                Three operator*(double f) const { return {{v[0] * f, v[1] * f, v[2] * f}}; }
                Three operator+(const Three& o) const { return {{v[0] + o.v[0], v[1] + o.v[1], v[2] + o.v[2]}}; }
            };
            std::vector<Three> firsts;
            for (int i = 0; i <= n; ++i)
                firsts.push_back({d[i]});
            const Three mirrored[2] = {firsts[1] * -1.0, firsts[2] * -1.0}; // the center and the angle are even in rho
            const std::vector<Three> seconds = second(firsts, h, mirrored);
            // One side's point and its two derivatives by rho, in (theta, t) and in space.
            const auto jet = [&](int i, double sign, Point& uv, Vector& uv1, Vector& uv2, Point& w, Vector& w1, Vector& w2) {
                const double rho = h * i, e[2] = {std::cos(x[i][2]), std::sin(x[i][2])}, t[2] = {-e[1], e[0]}, s1 = d[i][2], s2 = seconds[i].v[2];
                double p[2], p1[2], p2[2];
                for (int z = 0; z < 2; ++z) {
                    p[z] = x[i][z] + sign * rho * e[z];
                    p1[z] = d[i][z] + sign * (e[z] + rho * t[z] * s1);
                    p2[z] = seconds[i].v[z] + sign * (2 * t[z] * s1 + rho * (t[z] * s2 - e[z] * s1 * s1));
                }
                V3 dd[5];
                w = pt(fold.offset(p[0], p[1], dd));
                w1 = vec(dd[0] * p1[0] + dd[1] * p1[1]);
                w2 = vec(dd[2] * (p1[0] * p1[0]) + dd[3] * (2 * p1[0] * p1[1]) + dd[4] * (p1[1] * p1[1]) + dd[0] * p2[0] + dd[1] * p2[1]);
                uv = Point(p[0], p[1], 0), uv1 = Vector(p1[0], p1[1], 0), uv2 = Vector(p2[0], p2[1], 0);
            };
            std::vector<nurbs_hermite::QuinticSpan> world(n), flat_a(n), flat_b(n);
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                Point unused;
                Vector unused1, unused2;
                world[i].first = flat_a[i].first = flat_b[i].first = h * i, world[i].last = flat_a[i].last = flat_b[i].last = i + 1 == n ? rho_q : h * (i + 1);
                jet(i, 1.0, flat_b[i].start, flat_b[i].start_derivative, flat_b[i].start_second, world[i].start, world[i].start_derivative, world[i].start_second);
                jet(i + 1, 1.0, flat_b[i].end, flat_b[i].end_derivative, flat_b[i].end_second, world[i].end, world[i].end_derivative, world[i].end_second);
                jet(i, -1.0, flat_a[i].start, flat_a[i].start_derivative, flat_a[i].start_second, unused, unused1, unused2);
                jet(i + 1, -1.0, flat_a[i].end, flat_a[i].end_derivative, flat_a[i].end_second, unused, unused1, unused2);
                double mid[3];
                for (int z = 0; z < 3; ++z)
                    mid[z] = 0.5 * (x[i][z] + x[i + 1][z]) + (d[i][z] - d[i + 1][z]) * (5 * h / 32) + (seconds[i].v[z] + seconds[i + 1].v[z]) * (h * h / 64);
                const double rho = h * (i + 0.5);
                const V3 guess = fold.offset(mid[0] + rho * std::cos(mid[2]), mid[1] + rho * std::sin(mid[2]));
                worst = std::max(worst, fold.crease(rho, mid) ? norm(fold.offset(mid[0] + rho * std::cos(mid[2]), mid[1] + rho * std::sin(mid[2])) - guess) : 1.0);
            }
            if (worst > 10 * fit && rho_q / (2 * n) > 1e-3)
                continue;
            require(worst <= 10 * fit, FOLDED);
            made.push_back(nurbs_hermite::quintic(world));
            made.push_back(nurbs_hermite::quintic(flat_a));
            made.push_back(nurbs_hermite::quintic(flat_b));
            for (int i = 0; i <= n; ++i) {
                notch.a.push_back({x[i][0] - h * i * std::cos(x[i][2]), x[i][1] - h * i * std::sin(x[i][2])});
                notch.b.push_back({x[i][0] + h * i * std::cos(x[i][2]), x[i][1] + h * i * std::sin(x[i][2])});
            }
            break;
        }
        for (const NurbsCurve& curve : made)
            require(curve.is_valid(), FOLDED);
        notch.world_k = made[0], notch.flat_k = Curve2d(made[1]), notch.world_c = made[2], notch.flat_a = Curve2d(made[3]), notch.flat_b = Curve2d(made[4]);
        notch.outline.assign(notch.a.rbegin(), notch.a.rend());
        notch.outline.insert(notch.outline.end(), notch.b.begin() + 1, notch.b.end());
        notch.outline.insert(notch.outline.end(), notch.k.begin() + 1, notch.k.end());
        out.push_back(notch);
    }
    return out;
}
std::vector<brep_make::Use> turned(std::vector<brep_make::Use> uses) {
    std::reverse(uses.begin(), uses.end());
    for (brep_make::Use& use : uses) {
        use.orientation = use.orientation == F ? R : F;
        std::swap(use.from, use.to);
    }
    return uses;
}

/// Fit an offset patch S + sr * n over [u_nodes.front(), u_nodes.back()] x [t_nodes.front(), t_nodes.back()], refining u_nodes and t_nodes until midpoint error <= 0.5 * fit.
void refine_grid(const Carried& c, const std::vector<double>& srs, double fit, std::vector<double>& un, std::vector<double>& tn, bool periodic_u, std::vector<Carried::Frame>& frames, const std::function<bool(int, double, double)>& skip = {}) {
    for (int round = 0;; ++round) {
        require(round < 24 && un.size() <= 1024 && tn.size() <= 4096, "not built: brep_sweep::tumble: the envelope did not fit a spline within the tolerance");
        const int na = int(un.size()) - 1, nv = int(tn.size()) - 1, nu_eval = periodic_u ? na : na + 1;
        frames.assign(size_t(nu_eval) * (nv + 1), {});
        for (int a = 0; a < nu_eval; ++a)
            for (int bq = 0; bq <= nv; ++bq)
                frames[size_t(a) * (nv + 1) + bq] = c.frame(un[a], tn[bq]);
        std::vector<char> split_u(na, 0), split_t(nv, 0);
        const auto offset = [&](double u, double v, double sr) {
            const auto d = c.derivatives(u, v);
            const V3 nn = cross(d[1], d[2]);
            return d[0] + nn * (sr / norm(nn));
        };
        const auto jet = [&](int a, int bq, double sr, int i, int j) {
            const Carried::Frame& f = frames[size_t(periodic_u ? (a % na) : a) * (nv + 1) + bq];
            return V3{f.s[0].c[i][j] + sr * f.n[0].c[i][j], f.s[1].c[i][j] + sr * f.n[1].c[i][j], f.s[2].c[i][j] + sr * f.n[2].c[i][j]};
        };
        for (int s_idx = 0; s_idx < int(srs.size()); ++s_idx) {
            const double sr = srs[s_idx];
            for (int a = 0; a < na; ++a)
                for (int bq = 0; bq <= nv && !split_u[a]; ++bq) {
                    const double um = 0.5 * (un[a] + un[a + 1]);
                    if (skip && skip(s_idx, un[a], tn[bq]) && skip(s_idx, um, tn[bq]) && skip(s_idx, un[a + 1], tn[bq]))
                        continue;
                    const double h = un[a + 1] - un[a];
                    const V3 mid = (jet(a, bq, sr, 0, 0) + jet(a + 1, bq, sr, 0, 0)) * 0.5 + (jet(a, bq, sr, 1, 0) - jet(a + 1, bq, sr, 1, 0)) * (5.0 * h / 32.0) + (jet(a, bq, sr, 2, 0) + jet(a + 1, bq, sr, 2, 0)) * (h * h / 32.0);
                    split_u[a] = norm(mid - offset(um, tn[bq], sr)) > 0.5 * fit;
                }
            for (int bq = 0; bq < nv; ++bq)
                for (int a = 0; a < nu_eval && !split_t[bq]; ++a) {
                    const double vm = 0.5 * (tn[bq] + tn[bq + 1]);
                    if (skip && skip(s_idx, un[a], tn[bq]) && skip(s_idx, un[a], vm) && skip(s_idx, un[a], tn[bq + 1]))
                        continue;
                    const double h = tn[bq + 1] - tn[bq];
                    const V3 mid = (jet(a, bq, sr, 0, 0) + jet(a, bq + 1, sr, 0, 0)) * 0.5 + (jet(a, bq, sr, 0, 1) - jet(a, bq + 1, sr, 0, 1)) * (5.0 * h / 32.0) + (jet(a, bq, sr, 0, 2) + jet(a, bq + 1, sr, 0, 2)) * (h * h / 32.0);
                    split_t[bq] = norm(mid - offset(un[a], vm, sr)) > 0.5 * fit;
                }
        }
        if (std::find(split_u.begin(), split_u.end(), 1) == split_u.end() && std::find(split_t.begin(), split_t.end(), 1) == split_t.end())
            break;
        std::vector<double> nu, nt;
        for (int a = 0; a <= na; ++a) {
            nu.push_back(un[a]);
            if (a < na && split_u[a])
                nu.push_back(0.5 * (un[a] + un[a + 1]));
        }
        for (int bq = 0; bq <= nv; ++bq) {
            nt.push_back(tn[bq]);
            if (bq < nv && split_t[bq])
                nt.push_back(0.5 * (tn[bq] + tn[bq + 1]));
        }
        un = nu, tn = nt;
    }
}

/// When the inner tube fills across the middle of the roll, one offset stays regular over the whole sweep while only a D-shaped lens of the other survives against each end torus.
BRep tumble_lenses(const Carried& c, double major, double r, double from, double to, double speed, double tolerance) {
    const double rho = 1.1 * r, delta = 0.2 * r, fit = 0.01 * tolerance, ends[2] = {from, to};
    const int nth = std::max(16, int(std::ceil(2 * PI * major / delta))), nt = std::max(4, int(std::ceil(speed * (to - from) / delta)));
    require(double(nth) * nt < 6e6, "not built: brep_sweep::tumble cannot verify so thin a tube over so long a path");
    int outer_side = -1;
    for (int side = 0; side < 2 && outer_side < 0; ++side) {
        bool ok = true;
        const double sigma = side == 0 ? r : -r;
        for (int i = 0; i < 96 && ok; ++i)
            for (int j = 0; j <= 64 && ok; ++j)
                ok = regular(c.frame(2 * PI * i / 96, from + (to - from) * j / 64), sigma) > 1e-2;
        if (ok)
            outer_side = side;
    }
    require(outer_side >= 0, FOLDED);
    const int inner_side = 1 - outer_side;
    const double outer_sr = outer_side == 0 ? r : -r, sigma = inner_side == 0 ? r : -r;

    struct Lens {
        double u1 = 0.0, u2 = 0.0; // kept regular rim stretch [u1, u2]; back cut runs phi in [u2, u1 + 2*PI]
        double phi_mid = 0.0, u_mid = 0.0, t_mid = 0.0, w_mid = 0.0;
        double t_ext = 0.0;
        std::vector<std::array<double, 2>> k;
        std::vector<double> lift;
        NurbsCurve world_k0, world_k1, rim_curve, slit_curve;
        Curve2d flat_k0, flat_k1;
        std::array<NurbsSurface, 2> half;
    };
    std::array<Lens, 2> lenses;
    for (int e = 0; e < 2; ++e) {
        const Fold fold{c, sigma, ends[e], e == 0 ? 1.0 : -1.0};
        const double at = fold.at, inward = fold.inward;
        const int steps = 2880;
        const auto g = [&](double theta) { return regular(c.frame(theta, at), sigma); };
        std::vector<double> roots;
        double before = g(0.0);
        for (int i = 1; i <= steps; ++i) {
            const double now = g(2 * PI * i / steps);
            if ((before > 0) != (now > 0)) {
                double lo = 2 * PI * (i - 1) / steps, hi = 2 * PI * i / steps;
                for (int k = 0; k < 60; ++k)
                    ((g(0.5 * (lo + hi)) > 0) == (before > 0) ? lo : hi) = 0.5 * (lo + hi);
                roots.push_back(0.5 * (lo + hi));
            }
            before = now;
        }
        require(roots.size() >= 2 && roots.size() % 2 == 0, FOLDED);
        if (g(0.0) > 0) {
            roots.push_back(roots.front() + 2 * PI);
            roots.erase(roots.begin());
        }
        // Now (roots[2*m], roots[2*m+1]) are the regular stretches where g > 0.
        bool found = false;
        for (size_t s_idx = 0; s_idx + 1 < roots.size(); s_idx += 2) {
            const double u1 = roots[s_idx], u2 = roots[s_idx + 1], middle = 0.5 * (u1 + u2);
            if (!(u2 - u1 > 0.2 && u2 - u1 < 2 * PI - 0.2))
                continue;
            const auto depth = [&](double t, double& phi) {
                const V3 target = fold.offset(middle, t);
                double best_d2 = 1e300, best_phi = phi;
                for (int m = 0; m < 72; ++m) {
                    const double cand = u2 + (u1 + 2 * PI - u2) * (m + 0.5) / 72;
                    const V3 w = c.derivatives(cand, at)[0] - target;
                    const double d2 = dot(w, w);
                    if (d2 < best_d2)
                        best_d2 = d2, best_phi = cand;
                }
                phi = best_phi;
                for (int it = 0; it < 30; ++it) {
                    const auto y = c.derivatives(phi, at);
                    const V3 w = y[0] - target;
                    const double denom = dot(y[1], y[1]) - dot(w, y[3]) * c.radius;
                    if (!(std::abs(denom) > 1e-12))
                        break;
                    const double step = -dot(w, y[1]) / denom;
                    phi += step;
                    if (std::abs(step) < 1e-15)
                        break;
                }
                const Carried::Frame f = c.frame(middle, t);
                const V3 w = c.derivatives(phi, at)[0] - value(f.s);
                return dot(w, w) - 2 * sigma * dot(w, value(f.n));
            };
            // Scan inward from at: inside the kept lens depth > 0, crossing to depth < 0 where it meets the back of the end torus.
            double clear_h = 0.0, hit_h = 0.0;
            const int nscan = 128;
            for (int m = 1; m <= nscan; ++m) {
                const double h = (to - from) * m / nscan;
                double p = u2 + 0.5 * (u1 + 2 * PI - u2);
                const double dv = depth(at + inward * h, p);
                if (dv > 0.0 && hit_h == 0.0)
                    clear_h = h;
                else if (dv <= 0.0 && clear_h > 0.0) {
                    hit_h = h;
                    break;
                } else
                    break;
            }
            if (!(clear_h > 0.0 && hit_h > clear_h))
                continue;
            for (int k = 0; k < 60; ++k) {
                double p = 0.0;
                (depth(at + inward * 0.5 * (clear_h + hit_h), p) > 0.0 ? clear_h : hit_h) = 0.5 * (clear_h + hit_h);
            }
            double start[3] = {middle, at + inward * 0.5 * (clear_h + hit_h), 0.0};
            depth(start[1], start[2]);
            start[2] = u2 + std::remainder(start[2] - u2, 2 * PI);
            if (start[2] < u2)
                start[2] += 2 * PI;
            if (!(start[2] > u2 + 1e-3 && start[2] < u1 + 2 * PI - 1e-3 && fold.cut(start, 0)))
                continue;
            if (!((fold.beyond_rim(start) < 0.0) == (sigma < 0.0)))
                continue;

            // Solve evenly in phi across [u2, u1 + 2*PI] outward from the closest node to start[2], plus 3 steps past each W-endpoint.
            Lens lens;
            lens.u1 = u1, lens.u2 = u2;
            const double span_phi = u1 + 2 * PI - u2;
            bool built = false;
            for (int n = 64; n <= 1024; n *= 2) {
                const double h = span_phi / n;
                std::vector<std::array<double, 2>> p(n + 7), d(n + 7);
                const auto idx = [](int i) { return i + 3; };
                int mid_i = std::clamp(int(std::lround((start[2] - u2) / h)), 1, n - 1);
                bool ok = true;
                {
                    double x[3] = {start[0], start[1], u2 + h * mid_i}, sl[2] = {};
                    ok = fold.cut(x, 2, sl);
                    p[idx(mid_i)] = {x[0], x[1]}, d[idx(mid_i)] = {sl[0], sl[1]};
                }
                for (int dir : {1, -1}) {
                    for (int i = mid_i + dir; (dir > 0 ? i <= n + 3 : i >= -3) && ok; i += dir) {
                        if (i == 0) {
                            p[idx(0)] = {u2, at};
                            continue;
                        }
                        if (i == n) {
                            p[idx(n)] = {u1, at};
                            continue;
                        }
                        double x[3] = {0.0, 0.0, u2 + h * i}, sl[2] = {};
                        if ((dir > 0 && i == n + 1) || (dir < 0 && i == -1)) {
                            const int prev1 = i - 2 * dir, prev2 = i - 3 * dir;
                            x[0] = p[idx(i - dir)][0] + dir * h * (2 * d[idx(prev1)][0] - d[idx(prev2)][0]);
                            x[1] = p[idx(i - dir)][1] + dir * h * (2 * d[idx(prev1)][1] - d[idx(prev2)][1]);
                        } else {
                            x[0] = p[idx(i - dir)][0] + dir * h * d[idx(i - dir)][0];
                            x[1] = p[idx(i - dir)][1] + dir * h * d[idx(i - dir)][1];
                        }
                        ok = fold.cut(x, 2, sl) && ((x[1] - at) * inward > 0) == (i > 0 && i < n) && std::abs(x[1] - at) > 1e-10;
                        if (ok && i > 0 && i < n) {
                            ok = (fold.beyond_rim(x) < 0.0) == (sigma < 0.0) && regular(c.frame(x[0], x[1]), sigma) > 1e-6;
                            ok = ok && x[0] > u1 && x[0] < u2;
                        }
                        p[idx(i)] = {x[0], x[1]}, d[idx(i)] = {sl[0], sl[1]};
                    }
                }
                if (!ok)
                    break;
                for (int end_i : {0, n})
                    for (int z = 0; z < 2; ++z)
                        d[idx(end_i)][z] = (d[idx(end_i - 3)][z] - 6 * d[idx(end_i - 2)][z] + 15 * d[idx(end_i - 1)][z] + 15 * d[idx(end_i + 1)][z] - 6 * d[idx(end_i + 2)][z] + d[idx(end_i + 3)][z]) / 20;
                for (int i = 0; i < n && ok; ++i)
                    ok = p[idx(i + 1)][0] < p[idx(i)][0];
                if (!ok)
                    break;
                struct Two {
                    std::array<double, 2> v;
                    Two operator*(double f) const { return {{v[0] * f, v[1] * f}}; }
                    Two operator+(const Two& o) const { return {{v[0] + o.v[0], v[1] + o.v[1]}}; }
                };
                std::vector<Two> firsts;
                for (int i = -3; i <= n + 3; ++i)
                    firsts.push_back({d[idx(i)]});
                const std::vector<Two> seconds = second(firsts, h);
                std::vector<nurbs_hermite::QuinticSpan> world(n), flat(n);
                const auto jet = [&](int i, Point& uv, Vector& uv1, Vector& uv2, Point& x, Vector& x1, Vector& x2) {
                    V3 dd[5];
                    x = pt(fold.offset(p[idx(i)][0], p[idx(i)][1], dd));
                    const double a = d[idx(i)][0], bq = d[idx(i)][1], a2 = seconds[idx(i)].v[0], b2 = seconds[idx(i)].v[1];
                    x1 = vec(dd[0] * a + dd[1] * bq);
                    x2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2);
                    uv = Point(p[idx(i)][0], p[idx(i)][1], 0), uv1 = Vector(a, bq, 0), uv2 = Vector(a2, b2, 0);
                };
                double worst = 0.0;
                for (int i = 0; i < n; ++i) {
                    nurbs_hermite::QuinticSpan &w = world[i], &fl = flat[i];
                    w.first = fl.first = h * i, w.last = fl.last = i + 1 == n ? span_phi : h * (i + 1);
                    jet(i, fl.start, fl.start_derivative, fl.start_second, w.start, w.start_derivative, w.start_second);
                    jet(i + 1, fl.end, fl.end_derivative, fl.end_second, w.end, w.end_derivative, w.end_second);
                    double xm[3] = {0.5 * (p[idx(i)][0] + p[idx(i + 1)][0]) + (d[idx(i)][0] - d[idx(i + 1)][0]) * (5 * h / 32) + (seconds[idx(i)].v[0] + seconds[idx(i + 1)].v[0]) * (h * h / 64),
                                    0.5 * (p[idx(i)][1] + p[idx(i + 1)][1]) + (d[idx(i)][1] - d[idx(i + 1)][1]) * (5 * h / 32) + (seconds[idx(i)].v[1] + seconds[idx(i + 1)].v[1]) * (h * h / 64),
                                    u2 + h * (i + 0.5)};
                    const V3 guess = fold.offset(xm[0], xm[1]);
                    worst = std::max(worst, fold.cut(xm, 2) ? norm(fold.offset(xm[0], xm[1]) - guess) : 1.0);
                }
                if (worst > fit)
                    continue;
                const NurbsCurve wk = nurbs_hermite::quintic(world), fk = nurbs_hermite::quintic(flat);
                require(wk.is_valid() && fk.is_valid(), FOLDED);
                // Pick a split node near n/2 whose angles avoid quarter boundaries 0, PI/2, PI, 3*PI/2.
                int split_i = n / 2;
                for (int off = 0; off < n / 4; ++off) {
                    const int cand = n / 2 + (off % 2 ? -off : off);
                    const double pc = u2 + h * cand, uc = p[idx(cand)][0];
                    if (std::abs(std::remainder(pc, PI / 2)) > 1e-2 && std::abs(std::remainder(uc, PI / 2)) > 1e-2) {
                        split_i = cand;
                        break;
                    }
                }
                const double s_split = h * split_i;
                lens.phi_mid = u2 + s_split;
                lens.u_mid = p[idx(split_i)][0], lens.t_mid = p[idx(split_i)][1];
                const double xm_split[3] = {lens.u_mid, lens.t_mid, lens.phi_mid};
                lens.w_mid = fold.beyond_rim(xm_split) + (sigma > 0 ? 0.0 : PI);
                lens.world_k0 = wk, lens.world_k1 = wk;
                NurbsCurve fk0 = fk, fk1 = fk;
                require(lens.world_k0.trim(0.0, s_split) && lens.world_k1.trim(s_split, span_phi) && fk0.trim(0.0, s_split) && fk1.trim(s_split, span_phi), FOLDED);
                lens.flat_k0 = Curve2d(fk0), lens.flat_k1 = Curve2d(fk1);
                lens.k.clear();
                lens.lift.clear();
                lens.t_ext = at;
                for (int i = 0; i <= n; ++i) {
                    lens.k.push_back(p[idx(i)]);
                    lens.t_ext = e == 0 ? std::max(lens.t_ext, p[idx(i)][1]) : std::min(lens.t_ext, p[idx(i)][1]);
                    const double xi[3] = {p[idx(i)][0], p[idx(i)][1], u2 + h * i};
                    lens.lift.push_back(i == 0 || i == n ? (sigma > 0 ? 0.0 : PI) : fold.beyond_rim(xi) + (sigma > 0 ? 0.0 : PI));
                }
                built = true;
                break;
            }
            if (built) {
                require(!found, FOLDED);
                lenses[e] = std::move(lens);
                found = true;
            }
        }
        require(found, FOLDED);
    }

    // Verify reach on the outer offset, on both lenses, and on the kept parts of the end tori, and verify that the rest of the inner offset is buried inside the solid.
    const auto in_lens = [&](int e, double theta, double t, double margin_t) {
        const Lens& l = lenses[e];
        const double u = l.u1 + std::remainder(theta - l.u1, 2 * PI) + (std::remainder(theta - l.u1, 2 * PI) < 0 ? 2 * PI : 0.0);
        if (!(u > l.u1 && u < l.u2))
            return false;
        // lens.k[i][0] decreases monotonically from u2 (i=0) to u1 (i=n).
        size_t lo = 0, hi = l.k.size() - 1;
        while (lo + 1 < hi) {
            const size_t mid = (lo + hi) / 2;
            (l.k[mid][0] > u ? lo : hi) = mid;
        }
        const double f = (u - l.k[lo][0]) / (l.k[hi][0] - l.k[lo][0]);
        const double t_cut = l.k[lo][1] + (l.k[hi][1] - l.k[lo][1]) * f;
        return e == 0 ? (t < t_cut + margin_t) : (t > t_cut - margin_t);
    };
    {
        std::vector<V3> s(size_t(nth) * (nt + 1)), n(s.size()), out(s.size());
        V3 lo{1e300, 1e300, 1e300};
        for (int i = 0; i < nth; ++i)
            for (int j = 0; j <= nt; ++j) {
                const auto d = c.derivatives(2 * PI * i / nth, from + (to - from) * j / nt);
                const size_t k = size_t(i) * (nt + 1) + j;
                s[k] = d[0];
                const V3 nn = cross(d[1], d[2]);
                n[k] = nn * (1.0 / norm(nn));
                out[k] = cross(n[k], d[1]) * ((j == 0 ? -1.0 : 1.0) / norm(d[1]));
                for (int a = 0; a < 3; ++a)
                    lo[a] = std::min(lo[a], d[0][a]);
            }
        const auto cell = [&](const V3& p, int a) { return std::int64_t(std::floor((p[a] - lo[a]) / rho)) + 1; };
        const auto key = [](std::int64_t x, std::int64_t y, std::int64_t z) { return std::uint64_t(x) << 42 | std::uint64_t(y) << 21 | std::uint64_t(z); };
        std::vector<std::pair<std::uint64_t, std::uint32_t>> cells(s.size());
        for (size_t k = 0; k < s.size(); ++k)
            cells[k] = {key(cell(s[k], 0), cell(s[k], 1), cell(s[k], 2)), std::uint32_t(k)};
        std::sort(cells.begin(), cells.end());
        const auto close = [&](size_t a, size_t k) {
            const double ua = 2 * PI * (a / (nt + 1)) / nth, ub = ua + std::remainder(2 * PI * (k / (nt + 1)) / nth - ua, 2 * PI), ta = from + (to - from) * (a % (nt + 1)) / nt, tb = from + (to - from) * (k % (nt + 1)) / nt;
            double length = 0.0;
            V3 last = s[a];
            for (int i = 1; i <= 8; ++i) {
                const V3 next = c.at(ua + (ub - ua) * i / 8, ta + (tb - ta) * i / 8);
                length += norm(next - last), last = next;
            }
            return length < 3.0 * r;
        };
        const auto empty_r = [&](const V3& y, double rad2, bool beside, size_t self) {
            const std::int64_t cx = cell(y, 0), cy = cell(y, 1), cz = cell(y, 2);
            for (std::int64_t x = cx - 1; x <= cx + 1; ++x)
                for (std::int64_t yy = cy - 1; yy <= cy + 1; ++yy)
                    for (std::int64_t z = cz - 1; z <= cz + 1; ++z) {
                        if (x < 0 || yy < 0 || z < 0)
                            continue;
                        const std::uint64_t want = key(x, yy, z);
                        for (auto it = std::lower_bound(cells.begin(), cells.end(), std::pair<std::uint64_t, std::uint32_t>{want, 0}); it != cells.end() && it->first == want; ++it) {
                            const V3 d = s[it->second] - y;
                            if (dot(d, d) < rad2 && (beside ? it->second != self : !close(self, it->second)))
                                return false;
                        }
                    }
            return true;
        };
        const double margin_t = 2.5 * (to - from) / nt;
        for (size_t k = 0; k < s.size(); ++k) {
            const int j = int(k % (nt + 1)), e = j == 0 ? 0 : 1;
            const double theta = 2 * PI * (k / (nt + 1)) / nth, t = from + (to - from) * j / nt;
            const Carried::Frame f = c.frame(theta, t);
            require(f.area > 1e-6 * major * speed && regular(f, outer_sr) > 1e-3, FOLDED);
            const V3 n_out = n[k] * (outer_side == 0 ? 1.0 : -1.0), n_in = n_out * -1.0;
            if (j != 0 && j != nt) {
                require(empty_r(s[k] + n_out * rho, rho * rho * (1.0 - 1e-9), false, k), THROUGH);
                if (in_lens(0, theta, t, -margin_t) || in_lens(1, theta, t, -margin_t)) {
                    require(regular(f, sigma) > 1e-4, FOLDED);
                    require(empty_r(s[k] + n_in * r, r * r * (1.0 - 5e-4), true, k), THROUGH);
                } else if (!in_lens(0, theta, t, margin_t) && !in_lens(1, theta, t, margin_t)) {
                    require(!empty_r(s[k] + n_in * r, r * r * (1.0 + 5e-3), true, k), FOLDED);
                }
                continue;
            }
            const Lens& l = lenses[e];
            double u_back = l.u2 + std::remainder(theta - l.u2, 2 * PI);
            if (u_back < l.u2)
                u_back += 2 * PI;
            double low = -1.0, high = 4.0;
            if (u_back > l.u2 && u_back < l.u1 + 2 * PI) {
                const double x = (u_back - l.u2) / (l.u1 + 2 * PI - l.u2) * (l.lift.size() - 1);
                const size_t i = std::min(size_t(x), l.lift.size() - 2);
                const double lift = l.lift[i] + (l.lift[i + 1] - l.lift[i]) * (x - i);
                (inner_side == 0 ? low : high) = inner_side == 0 ? lift + 0.04 : lift - 0.04;
            }
            for (int w = 0; w <= 16; ++w)
                if (PI * w / 16 > low && PI * w / 16 < high)
                    require(empty_r(s[k] + (n[k] * std::cos(PI * w / 16) + out[k] * std::sin(PI * w / 16)) * r, r * r * (1.0 - 5e-4), true, k), THROUGH);
        }
    }

    // Fit the 4 outer quarters and the 2 sub-patches of each inner lens.
    const int quarters = 4;
    std::vector<NurbsSurface> outer_patch;
    std::vector<NurbsCurve> outer_rail;
    std::vector<std::array<NurbsCurve, 2>> outer_rim;
    {
        std::vector<double> un, tn;
        for (int a = 0; a <= 4 * quarters; ++a)
            un.push_back(2 * PI * a / (4 * quarters));
        for (int nv = std::max(4, int(std::ceil(speed * (to - from) / (0.4 * major)))), bq = 0; bq <= nv; ++bq)
            tn.push_back(bq == nv ? to : from + (to - from) * bq / nv);
        std::vector<Carried::Frame> frames;
        refine_grid(c, {outer_sr}, fit, un, tn, true, frames);
        const int na = int(un.size()) - 1, nv = int(tn.size()) - 1;
        std::vector<int> starts;
        for (int a = 0; a <= na; ++a)
            if (std::abs(std::remainder(un[a], 2 * PI / quarters)) < 1e-12)
                starts.push_back(a);
        const auto data = [&](int a, int bq, int i, int j) {
            const Carried::Frame& f = frames[size_t(a % na) * (nv + 1) + bq];
            const double scale = (i == 2 ? 2.0 : 1.0) * (j == 2 ? 2.0 : 1.0);
            return V3{(f.s[0].c[i][j] + outer_sr * f.n[0].c[i][j]) * scale, (f.s[1].c[i][j] + outer_sr * f.n[1].c[i][j]) * scale, (f.s[2].c[i][j] + outer_sr * f.n[2].c[i][j]) * scale};
        };
        std::vector<std::array<NurbsCurve, 3>> along(na + 1);
        for (int a = 0; a <= na; ++a)
            for (int i = 0; i < 3; ++i) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                for (int bq = 0; bq < nv; ++bq)
                    spans[bq] = {tn[bq], tn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                along[a][i] = nurbs_hermite::quintic(spans);
                require(along[a][i].is_valid(), FOLDED);
            }
        const int cvs = along[0][0].cv_count();
        for (int q = 0; q < quarters; ++q) {
            const int st = starts[q], nu = starts[q + 1] - st;
            std::vector<NurbsCurve> across(cvs);
            for (int j = 0; j < cvs; ++j) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nu);
                for (int a = 0; a < nu; ++a) {
                    const int g = st + a;
                    const auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                    const auto as_vec = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                    spans[a] = {un[g], un[g + 1], at(g, 0), at(g + 1, 0), as_vec(g, 1), as_vec(g + 1, 1), as_vec(g, 2), as_vec(g + 1, 2)};
                }
                across[j] = nurbs_hermite::quintic(spans);
                require(across[j].is_valid(), FOLDED);
            }
            NurbsSurface surf;
            surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
            for (int k = 0; k < across[0].nurbsknot_count(); ++k)
                surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
            for (int k = 0; k < along[0][0].nurbsknot_count(); ++k)
                surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
            for (int i = 0; i < across[0].cv_count(); ++i)
                for (int j = 0; j < cvs; ++j)
                    surf.set_cv(i, j, across[j].get_cv(i));
            outer_patch.push_back(surf);
            outer_rail.push_back(along[st][0]);
            outer_rim.push_back({across.front(), across.back()});
        }
    }
    for (int e = 0; e < 2; ++e) {
        Lens& l = lenses[e];
        const double t_lo = std::min(ends[e], l.t_ext), t_hi = std::max(ends[e], l.t_ext);
        std::vector<double> un, tn;
        for (int a = 0; a <= 4; ++a)
            un.push_back(l.u1 + (l.u_mid - l.u1) * a / 4);
        for (int a = 1; a <= 4; ++a)
            un.push_back(l.u_mid + (l.u2 - l.u_mid) * a / 4);
        for (int nv = std::max(4, int(std::ceil(speed * (t_hi - t_lo) / (0.3 * major)))), bq = 0; bq <= nv; ++bq)
            tn.push_back(bq == nv ? t_hi : t_lo + (t_hi - t_lo) * bq / nv);
        std::vector<Carried::Frame> frames;
        refine_grid(c, {sigma}, fit, un, tn, false, frames, [&](int, double u_m, double v_m) { return !in_lens(e, u_m, v_m, 0.0); });
        const int na = int(un.size()) - 1, nv = int(tn.size()) - 1;
        const auto data = [&](int a, int bq, int i, int j) {
            const Carried::Frame& f = frames[size_t(a) * (nv + 1) + bq];
            const double scale = (i == 2 ? 2.0 : 1.0) * (j == 2 ? 2.0 : 1.0);
            return V3{(f.s[0].c[i][j] + sigma * f.n[0].c[i][j]) * scale, (f.s[1].c[i][j] + sigma * f.n[1].c[i][j]) * scale, (f.s[2].c[i][j] + sigma * f.n[2].c[i][j]) * scale};
        };
        std::vector<std::array<NurbsCurve, 3>> along(na + 1);
        for (int a = 0; a <= na; ++a)
            for (int i = 0; i < 3; ++i) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                for (int bq = 0; bq < nv; ++bq)
                    spans[bq] = {tn[bq], tn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                along[a][i] = nurbs_hermite::quintic(spans);
                require(along[a][i].is_valid(), FOLDED);
            }
        const int cvs = along[0][0].cv_count();
        const int g_mid = int(std::find(un.begin(), un.end(), l.u_mid) - un.begin());
        require(g_mid > 0 && g_mid < na, FOLDED);
        l.slit_curve = along[g_mid][0];
            const auto build_sub = [&](int first_u, int count_u, NurbsCurve& rim_out) {
            std::vector<NurbsCurve> across(cvs);
            for (int j = 0; j < cvs; ++j) {
                std::vector<nurbs_hermite::QuinticSpan> spans(count_u);
                for (int a = 0; a < count_u; ++a) {
                    const int g = first_u + a;
                    const auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                    const auto as_vec = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                    spans[a] = {un[g], un[g + 1], at(g, 0), at(g + 1, 0), as_vec(g, 1), as_vec(g + 1, 1), as_vec(g, 2), as_vec(g + 1, 2)};
                }
                across[j] = nurbs_hermite::quintic(spans);
                require(across[j].is_valid(), FOLDED);
            }
            NurbsSurface surf;
            surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
            for (int k = 0; k < across[0].nurbsknot_count(); ++k)
                surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
            for (int k = 0; k < along[0][0].nurbsknot_count(); ++k)
                surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
            for (int i = 0; i < across[0].cv_count(); ++i)
                for (int j = 0; j < cvs; ++j)
                    surf.set_cv(i, j, across[j].get_cv(i));
            rim_out = e == 0 ? across.front() : across.back();
            return surf;
        };
        NurbsCurve full_rim, unused;
        build_sub(0, na, full_rim);
        l.rim_curve = full_rim;
        l.half = {build_sub(0, g_mid, unused), build_sub(g_mid, na - g_mid, unused)};
    }

    // Assemble the 12-face BRep.
    BRep b;
    b.name = "tumble";
    const auto offset = [&](double u, double v, int side) {
        const auto d = c.derivatives(u, v);
        const V3 nn = cross(d[1], d[2]);
        return d[0] + nn * ((side == 0 ? r : -r) / norm(nn));
    };
    const auto wound0 = [](double u) { return u - std::floor(u / (2 * PI)) * 2 * PI; };

    int v_out[quarters][2], e_rail[quarters];
    for (int q = 0; q < quarters; ++q)
        for (int e = 0; e < 2; ++e)
            v_out[q][e] = b.add_vertex(pt(offset(2 * PI * q / quarters, ends[e], outer_side)), tolerance);
    for (int q = 0; q < quarters; ++q)
        e_rail[q] = b.add_edge(b.add_curve_3d(Curve(outer_rail[q])), v_out[q][0], v_out[q][1], tolerance);

    struct OuterPiece {
        int edge;
        double u0, u1;
    };
    std::vector<OuterPiece> out_rim[quarters][2];
    int v_out_front[2], v_out_back[2], v_in_w1[2], v_in_w2[2], v_in_front[2], v_cut_mid[2];
    int e_in_rim0[2], e_in_rim1[2], e_cut0[2], e_cut1[2], e_slit[2], e_arc_front[2], e_arc_back[2];

    for (int e = 0; e < 2; ++e) {
        const Lens& l = lenses[e];
        const double af = wound0(l.u_mid), ab = wound0(l.phi_mid);
        v_out_front[e] = b.add_vertex(pt(offset(af, ends[e], outer_side)), tolerance);
        v_out_back[e] = b.add_vertex(pt(offset(ab, ends[e], outer_side)), tolerance);
        for (int q = 0; q < quarters; ++q) {
            const double q0 = 2 * PI * q / quarters, q1 = 2 * PI * (q + 1) / quarters;
            std::vector<std::pair<double, int>> splits;
            if (af > q0 + 1e-6 && af < q1 - 1e-6)
                splits.push_back({af, v_out_front[e]});
            if (ab > q0 + 1e-6 && ab < q1 - 1e-6)
                splits.push_back({ab, v_out_back[e]});
            std::sort(splits.begin(), splits.end());
            const int cid = b.add_curve_3d(Curve(outer_rim[q][e]));
            double u = q0;
            int v = v_out[q][e];
            for (const auto& [us, vs] : splits) {
                out_rim[q][e].push_back({b.add_edge(cid, v, vs, tolerance, {u, us}), u, us});
                u = us, v = vs;
            }
            out_rim[q][e].push_back({b.add_edge(cid, v, v_out[(q + 1) % quarters][e], tolerance, splits.empty() ? std::array<double, 2>{0.0, 0.0} : std::array<double, 2>{u, q1}), u, q1});
        }
        v_in_w1[e] = b.add_vertex(pt(offset(l.u1, ends[e], inner_side)), tolerance);
        v_in_w2[e] = b.add_vertex(pt(offset(l.u2, ends[e], inner_side)), tolerance);
        v_in_front[e] = b.add_vertex(pt(offset(l.u_mid, ends[e], inner_side)), tolerance);
        v_cut_mid[e] = b.add_vertex(pt(offset(l.u_mid, l.t_mid, inner_side)), tolerance);
        const int rcid = b.add_curve_3d(Curve(l.rim_curve));
        e_in_rim0[e] = b.add_edge(rcid, v_in_w1[e], v_in_front[e], tolerance, {l.u1, l.u_mid});
        e_in_rim1[e] = b.add_edge(rcid, v_in_front[e], v_in_w2[e], tolerance, {l.u_mid, l.u2});
        e_cut0[e] = b.add_edge(b.add_curve_3d(Curve(l.world_k0)), v_in_w2[e], v_cut_mid[e], tolerance);
        e_cut1[e] = b.add_edge(b.add_curve_3d(Curve(l.world_k1)), v_cut_mid[e], v_in_w1[e], tolerance);
        const int scid = b.add_curve_3d(Curve(l.slit_curve));
        e_slit[e] = e == 1 ? b.add_edge(scid, v_cut_mid[e], v_in_front[e], tolerance, {l.t_mid, ends[1]})
                           : b.add_edge(scid, v_in_front[e], v_cut_mid[e], tolerance, {ends[0], l.t_mid});
        {
            const auto d = c.derivatives(l.u_mid, ends[e]);
            const V3 nn = cross(d[1], d[2]), n = nn * (1.0 / norm(nn)), away = cross(n, d[1]) * ((e == 0 ? -1.0 : 1.0) / norm(d[1]));
            const double w0 = outer_side == 0 ? 0.0 : PI, w1 = outer_side == 0 ? PI : 0.0;
            e_arc_front[e] = outer_side == 0
                ? b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, w0, w1)), v_out_front[e], v_in_front[e], tolerance)
                : b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, w1, w0)), v_in_front[e], v_out_front[e], tolerance);
        }
        {
            const auto d = c.derivatives(l.phi_mid, ends[e]);
            const V3 nn = cross(d[1], d[2]), n = nn * (1.0 / norm(nn)), away = cross(n, d[1]) * ((e == 0 ? -1.0 : 1.0) / norm(d[1]));
            e_arc_back[e] = outer_side == 0
                ? b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, 0.0, l.w_mid)), v_out_back[e], v_cut_mid[e], tolerance)
                : b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, l.w_mid, PI)), v_cut_mid[e], v_out_back[e], tolerance);
        }
    }

    std::vector<BRepRef> faces;
    for (int q = 0; q < quarters; ++q) {
        const int p = (q + 1) % quarters;
        const double q0 = 2 * PI * q / quarters, q1 = 2 * PI * (q + 1) / quarters;
        std::vector<brep_make::Use> loop;
        for (const OuterPiece& op : out_rim[q][0])
            loop.push_back({op.edge, F, Point(op.u0, from, 0), Point(op.u1, from, 0), true});
        loop.push_back({e_rail[p], F, Point(q1, from, 0), Point(q1, to, 0), true});
        std::vector<brep_make::Use> top;
        for (const OuterPiece& op : out_rim[q][1])
            top.push_back({op.edge, F, Point(op.u0, to, 0), Point(op.u1, to, 0), true});
        top = turned(top);
        loop.insert(loop.end(), top.begin(), top.end());
        loop.push_back({e_rail[q], R, Point(q0, to, 0), Point(q0, from, 0), true});
        faces.push_back(brep_make::face(b, b.add_surface(Surface(outer_patch[q])), {outer_side == 0 ? loop : turned(loop)}, tolerance));
    }

    for (int e = 0; e < 2; ++e) {
        const Lens& l = lenses[e];
        const Point p_w1(l.u1, ends[e], 0), p_rf(l.u_mid, ends[e], 0), p_w2(l.u2, ends[e], 0), p_cm(l.u_mid, l.t_mid, 0);
        const brep_make::Use slit_to_rim = e == 1 ? brep_make::Use{e_slit[e], F, p_cm, p_rf, true} : brep_make::Use{e_slit[e], R, p_cm, p_rf, true};
        std::vector<brep_make::Use> h0, h1;
        if (e == 1) {
            h0 = {{e_cut1[e], R, p_w1, p_cm, false, &l.flat_k1}, slit_to_rim, {e_in_rim0[e], R, p_rf, p_w1, true}};
            h1 = {{e_cut0[e], R, p_cm, p_w2, false, &l.flat_k0}, {e_in_rim1[e], R, p_w2, p_rf, true}, turned({slit_to_rim})[0]};
        } else {
            h0 = {{e_in_rim0[e], F, p_w1, p_rf, true}, turned({slit_to_rim})[0], {e_cut1[e], F, p_cm, p_w1, false, &l.flat_k1}};
            h1 = {{e_in_rim1[e], F, p_rf, p_w2, true}, {e_cut0[e], F, p_w2, p_cm, false, &l.flat_k0}, slit_to_rim};
        }
        faces.push_back(brep_make::face(b, b.add_surface(Surface(l.half[0])), {inner_side == 0 ? h0 : turned(h0)}, tolerance));
        faces.push_back(brep_make::face(b, b.add_surface(Surface(l.half[1])), {inner_side == 0 ? h1 : turned(h1)}, tolerance));

        // End torus cap[e] centered in u at l.u_mid so u_cap runs [0, phi_mid - u_mid] and [phi_mid - u_mid, 2*PI].
        const double u_base = l.u_mid;
        const auto d0 = c.derivatives(u_base, ends[e]);
        const V3 ax = cross(d0[3], d0[1]) * (1.0 / major);
        const Surface cap_s = Surface::torus(pt(c.at_center(ends[e])), vec(ax), vec(d0[3]), major, r);
        const int csteps = 1024;
        std::vector<double> turn_v;
        for (int i = 0; i <= csteps; ++i) {
            const auto di = c.derivatives(u_base + 2 * PI * i / csteps, ends[e]);
            const V3 nn = cross(di[1], di[2]);
            const double v = std::atan2(dot(nn, ax), dot(nn, di[3]));
            turn_v.push_back(i == 0 ? v : turn_v.back() + std::remainder(v - turn_v.back(), 2 * PI));
        }
        const auto cap_uv = [&](double u, double w) {
            const auto d = c.derivatives(u, ends[e]);
            const V3 nn = cross(d[1], d[2]);
            const double near_v = turn_v[std::clamp(int(std::lround((u - u_base) / (2 * PI) * csteps)), 0, csteps)], v = std::atan2(dot(nn, ax), dot(nn, d[3]));
            return Point(u - u_base, near_v + std::remainder(v - near_v, 2 * PI) + (e == 0 ? -w : w), 0.0);
        };
        const double w_out = outer_side == 0 ? 0.0 : PI, w_in = outer_side == 0 ? PI : 0.0;
        // Gather outer rim pieces unwound into [u_base, u_base + 2*PI].
        struct CapOut {
            int edge;
            double u0, u1;
        };
        std::vector<CapOut> all_out;
        for (int q = 0; q < quarters; ++q)
            for (const OuterPiece& op : out_rim[q][e]) {
                const double mid = 0.5 * (op.u0 + op.u1);
                double shift = u_base + std::remainder(mid - u_base, 2 * PI) - mid;
                if (mid + shift < u_base)
                    shift += 2 * PI;
                all_out.push_back({op.edge, op.u0 + shift, op.u1 + shift});
            }
        std::sort(all_out.begin(), all_out.end(), [](const CapOut& x, const CapOut& y) { return x.u0 < y.u0; });
        std::vector<brep_make::Use> out0, out1;
        for (const CapOut& co : all_out)
            (0.5 * (co.u0 + co.u1) < l.phi_mid ? out0 : out1).push_back({co.edge, F, cap_uv(co.u0, w_out), cap_uv(co.u1, w_out), false});

        // CapHalf 0: u in [u_mid, phi_mid]; inner chain going UP in u is rim1 (u_mid -> u2) + cut0 (u2 -> phi_mid).
        const std::vector<brep_make::Use> in0 = {
            {e_in_rim1[e], F, cap_uv(l.u_mid, w_in), cap_uv(l.u2, w_in), false},
            {e_cut0[e], F, cap_uv(l.u2, w_in), cap_uv(l.phi_mid, l.w_mid), false},
        };
        const brep_make::Use af0 = outer_side == 0
            ? brep_make::Use{e_arc_front[e], F, cap_uv(l.u_mid, w_out), cap_uv(l.u_mid, w_in), true}
            : brep_make::Use{e_arc_front[e], R, cap_uv(l.u_mid, w_out), cap_uv(l.u_mid, w_in), true};
        const brep_make::Use ab0 = outer_side == 0
            ? brep_make::Use{e_arc_back[e], F, cap_uv(l.phi_mid, w_out), cap_uv(l.phi_mid, l.w_mid), true}
            : brep_make::Use{e_arc_back[e], R, cap_uv(l.phi_mid, w_out), cap_uv(l.phi_mid, l.w_mid), true};

        // CapHalf 1: u in [phi_mid, u_mid + 2*PI]; inner chain going UP in u is cut1 (phi_mid -> u1+2*PI) + rim0 (u1+2*PI -> u_mid+2*PI).
        const std::vector<brep_make::Use> in1 = {
            {e_cut1[e], F, cap_uv(l.phi_mid, l.w_mid), cap_uv(l.u1 + 2 * PI, w_in), false},
            {e_in_rim0[e], F, cap_uv(l.u1 + 2 * PI, w_in), cap_uv(l.u_mid + 2 * PI, w_in), false},
        };
        const brep_make::Use af1 = outer_side == 0
            ? brep_make::Use{e_arc_front[e], F, cap_uv(l.u_mid + 2 * PI, w_out), cap_uv(l.u_mid + 2 * PI, w_in), true}
            : brep_make::Use{e_arc_front[e], R, cap_uv(l.u_mid + 2 * PI, w_out), cap_uv(l.u_mid + 2 * PI, w_in), true};

        auto emit_cap = [&](const std::vector<brep_make::Use>& out_up, const std::vector<brep_make::Use>& in_up, const brep_make::Use& arc_lo, const brep_make::Use& arc_hi) {
            std::vector<brep_make::Use> cl;
            if ((e == 1) == (outer_side == 0)) {
                cl.insert(cl.end(), out_up.begin(), out_up.end());
                cl.push_back(arc_hi);
                const auto rev_in = turned(in_up);
                cl.insert(cl.end(), rev_in.begin(), rev_in.end());
                cl.push_back(turned({arc_lo})[0]);
            } else {
                cl.insert(cl.end(), in_up.begin(), in_up.end());
                cl.push_back(turned({arc_hi})[0]);
                const auto rev_out = turned(out_up);
                cl.insert(cl.end(), rev_out.begin(), rev_out.end());
                cl.push_back(arc_lo);
            }
            faces.push_back(brep_make::face(b, b.add_surface(cap_s), {cl}, tolerance));
        };
        emit_cap(out0, in0, af0, ab0);
        emit_cap(out1, in1, ab0, af1);
    }
    brep_make::solid(b, faces, "The tumbled torus");
    return b;
}

/// Choose (strips, first) in {4, 3, 2} so each notch outline stays strictly inside its own strip.
bool pick_strips(const std::vector<Notch>& cuts, int& strips_out, double& first_out) {
    if (cuts.empty()) {
        strips_out = 4, first_out = 0.0;
        return true;
    }
    for (int cand : {4, 3, 2}) {
        double best_first = 0.0, clear = -1.0;
        for (int k = 0; k < 64; ++k) {
            const double f0 = 2 * PI * k / 64, w = 2 * PI / cand;
            const auto wound_k = [&](double theta) { return theta - std::floor((theta - f0) / (2 * PI)) * 2 * PI; };
            bool used[2][2][4]{};
            double least = 1e300;
            for (const Notch& notch : cuts) {
                const double turns = notch.ua - wound_k(notch.ua), us = notch.a[0][0] - turns;
                double lo = 1e300, hi = -1e300;
                for (const auto& p : notch.outline)
                    lo = std::min(lo, p[0] - turns), hi = std::max(hi, p[0] - turns);
                const int q = int(std::floor((us - f0) / w));
                if (q < 0 || q >= cand || used[notch.end][notch.side][q]) {
                    least = -1.0;
                    break;
                }
                used[notch.end][notch.side][q] = true;
                const double q0 = f0 + w * q, q1 = q0 + w;
                least = std::min({least, lo - q0, q1 - hi});
                if (least <= 1e-3)
                    break;
            }
            if (least > clear)
                clear = least, best_first = f0;
        }
        if (clear > 1e-3) {
            strips_out = cand, first_out = best_first;
            return true;
        }
    }
    return false;
}

using RimSplits = std::array<std::array<std::vector<double>, 2>, 2>;

/// Single-span tumble with optional fixed (strips, first) and extra rim split angles for 3-piece splicing.
BRep tumble_span(const Carried& c, double major, double r, double from, double to, double tolerance, int fixed_strips = 0, double fixed_first = 0.0, const RimSplits* rim_splits = nullptr) {
    const double rho = 1.1 * r, delta = 0.2 * r, fit = 0.01 * tolerance;
    const double ends[2] = {from, to};
    double speed = 0.0;
    for (int i = 0; i < 64; ++i)
        for (int j = 0; j <= 64; ++j)
            speed = std::max(speed, norm(c.derivatives(2 * PI * i / 64, from + (to - from) * j / 64)[2]));
    speed *= 1.05;
    for (int i = 0; i < 256; ++i)
        for (int e = 0; e < 2; ++e)
            require(c.frame(2 * PI * i / 256, ends[e]).area > 1e-6 * major * speed, "not built: brep_sweep::tumble: a point of the torus's center circle moves along the circle, so the swept envelope has a singular point");
    std::vector<Notch> cuts;
    try {
        for (int e = 0; e < 2; ++e)
            for (int side = 0; side < 2; ++side)
                for (const Notch& notch : notches(c, r, e, side, from, to, fit))
                    cuts.push_back(notch);
    } catch (const std::runtime_error& err) {
        if (fixed_strips == 0 && std::string(err.what()).rfind(FOLDED, 0) == 0)
            return tumble_lenses(c, major, r, from, to, speed, tolerance);
        throw;
    }
    int quarters = fixed_strips;
    double first = fixed_first;
    if (quarters <= 0)
        require(pick_strips(cuts, quarters, first), FOLDED);
    const auto wound = [&](double theta) { return theta - std::floor((theta - first) / (2 * PI)) * 2 * PI; };
    std::vector<V3> feet;
    std::vector<double> reach;
    for (Notch& notch : cuts) {
        const double turns = notch.ua - wound(notch.ua);
        notch.ua -= turns, notch.uw -= turns;
        for (auto* list : {&notch.a, &notch.b, &notch.k, &notch.outline})
            for (auto& p : *list)
                p[0] -= turns;
        notch.flat_a = notch.flat_a.shifted(-turns, 0.0), notch.flat_b = notch.flat_b.shifted(-turns, 0.0), notch.flat_k = notch.flat_k.shifted(-turns, 0.0);
        // Parted below along the line of the swallowtail point's angle: the crease's two sides lie on either side of it.
        const double us = notch.a[0][0];
        const bool rising = notch.ua < notch.uw;
        for (int i = 0; i <= 64; ++i) {
            const auto at = [&](const Curve2d& curve) { const auto [t0, t1] = curve.domain(); return curve.point_at(t0 + (t1 - t0) * i / 64)[0] - us; };
            require((rising ? -at(notch.flat_a) : at(notch.flat_a)) > -1e-9 && (rising ? at(notch.flat_b) : -at(notch.flat_b)) > -1e-9, FOLDED);
        }
        notch.crossed = rising ? (notch.uw < us) : (notch.uw > us);
        if (!notch.crossed) {
            for (int i = 0; i <= 64; ++i) {
                const auto [t0, t1] = notch.flat_k.domain();
                const double du = notch.flat_k.point_at(t0 + (t1 - t0) * i / 64)[0] - us;
                require((rising ? du : -du) > -1e-9, FOLDED);
            }
        } else {
            require(rising ? (notch.ua < notch.uw && notch.uw < us) : (us < notch.uw && notch.uw < notch.ua), FOLDED);
            const auto [k0, k1] = notch.flat_k.domain();
            double lo = k0, hi = k1;
            const bool k0_pos = notch.flat_k.point_at(k0)[0] > us;
            require(k0_pos != (notch.flat_k.point_at(k1)[0] > us), FOLDED);
            for (int it = 0; it < 64; ++it)
                ((notch.flat_k.point_at(0.5 * (lo + hi))[0] > us) == k0_pos ? lo : hi) = 0.5 * (lo + hi);
            const double sk = 0.5 * (lo + hi);
            for (int i = 0; i <= 64; ++i) {
                const double du0 = notch.flat_k.point_at(k0 + (sk - k0) * i / 64)[0] - us;
                const double du1 = notch.flat_k.point_at(sk + (k1 - sk) * i / 64)[0] - us;
                require((rising ? du0 : -du0) > -1e-9 && (rising ? -du1 : du1) > -1e-9, FOLDED);
            }
            notch.tk = notch.flat_k.point_at(sk)[1];
            notch.uk_cap = notch.ua + (rising ? sk : -sk);
            const Fold fold{c, notch.side == 0 ? r : -r, ends[notch.end], notch.end == 0 ? 1.0 : -1.0};
            const double xk[3] = {us, notch.tk, notch.uk_cap};
            notch.wk = fold.beyond_rim(xk) + (notch.side == 0 ? 0.0 : PI);
            notch.world_k0 = notch.world_k, notch.world_k1 = notch.world_k;
            NurbsCurve fk0 = notch.flat_k.nurbs(), fk1 = fk0;
            require(notch.world_k0.trim(k0, sk) && notch.world_k1.trim(sk, k1) && fk0.trim(k0, sk) && fk1.trim(sk, k1), FOLDED);
            notch.flat_k0 = Curve2d(fk0), notch.flat_k1 = Curve2d(fk1);
        }
        V3 mean{0, 0, 0};
        for (const auto& p : notch.outline)
            mean = mean + c.at(p[0], p[1]) * (1.0 / notch.outline.size());
        double far = 0.0;
        for (const auto& p : notch.outline)
            far = std::max(far, norm(c.at(p[0], p[1]) - mean));
        feet.push_back(mean), reach.push_back(far + 3.5 * r);
    }
    const auto removed = [&](int side, double theta, double t) {
        for (const Notch& notch : cuts)
            if (notch.side == side && notch.inside(wound(theta), t))
                return true;
        return false;
    };
    const auto taken = [&](int side, double theta, double t) {
        for (const double du : {0.0, 1e-3, -1e-3})
            for (const double dv : {0.0, 1e-3, -1e-3})
                if (removed(side, theta + du, t + dv))
                    return true;
        return false;
    };
    const auto near = [&](const V3& p) {
        for (size_t i = 0; i < feet.size(); ++i)
            if (norm(p - feet[i]) < reach[i])
                return true;
        return false;
    };
    const int nth = std::max(16, int(std::ceil(2 * PI * major / delta))), nt = std::max(4, int(std::ceil(speed * (to - from) / delta)));
    require(double(nth) * nt < 6e6, "not built: brep_sweep::tumble cannot verify so thin a tube over so long a path");
    {
        const int kth = std::max(16, nth / 2), kt = std::max(4, nt / 2);
        const V3 wa = c.a.axis * c.a.rate, wb = c.b.axis * c.b.rate;
        for (int j = 0; j <= kt; ++j) {
            const double t = from + (to - from) * j / kt;
            const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t);
            for (int i = 0; i < kth; ++i) {
                const double theta = 2 * PI * i / kth;
                const Carried::Curv f = c.curvatures(theta, ma, mb, wa, wb);
                require(f.area > 1e-6 * major * speed, "not built: brep_sweep::tumble: a point of the torus's center circle moves along the circle, so the swept envelope has a singular point");
                for (int side = 0; side < 2; ++side) {
                    if (regular(f, side == 0 ? r : -r) > 0.1 || taken(side, theta, t))
                        continue;
                    for (int a = -4; a <= 4; ++a)
                        for (int bq = -4; bq <= 4; ++bq) {
                            const double u = theta + 2 * PI / kth * a / 9, v = std::clamp(t + (to - from) / kt * bq / 9, from, to);
                            require(regular(c.curvatures(u, v), side == 0 ? r : -r) > 1e-3 || taken(side, u, v), FOLDED);
                        }
                }
            }
        }
    }
    {
        std::vector<V3> s(size_t(nth) * (nt + 1)), n(s.size()), out(s.size());
        V3 lo{1e300, 1e300, 1e300};
        const V3 wa = c.a.axis * c.a.rate, wb = c.b.axis * c.b.rate;
        std::vector<double> cs(nth), sn(nth);
        for (int i = 0; i < nth; ++i)
            cs[i] = std::cos(2 * PI * i / nth), sn[i] = std::sin(2 * PI * i / nth);
        for (int j = 0; j <= nt; ++j) {
            const double t = from + (to - from) * j / nt;
            const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t), mba = mul(mb, ma);
            for (int i = 0; i < nth; ++i) {
                const V3 e = c.x * cs[i] + c.y * sn[i], de = c.y * cs[i] - c.x * sn[i];
                const V3 q = c.a.origin + mul(ma, c.center + e * c.radius - c.a.origin), sv = c.b.origin + mul(mb, q - c.b.origin);
                const V3 d1 = mul(mba, de) * c.radius, d2 = cross(wb, sv - c.b.origin) + mul(mb, cross(wa, q - c.a.origin));
                const size_t k = size_t(i) * (nt + 1) + j;
                s[k] = sv;
                const V3 nn = cross(d1, d2);
                n[k] = nn * (1.0 / norm(nn));
                if (j == 0 || j == nt)
                    out[k] = cross(n[k], d1) * ((j == 0 ? -1.0 : 1.0) / norm(d1));
                for (int a = 0; a < 3; ++a)
                    lo[a] = std::min(lo[a], sv[a]);
            }
        }
        const auto cell = [&](const V3& p, int a) { return std::int64_t(std::floor((p[a] - lo[a]) / rho)) + 1; };
        const auto key = [](std::int64_t x, std::int64_t y, std::int64_t z) { return std::uint64_t(x) << 42 | std::uint64_t(y) << 21 | std::uint64_t(z); };
        size_t hcap = 1024;
        int hbits = 10;
        while (hcap < s.size() * 2)
            hcap <<= 1, ++hbits;
        const size_t hmask = hcap - 1;
        const auto hslot = [&](std::uint64_t k) { return size_t((k * 11400714819323198485ull) >> (64 - hbits)) & hmask; };
        std::vector<std::uint64_t> cell_key(s.size());
        std::vector<std::int32_t> head(hcap, -1), next(s.size(), -1);
        for (size_t k = 0; k < s.size(); ++k) {
            const std::uint64_t ck = key(cell(s[k], 0), cell(s[k], 1), cell(s[k], 2));
            cell_key[k] = ck;
            const size_t sl = hslot(ck);
            next[k] = head[sl], head[sl] = std::int32_t(k);
        }
        const auto close = [&](size_t a, size_t k) {
            const int ia = int(a / (nt + 1)), ja = int(a % (nt + 1)), ik = int(k / (nt + 1)), jk = int(k % (nt + 1));
            const int di = std::min(std::abs(ia - ik), nth - std::abs(ia - ik)), dj = std::abs(ja - jk);
            if (di * (2 * PI * major / nth) + dj * (speed * (to - from) / nt) < 2.9 * r)
                return true;
            const double ua = 2 * PI * ia / nth, ub = ua + std::remainder(2 * PI * ik / nth - ua, 2 * PI), ta = from + (to - from) * ja / nt, tb = from + (to - from) * jk / nt;
            double length = 0.0;
            V3 last = s[a];
            for (int i = 1; i <= 8; ++i) {
                const V3 next_p = c.at(ua + (ub - ua) * i / 8, ta + (tb - ta) * i / 8);
                length += norm(next_p - last), last = next_p;
            }
            return length < 3.0 * r;
        };
        const auto empty = [&](const V3& y, bool beside, size_t self) {
            const double limit = beside ? r * r * (1.0 - 1e-4) : rho * rho * (1.0 - 1e-9);
            const std::int64_t cx = cell(y, 0), cy = cell(y, 1), cz = cell(y, 2);
            for (std::int64_t x = cx - 1; x <= cx + 1; ++x)
                for (std::int64_t yy = cy - 1; yy <= cy + 1; ++yy)
                    for (std::int64_t z = cz - 1; z <= cz + 1; ++z) {
                        if (x < 0 || yy < 0 || z < 0)
                            continue;
                        const std::uint64_t want = key(x, yy, z);
                        for (std::int32_t idx = head[hslot(want)]; idx >= 0; idx = next[size_t(idx)]) {
                            if (cell_key[size_t(idx)] != want)
                                continue;
                            const V3 d = s[size_t(idx)] - y;
                            if (dot(d, d) < limit && (beside || !close(self, size_t(idx))))
                                return false;
                        }
                    }
            return true;
        };
        for (size_t k = 0; k < s.size(); ++k) {
            const int j = int(k % (nt + 1)), e = j == 0 ? 0 : 1;
            const double theta = 2 * PI * (k / (nt + 1)) / nth, t = from + (to - from) * j / nt;
            const bool beside = near(s[k]);
            if (j != 0 && j != nt) {
                for (int side = 0; side < 2; ++side) {
                    const V3 normal = n[k] * (side == 0 ? 1.0 : -1.0);
                    const bool ok = removed(side, theta, t) || empty(s[k] + normal * (beside ? r : rho), beside, k);
                    require(ok, THROUGH);
                }
                continue;
            }
            double low = -1.0, high = 4.0;
            for (const Notch& notch : cuts)
                if (notch.end == e && (wound(theta) - notch.ua) * (wound(theta) - notch.uw) < 0) {
                    const double x = (wound(theta) - notch.ua) / (notch.uw - notch.ua) * (notch.lift.size() - 1);
                    const size_t i = std::min(size_t(x), notch.lift.size() - 2);
                    const double lift = notch.lift[i] + (notch.lift[i + 1] - notch.lift[i]) * (x - i);
                    (notch.side == 0 ? low : high) = notch.side == 0 ? lift + 0.03 : lift - 0.03;
                }
            for (int w = 0; w <= 16; ++w)
                if (PI * w / 16 > low && PI * w / 16 < high)
                    require(empty(s[k] + (n[k] * std::cos(PI * w / 16) + out[k] * std::sin(PI * w / 16)) * (beside ? r : rho), beside, k), THROUGH);
        }
    }

    struct Sheet {
        std::vector<NurbsSurface> patch;
        std::vector<NurbsCurve> rail;
        std::vector<std::array<NurbsCurve, 2>> rim;
    };
    std::array<Sheet, 2> sheets;
    {
        double worst = 0.0;
        std::vector<double> shared_un, shared_tn;
        std::vector<Carried::Frame> shared_frames;
        const auto init_grid = [&](int only_side, std::vector<double>& un, std::vector<double>& tn) {
            un.clear(), tn.clear();
            for (int a = 0; a <= 4 * quarters; ++a)
                un.push_back(first + 2 * PI * a / (4 * quarters));
            const auto insert_u = [&](double u_val) {
                const auto near_u = std::min_element(un.begin(), un.end(), [&](double x, double y) { return std::abs(x - u_val) < std::abs(y - u_val); });
                require(std::abs(std::remainder(*near_u - first, 2 * PI / quarters)) > 1e-12 || std::abs(*near_u - u_val) > 1e-3, FOLDED);
                if (std::abs(*near_u - u_val) < 1e-3)
                    *near_u = u_val;
                else
                    un.push_back(u_val);
                std::sort(un.begin(), un.end());
            };
            for (const Notch& notch : cuts)
                if (only_side < 0 || notch.side == only_side)
                    insert_u(notch.a[0][0]);
            if (rim_splits)
                for (int e = 0; e < 2; ++e)
                    for (int s_i = 0; s_i < 2; ++s_i)
                        if (only_side < 0 || s_i == only_side)
                            for (double us : (*rim_splits)[e][s_i])
                                insert_u(us);
            for (int nv = std::max(4, int(std::ceil(speed * (to - from) / (0.4 * major)))), bq = 0; bq <= nv; ++bq)
                tn.push_back(bq == nv ? to : from + (to - from) * bq / nv);
        };
        if (cuts.empty()) {
            init_grid(-1, shared_un, shared_tn);
            refine_grid(c, {r, -r}, fit, shared_un, shared_tn, true, shared_frames);
        }
        for (int side = 0; side < 2; ++side) {
            const double sr = side == 0 ? r : -r;
            std::vector<double> side_un, side_tn;
            std::vector<Carried::Frame> side_frames;
            if (!cuts.empty()) {
                init_grid(side, side_un, side_tn);
                refine_grid(c, {sr}, fit, side_un, side_tn, true, side_frames, [&](int, double u_m, double v_m) { return removed(side, u_m, v_m); });
                const int na0 = int(side_un.size()) - 1, nv0 = int(side_tn.size()) - 1;
                std::vector<int> starts0;
                for (int a = 0; a <= na0; ++a)
                    if (std::abs(std::remainder(side_un[a] - first, 2 * PI / quarters)) < 1e-12)
                        starts0.push_back(a);
                std::vector<int> mult(na0, 1);
                bool any_sub = false;
                for (const Notch& notch : cuts)
                    if (notch.side == side)
                        for (int q = 0; q < quarters; ++q) {
                            const int st = starts0[q], ed = starts0[q + 1];
                            if (notch.a[0][0] > side_un[st] && notch.a[0][0] < side_un[ed]) {
                                const int g = int(std::find(side_un.begin(), side_un.end(), notch.a[0][0]) - side_un.begin());
                                for (auto [lo, hi] : {std::pair{st, g}, std::pair{g, ed}})
                                    if (hi - lo > 0 && hi - lo < nv0) {
                                        const int m = (nv0 + (hi - lo) - 1) / (hi - lo);
                                        for (int a = lo; a < hi; ++a)
                                            mult[a] = std::max(mult[a], m), any_sub = true;
                                    }
                            }
                        }
                if (any_sub) {
                    std::vector<double> un2;
                    std::vector<Carried::Frame> frames2;
                    for (int a = 0; a < na0; ++a) {
                        un2.push_back(side_un[a]);
                        frames2.insert(frames2.end(), side_frames.begin() + size_t(a) * (nv0 + 1), side_frames.begin() + size_t(a + 1) * (nv0 + 1));
                        for (int s = 1; s < mult[a]; ++s) {
                            const double us = side_un[a] + (side_un[a + 1] - side_un[a]) * s / mult[a];
                            un2.push_back(us);
                            for (int bq = 0; bq <= nv0; ++bq)
                                frames2.push_back(c.frame(us, side_tn[bq]));
                        }
                    }
                    un2.push_back(side_un[na0]);
                    side_un = std::move(un2), side_frames = std::move(frames2);
                }
            }
            const std::vector<double>& un = cuts.empty() ? shared_un : side_un;
            const std::vector<double>& tn = cuts.empty() ? shared_tn : side_tn;
            const std::vector<Carried::Frame>& frames = cuts.empty() ? shared_frames : side_frames;
            const int na = int(un.size()) - 1, nv = int(tn.size()) - 1;
            std::vector<int> starts;
            for (int a = 0; a <= na; ++a)
                if (std::abs(std::remainder(un[a] - first, 2 * PI / quarters)) < 1e-12)
                    starts.push_back(a);
            const auto data = [&](int a, int bq, int i, int j) {
                const Carried::Frame& f = frames[size_t(a % na) * (nv + 1) + bq];
                const double scale = (i == 2 ? 2.0 : 1.0) * (j == 2 ? 2.0 : 1.0);
                return V3{(f.s[0].c[i][j] + sr * f.n[0].c[i][j]) * scale, (f.s[1].c[i][j] + sr * f.n[1].c[i][j]) * scale, (f.s[2].c[i][j] + sr * f.n[2].c[i][j]) * scale};
            };
            std::vector<std::array<NurbsCurve, 3>> along(na + 1);
            for (int a = 0; a <= na; ++a)
                for (int i = 0; i < 3; ++i) {
                    std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                    for (int bq = 0; bq < nv; ++bq)
                        spans[bq] = {tn[bq], tn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                    along[a][i] = nurbs_hermite::quintic(spans);
                    require(along[a][i].is_valid(), "not built: brep_sweep::tumble: an envelope spline is not valid");
                }
            Sheet& sheet = sheets[side];
            const int cvs = along[0][0].cv_count();
            const auto strip = [&](int first_u, int nu, std::array<NurbsCurve, 2>& rim) {
                std::vector<NurbsCurve> across(cvs);
                for (int j = 0; j < cvs; ++j) {
                    std::vector<nurbs_hermite::QuinticSpan> spans(nu);
                    for (int a = 0; a < nu; ++a) {
                        const int g = first_u + a;
                        const auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                        const auto as_vector = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                        spans[a] = {un[g], un[g + 1], at(g, 0), at(g + 1, 0), as_vector(g, 1), as_vector(g + 1, 1), as_vector(g, 2), as_vector(g + 1, 2)};
                    }
                    across[j] = nurbs_hermite::quintic(spans);
                    require(across[j].is_valid(), "not built: brep_sweep::tumble: an envelope spline is not valid");
                }
                NurbsSurface surf;
                surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
                for (int k = 0; k < across[0].nurbsknot_count(); ++k)
                    surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
                for (int k = 0; k < along[0][0].nurbsknot_count(); ++k)
                    surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
                for (int i = 0; i < across[0].cv_count(); ++i)
                    for (int j = 0; j < cvs; ++j)
                        surf.set_cv(i, j, across[j].get_cv(i));
                for (int a = 0; a < nu; a += std::max(1, nu / 12))
                    for (int bq = 0; bq < nv; bq += std::max(1, nv / 24)) {
                        const double u = 0.5 * (un[first_u + a] + un[first_u + a + 1]), v = 0.5 * (tn[bq] + tn[bq + 1]);
                        if (removed(side, u, v))
                            continue;
                        const auto d = c.derivatives(u, v);
                        const V3 nn = cross(d[1], d[2]);
                        worst = std::max(worst, norm(d[0] + nn * (sr / norm(nn)) - v3(surf.point_at(u, v))));
                    }
                rim = {across.front(), across.back()};
                return surf;
            };
            for (int q = 0; q < quarters; ++q) {
                const int st = starts[q], nu = starts[q + 1] - st;
                std::array<NurbsCurve, 2> rim, unused;
                sheet.patch.push_back(strip(st, nu, rim));
                sheet.rail.push_back(along[st][0]);
                sheet.rim.push_back(rim);
                for (Notch& notch : cuts)
                    if (notch.side == side && notch.a[0][0] > un[st] && notch.a[0][0] < un[st + nu]) {
                        const int g = int(std::find(un.begin(), un.end(), notch.a[0][0]) - un.begin());
                        notch.line = along[g][0];
                        notch.half = {strip(st, g - st, unused), strip(g, st + nu - g, unused)};
                    }
            }
        }
        require(worst <= 4.0 * fit, "not built: brep_sweep::tumble: the envelope did not fit a spline within the tolerance");
    }

    BRep b;
    b.name = "tumble";
    const auto theta = [&](int q) { return first + 2 * PI * q / quarters; };
    const auto offset = [&](double u, double v, int side) {
        const auto d = c.derivatives(u, v);
        const V3 nn = cross(d[1], d[2]);
        return d[0] + nn * ((side == 0 ? r : -r) / norm(nn));
    };
    std::array<Surface, 2> cap;
    const int steps = 256 * quarters;
    std::array<std::vector<double>, 2> turn;
    std::array<V3, 2> axis;
    for (int e = 0; e < 2; ++e) {
        const auto d = c.derivatives(first, ends[e]);
        axis[e] = cross(d[3], d[1]) * (1.0 / major);
        cap[e] = Surface::torus(pt(c.at_center(ends[e])), vec(axis[e]), vec(d[3]), major, r);
        for (int i = 0; i <= steps; ++i) {
            const auto di = c.derivatives(first + 2 * PI * i / steps, ends[e]);
            const V3 nn = cross(di[1], di[2]);
            const double v = std::atan2(dot(nn, axis[e]), dot(nn, di[3]));
            turn[e].push_back(i == 0 ? v : turn[e].back() + std::remainder(v - turn[e].back(), 2 * PI));
        }
    }
    const auto on_cap_lift = [&](int e, double u, double w) {
        const auto d = c.derivatives(u, ends[e]);
        const V3 nn = cross(d[1], d[2]);
        const double near_v = turn[e][std::clamp(int(std::lround((u - first) / (2 * PI) * steps)), 0, steps)], v = std::atan2(dot(nn, axis[e]), dot(nn, d[3]));
        return Point(u - first, near_v + std::remainder(v - near_v, 2 * PI) + (e == 0 ? -w : w), 0.0);
    };
    const auto on_cap = [&](int e, int side, double u) { return on_cap_lift(e, u, side == 0 ? 0.0 : PI); };

    std::vector<std::array<int, 2>> vertex[2];
    std::vector<int> rail[2], arc[2];
    struct Link {
        int edge;
        double u0, u1;
        const Notch* notch;
    };
    std::vector<std::array<std::vector<Link>, 2>> rim[2];
    for (int side = 0; side < 2; ++side) {
        vertex[side].resize(quarters);
        rail[side].resize(quarters);
        rim[side].resize(quarters);
        for (int q = 0; q < quarters; ++q)
            for (int e = 0; e < 2; ++e)
                vertex[side][q][e] = b.add_vertex(pt(offset(theta(q), ends[e], side)), tolerance);
    }
    arc[0].resize(quarters), arc[1].resize(quarters);
    for (Notch& notch : cuts) {
        notch.vq = b.add_vertex(pt(offset(notch.ua, ends[notch.end], notch.side)), tolerance);
        notch.vw = b.add_vertex(pt(offset(notch.uw, ends[notch.end], notch.side)), tolerance);
        notch.vs = b.add_vertex(pt(offset(notch.a[0][0], notch.a[0][1], notch.side)), tolerance);
        notch.crease = b.add_edge(b.add_curve_3d(Curve(notch.world_c)), notch.vs, notch.vq, tolerance);
        const int line_cid = b.add_curve_3d(Curve(notch.line));
        if (!notch.crossed) {
            notch.cut = b.add_edge(b.add_curve_3d(Curve(notch.world_k)), notch.vq, notch.vw, tolerance);
        } else {
            notch.vk = b.add_vertex(pt(offset(notch.a[0][0], notch.tk, notch.side)), tolerance);
            notch.vr = b.add_vertex(pt(offset(notch.a[0][0], ends[notch.end], notch.side)), tolerance);
            notch.cut = b.add_edge(b.add_curve_3d(Curve(notch.world_k0)), notch.vq, notch.vk, tolerance);
            notch.cut2 = b.add_edge(b.add_curve_3d(Curve(notch.world_k1)), notch.vk, notch.vw, tolerance);
            notch.slit2 = notch.end == 1
                ? b.add_edge(line_cid, notch.vk, notch.vr, tolerance, {notch.tk, to})
                : b.add_edge(line_cid, notch.vr, notch.vk, tolerance, {from, notch.tk});
        }
        notch.vf = b.add_vertex(pt(offset(notch.a[0][0], ends[1 - notch.end], notch.side)), tolerance);
        notch.slit = notch.end == 1 ? b.add_edge(line_cid, notch.vf, notch.vs, tolerance, {from, notch.a[0][1]}) : b.add_edge(line_cid, notch.vs, notch.vf, tolerance, {notch.a[0][1], to});
    }
    std::vector<const Notch*> parted[2];
    parted[0].assign(quarters, nullptr), parted[1].assign(quarters, nullptr);
    for (const Notch& notch : cuts) {
        const int q = int((notch.a[0][0] - first) / (2 * PI / quarters));
        require(q >= 0 && q < quarters && !parted[notch.side][q], FOLDED);
        require(notch.ua > theta(q) && notch.ua < theta(q + 1) && notch.uw > theta(q) && notch.uw < theta(q + 1), FOLDED);
        parted[notch.side][q] = &notch;
    }
    for (int side = 0; side < 2; ++side)
        for (int q = 0; q < quarters; ++q) {
            rail[side][q] = b.add_edge(b.add_curve_3d(Curve(sheets[side].rail[q])), vertex[side][q][0], vertex[side][q][1], tolerance);
            for (int e = 0; e < 2; ++e) {
                const int curve = b.add_curve_3d(Curve(sheets[side].rim[q][e]));
                const double q0 = theta(q), q1 = theta(q + 1);
                if (const Notch* far = parted[side][q]; far && far->end != e) {
                    rim[side][q][e].push_back({b.add_edge(curve, vertex[side][q][e], far->vf, tolerance, {q0, far->a[0][0]}), q0, far->a[0][0], nullptr});
                    rim[side][q][e].push_back({b.add_edge(curve, far->vf, vertex[side][(q + 1) % quarters][e], tolerance, {far->a[0][0], q1}), far->a[0][0], q1, nullptr});
                    continue;
                }
                if (const Notch* notch = parted[side][q]; notch && notch->end == e) {
                    const double us = notch->a[0][0];
                    const bool up = notch->ua < notch->uw;
                    if (!notch->crossed) {
                        const double lo = std::min(notch->ua, notch->uw), hi = std::max(notch->ua, notch->uw);
                        rim[side][q][e].push_back({b.add_edge(curve, vertex[side][q][e], up ? notch->vq : notch->vw, tolerance, {q0, lo}), q0, lo, nullptr});
                        rim[side][q][e].push_back({-1, lo, hi, notch});
                        rim[side][q][e].push_back({b.add_edge(curve, up ? notch->vw : notch->vq, vertex[side][(q + 1) % quarters][e], tolerance, {hi, q1}), hi, q1, nullptr});
                    } else if (up) {
                        rim[side][q][e].push_back({b.add_edge(curve, vertex[side][q][e], notch->vq, tolerance, {q0, notch->ua}), q0, notch->ua, nullptr});
                        rim[side][q][e].push_back({-1, notch->ua, notch->uw, notch});
                        rim[side][q][e].push_back({b.add_edge(curve, notch->vw, notch->vr, tolerance, {notch->uw, us}), notch->uw, us, nullptr});
                        rim[side][q][e].push_back({b.add_edge(curve, notch->vr, vertex[side][(q + 1) % quarters][e], tolerance, {us, q1}), us, q1, nullptr});
                    } else {
                        rim[side][q][e].push_back({b.add_edge(curve, vertex[side][q][e], notch->vr, tolerance, {q0, us}), q0, us, nullptr});
                        rim[side][q][e].push_back({b.add_edge(curve, notch->vr, notch->vw, tolerance, {us, notch->uw}), us, notch->uw, nullptr});
                        rim[side][q][e].push_back({-1, notch->uw, notch->ua, notch});
                        rim[side][q][e].push_back({b.add_edge(curve, notch->vq, vertex[side][(q + 1) % quarters][e], tolerance, {notch->ua, q1}), notch->ua, q1, nullptr});
                    }
                    continue;
                }
                std::vector<double> extra;
                if (rim_splits)
                    for (double us : (*rim_splits)[e][side])
                        if (us > q0 + 1e-9 && us < q1 - 1e-9)
                            extra.push_back(us);
                if (!extra.empty()) {
                    std::sort(extra.begin(), extra.end());
                    double u_prev = q0;
                    int v_prev = vertex[side][q][e];
                    for (double us : extra) {
                        const int vm = b.add_vertex(pt(offset(us, ends[e], side)), tolerance);
                        rim[side][q][e].push_back({b.add_edge(curve, v_prev, vm, tolerance, {u_prev, us}), u_prev, us, nullptr});
                        u_prev = us, v_prev = vm;
                    }
                    rim[side][q][e].push_back({b.add_edge(curve, v_prev, vertex[side][(q + 1) % quarters][e], tolerance, {u_prev, q1}), u_prev, q1, nullptr});
                    continue;
                }
                rim[side][q][e].push_back({b.add_edge(curve, vertex[side][q][e], vertex[side][(q + 1) % quarters][e], tolerance), q0, q1, nullptr});
            }
        }
    for (int q = 0; q < quarters; ++q)
        for (int e = 0; e < 2; ++e) {
            const auto d = c.derivatives(theta(q), ends[e]);
            const V3 nn = cross(d[1], d[2]), n = nn * (1.0 / norm(nn)), away = cross(n, d[1]) * ((e == 0 ? -1.0 : 1.0) / norm(d[1]));
            arc[e][q] = b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, 0.0, PI)), vertex[0][q][e], vertex[1][q][e], tolerance);
        }
    const auto walk = [&](std::vector<brep_make::Use>& loop, int side, int q, int e, bool up, bool patch) {
        std::vector<brep_make::Use> uses;
        for (const Link& link : rim[side][q][e]) {
            const Point p0 = patch ? Point(link.u0, ends[e], 0) : on_cap(e, side, link.u0), p1 = patch ? Point(link.u1, ends[e], 0) : on_cap(e, side, link.u1);
            if (link.notch) {
                const Notch* n = link.notch;
                if (!n->crossed) {
                    uses.push_back({n->cut, n->ua < n->uw ? F : R, p0, p1, false});
                } else {
                    const Point pm = on_cap_lift(e, n->uk_cap, n->wk);
                    if (n->ua < n->uw) {
                        uses.push_back({n->cut, F, p0, pm, false});
                        uses.push_back({n->cut2, F, pm, p1, false});
                    } else {
                        uses.push_back({n->cut2, R, p0, pm, false});
                        uses.push_back({n->cut, R, pm, p1, false});
                    }
                }
            } else
                uses.push_back({link.edge, F, p0, p1, patch});
        }
        if (!up)
            uses = turned(uses);
        loop.insert(loop.end(), uses.begin(), uses.end());
    };
    std::vector<BRepRef> faces;
    for (int q = 0; q < quarters; ++q) {
        const int p = (q + 1) % quarters;
        const double u0 = theta(q), u1 = theta(q + 1);
        const Point a0(u0, from, 0), a1(u1, from, 0), c1(u1, to, 0), c0(u0, to, 0);
        std::vector<brep_make::Use> loop;
        for (int side = 0; side < 2; ++side) {
            const Notch* n = parted[side][q];
            if (!n) {
                loop.clear();
                walk(loop, side, q, 0, true, true);
                loop.push_back({rail[side][p], F, a1, c1, true});
                walk(loop, side, q, 1, false, true);
                loop.push_back({rail[side][q], R, c0, a0, true});
                faces.push_back(brep_make::face(b, b.add_surface(Surface(sheets[side].patch[q])), {side == 0 ? loop : turned(loop)}, tolerance));
                continue;
            }
            using Chain = std::vector<brep_make::Use>;
            const int e = n->end;
            const bool rising = n->ua < n->uw;
            const double us = n->a[0][0];
            const Point swallow(us, n->a[0][1], 0), inner(n->b.back()[0], n->b.back()[1], 0), far(us, ends[1 - e], 0);
            const Point k_pt(us, n->tk, 0), r_pt(us, ends[e], 0), w_pt(n->uw, ends[e], 0);
            const brep_make::Use slit2_to_rim = e == 1 ? brep_make::Use{n->slit2, F, k_pt, r_pt, true} : brep_make::Use{n->slit2, R, k_pt, r_pt, true};
            const Chain to_q = {{n->crease, F, swallow, Point(n->ua, ends[e], 0), false, &n->flat_a}};
            Chain to_w;
            if (n->crossed)
                to_w = {{n->crease, F, swallow, inner, false, &n->flat_b}, {n->cut, F, inner, k_pt, false, &n->flat_k0}, slit2_to_rim};
            else
                to_w = {{n->crease, F, swallow, inner, false, &n->flat_b}, {n->cut, F, inner, w_pt, false, &n->flat_k}};
            const Chain &low = rising ? to_q : to_w, &high = rising ? to_w : to_q;
            const auto piece = [&](int end, size_t i, bool forward) {
                const Link& link = rim[side][q][end][i];
                const Point x(link.u0, ends[end], 0), y(link.u1, ends[end], 0);
                return brep_make::Use{link.edge, forward ? F : R, forward ? x : y, forward ? y : x, true};
            };
            const size_t hi_piece = n->crossed ? 3 : 2;
            const brep_make::Use slit = e == 1 ? brep_make::Use{n->slit, F, far, swallow, true} : brep_make::Use{n->slit, F, swallow, far, true};
            const brep_make::Use left = {rail[side][q], R, c0, a0, true}, right = {rail[side][p], F, a1, c1, true};
            Chain lower, upper;
            const auto add = [](Chain& chain, const Chain& more) { chain.insert(chain.end(), more.begin(), more.end()); };
            if (e == 1) {
                lower = {left, piece(0, 0, true), slit};
                add(lower, low);
                add(lower, {piece(1, 0, false)});
                upper = {right, piece(1, hi_piece, false)};
                add(upper, turned(high));
                add(upper, {turned({slit})[0], piece(0, 1, true)});
            } else {
                lower = {left, piece(0, 0, true)};
                add(lower, turned(low));
                add(lower, {slit, piece(1, 0, false)});
                upper = {right, piece(1, 1, false), turned({slit})[0]};
                add(upper, high);
                add(upper, {piece(0, hi_piece, true)});
            }
            faces.push_back(brep_make::face(b, b.add_surface(Surface(n->half[0])), {side == 0 ? lower : turned(lower)}, tolerance));
            faces.push_back(brep_make::face(b, b.add_surface(Surface(n->half[1])), {side == 0 ? upper : turned(upper)}, tolerance));
            if (n->crossed) {
                Chain corner;
                if (rising) {
                    if (e == 1)
                        corner = {piece(1, 2, false), {n->cut2, R, w_pt, k_pt, false, &n->flat_k1}, slit2_to_rim};
                    else
                        corner = {piece(0, 2, true), turned({slit2_to_rim})[0], {n->cut2, F, k_pt, w_pt, false, &n->flat_k1}};
                } else {
                    if (e == 1)
                        corner = {piece(1, 1, false), turned({slit2_to_rim})[0], {n->cut2, F, k_pt, w_pt, false, &n->flat_k1}};
                    else
                        corner = {piece(0, 1, true), {n->cut2, R, w_pt, k_pt, false, &n->flat_k1}, slit2_to_rim};
                }
                NurbsSurface s_cor = n->half[rising ? 0 : 1];
                s_cor.trim(0, {std::min(n->uw, us), std::max(n->uw, us)});
                s_cor.trim(1, {std::min(n->tk, ends[e]), std::max(n->tk, ends[e])});
                faces.push_back(brep_make::face(b, b.add_surface(Surface(s_cor)), {side == 0 ? corner : turned(corner)}, tolerance));
            }
        }
        loop.clear();
        walk(loop, 1, q, 0, true, false);
        loop.push_back({arc[0][p], R, on_cap(0, 1, u1), on_cap(0, 0, u1), true});
        walk(loop, 0, q, 0, false, false);
        loop.push_back({arc[0][q], F, on_cap(0, 0, u0), on_cap(0, 1, u0), true});
        faces.push_back(brep_make::face(b, b.add_surface(cap[0]), {loop}, tolerance));
        loop.clear();
        walk(loop, 0, q, 1, true, false);
        loop.push_back({arc[1][p], F, on_cap(1, 0, u1), on_cap(1, 1, u1), true});
        walk(loop, 1, q, 1, false, false);
        loop.push_back({arc[1][q], R, on_cap(1, 1, u0), on_cap(1, 0, u0), true});
        faces.push_back(brep_make::face(b, b.add_surface(cap[1]), {loop}, tolerance));
    }
    brep_make::solid(b, faces, "The tumbled torus");
    return b;
}

/// Weld oriented faces from two BReps (LR minus interior caps, and M's envelope faces) into one multi-shell solid.
BRep weld_spliced(const BRep& lr, const std::vector<int>& lr_faces, const BRep& mid, const std::vector<int>& mid_faces, double tolerance) {
    BRep all;
    std::vector<BRepOrientation> face_ori;
    const auto append_from = [&](const BRep& src, const std::vector<int>& chosen) {
        std::map<int, int> surfaces, vertices, edges;
        const auto vmap = [&](int i) {
            if (!vertices.count(i))
                vertices[i] = all.add_vertex(src.m_vertices[i].point, src.m_vertices[i].tolerance);
            return vertices[i];
        };
        for (int f : chosen) {
            const BRepFace& face = src.m_faces.at(f);
            if (!surfaces.count(face.surface_index))
                surfaces[face.surface_index] = all.add_surface(src.m_surfaces[face.surface_index]);
            const int si = surfaces[face.surface_index];
            std::vector<BRepRef> wires;
            for (const BRepRef& w : face.wires) {
                std::vector<BRepRef> refs;
                for (const BRepRef& r : src.m_wires[w.index].edges) {
                    const BRepEdge& e = src.m_edges[r.index];
                    if (!edges.count(r.index))
                        edges[r.index] = all.add_edge(e.degenerated ? -1 : all.add_curve_3d(src.m_curves_3d[e.curve_3d_index]), vmap(e.start_vertex), vmap(e.end_vertex), e.tolerance, e.range);
                    for (const BRepCurveOnSurface& pc : e.pcurves)
                        if (pc.surface_index == face.surface_index)
                            all.add_pcurve(edges[r.index], si, all.add_curve_2d(src.m_curves_2d[pc.curve_2d_index]), pc.curve_2d_index_2 < 0 ? -1 : all.add_curve_2d(src.m_curves_2d[pc.curve_2d_index_2]), pc.range, pc.range_2);
                    refs.push_back({edges[r.index], r.orientation});
                }
                wires.push_back({all.add_wire(refs), w.orientation});
            }
            all.add_face(si, wires, face.tolerance);
            face_ori.push_back(src.face_orientation(f));
        }
    };
    append_from(lr, lr_faces);
    append_from(mid, mid_faces);
    const int nv = all.vertex_count(), ne = all.edge_count(), nf = all.face_count();
    const double vtol = std::max(tolerance, 1e-6);
    std::vector<int> vkept(nv);
    for (int i = 0; i < nv; ++i) {
        vkept[i] = i;
        for (int k = 0; k < i && vkept[i] == i; ++k)
            if (vkept[k] == k && all.m_vertices[k].point.distance(all.m_vertices[i].point) <= vtol)
                vkept[i] = k;
    }
    for (BRepEdge& e : all.m_edges)
        e.start_vertex = vkept[e.start_vertex], e.end_vertex = vkept[e.end_vertex];
    std::vector<int> ekept(ne);
    std::vector<bool> against(ne, false);
    for (int j = 0; j < ne; ++j) {
        ekept[j] = j;
        const BRepEdge& ej = all.m_edges[j];
        if (ej.degenerated)
            continue;
        const Curve cj = all.edge_curve(j);
        const auto [s0, s1] = cj.domain();
        for (int i = 0; i < j && ekept[j] == j; ++i) {
            const BRepEdge& ei = all.m_edges[i];
            if (ekept[i] != i || ei.degenerated)
                continue;
            const bool along = ei.start_vertex == ej.start_vertex && ei.end_vertex == ej.end_vertex;
            const bool back = ei.start_vertex == ej.end_vertex && ei.end_vertex == ej.start_vertex;
            if (!along && !back)
                continue;
            const Curve ci = all.edge_curve(i);
            const auto [t0, t1] = ci.domain();
            for (int way = 0; way < 2; ++way) {
                if (way == 0 ? !along : !back)
                    continue;
                bool alike = true, on = true;
                double ahead = 0.0;
                for (double f : {0.21, 0.5, 0.83}) {
                    const double s = s0 + (s1 - s0) * f;
                    const Point p = cj.point_at(s);
                    alike = alike && p.distance(ci.point_at(way == 0 ? t0 + (t1 - t0) * f : t1 - (t1 - t0) * f)) <= vtol;
                    const double t = std::clamp(ci.closest_parameter(p), t0, t1);
                    on = on && p.distance(ci.point_at(t)) <= vtol;
                    ahead += cj.tangent_at(s).dot(ci.tangent_at(t));
                }
                if (!alike && !(on && (ahead > 0.0) == (way == 0)))
                    continue;
                ekept[j] = i, against[j] = way == 1;
                const Curve world = all.edge_curve(i);
                const auto [w0, w1] = world.domain();
                for (BRepCurveOnSurface& pc : all.m_edges[j].pcurves) {
                    const Surface& s = all.m_surfaces[pc.surface_index];
                    for (int sec = 0; sec < (pc.curve_2d_index_2 >= 0 ? 2 : 1); ++sec) {
                        Curve2d old = all.pcurve(pc, sec), made;
                        if (alike) {
                            made = old;
                            if (way == 1)
                                made.reverse();
                        } else {
                            const auto [o0, o1] = old.domain();
                            double dev = 0.0;
                            made = true_pcurve(s, world, [&](double t) {
                                const double f = (t - w0) / (w1 - w0);
                                return old.point_at(way == 0 ? o0 + (o1 - o0) * f : o1 - (o1 - o0) * f);
                            }, dev);
                            require(dev <= vtol, THROUGH);
                        }
                        (sec ? pc.curve_2d_index_2 : pc.curve_2d_index) = all.add_curve_2d(made);
                        (sec ? pc.range_2 : pc.range) = {0.0, 0.0};
                    }
                    if (way == 1 && pc.curve_2d_index_2 >= 0)
                        std::swap(pc.curve_2d_index, pc.curve_2d_index_2);
                }
                break;
            }
        }
    }
    BRep b;
    b.name = "tumble";
    std::map<int, int> vertices, edges;
    std::vector<std::vector<std::pair<int, BRepOrientation>>> uses;
    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = all.m_faces[f];
        const int si = b.add_surface(all.m_surfaces[face.surface_index]);
        std::vector<BRepRef> wires;
        std::map<int, std::array<int, 2>> slots;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : all.m_wires[w.index].edges) {
                const int keep = ekept[r.index];
                const BRepEdge& e = all.m_edges[keep];
                for (int v : {e.start_vertex, e.end_vertex})
                    if (!vertices.count(v))
                        vertices[v] = b.add_vertex(all.m_vertices[v].point, all.m_vertices[v].tolerance);
                if (!edges.count(keep)) {
                    edges[keep] = b.add_edge(e.degenerated ? -1 : b.add_curve_3d(all.m_curves_3d[e.curve_3d_index]), vertices[e.start_vertex], vertices[e.end_vertex], e.tolerance, e.range);
                    uses.emplace_back();
                }
                const BRepOrientation o = against[r.index] ? brep_reverse(r.orientation) : r.orientation;
                const BRepOrientation in_face = brep_compose(w.orientation, o);
                for (const BRepCurveOnSurface& pc : all.m_edges[r.index].pcurves)
                    if (pc.surface_index == face.surface_index) {
                        const bool sec = pc.curve_2d_index_2 >= 0 && in_face == R;
                        slots.try_emplace(edges[keep], std::array<int, 2>{-1, -1}).first->second[in_face == F ? 0 : 1] = b.add_curve_2d(all.pcurve(pc, sec));
                    }
                uses[edges[keep]].push_back({f, brep_compose(face_ori[f], in_face)});
                refs.push_back({edges[keep], o});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }
        for (const auto& [edge, slot] : slots)
            if (slot[0] >= 0 && slot[1] >= 0)
                b.add_pcurve(edge, si, slot[0], slot[1]);
            else
                b.add_pcurve(edge, si, std::max(slot[0], slot[1]));
        b.add_face(si, wires, face.tolerance);
    }
    for (size_t e = 0; e < uses.size(); ++e)
        if (!b.m_edges[e].degenerated)
            require(uses[e].size() == 2 && uses[e][0].second != uses[e][1].second, THROUGH);
    std::vector<int> seen(nf, 0);
    std::vector<std::pair<double, std::vector<BRepRef>>> comps;
    for (int f0 = 0; f0 < nf; ++f0) {
        if (seen[f0])
            continue;
        std::vector<int> q{f0};
        seen[f0] = 1;
        for (size_t qi = 0; qi < q.size(); ++qi)
            for (size_t e = 0; e < uses.size(); ++e)
                if (!b.m_edges[e].degenerated && (uses[e][0].first == q[qi] || uses[e][1].first == q[qi])) {
                    const int other = uses[e][0].first == q[qi] ? uses[e][1].first : uses[e][0].first;
                    if (!seen[other])
                        seen[other] = 1, q.push_back(other);
                }
        std::vector<BRepRef> refs;
        for (int f : q)
            refs.push_back({f, face_ori[f]});
        BRep tmp = b;
        tmp.m_shells.clear(), tmp.m_solids.clear();
        tmp.add_solid({{tmp.add_shell(refs), F}});
        double vol = brep_check::solid_volume(tmp);
        if (!std::isfinite(vol))
            vol = tmp.volume_exact(1e-5);
        comps.push_back({vol, std::move(refs)});
    }
    std::sort(comps.begin(), comps.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
    require(!comps.empty() && comps[0].first > 0.0, THROUGH);
    for (size_t i = 1; i < comps.size(); ++i)
        require(comps[i].first < 0.0, THROUGH);
    std::vector<BRepRef> shells;
    for (const auto& comp : comps)
        shells.push_back({b.add_shell(comp.second), F});
    b.add_solid(shells);
    b.update_tolerances();
    brep_make::checked(b, "The tumbled torus");
    return b;
}

/// When a long roll overlaps its own other end, build the shortest clear end spans apart, unite them where they meet, and splice the untouched middle envelope between them.
BRep tumble_spliced(const Carried& c, double major, double r, double from, double to, double tolerance) {
    const double fit = 0.01 * tolerance;
    double speed = 0.0;
    for (int i = 0; i < 64; ++i)
        for (int j = 0; j <= 64; ++j)
            speed = std::max(speed, norm(c.derivatives(2 * PI * i / 64, from + (to - from) * j / 64)[2]));
    speed = std::max(speed * 1.05, 1e-6);
    // Coarse scan of distant circle overlaps and folded stretches to pick the shortest safe end spans [from, t1] and [t2, to].
    const int nscan_u = 72, nscan_t = 96;
    std::vector<V3> grid(size_t(nscan_t + 1) * nscan_u);
    double t_left = from, t_right = to;
    const V3 wa = c.a.axis * c.a.rate, wb = c.b.axis * c.b.rate;
    for (int j = 0; j <= nscan_t; ++j) {
        const double t = from + (to - from) * j / nscan_t;
        const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t);
        bool folded = false;
        for (int i = 0; i < nscan_u; ++i) {
            const double th = 2 * PI * i / nscan_u;
            grid[size_t(j) * nscan_u + i] = c.at(th, t);
            const Carried::Curv cv = c.curvatures(th, ma, mb, wa, wb);
            if (regular(cv, r) <= 1e-2 || regular(cv, -r) <= 1e-2)
                folded = true;
        }
        if (folded) {
            if (t < 0.5 * (from + to))
                t_left = std::max(t_left, t);
            else
                t_right = std::min(t_right, t);
        }
    }
    const auto far_along = [&](int i1, int j1, int i2, int j2, int nu, int ntc) {
        const double ua = 2 * PI * i1 / nu, ub = ua + std::remainder(2 * PI * i2 / nu - ua, 2 * PI);
        const double ta = from + (to - from) * j1 / ntc, tb = from + (to - from) * j2 / ntc;
        double len = 0.0;
        V3 last = c.at(ua, ta);
        for (int s = 1; s <= 8; ++s) {
            const V3 nxt = c.at(ua + (ub - ua) * s / 8, ta + (tb - ta) * s / 8);
            len += norm(nxt - last), last = nxt;
        }
        return len >= 3.5 * r;
    };
    bool any_distant = false;
    for (int j1 = 0; j1 <= nscan_t; ++j1)
        for (int j2 = j1 + 2; j2 <= nscan_t; ++j2) {
            bool hit = false;
            for (int i1 = 0; i1 < nscan_u && !hit; ++i1) {
                const V3& p = grid[size_t(j1) * nscan_u + i1];
                for (int i2 = 0; i2 < nscan_u; ++i2) {
                    const V3 d = p - grid[size_t(j2) * nscan_u + i2];
                    if (dot(d, d) < (2.2 * r) * (2.2 * r) && far_along(i1, j1, i2, j2, nscan_u, nscan_t)) {
                        hit = true;
                        break;
                    }
                }
            }
            if (hit) {
                any_distant = true;
                const double tj1 = from + (to - from) * j1 / nscan_t, tj2 = from + (to - from) * j2 / nscan_t;
                if (tj1 < 0.5 * (from + to))
                    t_left = std::max(t_left, tj1);
                if (tj2 > 0.5 * (from + to))
                    t_right = std::min(t_right, tj2);
            }
        }
    require(any_distant, THROUGH);
    const double margin = std::max(3.5 * r / speed, 0.05 * (to - from));
    const double t1 = std::min(from + 0.42 * (to - from), t_left + margin);
    const double t2 = std::max(to - 0.42 * (to - from), t_right - margin);
    require(t2 - t1 > 0.1 * (to - from), THROUGH);
    // Verify the interior caps at t1 and t2 stand clear of the opposite end span.
    for (int i = 0; i < 72; ++i) {
        const V3 p1 = c.at(2 * PI * i / 72, t1), p2 = c.at(2 * PI * i / 72, t2);
        for (int j = 0; j <= 48; ++j)
            for (int k = 0; k < 72; ++k) {
                require(norm(p1 - c.at(2 * PI * k / 72, t2 + (to - t2) * j / 48)) > 2.2 * r, THROUGH);
                require(norm(p2 - c.at(2 * PI * k / 72, from + (t1 - from) * j / 48)) > 2.2 * r, THROUGH);
            }
    }
    std::vector<Notch> left_cuts, right_cuts, all_cuts;
    for (int side = 0; side < 2; ++side) {
        require(notches(c, r, 1, side, from, t1, fit).empty(), FOLDED);
        require(notches(c, r, 0, side, t2, to, fit).empty(), FOLDED);
        for (const Notch& n : notches(c, r, 0, side, from, t1, fit))
            left_cuts.push_back(n), all_cuts.push_back(n);
        for (const Notch& n : notches(c, r, 1, side, t2, to, fit))
            right_cuts.push_back(n), all_cuts.push_back(n);
    }
    int strips = 4;
    double first = 0.0;
    require(pick_strips(all_cuts, strips, first), FOLDED);
    const auto wound = [&](double theta) { return theta - std::floor((theta - first) / (2 * PI)) * 2 * PI; };
    RimSplits mid_splits;
    for (const Notch& n : left_cuts)
        mid_splits[0][n.side].push_back(n.a[0][0] - (n.ua - wound(n.ua)));
    for (const Notch& n : right_cuts)
        mid_splits[1][n.side].push_back(n.a[0][0] - (n.ua - wound(n.ua)));
    const BRep left = tumble_span(c, major, r, from, t1, tolerance, strips, first);
    const BRep right = tumble_span(c, major, r, t2, to, tolerance, strips, first);
    const BRep mid = tumble_span(c, major, r, t1, t2, tolerance, strips, first, &mid_splits);
    bop::Report rep;
    const BRep lr = bop::apply(left, right, bop::Operation::Union, 0.0, &rep);
    require(rep.failure.empty() && lr.is_solid(), THROUGH);
    const Point c1 = pt(c.at_center(t1)), c2 = pt(c.at_center(t2)), c_from = pt(c.at_center(from)), c_to = pt(c.at_center(to));
    require(c1.distance(c_from) > 1e-3 * r && c1.distance(c_to) > 1e-3 * r && c2.distance(c_from) > 1e-3 * r && c2.distance(c_to) > 1e-3 * r, THROUGH);
    std::vector<int> lr_keep, mid_keep;
    int dropped_caps = 0;
    for (int f = 0; f < lr.face_count(); ++f) {
        const Surface& s = lr.m_surfaces[lr.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Torus && (s.origin().distance(c1) <= 1e-4 * r || s.origin().distance(c2) <= 1e-4 * r))
            ++dropped_caps;
        else
            lr_keep.push_back(f);
    }
    require(dropped_caps == 2 * strips, THROUGH);
    for (int f = 0; f < mid.face_count(); ++f)
        if (mid.m_surfaces[mid.m_faces[f].surface_index].kind() == Surface::Kind::Nurbs)
            mid_keep.push_back(f);
    require(int(mid_keep.size()) == 2 * strips, THROUGH);
    return weld_spliced(lr, lr_keep, mid, mid_keep, tolerance);
}

template <int M>
bool solve_n(double m[M][M + 1], double x[M]) {
    for (int i = 0; i < M; ++i) {
        int p = i;
        for (int q = i + 1; q < M; ++q)
            if (std::abs(m[q][i]) > std::abs(m[p][i])) p = q;
        for (int z = 0; z <= M; ++z) std::swap(m[i][z], m[p][z]);
        if (!(std::abs(m[i][i]) > 1e-300)) return false;
        for (int q = i + 1; q < M; ++q) {
            const double f = m[q][i] / m[i][i];
            for (int z = M; z >= i; --z) m[q][z] -= f * m[i][z];
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        x[i] = m[i][M];
        for (int q = i + 1; q < M; ++q) x[i] -= m[i][q] * x[q];
        x[i] /= m[i][i];
    }
    return true;
}

bool solve3(double m[3][4], double x[3]) { return solve_n<3>(m, x); }

bool crease_exact(const Fold& fold, double rho, double x[3], double slope[3] = nullptr) {
    for (int it = 0; it < 40; ++it) {
        const double e[2] = {std::cos(x[2]), std::sin(x[2])};
        const Carried::Frame fm = fold.c.frame(x[0], x[1]);
        V3 da[5], db[5];
        const V3 gap = fold.offset(x[0] + rho * e[0], x[1] + rho * e[1], db) - fold.offset(x[0] - rho * e[0], x[1] - rho * e[1], da);
        const V3 rows[3] = {part(fm.s, 1, 0) * (1.0 / rho), part(fm.s, 0, 1) * (1.0 / rho), value(fm.n) * (1.0 / (rho * rho * rho))};
        const V3 cols[4] = {db[0] - da[0], db[1] - da[1], (db[1] + da[1]) * (rho * e[0]) - (db[0] + da[0]) * (rho * e[1]), (db[0] + da[0]) * e[0] + (db[1] + da[1]) * e[1]};
        double m[3][4], step[3];
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 4; ++k)
                m[i][k] = dot(rows[i], k == 3 ? gap * -1.0 : cols[k]);
        if (slope) {
            double ms[3][4];
            for (int i = 0; i < 3; ++i)
                for (int k = 0; k < 4; ++k)
                    ms[i][k] = dot(rows[i], k == 3 ? cols[3] * -1.0 : cols[k]);
            if (!solve3(ms, slope)) return false;
        }
        if (!solve3(m, step)) return false;
        for (int i = 0; i < 3; ++i) x[i] += step[i];
        if (std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1e-12) return true;
        if (!(std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1.0)) return false;
    }
    return norm(fold.offset(x[0] + rho * std::cos(x[2]), x[1] + rho * std::sin(x[2])) - fold.offset(x[0] - rho * std::cos(x[2]), x[1] - rho * std::sin(x[2]))) < 1e-12;
}

bool swallowtail_exact(const Fold& fold, double x[3]) {
    const auto g = [&](const double y[3], double out[3]) {
        const Carried::Frame f = fold.c.frame(y[0], y[1]);
        const double e[2] = {std::cos(y[2]), std::sin(y[2])};
        V3 first{0, 0, 0}, third{0, 0, 0};
        for (int i = 0; i <= 3; ++i)
            for (int k = 0; i + k <= 3; ++k)
                if ((i + k) % 2)
                    (i + k == 1 ? first : third) = (i + k == 1 ? first : third) + (part(f.s, i, k) + part(f.n, i, k) * fold.sigma) * (std::pow(e[0], i) * std::pow(e[1], k));
        out[0] = dot(first, part(f.s, 1, 0)), out[1] = dot(first, part(f.s, 0, 1)), out[2] = dot(third, value(f.n));
    };
    double last = 1.0;
    for (int it = 0; it < 35; ++it) {
        double base[3], m[3][4], step[3];
        g(x, base);
        for (int k = 0; k < 3; ++k) {
            double y[3] = {x[0], x[1], x[2]}, moved[3];
            y[k] += 1e-6; g(y, moved);
            for (int i = 0; i < 3; ++i) m[i][k] = (moved[i] - base[i]) / 1e-6;
        }
        for (int i = 0; i < 3; ++i) m[i][3] = -base[i];
        if (!solve3(m, step)) return false;
        last = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
        if (!(last < 0.25)) return false;
        for (int i = 0; i < 3; ++i) x[i] += step[i];
        if (last < 1e-13) return true;
    }
    double base[3];
    g(x, base);
    return last < 1e-9 && std::abs(base[0]) + std::abs(base[1]) + std::abs(base[2]) < 1e-11;
}

struct CrossedBuilder {
    const Carried& c;
    double major, r, from, to, tolerance, fit;
    V3 z0{};

    struct Pose { double t; V3 c, x, y, z; };
    std::vector<Pose> poses{};

    struct BridgeSpec {
        double ths, ts, s0;
        double phi_sign;
        double phi_lo_0, phi_hi_0;
        double du_umb = 0.0, dt_umb = 0.0;
        int v_corner[4]{-1, -1, -1, -1};
        double phi_corner[4]{0, 0, 0, 0};
        int w_side[2]{-1, -1};
        std::array<double, 2> w_uv[4];
    };
    std::vector<BridgeSpec> bridges{};
    std::vector<std::array<double, 2>> all_umbilics{};

    struct CapFrame {
        double te, inward;
        V3 center, axis, x_dir, y_dir;
        std::vector<double> turn;
    };
    std::array<CapFrame, 2> caps{};

    struct Vertex {
        V3 pos;
        bool is_sw = false;
        int sw_side = -1;
        std::array<double, 2> sw_uv{0, 0};
    };
    std::vector<Vertex> verts{};

    enum class EKind { BrSide, BrSeam, Rim, CapCut, SideSide };

    struct HalfEdge {
        int chart = -1;
        bool forward = true;
        std::vector<std::array<double, 2>> uv;
    };

    struct Edge {
        int v0 = -1, v1 = -1;
        EKind kind = EKind::Rim;
        int bk_or_end = 0;
        int side_a = 0, side_b = 0;
        double fixed_param = 0.0; // sv for BrSeam, te for Rim
        std::vector<std::array<double, 3>> x_path; // BrSide: {s, phi, uw, tw -> stored in y_path}; CapCut: {th_w, t_w, phi_cap}
        std::vector<std::array<double, 4>> y_path; // BrSide: {s, phi, uw, tw}; BrSeam: {phi, th_s, t_s, 0}; Rim: {th, te, cap_u, cap_v}; SideSide: {uA, tA, uB, tB}
        bool sw_v0 = false, sw_v1 = false;
        std::vector<V3> pts;
        HalfEdge ha, hb;

        int brep_edge = -1;
        Curve2d pc_a, pc_b;
        bool has_pca = false, has_pcb = false;
        bool straight_a = false, straight_b = false;
    };
    std::vector<Edge> edges{};

    Pose make_pose(double t) const {
        const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t), m = mul(mb, ma);
        const V3 qa = c.a.origin + mul(ma, c.center - c.a.origin);
        return {t, c.b.origin + mul(mb, qa - c.b.origin), mul(m, c.x), mul(m, c.y), mul(m, z0)};
    }

    double d_pose(const V3& p, const Pose& ps) const {
        const V3 v = p - ps.c;
        return std::hypot(std::hypot(dot(v, ps.x), dot(v, ps.y)) - major, dot(v, ps.z)) - r;
    }

    double min_other_d(const V3& p, double t_self, double& tau_out, double exclude_dt = 0.02) const {
        const int n = int(poses.size()) - 1;
        const double dt = (to - from) / n;
        double best = 1e300;
        int bk = -1;
        for (int k = 0; k <= n; ++k) {
            if (std::abs(poses[k].t - t_self) < exclude_dt) continue;
            const double d = d_pose(p, poses[k]);
            if (d < best) { best = d; bk = k; }
        }
        const auto ref = [&](double ta, double tb, double& tr) {
            for (int it = 0; it < 28; ++it) {
                const double m1 = ta + (tb - ta) / 3.0, m2 = tb - (tb - ta) / 3.0;
                if (d_pose(p, make_pose(m1)) < d_pose(p, make_pose(m2))) tb = m2; else ta = m1;
            }
            tr = 0.5 * (ta + tb);
            return d_pose(p, make_pose(tr));
        };
        tau_out = t_self;
        if (bk >= 0) {
            double tr;
            const double dr = ref(std::max(from, poses[bk].t - dt), std::min(to, poses[bk].t + dt), tr);
            best = dr; tau_out = tr;
        }
        if (t_self - 1e-4 > from) {
            double tr;
            const double dr = ref(std::max(from, t_self - exclude_dt * 1.2), t_self - 2e-5, tr);
            if (dr < best && tr < t_self - 1e-4) { best = dr; tau_out = tr; }
        }
        if (t_self + 1e-4 < to) {
            double tr;
            const double dr = ref(t_self + 2e-5, std::min(to, t_self + exclude_dt * 1.2), tr);
            if (dr < best && tr > t_self + 1e-4) { best = dr; tau_out = tr; }
        }
        return best;
    }

    std::pair<double, double> eval_ab(double th, double t, double jab[2][2] = nullptr) const {
        const auto s = c.series(th, t);
        const V3 sth = s[1][0], st = s[0][1];
        const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t), m = mul(mb, ma);
        const V3 er = mul(m, c.x * std::cos(th) + c.y * std::sin(th)), zt = mul(m, z0);
        const double av = dot(er, st), bv = dot(zt, st);
        if (jab) {
            const V3 er_th = sth * (1.0 / major);
            const V3 w_tot = c.b.axis * c.b.rate + mul(mb, c.a.axis * c.a.rate);
            const V3 er_t = cross(w_tot, er), zt_t = cross(w_tot, zt);
            const V3 s11 = s[1][1], s02 = s[0][2] * 2.0;
            jab[0][0] = dot(er_th, st) + dot(er, s11);
            jab[0][1] = dot(er_t, st) + dot(er, s02);
            jab[1][0] = dot(zt, s11);
            jab[1][1] = dot(zt_t, st) + dot(zt, s02);
        }
        return {av, bv};
    }

    bool solve_umbilic_pt(double uz, double tz, double phi, double s, double& th_out, double& t_out, double dth_dps[2][2] = nullptr) const {
        double th = uz, t = tz;
        const double ta = -s * std::sin(phi), tb = s * std::cos(phi);
        double jab[2][2]{};
        for (int it = 0; it < 25; ++it) {
            auto [f0, f1] = eval_ab(th, t, jab);
            f0 -= ta; f1 -= tb;
            const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
            if (!(std::abs(det) > 1e-14)) return false;
            const double dth = -(f0 * jab[1][1] - jab[0][1] * f1) / det;
            const double dt  = -(jab[0][0] * f1 - jab[1][0] * f0) / det;
            if (std::hypot(dth, dt) > 0.35) return false;
            th += dth; t += dt;
            if ((std::hypot(f0, f1) < 1e-13 && std::hypot(dth, dt) < 1e-12) || (it == 24 && std::hypot(f0, f1) < 1e-11 && std::hypot(dth, dt) < 1e-10)) {
                if (std::hypot(th - uz, t - tz) > 0.65) return false;
                th_out = th; t_out = t;
                if (dth_dps) {
                    const double r_p0 = -s * std::cos(phi), r_p1 = -s * std::sin(phi);
                    const double r_s0 = -std::sin(phi),     r_s1 = std::cos(phi);
                    dth_dps[0][0] = (r_p0 * jab[1][1] - jab[0][1] * r_p1) / det;
                    dth_dps[1][0] = (jab[0][0] * r_p1 - jab[1][0] * r_p0) / det;
                    dth_dps[0][1] = (r_s0 * jab[1][1] - jab[0][1] * r_s1) / det;
                    dth_dps[1][1] = (jab[0][0] * r_s1 - jab[1][0] * r_s0) / det;
                }
                return true;
            }
        }
        return false;
    }

    bool eval_umbilic_pt(double uz, double tz, double u, double v, V3& p, V3& pu, V3& pv, double* th_o = nullptr, double* t_o = nullptr) const {
        double th, t, dth[2][2];
        if (!solve_umbilic_pt(uz, tz, u, v, th, t, dth)) return false;
        if (th_o) *th_o = th;
        if (t_o)  *t_o  = t;
        const auto ser = c.series(th, t);
        const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t), m = mul(mb, ma);
        const V3 er = mul(m, c.x * std::cos(th) + c.y * std::sin(th)), zt = mul(m, z0);
        const V3 er_th = ser[1][0] * (1.0 / major);
        const V3 w_tot = c.b.axis * c.b.rate + mul(mb, c.a.axis * c.a.rate);
        const V3 er_t = cross(w_tot, er), zt_t = cross(w_tot, zt);
        const double cp = std::cos(u), sp = std::sin(u);
        const V3 n_out = er * cp + zt * sp;
        p = ser[0][0] + n_out * r;
        const V3 dp_dth = ser[1][0] + er_th * (r * cp);
        const V3 dp_dt  = ser[0][1] + (er_t * cp + zt_t * sp) * r;
        const V3 dp_dphi_explicit = (er * (-sp) + zt * cp) * r;
        pu = dp_dth * dth[0][0] + dp_dt * dth[1][0] + dp_dphi_explicit;
        pv = dp_dth * dth[0][1] + dp_dt * dth[1][1];
        return true;
    }

    bool solve_bridge(int bk, double phi, double s, double& th_out, double& t_out, double dth_dps[2][2] = nullptr) const {
        const BridgeSpec& br = bridges[bk];
        double th = br.ths, t = br.ts;
        const double ta = -s * std::sin(phi), tb = s * std::cos(phi);
        double jab[2][2]{};
        for (int it = 0; it < 25; ++it) {
            auto [f0, f1] = eval_ab(th, t, jab);
            f0 -= ta; f1 -= tb;
            const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
            if (!(std::abs(det) > 1e-14)) return false;
            const double dth = -(f0 * jab[1][1] - jab[0][1] * f1) / det;
            const double dt  = -(jab[0][0] * f1 - jab[1][0] * f0) / det;
            th += dth; t += dt;
            if ((std::hypot(f0, f1) < 1e-14 && std::hypot(dth, dt) < 1e-13) || (it == 24 && std::hypot(f0, f1) < 1e-11 && std::hypot(dth, dt) < 1e-10)) {
                th_out = th; t_out = t;
                if (dth_dps) {
                    const double r_p0 = -s * std::cos(phi), r_p1 = -s * std::sin(phi);
                    const double r_s0 = -std::sin(phi),     r_s1 = std::cos(phi);
                    dth_dps[0][0] = (r_p0 * jab[1][1] - jab[0][1] * r_p1) / det;
                    dth_dps[1][0] = (jab[0][0] * r_p1 - jab[1][0] * r_p0) / det;
                    dth_dps[0][1] = (r_s0 * jab[1][1] - jab[0][1] * r_s1) / det;
                    dth_dps[1][1] = (jab[0][0] * r_s1 - jab[1][0] * r_s0) / det;
                }
                return true;
            }
        }
        return false;
    }

    void eval_chart(int chart, double u, double v, V3& p, V3& pu, V3& pv, V3& n_out, double& t_pose) const {
        if (chart == 0 || chart == 1) {
            const double sigma = chart == 0 ? r : -r;
            const Carried::Frame f = c.frame(u, v);
            const V3 n = value(f.n);
            p = value(f.s) + n * sigma;
            pu = part(f.s, 1, 0) + part(f.n, 1, 0) * sigma;
            pv = part(f.s, 0, 1) + part(f.n, 0, 1) * sigma;
            n_out = chart == 0 ? n : n * -1.0;
            t_pose = v;
            return;
        }
        if (chart == 2 || chart == 3) {
            const CapFrame& cf = caps[chart - 2];
            const double cu = std::cos(u), su = std::sin(u), cv = std::cos(v), sv = std::sin(v);
            const V3 er = cf.x_dir * cu + cf.y_dir * su, eth = cf.y_dir * cu - cf.x_dir * su;
            n_out = er * cv + cf.axis * sv;
            p = cf.center + er * (major + r * cv) + cf.axis * (r * sv);
            pu = eth * (major + r * cv);
            pv = (er * (-sv) + cf.axis * cv) * r;
            t_pose = cf.te;
            return;
        }
        const int bk = chart - 4;
        double th, t, dth[2][2];
        require(solve_bridge(bk, u, v, th, t, dth), "bridge solve failed");
        const auto ser = c.series(th, t);
        const M3 ma = rotation(c.a.axis, c.a.rate * t), mb = rotation(c.b.axis, c.b.rate * t), m = mul(mb, ma);
        const V3 er = mul(m, c.x * std::cos(th) + c.y * std::sin(th)), zt = mul(m, z0);
        const V3 er_th = ser[1][0] * (1.0 / major);
        const V3 w_tot = c.b.axis * c.b.rate + mul(mb, c.a.axis * c.a.rate);
        const V3 er_t = cross(w_tot, er), zt_t = cross(w_tot, zt);
        const double cp = std::cos(u), sp = std::sin(u);
        n_out = er * cp + zt * sp;
        p = ser[0][0] + n_out * r;
        const V3 dp_dth = ser[1][0] + er_th * (r * cp);
        const V3 dp_dt  = ser[0][1] + (er_t * cp + zt_t * sp) * r;
        const V3 dp_dphi_explicit = (er * (-sp) + zt * cp) * r;
        pu = dp_dth * dth[0][0] + dp_dt * dth[1][0] + dp_dphi_explicit;
        pv = dp_dth * dth[0][1] + dp_dt * dth[1][1];
        t_pose = t;
    }

    int in_bridge_oval(double th, double t) const {
        for (int k = 0; k < int(bridges.size()); ++k) {
            if (std::hypot(std::remainder(th - bridges[k].ths, 2 * PI), t - bridges[k].ts) < 0.35) {
                auto [av, bv] = eval_ab(th, t);
                if (std::hypot(av, bv) < bridges[k].s0 - 1e-9) return k;
            }
        }
        return -1;
    }

    double cap_w_angle(int e_idx, int w_side, const double x[3]) const {
        const double te = caps[e_idx].te, inward = caps[e_idx].inward;
        const Fold fold{c, w_side == 0 ? r : -r, te, inward};
        const auto y = c.derivatives(x[2], te);
        const V3 ny = cross(y[1], y[2]), n = ny * (1.0 / norm(ny)), away = cross(n, y[1]) * (-inward / norm(y[1]));
        const V3 w = fold.offset(x[0], x[1]) - y[0];
        return std::atan2(dot(w, away), dot(w, n));
    }

    std::array<double, 2> cap_uv_from_lift(int e, double u_th, double w) const {
        const CapFrame& cf = caps[e];
        const int steps = int(cf.turn.size()) - 1;
        const auto d = c.derivatives(u_th, cf.te);
        const V3 nn = cross(d[1], d[2]);
        const double u_wrapped = u_th - std::floor(u_th / (2 * PI)) * (2 * PI);
        const int idx = std::clamp(int(std::lround(u_wrapped / (2 * PI) * steps)), 0, steps);
        const double near_v = cf.turn[idx], v = std::atan2(dot(nn, cf.axis), dot(nn, d[3]));
        return {u_th, near_v + std::remainder(v - near_v, 2 * PI) + (e == 0 ? -w : w)};
    }

    std::array<double, 2> cap_uv_from_rim(int e, int side, double th) const {
        return cap_uv_from_lift(e, th, side == 0 ? 0.0 : PI);
    }

    int add_or_find_vertex(const V3& p, double tol = 1e-5, int sw_side = -1, double sw_u = 0.0, double sw_t = 0.0) {
        for (int i = 0; i < int(verts.size()); ++i)
            if (norm(verts[i].pos - p) < tol) {
                if (sw_side >= 0 && !verts[i].is_sw) {
                    verts[i].is_sw = true;
                    verts[i].sw_side = sw_side;
                    verts[i].sw_uv = {sw_u, sw_t};
                }
                return i;
            }
        Vertex v;
        v.pos = p;
        if (sw_side >= 0) {
            v.is_sw = true;
            v.sw_side = sw_side;
            v.sw_uv = {sw_u, sw_t};
        }
        verts.push_back(v);
        return int(verts.size()) - 1;
    }

    void witness_seed(const V3& p, double tau, int& side_w, double& th_w, double& t_w) const {
        t_w = std::clamp(tau, from, to);
        const Pose ps = make_pose(t_w);
        const V3 v = p - ps.c;
        th_w = std::atan2(dot(v, ps.y), dot(v, ps.x));
        if (th_w < 0) th_w += 2 * PI;
        V3 p0, p1, u0, v0, n0; double tp;
        eval_chart(0, th_w, t_w, p0, u0, v0, n0, tp);
        eval_chart(1, th_w, t_w, p1, u0, v0, n0, tp);
        side_w = norm(p - p0) < norm(p - p1) ? 0 : 1;
    }

    bool solve_bridge_side(int bk, int w_side, double s_val, double& p_io, double& uw_io, double& tw_io, double slope[3] = nullptr) const {
        const int b_chart = 4 + bk;
        for (int it = 0; it < 25; ++it) {
            V3 pb, pbu, pbv, nb, pw, pwu, pwv, nw; double t1, t2;
            eval_chart(b_chart, p_io, s_val, pb, pbu, pbv, nb, t1);
            eval_chart(w_side, uw_io, tw_io, pw, pwu, pwv, nw, t2);
            const V3 gap = pb - pw;
            double m[3][4];
            for (int d = 0; d < 3; ++d) {
                m[d][0] = pbu[d]; m[d][1] = -pwu[d]; m[d][2] = -pwv[d]; m[d][3] = -gap[d];
            }
            if (norm(gap) < 1e-13 || (it == 24 && norm(gap) < 1e-11)) {
                if (slope) {
                    double ms[3][4];
                    for (int d = 0; d < 3; ++d) {
                        ms[d][0] = pbu[d]; ms[d][1] = -pwu[d]; ms[d][2] = -pwv[d]; ms[d][3] = -pbv[d];
                    }
                    if (!solve3(ms, slope)) return false;
                }
                return true;
            }
            double step[3];
            if (!solve3(m, step)) return false;
            p_io += step[0]; uw_io += step[1]; tw_io += step[2];
        }
        return false;
    }

    bool side_nullspace(int sA, int sB, const double y[4], double tang[4]) const {
        V3 pa, pau, pav, na, pb, pbu, pbv, nb; double tp;
        eval_chart(sA, y[0], y[1], pa, pau, pav, na, tp);
        eval_chart(sB, y[2], y[3], pb, pbu, pbv, nb, tp);
        const double J[3][4] = {
            {pau[0], pav[0], -pbu[0], -pbv[0]},
            {pau[1], pav[1], -pbu[1], -pbv[1]},
            {pau[2], pav[2], -pbu[2], -pbv[2]}
        };
        auto det3 = [&](int c0, int c1, int c2) {
            return J[0][c0]*(J[1][c1]*J[2][c2]-J[1][c2]*J[2][c1])
                 - J[0][c1]*(J[1][c0]*J[2][c2]-J[1][c2]*J[2][c0])
                 + J[0][c2]*(J[1][c0]*J[2][c1]-J[1][c1]*J[2][c0]);
        };
        tang[0] =  det3(1, 2, 3);
        tang[1] = -det3(0, 2, 3);
        tang[2] =  det3(0, 1, 3);
        tang[3] = -det3(0, 1, 2);
        const double n4 = std::sqrt(tang[0]*tang[0]+tang[1]*tang[1]+tang[2]*tang[2]+tang[3]*tang[3]);
        if (!(n4 > 1e-12)) return false;
        for (int k = 0; k < 4; ++k) tang[k] /= n4;
        return true;
    }

    bool side_correct(int sA, int sB, double y[4], const double tang[4], double rhs3 = 0.0, double slope[4] = nullptr) const {
        for (int it = 0; it < 22; ++it) {
            V3 pa, pau, pav, na, pb, pbu, pbv, nb; double tp;
            eval_chart(sA, y[0], y[1], pa, pau, pav, na, tp);
            eval_chart(sB, y[2], y[3], pb, pbu, pbv, nb, tp);
            const V3 gap = pa - pb;
            double m[4][5] = {
                {pau[0], pav[0], -pbu[0], -pbv[0], -gap[0]},
                {pau[1], pav[1], -pbu[1], -pbv[1], -gap[1]},
                {pau[2], pav[2], -pbu[2], -pbv[2], -gap[2]},
                {tang[0], tang[1], tang[2], tang[3], rhs3}
            };
            rhs3 = 0.0;
            double st[4];
            if (!solve_n<4>(m, st)) return false;
            const double sn = std::abs(st[0])+std::abs(st[1])+std::abs(st[2])+std::abs(st[3]);
            if (!(sn < 0.25)) return false;
            for (int k = 0; k < 4; ++k) y[k] += st[k];
            if (sn < 1e-12 || (it == 21 && sn < 1e-9)) {
                if (slope) {
                    V3 pa2, pau2, pav2, na2, pb2, pbu2, pbv2, nb2;
                    eval_chart(sA, y[0], y[1], pa2, pau2, pav2, na2, tp);
                    eval_chart(sB, y[2], y[3], pb2, pbu2, pbv2, nb2, tp);
                    double ms[4][5] = {
                        {pau2[0], pav2[0], -pbu2[0], -pbv2[0], 0.0},
                        {pau2[1], pav2[1], -pbu2[1], -pbv2[1], 0.0},
                        {pau2[2], pav2[2], -pbu2[2], -pbv2[2], 0.0},
                        {tang[0], tang[1], tang[2], tang[3], 1.0}
                    };
                    if (!solve_n<4>(ms, slope)) return false;
                }
                return true;
            }
        }
        return false;
    }

    void build_stage1() {
        z0 = cross(c.x, c.y);
        const int Ntau = 1024;
        poses.resize(Ntau + 1);
        for (int k = 0; k <= Ntau; ++k) poses[k] = make_pose(from + (to - from) * k / Ntau);

        for (int e = 0; e < 2; ++e) {
            CapFrame& cf = caps[e];
            cf.te = e == 0 ? from : to;
            cf.inward = e == 0 ? 1.0 : -1.0;
            cf.center = c.at_center(cf.te);
            const auto d0 = c.derivatives(0.0, cf.te);
            cf.axis = cross(d0[3], d0[1]) * (1.0 / major);
            cf.x_dir = d0[3];
            cf.y_dir = cross(cf.axis, cf.x_dir);
            const int steps = 1024;
            cf.turn.resize(steps + 1);
            for (int i = 0; i <= steps; ++i) {
                const auto di = c.derivatives(2 * PI * i / steps, cf.te);
                const V3 nn = cross(di[1], di[2]);
                const double v = std::atan2(dot(nn, cf.axis), dot(nn, di[3]));
                cf.turn[i] = i == 0 ? v : cf.turn[i - 1] + std::remainder(v - cf.turn[i - 1], 2 * PI);
            }
        }

        const double v_scale = std::max(1e-6, major * (std::abs(c.a.rate) + std::abs(c.b.rate)) / 1.7);
        for (int jt = 1; jt < 80; ++jt) {
            const double t0 = from + (to - from) * jt / 80;
            for (int it = 0; it < 120; ++it) {
                double th = 2 * PI * it / 120, t = t0;
                auto [a0, b0] = eval_ab(th, t);
                if (std::hypot(a0, b0) > 0.12 * v_scale) continue;
                double jab[2][2];
                bool conv = false;
                for (int k = 0; k < 25; ++k) {
                    auto [f0, f1] = eval_ab(th, t, jab);
                    if (std::hypot(f0, f1) < 1e-13) { conv = true; break; }
                    const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
                    if (!(std::abs(det) > 1e-10)) break;
                    const double dth = -(f0 * jab[1][1] - jab[0][1] * f1) / det;
                    const double dt  = -(jab[0][0] * f1 - jab[1][0] * f0) / det;
                    if (std::hypot(dth, dt) > 0.25) break;
                    th += dth; t += dt;
                }
                if (!conv || t <= from - 0.05 || t >= to + 0.05) continue;
                th -= std::floor(th / (2 * PI)) * (2 * PI);
                bool udup = false;
                for (const auto& uz : all_umbilics)
                    if (std::hypot(std::remainder(th - uz[0], 2 * PI), t - uz[1]) < 1e-3) udup = true;
                if (!udup) all_umbilics.push_back({th, t});
                if (t <= from + 0.05 || t >= to - 0.05) continue;
                bool dup = false;
                for (const auto& b : bridges)
                    if (std::hypot(std::remainder(th - b.ths, 2 * PI), t - b.ts) < 1e-3) dup = true;
                if (dup) continue;
                const Pose ps = make_pose(t);
                const V3 er = ps.x * std::cos(th) + ps.y * std::sin(th);
                std::vector<int> surv(360, 0);
                int cnt = 0;
                for (int ip = 0; ip < 360; ++ip) {
                    const double phi = 2 * PI * ip / 360;
                    const V3 p = ps.c + er * major + (er * std::cos(phi) + ps.z * std::sin(phi)) * r;
                    double tau_w;
                    if (min_other_d(p, t, tau_w, 0.03) >= -1e-6) { surv[ip] = 1; ++cnt; }
                }
                if (cnt == 0 || cnt == 360) continue;
                int i_enter = -1, i_leave = -1;
                for (int ip = 0; ip < 360; ++ip) {
                    if (!surv[ip] && surv[(ip + 1) % 360]) i_enter = (ip + 1) % 360;
                    if (surv[ip] && !surv[(ip + 1) % 360]) i_leave = ip;
                }
                require(i_enter >= 0 && i_leave >= 0, "multi-arc meridian");
                double phi_lo = 2 * PI * i_enter / 360;
                double phi_hi = 2 * PI * i_leave / 360;
                if (phi_hi < phi_lo) phi_hi += 2 * PI;
                eval_ab(th, t, jab);
                const double s0 = 0.018 * std::clamp(std::hypot(jab[0][0], jab[1][0]), 0.8 * v_scale, 1.5 * v_scale);
                const double du_umb = 0.42 * s0 / std::hypot(jab[0][0], jab[1][0]);
                const double dt_umb = 0.42 * s0 / std::hypot(jab[0][1], jab[1][1]);
                BridgeSpec bs;
                bs.ths = th; bs.ts = t; bs.s0 = s0; bs.phi_sign = 1.0;
                bs.phi_lo_0 = phi_lo; bs.phi_hi_0 = phi_hi;
                bs.du_umb = du_umb; bs.dt_umb = dt_umb;
                bridges.push_back(bs);
            }
        }

        require(!bridges.empty(), FOLDED);
        for (int bk = 0; bk < int(bridges.size()); ++bk) {
            BridgeSpec& br = bridges[bk];
            const int b_chart = 4 + bk;
            V3 p_m, pu_m, pv_m, n_m; double tp_m;
            eval_chart(b_chart, 0.5 * (br.phi_lo_0 + br.phi_hi_0), 0.0, p_m, pu_m, pv_m, n_m, tp_m);
            br.phi_sign = dot(cross(pu_m, pv_m), n_m) > 0 ? 1.0 : -1.0;

            for (int il = 0; il < 2; ++il) {
                double phi_seed = il == 0 ? br.phi_lo_0 : br.phi_hi_0;
                const double dir = il == 0 ? -1.0 : 1.0;
                double a_p = 0.5 * (br.phi_lo_0 + br.phi_hi_0), b_p = phi_seed + dir * 0.1;
                double tau_w = br.ts;
                for (int it = 0; it < 35; ++it) {
                    const double mid = 0.5 * (a_p + b_p);
                    V3 pm, u1, v1, n1; double tm;
                    eval_chart(b_chart, mid, 0.0, pm, u1, v1, n1, tm);
                    if (min_other_d(pm, tm, tau_w, 0.03) >= 0) a_p = mid; else b_p = mid;
                }
                double phi0 = 0.5 * (a_p + b_p);
                V3 pm, u1, v1, n1; double tm;
                eval_chart(b_chart, b_p, 0.0, pm, u1, v1, n1, tm);
                min_other_d(pm, tm, tau_w, 0.03);
                int w_side; double th_w, t_w;
                witness_seed(pm, tau_w, w_side, th_w, t_w);
                br.w_side[il] = w_side;

                const int Ms = 24;
                std::vector<double> phis(Ms + 1), uws(Ms + 1), tws(Ms + 1);
                phis[Ms / 2] = phi0; uws[Ms / 2] = th_w; tws[Ms / 2] = t_w;
                require(solve_bridge_side(bk, w_side, 0.0, phis[Ms / 2], uws[Ms / 2], tws[Ms / 2]), "bridge mid failed");
                for (int k = Ms / 2 + 1; k <= Ms; ++k) {
                    phis[k] = phis[k - 1]; uws[k] = uws[k - 1]; tws[k] = tws[k - 1];
                    require(solve_bridge_side(bk, w_side, -br.s0 + 2 * br.s0 * k / Ms, phis[k], uws[k], tws[k]), "bridge +s failed");
                }
                for (int k = Ms / 2 - 1; k >= 0; --k) {
                    phis[k] = phis[k + 1]; uws[k] = uws[k + 1]; tws[k] = tws[k + 1];
                    require(solve_bridge_side(bk, w_side, -br.s0 + 2 * br.s0 * k / Ms, phis[k], uws[k], tws[k]), "bridge -s failed");
                }
                V3 p_lo, p_hi, du, dv, dn; double tp;
                eval_chart(b_chart, phis[0], -br.s0, p_lo, du, dv, dn, tp);
                eval_chart(b_chart, phis[Ms], +br.s0, p_hi, du, dv, dn, tp);
                br.v_corner[0 + il] = add_or_find_vertex(p_lo);
                br.v_corner[2 + il] = add_or_find_vertex(p_hi);
                br.phi_corner[0 + il] = phis[0];
                br.phi_corner[2 + il] = phis[Ms];
                br.w_uv[0 + il] = {uws[0], tws[0]};
                br.w_uv[2 + il] = {uws[Ms], tws[Ms]};

                Edge e;
                e.v0 = br.v_corner[0 + il]; e.v1 = br.v_corner[2 + il];
                e.kind = EKind::BrSide;
                e.bk_or_end = bk; e.side_a = b_chart; e.side_b = w_side;
                e.ha.chart = b_chart; e.hb.chart = w_side;
                for (int k = 0; k <= Ms; ++k) {
                    const double sv = -br.s0 + 2 * br.s0 * k / Ms;
                    V3 pk; eval_chart(b_chart, phis[k], sv, pk, du, dv, dn, tp);
                    e.pts.push_back(pk);
                    e.y_path.push_back({sv, phis[k], uws[k], tws[k]});
                    e.ha.uv.push_back({phis[k], sv});
                    e.hb.uv.push_back({uws[k], tws[k]});
                }
                V3 pm_a, pm_b, na, nb;
                eval_chart(b_chart, phis[Ms / 2], 0.0, pm_a, du, dv, na, tp);
                eval_chart(w_side, uws[Ms / 2], tws[Ms / 2], pm_b, du, dv, nb, tp);
                const V3 tang = e.pts[Ms / 2 + 1] - e.pts[Ms / 2 - 1];
                const bool a_fwd = dot(nb, cross(na, tang)) > 0;
                e.ha.forward = a_fwd; e.hb.forward = !a_fwd;
                edges.push_back(std::move(e));
            }

            for (int is = 0; is < 2; ++is) {
                const double sv = is == 0 ? -br.s0 : +br.s0;
                const int s_chart = is == 0 ? 1 : 0;
                const double p0 = br.phi_corner[2 * is + 0], p1 = br.phi_corner[2 * is + 1];
                Edge e;
                e.v0 = br.v_corner[2 * is + 0]; e.v1 = br.v_corner[2 * is + 1];
                e.kind = EKind::BrSeam;
                e.bk_or_end = bk; e.side_a = b_chart; e.side_b = s_chart; e.fixed_param = sv;
                e.ha.chart = b_chart; e.hb.chart = s_chart;
                const int Mp = 32;
                for (int k = 0; k <= Mp; ++k) {
                    const double phi = p0 + (p1 - p0) * k / Mp;
                    double th_s, t_s;
                    require(solve_bridge(bk, phi, sv, th_s, t_s), "seam bridge solve");
                    V3 pk, du, dv, dn; double tp;
                    eval_chart(b_chart, phi, sv, pk, du, dv, dn, tp);
                    e.pts.push_back(pk);
                    e.y_path.push_back({phi, th_s, t_s, 0.0});
                    e.ha.uv.push_back({phi, sv});
                    e.hb.uv.push_back({th_s, t_s});
                }
                V3 pm, pu, pv, n_out; double tp;
                eval_chart(b_chart, 0.5 * (p0 + p1), sv, pm, pu, pv, n_out, tp);
                const V3 tang = e.pts[Mp / 2 + 1] - e.pts[Mp / 2 - 1];
                const V3 into_br = pv * (is == 0 ? 1.0 : -1.0);
                const bool a_fwd = dot(into_br, cross(n_out, tang)) > 0;
                e.ha.forward = a_fwd; e.hb.forward = !a_fwd;
                edges.push_back(std::move(e));
            }
        }

        // 2. Rim transitions & CapCut curves
        struct RimEvent {
            int vid = -1, end = 0, rim_side = 0;
            double th_cap = 0.0;
            bool is_w = false, enter_surv = false;
            int w_side = -1;
            double th_w = 0.0, t_w = 0.0;
            bool cap_traced = false;
        };
        std::vector<RimEvent> rim_events;

        for (int e_idx = 0; e_idx < 2; ++e_idx) {
            const double te = caps[e_idx].te, inward = caps[e_idx].inward;
            const int c_chart = 2 + e_idx;
            for (int side = 0; side < 2; ++side) {
                const double sigma = side == 0 ? r : -r;
                const int M = 1440;
                auto rim_surv = [&](double th, double& tau_w) {
                    V3 p, pu, pv, n; double tp;
                    eval_chart(side, th, te, p, pu, pv, n, tp);
                    return min_other_d(p, te, tau_w, 0.015) >= -1e-7;
                };
                double tau0;
                bool prev = rim_surv(0.0, tau0);
                std::vector<int> ev_indices;
                for (int i = 1; i <= M; ++i) {
                    const double th = 2 * PI * i / M;
                    double tau_c;
                    const bool cur = rim_surv(th, tau_c);
                    if (cur != prev) {
                        double lo = 2 * PI * (i - 1) / M, hi = th, tw = te;
                        for (int it = 0; it < 36; ++it) {
                            const double mid = 0.5 * (lo + hi);
                            if (rim_surv(mid, tw) == prev) lo = mid; else hi = mid;
                        }
                        const double th_tr = 0.5 * (lo + hi);
                        const double th_bur = cur ? lo - 1e-4 : hi + 1e-4;
                        rim_surv(th_bur, tw);
                        const double greg = regular(c.frame(th_tr, te), sigma);
                        RimEvent rev;
                        rev.end = e_idx; rev.rim_side = side; rev.enter_surv = cur;
                        if (std::abs(greg) < 0.05 && std::abs(tw - te) < 0.05) {
                            double a_w = th_tr - 0.05, b_w = th_tr + 0.05;
                            const bool ga = regular(c.frame(a_w, te), sigma) > 0;
                            for (int it = 0; it < 60; ++it) {
                                const double mid = 0.5 * (a_w + b_w);
                                if ((regular(c.frame(mid, te), sigma) > 0) == ga) a_w = mid; else b_w = mid;
                            }
                            rev.is_w = true;
                            rev.th_cap = 0.5 * (a_w + b_w);
                            rev.w_side = side; rev.th_w = rev.th_cap; rev.t_w = te;
                        } else {
                            rev.is_w = false;
                            rev.th_cap = th_tr;
                            V3 p_tr, pu, pv, n; double tp;
                            eval_chart(side, th_tr, te, p_tr, pu, pv, n, tp);
                            witness_seed(p_tr, tw, rev.w_side, rev.th_w, rev.t_w);
                            for (int it = 0; it < 30; ++it) {
                                V3 pa, pau, pav, na, pb, pbu, pbv, nb;
                                eval_chart(side, rev.th_cap, te, pa, pau, pav, na, tp);
                                eval_chart(rev.w_side, rev.th_w, rev.t_w, pb, pbu, pbv, nb, tp);
                                const V3 gap = pa - pb;
                                if (norm(gap) < 1e-13) break;
                                double m[3][4], step[3];
                                for (int d = 0; d < 3; ++d) {
                                    m[d][0] = pau[d]; m[d][1] = -pbu[d]; m[d][2] = -pbv[d]; m[d][3] = -gap[d];
                                }
                                require(solve3(m, step), "Q-point singular");
                                rev.th_cap += step[0]; rev.th_w += step[1]; rev.t_w += step[2];
                            }
                        }
                        rev.th_cap -= std::floor(rev.th_cap / (2 * PI)) * (2 * PI);
                        rev.th_w   -= std::floor(rev.th_w   / (2 * PI)) * (2 * PI);
                        V3 pv_pos, pu, pv, n; double tp;
                        eval_chart(side, rev.th_cap, te, pv_pos, pu, pv, n, tp);
                        rev.vid = add_or_find_vertex(pv_pos);
                        ev_indices.push_back(int(rim_events.size()));
                        rim_events.push_back(rev);
                    }
                    prev = cur;
                }

                auto add_rim_arc = [&](double th0, double th1, int v0, int v1) {
                    Edge e;
                    e.v0 = v0; e.v1 = v1;
                    e.kind = EKind::Rim;
                    e.bk_or_end = e_idx; e.side_a = side; e.side_b = c_chart; e.fixed_param = te;
                    e.ha.chart = side; e.hb.chart = c_chart;
                    const int Mr = 24;
                    std::array<double, 2> prev_c = cap_uv_from_rim(e_idx, side, th0);
                    for (int k = 0; k <= Mr; ++k) {
                        const double th = th0 + (th1 - th0) * k / Mr;
                        V3 pk, pu, pv, n; double tp;
                        eval_chart(side, th, te, pk, pu, pv, n, tp);
                        e.pts.push_back(pk);
                        e.ha.uv.push_back({th, te});
                        auto ck = cap_uv_from_rim(e_idx, side, th);
                        ck[1] = prev_c[1] + std::remainder(ck[1] - prev_c[1], 2 * PI);
                        prev_c = ck;
                        e.hb.uv.push_back(ck);
                        e.y_path.push_back({th, te, ck[0], ck[1]});
                    }
                    V3 pm, pu, pv, n_out; double tp;
                    eval_chart(side, 0.5 * (th0 + th1), te, pm, pu, pv, n_out, tp);
                    const V3 tang = e.pts[Mr / 2 + 1] - e.pts[Mr / 2 - 1];
                    const bool a_fwd = dot(pv * inward, cross(n_out, tang)) > 0;
                    e.ha.forward = a_fwd; e.hb.forward = !a_fwd;
                    edges.push_back(std::move(e));
                };

                if (ev_indices.empty()) {
                    require(prev, "entire rim buried");
                    int vr[3];
                    for (int q = 0; q < 3; ++q) {
                        V3 pk, pu, pv, n; double tp;
                        eval_chart(side, 2 * PI * q / 3, te, pk, pu, pv, n, tp);
                        vr[q] = add_or_find_vertex(pk);
                    }
                    for (int q = 0; q < 3; ++q)
                        add_rim_arc(2 * PI * q / 3, 2 * PI * (q + 1) / 3, vr[q], vr[(q + 1) % 3]);
                } else {
                    std::sort(ev_indices.begin(), ev_indices.end(), [&](int a, int b) {
                        return rim_events[a].th_cap < rim_events[b].th_cap;
                    });
                    const int ne = int(ev_indices.size());
                    for (int k = 0; k < ne; ++k) {
                        const RimEvent& ra = rim_events[ev_indices[k]];
                        const RimEvent& rb = rim_events[ev_indices[(k + 1) % ne]];
                        if (!ra.enter_surv) continue;
                        double th0 = ra.th_cap, th1 = rb.th_cap;
                        if (th1 <= th0) th1 += 2 * PI;
                        if (th1 - th0 > 1.2 * PI) {
                            const double thm = 0.5 * (th0 + th1);
                            V3 pm, pu, pv, n; double tp;
                            eval_chart(side, thm, te, pm, pu, pv, n, tp);
                            const int vm = add_or_find_vertex(pm);
                            add_rim_arc(th0, thm, ra.vid, vm);
                            add_rim_arc(thm, th1, vm, rb.vid);
                        } else {
                            add_rim_arc(th0, th1, ra.vid, rb.vid);
                        }
                    }
                }
            }

            // Trace CapCut curves
            for (int ri = 0; ri < int(rim_events.size()); ++ri) {
                if (rim_events[ri].end != e_idx || rim_events[ri].is_w || rim_events[ri].cap_traced) continue;
                const int w_side = rim_events[ri].w_side;
                const Fold fold{c, w_side == 0 ? r : -r, te, inward};
                double x[3] = {rim_events[ri].th_w, rim_events[ri].t_w, rim_events[ri].th_cap};
                double f[2], j[2][3];
                fold.on_torus(x, f, j);
                double t3[3] = {j[0][1]*j[1][2]-j[0][2]*j[1][1], j[0][2]*j[1][0]-j[0][0]*j[1][2], j[0][0]*j[1][1]-j[0][1]*j[1][0]};
                const double sz = std::sqrt(t3[0]*t3[0]+t3[1]*t3[1]+t3[2]*t3[2]);
                for (int d = 0; d < 3; ++d) t3[d] /= sz;
                double x_plus[3] = {x[0] + 1e-3*t3[0], x[1] + 1e-3*t3[1], x[2] + 1e-3*t3[2]};
                const double wp = cap_w_angle(e_idx, w_side, x_plus);
                if (!(wp > 0.0 && wp < PI))
                    for (int d = 0; d < 3; ++d) t3[d] = -t3[d];

                std::vector<std::array<double, 3>> path;
                path.push_back({x[0], x[1], x[2]});
                const double ds = 0.005;
                int hit_ri = -1;
                double tangent[3] = {t3[0], t3[1], t3[2]};
                for (int step_k = 0; step_k < 4000; ++step_k) {
                    fold.on_torus(x, f, j);
                    double nt[3] = {j[0][1]*j[1][2]-j[0][2]*j[1][1], j[0][2]*j[1][0]-j[0][0]*j[1][2], j[0][0]*j[1][1]-j[0][1]*j[1][0]};
                    double nsz = std::sqrt(nt[0]*nt[0]+nt[1]*nt[1]+nt[2]*nt[2]);
                    if (nt[0]*tangent[0]+nt[1]*tangent[1]+nt[2]*tangent[2] < 0) nsz = -nsz;
                    for (int d = 0; d < 3; ++d) { tangent[d] = nt[d] / nsz; x[d] += ds * tangent[d]; }
                    for (int it = 0; it < 20; ++it) {
                        fold.on_torus(x, f, j);
                        double m[3][4] = {{j[0][0], j[0][1], j[0][2], -f[0]}, {j[1][0], j[1][1], j[1][2], -f[1]}, {tangent[0], tangent[1], tangent[2], 0.0}}, st[3];
                        if (!solve3(m, st)) break;
                        for (int d = 0; d < 3; ++d) x[d] += st[d];
                        if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-12) break;
                    }
                    const double w_cur = cap_w_angle(e_idx, w_side, x);
                    const V3 p_cur = fold.offset(x[0], x[1]);
                    if (step_k > 3) {
                        for (int rj = 0; rj < int(rim_events.size()); ++rj) {
                            if (rj == ri || rim_events[rj].end != e_idx || rim_events[rj].cap_traced) continue;
                            if (norm(p_cur - verts[rim_events[rj].vid].pos) < 1.5 * ds) { hit_ri = rj; break; }
                        }
                    }
                    if (hit_ri >= 0) break;
                    if (!(w_cur > 0.0 && w_cur < PI) || (x[1] - te) * inward <= 0.0) {
                        double best_d = 1e9;
                        for (int rj = 0; rj < int(rim_events.size()); ++rj) {
                            if (rj == ri || rim_events[rj].end != e_idx || rim_events[rj].cap_traced) continue;
                            const double d = norm(p_cur - verts[rim_events[rj].vid].pos);
                            if (d < best_d) { best_d = d; hit_ri = rj; }
                        }
                        require(hit_ri >= 0 && best_d < 0.05, "cap cut missed target rim event");
                        break;
                    }
                    path.push_back({x[0], x[1], x[2]});
                }
                require(hit_ri >= 0, "cap cut did not terminate");
                const RimEvent& dst = rim_events[hit_ri];
                const double phi_end = path.back()[2] + std::remainder(dst.th_cap - path.back()[2], 2 * PI);
                const double thw_end = path.back()[0] + std::remainder(dst.th_w - path.back()[0], 2 * PI);
                path.push_back({thw_end, dst.t_w, phi_end});
                rim_events[ri].cap_traced = true;
                rim_events[hit_ri].cap_traced = true;

                Edge e;
                e.v0 = rim_events[ri].vid; e.v1 = dst.vid;
                e.kind = EKind::CapCut;
                e.bk_or_end = e_idx; e.side_a = c_chart; e.side_b = w_side;
                e.ha.chart = c_chart; e.hb.chart = w_side;
                e.x_path = path;
                auto prev_c = cap_uv_from_rim(e_idx, rim_events[ri].rim_side, path.front()[2]);
                for (size_t k = 0; k < path.size(); ++k) {
                    const V3 pk = fold.offset(path[k][0], path[k][1]);
                    e.pts.push_back(pk);
                    const double wk = (k == 0) ? (rim_events[ri].rim_side == 0 ? 0.0 : PI)
                                    : (k + 1 == path.size() ? (dst.rim_side == 0 ? 0.0 : PI) : cap_w_angle(e_idx, w_side, path[k].data()));
                    auto ck = cap_uv_from_lift(e_idx, path[k][2], wk);
                    ck[1] = prev_c[1] + std::remainder(ck[1] - prev_c[1], 2 * PI);
                    prev_c = ck;
                    e.ha.uv.push_back(ck);
                    e.hb.uv.push_back({path[k][0], path[k][1]});
                }
                const size_t mid = path.size() / 2;
                V3 pm_a, pm_b, du, dv, na, nb; double tp;
                eval_chart(c_chart, e.ha.uv[mid][0], e.ha.uv[mid][1], pm_a, du, dv, na, tp);
                eval_chart(w_side, e.hb.uv[mid][0], e.hb.uv[mid][1], pm_b, du, dv, nb, tp);
                const V3 tang = e.pts[mid + 1] - e.pts[mid > 0 ? mid - 1 : 0];
                const bool a_fwd = dot(nb, cross(na, tang)) > 0;
                e.ha.forward = a_fwd; e.hb.forward = !a_fwd;
                edges.push_back(std::move(e));
            }
        }

        // 3. Side <-> Side open ports
        struct Port {
            int vid = -1, sA = -1, sB = -1;
            double uA = 0, tA = 0, uB = 0, tB = 0;
            bool is_rim = false;
            int end_or_bk = 0;
            bool used = false;
        };
        std::vector<Port> ports;
        for (const auto& rev : rim_events)
            if (!rev.is_w)
                ports.push_back({rev.vid, rev.rim_side, rev.w_side, rev.th_cap, caps[rev.end].te, rev.th_w, rev.t_w, true, rev.end, false});
        require(!bridges.empty(), FOLDED);
        for (int bk = 0; bk < int(bridges.size()); ++bk) {
            const BridgeSpec& br = bridges[bk];
            for (int is = 0; is < 2; ++is) {
                const double sv = is == 0 ? -br.s0 : +br.s0;
                const int s_side = is == 0 ? 1 : 0;
                for (int il = 0; il < 2; ++il) {
                    const int idx = 2 * is + il;
                    double th_s, t_s;
                    solve_bridge(bk, br.phi_corner[idx], sv, th_s, t_s);
                    th_s -= std::floor(th_s / (2 * PI)) * (2 * PI);
                    double uw = br.w_uv[idx][0], tw = br.w_uv[idx][1];
                    uw -= std::floor(uw / (2 * PI)) * (2 * PI);
                    ports.push_back({br.v_corner[idx], s_side, br.w_side[il], th_s, t_s, uw, tw, false, bk, false});
                }
            }
        }

        auto emit_side_edge = [&](int sA, int sB, int v0, int v1, bool sw0, bool sw1, const std::vector<std::array<double, 4>>& ypath) {
            Edge e;
            e.v0 = v0; e.v1 = v1;
            e.kind = EKind::SideSide;
            e.side_a = sA; e.side_b = sB;
            e.sw_v0 = sw0; e.sw_v1 = sw1;
            e.y_path = ypath;
            e.ha.chart = sA; e.hb.chart = sB;
            for (const auto& y : ypath) {
                V3 pk, du, dv, dn; double tp;
                eval_chart(sA, y[0], y[1], pk, du, dv, dn, tp);
                e.pts.push_back(pk);
                e.ha.uv.push_back({y[0], y[1]});
                e.hb.uv.push_back({y[2], y[3]});
            }
            const size_t mid = ypath.size() / 2;
            V3 pma, pmb, du, dv, na, nb; double tp;
            eval_chart(sA, ypath[mid][0], ypath[mid][1], pma, du, dv, na, tp);
            eval_chart(sB, ypath[mid][2], ypath[mid][3], pmb, du, dv, nb, tp);
            const size_t i0 = mid > 0 ? mid - 1 : 0, i1 = std::min(ypath.size() - 1, mid + 1);
            const V3 tang = e.pts[i1] - e.pts[i0];
            const bool a_fwd = dot(nb, cross(na, tang)) > 0;
            e.ha.forward = a_fwd; e.hb.forward = !a_fwd;
            edges.push_back(std::move(e));
        };

        for (int pi = 0; pi < int(ports.size()); ++pi) {
            if (ports[pi].used) continue;
            const Port& sp = ports[pi];
            double y[4] = {sp.uA, sp.tA, sp.uB, sp.tB}, tang[4]{};
            if (!(sp.sA == sp.sB && 0.5 * std::hypot(std::remainder(y[2] - y[0], 2 * PI), y[3] - y[1]) < 0.22)) {
                require(side_nullspace(sp.sA, sp.sB, y, tang), "port nullspace failed");
                if (sp.is_rim) {
                    const double inward = caps[sp.end_or_bk].inward;
                    if (tang[1] * inward < 0) for (double& v : tang) v = -v;
                } else {
                    double jab[2][2];
                    auto [av, bv] = eval_ab(y[0], y[1], jab);
                    const double d_ab2 = av * (jab[0][0]*tang[0] + jab[0][1]*tang[1]) + bv * (jab[1][0]*tang[0] + jab[1][1]*tang[1]);
                    if (d_ab2 < 0) for (double& v : tang) v = -v;
                }
            }
            ports[pi].used = true;
            std::vector<std::array<double, 4>> ypath;
            ypath.push_back({y[0], y[1], y[2], y[3]});
            const double ds = 0.008;
            int end_vid = -1;
            bool hit_sw = false;

            for (int step_k = 0; step_k < 5000; ++step_k) {
                if (sp.sA == sp.sB) {
                    const double du = std::remainder(y[2] - y[0], 2 * PI), dt = y[3] - y[1];
                    const double rho = 0.5 * std::hypot(du, dt);
                    if (rho < 0.22) {
                        const Fold fold{c, sp.sA == 0 ? r : -r, to, -1.0};
                        const int n_sw = 24;
                        std::vector<std::array<double, 3>> cx(n_sw + 1);
                        cx[n_sw] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
                        for (int i = n_sw; i >= 1; --i) {
                            if (i < n_sw) cx[i] = cx[i + 1];
                            require(crease_exact(fold, rho * i / n_sw, cx[i].data()), "crease handoff failed");
                        }
                        cx[0] = {(4*cx[1][0]-cx[2][0])/3, (4*cx[1][1]-cx[2][1])/3, (4*cx[1][2]-cx[2][2])/3};
                        require(swallowtail_exact(fold, cx[0].data()), "swallowtail polish failed");
                        const double u_ref = y[0];
                        for (int i = n_sw - 1; i >= 0; --i) {
                            const double rk = rho * i / n_sw;
                            const double m_u = u_ref + std::remainder(cx[i][0] - u_ref, 2 * PI);
                            const double ua = m_u - rk * std::cos(cx[i][2]), ta = cx[i][1] - rk * std::sin(cx[i][2]);
                            const double ub_raw = m_u + rk * std::cos(cx[i][2]);
                            const double ub = y[2] + std::remainder(ub_raw - y[2], 2 * PI), tb = cx[i][1] + rk * std::sin(cx[i][2]);
                            ypath.push_back({ua, ta, ub, tb});
                        }
                        end_vid = add_or_find_vertex(fold.offset(cx[0][0], cx[0][1]), 1e-5, sp.sA, cx[0][0], cx[0][1]);
                        hit_sw = true;
                        break;
                    }
                }
                double nt[4];
                require(side_nullspace(sp.sA, sp.sB, y, nt), "march nullspace failed");
                if (nt[0]*tang[0]+nt[1]*tang[1]+nt[2]*tang[2]+nt[3]*tang[3] < 0)
                    for (double& v : nt) v = -v;
                for (int k = 0; k < 4; ++k) { tang[k] = nt[k]; y[k] += ds * tang[k]; }
                if (step_k >= 1) {
                    int pre_pj = -1; bool pre_swap = false; double pre_d = 1e9;
                    for (int pj = 0; pj < int(ports.size()); ++pj) {
                        if (ports[pj].used) continue;
                        const Port& dp = ports[pj];
                        if (dp.sA == sp.sA && dp.sB == sp.sB) {
                            const double d = std::hypot(std::remainder(y[0]-dp.uA, 2*PI), y[1]-dp.tA) + std::hypot(std::remainder(y[2]-dp.uB, 2*PI), y[3]-dp.tB);
                            if (d < pre_d) { pre_d = d; pre_pj = pj; pre_swap = false; }
                        }
                        if (dp.sB == sp.sA && dp.sA == sp.sB) {
                            const double d = std::hypot(std::remainder(y[0]-dp.uB, 2*PI), y[1]-dp.tB) + std::hypot(std::remainder(y[2]-dp.uA, 2*PI), y[3]-dp.tA);
                            if (d < pre_d) { pre_d = d; pre_pj = pj; pre_swap = true; }
                        }
                    }
                    if (pre_pj >= 0 && pre_d < 1.6 * ds) {
                        ports[pre_pj].used = true;
                        const Port& dp = ports[pre_pj];
                        ypath.push_back({
                            ypath.back()[0] + std::remainder((pre_swap ? dp.uB : dp.uA) - ypath.back()[0], 2 * PI),
                            pre_swap ? dp.tB : dp.tA,
                            ypath.back()[2] + std::remainder((pre_swap ? dp.uA : dp.uB) - ypath.back()[2], 2 * PI),
                            pre_swap ? dp.tA : dp.tB
                        });
                        end_vid = dp.vid;
                        break;
                    }
                }
                require(side_correct(sp.sA, sp.sB, y, tang), "march correct failed");
                if (step_k >= 1) {
                    const bool hit_bdy = step_k > 2 && (y[1] <= from || y[1] >= to || y[3] <= from || y[3] >= to || in_bridge_oval(y[0], y[1]) >= 0 || in_bridge_oval(y[2], y[3]) >= 0);
                    int hit_pj = -1; bool swapped = false; double best_d = 1e9;
                    for (int pj = 0; pj < int(ports.size()); ++pj) {
                        if (ports[pj].used) continue;
                        const Port& dp = ports[pj];
                        if (dp.sA == sp.sA && dp.sB == sp.sB) {
                            const double d = std::hypot(std::remainder(y[0]-dp.uA, 2*PI), y[1]-dp.tA) + std::hypot(std::remainder(y[2]-dp.uB, 2*PI), y[3]-dp.tB);
                            if (d < best_d) { best_d = d; hit_pj = pj; swapped = false; }
                        }
                        if (dp.sB == sp.sA && dp.sA == sp.sB) {
                            const double d = std::hypot(std::remainder(y[0]-dp.uB, 2*PI), y[1]-dp.tB) + std::hypot(std::remainder(y[2]-dp.uA, 2*PI), y[3]-dp.tA);
                            if (d < best_d) { best_d = d; hit_pj = pj; swapped = true; }
                        }
                    }
                    if (hit_pj >= 0 && (best_d < 2.2 * ds || (hit_bdy && best_d < 0.1))) {
                        ports[hit_pj].used = true;
                        const Port& dp = ports[hit_pj];
                        ypath.push_back({
                            y[0] + std::remainder((swapped ? dp.uB : dp.uA) - y[0], 2 * PI),
                            swapped ? dp.tB : dp.tA,
                            y[2] + std::remainder((swapped ? dp.uA : dp.uB) - y[2], 2 * PI),
                            swapped ? dp.tA : dp.tB
                        });
                        end_vid = dp.vid;
                        break;
                    }
                }
                ypath.push_back({y[0], y[1], y[2], y[3]});
            }
            require(end_vid >= 0, "open side-side march did not terminate");
            emit_side_edge(sp.sA, sp.sB, sp.vid, end_vid, false, hit_sw, ypath);
        }

        // 4. ClosedLens discovery
        auto near_traced = [&](int side, double th, double t) {
            for (const auto& ed : edges)
                for (const HalfEdge* he : {&ed.ha, &ed.hb}) {
                    if (he->chart != side) continue;
                    for (const auto& uv : he->uv)
                        if (std::hypot(std::remainder(th - uv[0], 2 * PI), t - uv[1]) < 0.035) return true;
                }
            return false;
        };

        for (int side = 0; side < 2; ++side) {
            const Fold fold{c, side == 0 ? r : -r, to, -1.0};
            const int Nt_s = 120, Nu_s = 180;
            for (int jt = 1; jt < Nt_s; ++jt) {
                const double t = from + (to - from) * jt / Nt_s;
                double tw0;
                auto surv_at = [&](double th, double& tw) {
                    if (in_bridge_oval(th, t) >= 0) { tw = t; return true; }
                    V3 p, pu, pv, n; double tp;
                    eval_chart(side, th, t, p, pu, pv, n, tp);
                    return min_other_d(p, t, tw, 0.015) >= -1e-7;
                };
                bool p_s = surv_at(0.0, tw0);
                for (int iu = 1; iu <= Nu_s; ++iu) {
                    const double th = 2 * PI * iu / Nu_s;
                    double tw1;
                    const bool c_s = surv_at(th, tw1);
                    if (c_s != p_s) {
                        double lo = 2 * PI * (iu - 1) / Nu_s, hi = th, tw = t;
                        for (int it = 0; it < 28; ++it) {
                            const double mid = 0.5 * (lo + hi);
                            if (surv_at(mid, tw) == p_s) lo = mid; else hi = mid;
                        }
                        const double th_z = 0.5 * (lo + hi);
                        if (in_bridge_oval(lo, t) >= 0 || in_bridge_oval(hi, t) >= 0 || in_bridge_oval(th_z, t) >= 0) {
                            p_s = c_s; continue;
                        }
                        if (!near_traced(side, th_z, t)) {
                            surv_at(c_s ? lo - 1e-4 : hi + 1e-4, tw);
                            if (std::abs(tw - t) < 0.12) { p_s = c_s; continue; }
                            V3 pz, pu, pv, n; double tp;
                            eval_chart(side, th_z, t, pz, pu, pv, n, tp);
                            int w_side; double th_w, t_w;
                            witness_seed(pz, tw, w_side, th_w, t_w);
                            require(w_side == side, "unexpected uncovered cross-side loop");
                            double y0[4] = {th_z, t, th_w, t_w}, t0[4];
                            for (int it = 0; it < 25; ++it) {
                                V3 pa, pau, pav, na, pb, pbu, pbv, nb;
                                eval_chart(side, y0[0], y0[1], pa, pau, pav, na, tp);
                                eval_chart(side, y0[2], y0[3], pb, pbu, pbv, nb, tp);
                                const V3 gap = pa - pb;
                                if (norm(gap) < 1e-13) break;
                                double m[3][4], st[3];
                                for (int d = 0; d < 3; ++d) { m[d][0] = pau[d]; m[d][1] = -pbu[d]; m[d][2] = -pbv[d]; m[d][3] = -gap[d]; }
                                require(solve3(m, st), "lens seed polish failed");
                                y0[0] += st[0]; y0[2] += st[1]; y0[3] += st[2];
                            }
                            require(side_nullspace(side, side, y0, t0), "lens nullspace failed");
                            std::array<std::vector<std::array<double, 4>>, 2> ways;
                            int v_end[2]{-1, -1};
                            const double ds = 0.006;
                            for (int dir = 0; dir < 2; ++dir) {
                                double y[4] = {y0[0], y0[1], y0[2], y0[3]};
                                double tang[4] = {dir==0?t0[0]:-t0[0], dir==0?t0[1]:-t0[1], dir==0?t0[2]:-t0[2], dir==0?t0[3]:-t0[3]};
                                for (int sk = 0; sk < 3000; ++sk) {
                                    double nt[4];
                                    require(side_nullspace(side, side, y, nt), "lens march nullspace");
                                    if (nt[0]*tang[0]+nt[1]*tang[1]+nt[2]*tang[2]+nt[3]*tang[3] < 0)
                                        for (double& v : nt) v = -v;
                                    for (int k = 0; k < 4; ++k) { tang[k] = nt[k]; y[k] += ds * tang[k]; }
                                    require(side_correct(side, side, y, tang), "lens march correct");
                                    const double du = std::remainder(y[2] - y[0], 2 * PI), dt = y[3] - y[1];
                                    const double rho = 0.5 * std::hypot(du, dt);
                                    if (rho < 0.22) {
                                        const int n_sw = 24;
                                        std::vector<std::array<double, 3>> cx(n_sw + 1);
                                        cx[n_sw] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
                                        for (int i = n_sw; i >= 1; --i) {
                                            if (i < n_sw) cx[i] = cx[i + 1];
                                            require(crease_exact(fold, rho * i / n_sw, cx[i].data()), "lens crease failed");
                                        }
                                        cx[0] = {(4*cx[1][0]-cx[2][0])/3, (4*cx[1][1]-cx[2][1])/3, (4*cx[1][2]-cx[2][2])/3};
                                        require(swallowtail_exact(fold, cx[0].data()), "lens swallowtail failed");
                                        const double u_ref = y[0];
                                        for (int i = n_sw; i >= 0; --i) {
                                            const double rk = rho * i / n_sw;
                                            const double m_u = u_ref + std::remainder(cx[i][0] - u_ref, 2 * PI);
                                            const double ua = m_u - rk * std::cos(cx[i][2]), ta = cx[i][1] - rk * std::sin(cx[i][2]);
                                            const double ub_raw = m_u + rk * std::cos(cx[i][2]);
                                            const double ub = y[2] + std::remainder(ub_raw - y[2], 2 * PI), tb = cx[i][1] + rk * std::sin(cx[i][2]);
                                            ways[dir].push_back({ua, ta, ub, tb});
                                        }
                                        v_end[dir] = add_or_find_vertex(fold.offset(cx[0][0], cx[0][1]), 1e-5, side, cx[0][0], cx[0][1]);
                                        break;
                                    }
                                    ways[dir].push_back({y[0], y[1], y[2], y[3]});
                                }
                                require(v_end[dir] >= 0, "lens march did not hit swallowtail");
                            }
                            std::vector<std::array<double, 4>> full(ways[1].rbegin(), ways[1].rend());
                            full.push_back({y0[0], y0[1], y0[2], y0[3]});
                            full.insert(full.end(), ways[0].begin(), ways[0].end());
                            emit_side_edge(side, side, v_end[1], v_end[0], true, true, full);
                        }
                    }
                    p_s = c_s;
                }
            }
        }
    }

    // ==================== STAGE 2: GRID DECOMPOSITION & BREP EMISSION ====================
    static double wrap_to(double u, double u0) {
        return u - std::floor((u - u0) / (2 * PI)) * (2 * PI);
    }

    // Split a single Edge at fractional index (k + alpha) with exact polished state!
    Edge split_edge_at(Edge& e, size_t k, double alpha) {
        Edge hi;
        hi.kind = e.kind;
        hi.bk_or_end = e.bk_or_end;
        hi.side_a = e.side_a;
        hi.side_b = e.side_b;
        hi.fixed_param = e.fixed_param;
        hi.ha.chart = e.ha.chart; hi.ha.forward = e.ha.forward;
        hi.hb.chart = e.hb.chart; hi.hb.forward = e.hb.forward;

        V3 p_mid{};
        std::array<double, 2> uva_mid{}, uvb_mid{};
        std::array<double, 3> x_mid{};
        std::array<double, 4> y_mid{};

        if (e.kind == EKind::Rim) {
            const double th = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            const double te = e.fixed_param;
            V3 pu, pv, n; double tp;
            eval_chart(e.side_a, th, te, p_mid, pu, pv, n, tp);
            uva_mid = {th, te};
            auto ck = cap_uv_from_rim(e.bk_or_end, e.side_a, th);
            ck[1] = e.hb.uv[k][1] + std::remainder(ck[1] - e.hb.uv[k][1], 2 * PI);
            uvb_mid = ck;
            y_mid = {th, te, ck[0], ck[1]};
        } else if (e.kind == EKind::BrSeam) {
            const double phi = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            const double sv = e.fixed_param;
            double th_s, t_s;
            require(solve_bridge(e.bk_or_end, phi, sv, th_s, t_s), "split BrSeam");
            th_s = e.hb.uv[k][0] + std::remainder(th_s - e.hb.uv[k][0], 2 * PI);
            V3 pu, pv, n; double tp;
            eval_chart(e.side_a, phi, sv, p_mid, pu, pv, n, tp);
            uva_mid = {phi, sv};
            uvb_mid = {th_s, t_s};
            y_mid = {phi, th_s, t_s, 0.0};
        } else if (e.kind == EKind::BrSide) {
            const double sv = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            double phi = e.y_path[k][1] + alpha * (e.y_path[k + 1][1] - e.y_path[k][1]);
            double uw = e.y_path[k][2] + alpha * (e.y_path[k + 1][2] - e.y_path[k][2]);
            double tw = e.y_path[k][3] + alpha * (e.y_path[k + 1][3] - e.y_path[k][3]);
            require(solve_bridge_side(e.bk_or_end, e.side_b, sv, phi, uw, tw), "split BrSide");
            uw = e.hb.uv[k][0] + std::remainder(uw - e.hb.uv[k][0], 2 * PI);
            V3 pu, pv, n; double tp;
            eval_chart(e.side_a, phi, sv, p_mid, pu, pv, n, tp);
            uva_mid = {phi, sv};
            uvb_mid = {uw, tw};
            y_mid = {sv, phi, uw, tw};
        } else if (e.kind == EKind::CapCut) {
            const int e_idx = e.bk_or_end, w_side = e.side_b;
            const Fold fold{c, w_side == 0 ? r : -r, caps[e_idx].te, caps[e_idx].inward};
            double x[3], tang[3];
            for (int d = 0; d < 3; ++d) {
                x[d] = e.x_path[k][d] + alpha * (e.x_path[k + 1][d] - e.x_path[k][d]);
                tang[d] = e.x_path[k + 1][d] - e.x_path[k][d];
            }
            const double tsz = std::hypot(std::hypot(tang[0], tang[1]), tang[2]);
            for (double& v : tang) v /= tsz;
            for (int it = 0; it < 25; ++it) {
                double f[2], j[2][3];
                fold.on_torus(x, f, j);
                double m[3][4] = {{j[0][0], j[0][1], j[0][2], -f[0]}, {j[1][0], j[1][1], j[1][2], -f[1]}, {tang[0], tang[1], tang[2], 0.0}}, st[3];
                require(solve3(m, st), "split CapCut");
                for (int d = 0; d < 3; ++d) x[d] += st[d];
                if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-13) break;
            }
            p_mid = fold.offset(x[0], x[1]);
            const double wk = cap_w_angle(e_idx, w_side, x);
            auto ck = cap_uv_from_lift(e_idx, x[2], wk);
            ck[0] = e.ha.uv[k][0] + std::remainder(ck[0] - e.ha.uv[k][0], 2 * PI);
            ck[1] = e.ha.uv[k][1] + std::remainder(ck[1] - e.ha.uv[k][1], 2 * PI);
            uva_mid = ck;
            uvb_mid = {x[0], x[1]};
            x_mid = {x[0], x[1], x[2]};
        } else {
            double y[4], tang[4];
            for (int d = 0; d < 4; ++d) {
                y[d] = e.y_path[k][d] + alpha * (e.y_path[k + 1][d] - e.y_path[k][d]);
                tang[d] = e.y_path[k + 1][d] - e.y_path[k][d];
            }
            if (e.side_a == e.side_b && 0.5 * std::hypot(std::remainder(y[2] - y[0], 2 * PI), y[3] - y[1]) < 0.16) {
                const Fold fold{c, e.side_a == 0 ? r : -r, to, -1.0};
                const double du = std::remainder(y[2] - y[0], 2 * PI), dt = y[3] - y[1];
                const double rho = 0.5 * std::hypot(du, dt);
                double cx[3] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
                require(crease_exact(fold, rho, cx), "split SideSide crease");
                const double m_u = e.y_path[k][0] + std::remainder(cx[0] - e.y_path[k][0], 2 * PI);
                y[0] = m_u - rho * std::cos(cx[2]); y[1] = cx[1] - rho * std::sin(cx[2]);
                y[2] = e.y_path[k][2] + std::remainder(m_u + rho * std::cos(cx[2]) - e.y_path[k][2], 2 * PI);
                y[3] = cx[1] + rho * std::sin(cx[2]);
            } else {
                const double n4 = std::sqrt(tang[0]*tang[0]+tang[1]*tang[1]+tang[2]*tang[2]+tang[3]*tang[3]);
                for (double& v : tang) v /= n4;
                require(side_correct(e.side_a, e.side_b, y, tang), "split SideSide");
            }
            V3 pu, pv, n; double tp;
            eval_chart(e.side_a, y[0], y[1], p_mid, pu, pv, n, tp);
            uva_mid = {y[0], y[1]};
            uvb_mid = {y[2], y[3]};
            y_mid = {y[0], y[1], y[2], y[3]};
        }

        verts.push_back({p_mid, false, -1, {0, 0}});
        const int v_mid = int(verts.size()) - 1;
        hi.v0 = v_mid; hi.v1 = e.v1;
        hi.sw_v0 = false; hi.sw_v1 = e.sw_v1;
        e.v1 = v_mid; e.sw_v1 = false;

        hi.pts.push_back(p_mid);
        hi.pts.insert(hi.pts.end(), e.pts.begin() + k + 1, e.pts.end());
        e.pts.resize(k + 1); e.pts.push_back(p_mid);

        hi.ha.uv.push_back(uva_mid);
        hi.ha.uv.insert(hi.ha.uv.end(), e.ha.uv.begin() + k + 1, e.ha.uv.end());
        e.ha.uv.resize(k + 1); e.ha.uv.push_back(uva_mid);

        hi.hb.uv.push_back(uvb_mid);
        hi.hb.uv.insert(hi.hb.uv.end(), e.hb.uv.begin() + k + 1, e.hb.uv.end());
        e.hb.uv.resize(k + 1); e.hb.uv.push_back(uvb_mid);

        if (e.kind == EKind::CapCut) {
            hi.x_path.push_back(x_mid);
            hi.x_path.insert(hi.x_path.end(), e.x_path.begin() + k + 1, e.x_path.end());
            e.x_path.resize(k + 1); e.x_path.push_back(x_mid);
        } else {
            hi.y_path.push_back(y_mid);
            hi.y_path.insert(hi.y_path.end(), e.y_path.begin() + k + 1, e.y_path.end());
            e.y_path.resize(k + 1); e.y_path.push_back(y_mid);
        }
        return hi;
    }

    void split_all_at_line(int target_chart, int coord, double target_val, bool periodic_coord) {
        auto signed_diff = [&](double v) {
            return periodic_coord ? std::remainder(v - target_val, 2 * PI) : (v - target_val);
        };
        for (int which = 0; which < 2; ++which) {
            for (size_t ei = 0; ei < edges.size(); ++ei) {
                if (edges[ei].kind == EKind::Rim && coord == 1 && (target_chart == 0 || target_chart == 1))
                    continue;
                const HalfEdge& he = which == 0 ? edges[ei].ha : edges[ei].hb;
                if (he.chart != target_chart) continue;
                const size_t m = he.uv.size();
                for (size_t k = 0; k + 1 < m; ++k) {
                    const double d0 = signed_diff(he.uv[k][coord]);
                    const double d1 = signed_diff(he.uv[k + 1][coord]);
                    if (k > 0 && std::abs(d0) <= 1e-7) {
                        double dp = 0.0, dn = 0.0;
                        for (size_t kp = k; kp-- > 0;) { dp = signed_diff(he.uv[kp][coord]); if (std::abs(dp) > 1e-7) break; }
                        for (size_t kn = k + 1; kn < m; ++kn) { dn = signed_diff(he.uv[kn][coord]); if (std::abs(dn) > 1e-7) break; }
                        if (dp * dn < 0.0 &&
                            std::hypot(he.uv[k][0] - he.uv.front()[0], he.uv[k][1] - he.uv.front()[1]) >= 1e-5 &&
                            std::hypot(he.uv[k][0] - he.uv.back()[0],  he.uv[k][1] - he.uv.back()[1])  >= 1e-5) {
                            Edge tail = split_edge_at(edges[ei], k, 0.0);
                            auto snap_uv = [&](HalfEdge& h_lo, HalfEdge& h_hi, int w_idx) {
                                if (w_idx != which || h_lo.chart != target_chart) return;
                                double& vlo = h_lo.uv.back()[coord];
                                double& vhi = h_hi.uv.front()[coord];
                                vlo = periodic_coord ? (vlo - std::remainder(vlo - target_val, 2 * PI)) : target_val;
                                vhi = vlo;
                            };
                            snap_uv(edges[ei].ha, tail.ha, 0);
                            snap_uv(edges[ei].hb, tail.hb, 1);
                            edges.push_back(std::move(tail));
                            break;
                        }
                    }
                    if (std::abs(d0) <= 1e-7 || std::abs(d1) <= 1e-7) continue;
                    if (!((d0 < 0 && d1 > 0) || (d0 > 0 && d1 < 0)) || std::abs(d1 - d0) > 1.5) continue;
                    double lo = 0.0, hi_a = 1.0;
                    const bool neg0 = d0 < 0;
                    for (int it = 0; it < 46; ++it) {
                        const double mid = 0.5 * (lo + hi_a);
                        const Edge& e_copy = edges[ei];
                        double val_mid = 0.0;
                        if (e_copy.kind == EKind::Rim) {
                            const double th = e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
                            val_mid = (which == 0) ? (coord == 0 ? th : e_copy.fixed_param)
                                                   : cap_uv_from_rim(e_copy.bk_or_end, e_copy.side_a, th)[coord];
                        } else if (e_copy.kind == EKind::BrSeam) {
                            const double phi = e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
                            double th_s, t_s;
                            solve_bridge(e_copy.bk_or_end, phi, e_copy.fixed_param, th_s, t_s);
                            val_mid = coord == 0 ? th_s : t_s;
                        } else if (e_copy.kind == EKind::BrSide) {
                            const double sv = e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
                            double phi = e_copy.y_path[k][1] + mid * (e_copy.y_path[k + 1][1] - e_copy.y_path[k][1]);
                            double uw  = e_copy.y_path[k][2] + mid * (e_copy.y_path[k + 1][2] - e_copy.y_path[k][2]);
                            double tw  = e_copy.y_path[k][3] + mid * (e_copy.y_path[k + 1][3] - e_copy.y_path[k][3]);
                            solve_bridge_side(e_copy.bk_or_end, e_copy.side_b, sv, phi, uw, tw);
                            val_mid = coord == 0 ? uw : tw;
                        } else if (e_copy.kind == EKind::CapCut) {
                            const int e_idx = e_copy.bk_or_end, w_side = e_copy.side_b;
                            const Fold fold{c, w_side == 0 ? r : -r, caps[e_idx].te, caps[e_idx].inward};
                            double x[3], tang[3];
                            for (int d = 0; d < 3; ++d) {
                                x[d] = e_copy.x_path[k][d] + mid * (e_copy.x_path[k + 1][d] - e_copy.x_path[k][d]);
                                tang[d] = e_copy.x_path[k + 1][d] - e_copy.x_path[k][d];
                            }
                            const double tsz = std::hypot(std::hypot(tang[0], tang[1]), tang[2]);
                            for (double& v : tang) v /= tsz;
                            for (int nit = 0; nit < 15; ++nit) {
                                double f[2], j[2][3];
                                fold.on_torus(x, f, j);
                                double mm[3][4] = {{j[0][0], j[0][1], j[0][2], -f[0]}, {j[1][0], j[1][1], j[1][2], -f[1]}, {tang[0], tang[1], tang[2], 0.0}}, st[3];
                                if (!solve3(mm, st)) break;
                                for (int d = 0; d < 3; ++d) x[d] += st[d];
                                if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-11) break;
                            }
                            if (which == 0) {
                                const double wk = cap_w_angle(e_idx, w_side, x);
                                val_mid = cap_uv_from_lift(e_idx, x[2], wk)[coord];
                            } else {
                                val_mid = x[coord];
                            }
                        } else {
                            double y[4], tang[4];
                            for (int d = 0; d < 4; ++d) {
                                y[d] = e_copy.y_path[k][d] + mid * (e_copy.y_path[k + 1][d] - e_copy.y_path[k][d]);
                                tang[d] = e_copy.y_path[k + 1][d] - e_copy.y_path[k][d];
                            }
                            if (e_copy.side_a == e_copy.side_b && 0.5 * std::hypot(std::remainder(y[2] - y[0], 2 * PI), y[3] - y[1]) < 0.16) {
                                const Fold fold{c, e_copy.side_a == 0 ? r : -r, to, -1.0};
                                const double du = std::remainder(y[2] - y[0], 2 * PI), dt = y[3] - y[1];
                                const double rho = 0.5 * std::hypot(du, dt);
                                double cx[3] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
                                crease_exact(fold, rho, cx);
                                const double m_u = e_copy.y_path[k][0] + std::remainder(cx[0] - e_copy.y_path[k][0], 2 * PI);
                                y[0] = m_u - rho * std::cos(cx[2]); y[1] = cx[1] - rho * std::sin(cx[2]);
                                y[2] = e_copy.y_path[k][2] + std::remainder(m_u + rho * std::cos(cx[2]) - e_copy.y_path[k][2], 2 * PI);
                                y[3] = cx[1] + rho * std::sin(cx[2]);
                            } else {
                                const double n4 = std::sqrt(tang[0]*tang[0]+tang[1]*tang[1]+tang[2]*tang[2]+tang[3]*tang[3]);
                                for (double& v : tang) v /= n4;
                                side_correct(e_copy.side_a, e_copy.side_b, y, tang);
                            }
                            val_mid = y[2 * which + coord];
                        }
                        if ((signed_diff(val_mid) < 0) == neg0) lo = mid; else hi_a = mid;
                    }
                    const double alpha = 0.5 * (lo + hi_a);
                    const double u_est = he.uv[k][0] + alpha * (he.uv[k + 1][0] - he.uv[k][0]);
                    const double t_est = he.uv[k][1] + alpha * (he.uv[k + 1][1] - he.uv[k][1]);
                    if (std::hypot(u_est - he.uv.front()[0], t_est - he.uv.front()[1]) < 1e-5 ||
                        std::hypot(u_est - he.uv.back()[0],  t_est - he.uv.back()[1])  < 1e-5)
                        continue;
                    Edge tail = split_edge_at(edges[ei], k, alpha);
                    auto snap_uv = [&](HalfEdge& h_lo, HalfEdge& h_hi, int w_idx) {
                        if (w_idx != which || h_lo.chart != target_chart) return;
                        double& vlo = h_lo.uv.back()[coord];
                        double& vhi = h_hi.uv.front()[coord];
                        vlo = periodic_coord ? (vlo - std::remainder(vlo - target_val, 2 * PI)) : target_val;
                        vhi = vlo;
                    };
                    snap_uv(edges[ei].ha, tail.ha, 0);
                    snap_uv(edges[ei].hb, tail.hb, 1);
                    edges.push_back(std::move(tail));
                    break;
                }
            }
        }
    }

    // Fit 3D NurbsCurve + 2D Curve2d pcurves for every split Stage-1 edge
    void fit_stage1_edge(BRep& b, Edge& e) {
        // Ensure any swallowtail edge starts at v0 (sw_v0 == true, sw_v1 == false)
        if (!e.sw_v0 && e.sw_v1) {
            std::swap(e.v0, e.v1);
            std::swap(e.sw_v0, e.sw_v1);
            std::reverse(e.pts.begin(), e.pts.end());
            std::reverse(e.ha.uv.begin(), e.ha.uv.end());
            std::reverse(e.hb.uv.begin(), e.hb.uv.end());
            e.ha.forward = !e.ha.forward;
            e.hb.forward = !e.hb.forward;
            std::reverse(e.x_path.begin(), e.x_path.end());
            std::reverse(e.y_path.begin(), e.y_path.end());
        }

        struct Two {
            std::array<double, 2> v;
            Two operator*(double f) const { return {{v[0] * f, v[1] * f}}; }
            Two operator+(const Two& o) const { return {{v[0] + o.v[0], v[1] + o.v[1]}}; }
        };
        struct Three {
            std::array<double, 3> v;
            Three operator*(double f) const { return {{v[0] * f, v[1] * f, v[2] * f}}; }
            Three operator+(const Three& o) const { return {{v[0] + o.v[0], v[1] + o.v[1], v[2] + o.v[2]}}; }
        };
        struct Four {
            std::array<double, 4> v;
            Four operator*(double f) const { return {{v[0] * f, v[1] * f, v[2] * f, v[3] * f}}; }
            Four operator+(const Four& o) const { return {{v[0] + o.v[0], v[1] + o.v[1], v[2] + o.v[2], v[3] + o.v[3]}}; }
        };

        if (e.kind == EKind::Rim) {
            const double th0 = e.ha.uv.front()[0], th1 = e.ha.uv.back()[0], te = e.fixed_param;
            const double sgn = th1 >= th0 ? 1.0 : -1.0, span = std::abs(th1 - th0);
            const Fold fold{c, e.side_a == 0 ? r : -r, te, 1.0};
            NurbsCurve world;
            for (int n = 16; n <= 512; n *= 2) {
                const double h = span / n;
                std::vector<nurbs_hermite::QuinticSpan> wsp(n);
                double worst = 0.0;
                auto jet = [&](double s_val, Point& w, Vector& w1, Vector& w2) {
                    V3 dd[5];
                    w = pt(fold.offset(th0 + sgn * s_val, te, dd));
                    w1 = vec(dd[0] * sgn);
                    w2 = vec(dd[2]);
                };
                for (int i = 0; i < n; ++i) {
                    wsp[i].first = h * i; wsp[i].last = i + 1 == n ? span : h * (i + 1);
                    jet(wsp[i].first, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                    jet(wsp[i].last,  wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
                }
                world = nurbs_hermite::quintic(wsp);
                for (int i = 0; i < n; ++i) {
                    const double sm = h * (i + 0.5);
                    const Point pm = world.point_at(sm);
                    worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - fold.offset(th0 + sgn * sm, te)));
                }
                if (worst <= 0.05 * tolerance) break;
            }
            require(world.is_valid(), "Rim world invalid");
            e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
            e.straight_a = true;
            e.straight_b = false;
            return;
        }

        if (e.kind == EKind::BrSeam) {
            const int bk = e.bk_or_end;
            const double p0 = e.ha.uv.front()[0], p1 = e.ha.uv.back()[0], sv = e.fixed_param;
            const double sgn = p1 >= p0 ? 1.0 : -1.0, span = std::abs(p1 - p0);
            const Fold fold{c, e.side_b == 0 ? r : -r, to, -1.0};
            const double ref_u = e.hb.uv.front()[0];
            NurbsCurve world, flat_s;
            for (int n = 8; n <= 256; n *= 2) {
                const double h = span / n;
                std::vector<std::array<double, 2>> uv(n + 1);
                std::vector<Two> d1(n + 1);
                double prev_u = ref_u;
                for (int i = 0; i <= n; ++i) {
                    const double phi = i == n ? p1 : p0 + sgn * h * i;
                    double th_s, t_s, dth[2][2];
                    require(solve_bridge(bk, phi, sv, th_s, t_s, dth), "BrSeam fit solve");
                    th_s = prev_u + std::remainder(th_s - prev_u, 2 * PI);
                    prev_u = th_s;
                    uv[i] = {th_s, t_s};
                    d1[i] = {{dth[0][0] * sgn, dth[1][0] * sgn}};
                }
                const auto d2 = second(d1, h);
                std::vector<nurbs_hermite::QuinticSpan> wsp(n), fsp(n);
                auto jet = [&](int i, Point& fp, Vector& f1, Vector& f2, Point& wp, Vector& w1, Vector& w2) {
                    V3 dd[5];
                    wp = pt(fold.offset(uv[i][0], uv[i][1], dd));
                    const double a = d1[i].v[0], bq = d1[i].v[1], a2 = d2[i].v[0], b2 = d2[i].v[1];
                    w1 = vec(dd[0] * a + dd[1] * bq);
                    w2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2);
                    fp = Point(uv[i][0], uv[i][1], 0);
                    f1 = Vector(a, bq, 0); f2 = Vector(a2, b2, 0);
                };
                for (int i = 0; i < n; ++i) {
                    wsp[i].first = fsp[i].first = h * i;
                    wsp[i].last  = fsp[i].last  = i + 1 == n ? span : h * (i + 1);
                    jet(i,     fsp[i].start, fsp[i].start_derivative, fsp[i].start_second, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                    jet(i + 1, fsp[i].end,   fsp[i].end_derivative,   fsp[i].end_second,   wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
                }
                world = nurbs_hermite::quintic(wsp);
                flat_s = nurbs_hermite::quintic(fsp);
                double worst = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double sm = h * (i + 0.5);
                    V3 pk, du, dv, dn; double tp;
                    eval_chart(4 + bk, p0 + sgn * sm, sv, pk, du, dv, dn, tp);
                    const Point pm = world.point_at(sm);
                    worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - pk));
                }
                if (worst <= 0.05 * tolerance) break;
            }
            require(world.is_valid() && flat_s.is_valid(), "BrSeam spline invalid");
            e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
            e.straight_a = true;
            e.pc_b = Curve2d(flat_s); e.has_pcb = true;
            return;
        }

        if (e.kind == EKind::BrSide) {
            const int bk = e.bk_or_end, w_side = e.side_b;
            const double s0_v = e.y_path.front()[0], s1_v = e.y_path.back()[0];
            const double sgn = s1_v >= s0_v ? 1.0 : -1.0, span = std::abs(s1_v - s0_v);
            const Fold fold{c, w_side == 0 ? r : -r, to, -1.0};
            NurbsCurve world, flat_br, flat_w;
            for (int n = 8; n <= 256; n *= 2) {
                const double h = span / n;
                std::vector<std::array<double, 3>> q(n + 1);
                std::vector<Three> d1(n + 1);
                for (int i = 0; i <= n; ++i) {
                    const double sv = i == n ? s1_v : s0_v + sgn * h * i;
                    double f = double(i) / n * (e.y_path.size() - 1);
                    size_t kz = std::min(size_t(f), e.y_path.size() - 2);
                    double af = f - kz;
                    double phi = e.y_path[kz][1] + af * (e.y_path[kz + 1][1] - e.y_path[kz][1]);
                    double uw  = e.y_path[kz][2] + af * (e.y_path[kz + 1][2] - e.y_path[kz][2]);
                    double tw  = e.y_path[kz][3] + af * (e.y_path[kz + 1][3] - e.y_path[kz][3]);
                    double sl[3];
                    require(solve_bridge_side(bk, w_side, sv, phi, uw, tw, sl), "BrSide node solve");
                    if (i > 0) uw = q[i - 1][1] + std::remainder(uw - q[i - 1][1], 2 * PI);
                    else uw = e.hb.uv.front()[0] + std::remainder(uw - e.hb.uv.front()[0], 2 * PI);
                    q[i] = {phi, uw, tw};
                    d1[i] = {{sl[0] * sgn, sl[1] * sgn, sl[2] * sgn}};
                }
                const auto d2 = second(d1, h);
                std::vector<nurbs_hermite::QuinticSpan> wsp(n), bsp(n), ssp(n);
                auto jet = [&](int i, Point& bp, Vector& b1, Vector& b2, Point& sp, Vector& s1, Vector& s2, Point& wp, Vector& w1, Vector& w2) {
                    const double sv = i == n ? s1_v : s0_v + sgn * h * i;
                    V3 dd[5];
                    wp = pt(fold.offset(q[i][1], q[i][2], dd));
                    const double a = d1[i].v[1], bq = d1[i].v[2], a2v = d2[i].v[1], b2v = d2[i].v[2];
                    w1 = vec(dd[0] * a + dd[1] * bq);
                    w2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2v + dd[1] * b2v);
                    bp = Point(q[i][0], sv, 0);
                    b1 = Vector(d1[i].v[0], sgn, 0); b2 = Vector(d2[i].v[0], 0, 0);
                    sp = Point(q[i][1], q[i][2], 0);
                    s1 = Vector(a, bq, 0); s2 = Vector(a2v, b2v, 0);
                };
                for (int i = 0; i < n; ++i) {
                    wsp[i].first = bsp[i].first = ssp[i].first = h * i;
                    wsp[i].last  = bsp[i].last  = ssp[i].last  = i + 1 == n ? span : h * (i + 1);
                    jet(i,     bsp[i].start, bsp[i].start_derivative, bsp[i].start_second, ssp[i].start, ssp[i].start_derivative, ssp[i].start_second, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                    jet(i + 1, bsp[i].end,   bsp[i].end_derivative,   bsp[i].end_second,   ssp[i].end,   ssp[i].end_derivative,   ssp[i].end_second,   wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
                }
                world = nurbs_hermite::quintic(wsp);
                flat_br = nurbs_hermite::quintic(bsp);
                flat_w  = nurbs_hermite::quintic(ssp);
                double worst = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double sm = h * (i + 0.5), svm = s0_v + sgn * sm;
                    double phi = 0.5 * (q[i][0] + q[i + 1][0]);
                    double uw  = 0.5 * (q[i][1] + q[i + 1][1]);
                    double tw  = 0.5 * (q[i][2] + q[i + 1][2]);
                    solve_bridge_side(bk, w_side, svm, phi, uw, tw);
                    const Point pm = world.point_at(sm);
                    worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - fold.offset(uw, tw)));
                }
                if (worst <= 0.05 * tolerance) break;
            }
            require(world.is_valid() && flat_br.is_valid() && flat_w.is_valid(), "BrSide spline invalid");
            e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
            e.pc_a = Curve2d(flat_br); e.has_pca = true;
            e.pc_b = Curve2d(flat_w);  e.has_pcb = true;
            return;
        }

        if (e.kind == EKind::CapCut) {
            const int e_idx = e.bk_or_end, w_side = e.side_b;
            const Fold fold{c, w_side == 0 ? r : -r, caps[e_idx].te, caps[e_idx].inward};
            const auto& xp = e.x_path;
            double dx[3] = {xp.back()[0] - xp.front()[0], xp.back()[1] - xp.front()[1], xp.back()[2] - xp.front()[2]};
            const double span = std::hypot(std::hypot(dx[0], dx[1]), dx[2]);
            const double u_hat[3] = {dx[0] / span, dx[1] / span, dx[2] / span};
            auto solve_xi = [&](double xi, double x[3], double sl[3]) -> bool {
                for (int it = 0; it < 25; ++it) {
                    double f[2], j[2][3];
                    fold.on_torus(x, f, j);
                    const double f2 = (x[0] - xp.front()[0]) * u_hat[0] + (x[1] - xp.front()[1]) * u_hat[1] + (x[2] - xp.front()[2]) * u_hat[2] - xi;
                    double m[3][4] = {{j[0][0], j[0][1], j[0][2], -f[0]}, {j[1][0], j[1][1], j[1][2], -f[1]}, {u_hat[0], u_hat[1], u_hat[2], -f2}}, st[3];
                    if (!solve3(m, st)) return false;
                    const double sn = std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]);
                    if (!(sn < 0.5)) return false;
                    for (int d = 0; d < 3; ++d) x[d] += st[d];
                    if (sn < 1e-11 || (it == 24 && sn < 1e-5)) {
                        if (sl) {
                            fold.on_torus(x, f, j);
                            double ms[3][4] = {{j[0][0], j[0][1], j[0][2], 0.0}, {j[1][0], j[1][1], j[1][2], 0.0}, {u_hat[0], u_hat[1], u_hat[2], 1.0}};
                            if (!solve3(ms, sl)) return false;
                        }
                        return true;
                    }
                }
                return false;
            };
            NurbsCurve world, flat_w;
            for (int n = 6; n <= 512; n *= 2) {
                const double h = span / n;
                std::vector<std::array<double, 3>> q(n + 1);
                std::vector<Three> d1(n + 1);
                std::vector<char> has_d(n + 1, 1);
                size_t kz = 0;
                for (int i = 0; i <= n; ++i) {
                    const double xi = i == n ? span : h * i;
                    while (kz + 2 < xp.size() && ((xp[kz + 1][0] - xp.front()[0]) * u_hat[0] + (xp[kz + 1][1] - xp.front()[1]) * u_hat[1] + (xp[kz + 1][2] - xp.front()[2]) * u_hat[2]) < xi)
                        ++kz;
                    const double xi0 = (xp[kz][0] - xp.front()[0]) * u_hat[0] + (xp[kz][1] - xp.front()[1]) * u_hat[1] + (xp[kz][2] - xp.front()[2]) * u_hat[2];
                    const double xi1 = (xp[kz + 1][0] - xp.front()[0]) * u_hat[0] + (xp[kz + 1][1] - xp.front()[1]) * u_hat[1] + (xp[kz + 1][2] - xp.front()[2]) * u_hat[2];
                    const double af = std::clamp((xi - xi0) / std::max(1e-12, xi1 - xi0), 0.0, 1.0);
                    double x[3] = {xp[kz][0] + af * (xp[kz + 1][0] - xp[kz][0]), xp[kz][1] + af * (xp[kz + 1][1] - xp[kz][1]), xp[kz][2] + af * (xp[kz + 1][2] - xp[kz][2])};
                    if (i == 0) { x[0] = xp.front()[0]; x[1] = xp.front()[1]; x[2] = xp.front()[2]; }
                    if (i == n) { x[0] = xp.back()[0];  x[1] = xp.back()[1];  x[2] = xp.back()[2]; }
                    double sl[3]{};
                    const bool ok = solve_xi(xi, x, sl);
                    if (i == 0 || i == n) {
                        const auto& end = i == 0 ? xp.front() : xp.back();
                        const bool drifted = !ok || norm(fold.offset(x[0], x[1]) - fold.offset(end[0], end[1])) > 1e-9;
                        q[i] = drifted ? end : std::array<double, 3>{x[0], x[1], x[2]};
                        if (drifted) has_d[i] = 0;
                        else d1[i] = {{sl[0], sl[1], sl[2]}};
                    } else {
                        require(ok, "CapCut node solve");
                        q[i] = {x[0], x[1], x[2]}; d1[i] = {{sl[0], sl[1], sl[2]}};
                    }
                }
                auto bad_end3 = [&](int idx, int nxt, double sgn) {
                    if (!has_d[idx]) return true;
                    double nd2 = 0.0, ns2 = 0.0, dt = 0.0;
                    for (int d = 0; d < 3; ++d) {
                        const double sv = sgn * (q[nxt][d] - q[idx][d]) / h;
                        nd2 += d1[idx].v[d] * d1[idx].v[d];
                        ns2 += sv * sv;
                        dt  += d1[idx].v[d] * sv;
                    }
                    const double nd = std::sqrt(nd2), ns = std::sqrt(ns2);
                    return !(nd > 1e-12 && nd <= 2.2 * ns && dt >= 0.75 * nd * ns);
                };
                if (bad_end3(0, 1, 1.0))
                    for (int d = 0; d < 3; ++d) d1[0].v[d] = (q[1][d] - q[0][d]) / h;
                if (bad_end3(n, n - 1, -1.0))
                    for (int d = 0; d < 3; ++d) d1[n].v[d] = (q[n][d] - q[n - 1][d]) / h;
                const auto d2 = second(d1, h);
                std::vector<nurbs_hermite::QuinticSpan> wsp(n), ssp(n);
                auto jet = [&](int i, Point& sp, Vector& s1, Vector& s2, Point& wp, Vector& w1, Vector& w2) {
                    V3 dd[5];
                    wp = pt(fold.offset(q[i][0], q[i][1], dd));
                    const double a = d1[i].v[0], bq = d1[i].v[1], a2 = d2[i].v[0], b2 = d2[i].v[1];
                    w1 = vec(dd[0] * a + dd[1] * bq);
                    w2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2);
                    sp = Point(q[i][0], q[i][1], 0);
                    s1 = Vector(a, bq, 0); s2 = Vector(a2, b2, 0);
                };
                for (int i = 0; i < n; ++i) {
                    wsp[i].first = ssp[i].first = h * i;
                    wsp[i].last  = ssp[i].last  = i + 1 == n ? span : h * (i + 1);
                    jet(i,     ssp[i].start, ssp[i].start_derivative, ssp[i].start_second, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                    jet(i + 1, ssp[i].end,   ssp[i].end_derivative,   ssp[i].end_second,   wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
                }
                world  = nurbs_hermite::quintic(wsp);
                flat_w = nurbs_hermite::quintic(ssp);
                double worst = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double xim = h * (i + 0.5);
                    double xm[3] = {0.5 * (q[i][0] + q[i + 1][0]), 0.5 * (q[i][1] + q[i + 1][1]), 0.5 * (q[i][2] + q[i + 1][2])};
                    solve_xi(xim, xm, nullptr);
                    const Point pm = world.point_at(xim);
                    worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - fold.offset(xm[0], xm[1])));
                }
                if (worst <= 0.05 * tolerance || h <= 1.5e-3) break;
            }
            require(world.is_valid() && flat_w.is_valid(), "CapCut spline invalid");
            e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
            e.straight_a = false;
            e.pc_b = Curve2d(flat_w); e.has_pcb = true;
            return;
        }

        // SideSide edge
        const int sA = e.side_a, sB = e.side_b;
        const Fold foldA{c, sA == 0 ? r : -r, to, -1.0};
        if (e.sw_v0) {
            // Swallowtail crease from v0 (rho = 0) to v1 (rho = rho_end)
            const auto& y_end = e.y_path.back();
            const double du_end = std::remainder(y_end[2] - y_end[0], 2 * PI), dt_end = y_end[3] - y_end[1];
            const double rho_end = 0.5 * std::hypot(du_end, dt_end);
            // Check sign: at y_end, is ha = m - rho*e and hb = m + rho*e?
            const double psi_end = std::atan2(dt_end, du_end);
            const double u_refA = e.ha.uv.front()[0], u_refB = e.hb.uv.front()[0];
            NurbsCurve world, fa, fb;
            for (int n = 16; n <= 256; n *= 2) {
                const double h = rho_end / n;
                std::vector<std::array<double, 3>> cx(n + 1), d(n + 1);
                cx[n] = {y_end[0] + 0.5 * du_end, 0.5 * (y_end[1] + y_end[3]), psi_end};
                bool ok = true;
                for (int i = n; i >= 1 && ok; --i) {
                    if (i < n) for (int z = 0; z < 3; ++z) cx[i][z] = cx[i + 1][z] - h * d[i + 1][z];
                    ok = crease_exact(foldA, h * i, cx[i].data(), d[i].data());
                }
                require(ok, "SW crease fit failed");
                for (int i = n - 1; i >= 1; --i)
                    cx[i][2] = cx[i + 1][2] + std::remainder(cx[i][2] - cx[i + 1][2], 2 * PI);
                for (int z = 0; z < 3; ++z) cx[0][z] = (4 * cx[1][z] - cx[2][z]) / 3;
                require(swallowtail_exact(foldA, cx[0].data()), "SW endpoint fit failed");
                cx[0][2] = cx[1][2] + std::remainder(cx[0][2] - cx[1][2], 2 * PI);
                d[0] = {0.0, 0.0, 0.0};
                // Unwrap cx[i][0] continuously from cx[0][0] near u_refA
                cx[0][0] = u_refA + std::remainder(cx[0][0] - u_refA, 2 * PI);
                for (int i = 1; i <= n; ++i)
                    cx[i][0] = cx[i - 1][0] + std::remainder(cx[i][0] - cx[i - 1][0], 2 * PI);
                const double shiftB = std::round((u_refB - cx[0][0]) / (2 * PI)) * (2 * PI);

                std::vector<Three> firsts(n + 1);
                for (int i = 0; i <= n; ++i) firsts[i] = {d[i]};
                const Three mirrored[2] = {firsts[1] * -1.0, firsts[2] * -1.0};
                const auto seconds = second(firsts, h, mirrored);
                auto jet = [&](int i, double sign, double u_sh, Point& uv, Vector& uv1, Vector& uv2, Point& w, Vector& w1, Vector& w2) {
                    const double rho = h * i, ev[2] = {std::cos(cx[i][2]), std::sin(cx[i][2])}, tv[2] = {-ev[1], ev[0]}, s1 = d[i][2], s2 = seconds[i].v[2];
                    double p[2], p1[2], p2[2];
                    for (int z = 0; z < 2; ++z) {
                        p[z] = cx[i][z] + sign * rho * ev[z];
                        p1[z] = d[i][z] + sign * (ev[z] + rho * tv[z] * s1);
                        p2[z] = seconds[i].v[z] + sign * (2 * tv[z] * s1 + rho * (tv[z] * s2 - ev[z] * s1 * s1));
                    }
                    V3 dd[5];
                    w = pt(foldA.offset(p[0], p[1], dd));
                    w1 = vec(dd[0] * p1[0] + dd[1] * p1[1]);
                    w2 = vec(dd[2] * (p1[0] * p1[0]) + dd[3] * (2 * p1[0] * p1[1]) + dd[4] * (p1[1] * p1[1]) + dd[0] * p2[0] + dd[1] * p2[1]);
                    uv = Point(p[0] + u_sh, p[1], 0); uv1 = Vector(p1[0], p1[1], 0); uv2 = Vector(p2[0], p2[1], 0);
                };
                std::vector<nurbs_hermite::QuinticSpan> wsp(n), asp(n), bsp(n);
                for (int i = 0; i < n; ++i) {
                    Point un_p; Vector un_1, un_2;
                    wsp[i].first = asp[i].first = bsp[i].first = h * i;
                    wsp[i].last  = asp[i].last  = bsp[i].last  = i + 1 == n ? rho_end : h * (i + 1);
                    jet(i,     -1.0, 0.0,    asp[i].start, asp[i].start_derivative, asp[i].start_second, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                    jet(i + 1, -1.0, 0.0,    asp[i].end,   asp[i].end_derivative,   asp[i].end_second,   wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
                    jet(i,     +1.0, shiftB, bsp[i].start, bsp[i].start_derivative, bsp[i].start_second, un_p, un_1, un_2);
                    jet(i + 1, +1.0, shiftB, bsp[i].end,   bsp[i].end_derivative,   bsp[i].end_second,   un_p, un_1, un_2);
                }
                world = nurbs_hermite::quintic(wsp);
                fa = nurbs_hermite::quintic(asp);
                fb = nurbs_hermite::quintic(bsp);
                double worst = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double rm = h * (i + 0.5);
                    double cm[3] = {0.5*(cx[i][0]+cx[i+1][0]), 0.5*(cx[i][1]+cx[i+1][1]), 0.5*(cx[i][2]+cx[i+1][2])};
                    crease_exact(foldA, rm, cm);
                    const Point pm = world.point_at(rm);
                    worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - foldA.offset(cm[0] - rm * std::cos(cm[2]), cm[1] - rm * std::sin(cm[2]))));
                }
                if (worst <= 5 * fit) break;
            }
            require(world.is_valid() && fa.is_valid() && fb.is_valid(), "SW spline invalid");
            e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
            e.pc_a = Curve2d(fa); e.has_pca = true;
            e.pc_b = Curve2d(fb); e.has_pcb = true;
            return;
        }

        // Regular SideSide edge (no SW endpoint)
        const auto& yp = e.y_path;
        double dy[4] = {yp.back()[0] - yp.front()[0], yp.back()[1] - yp.front()[1], yp.back()[2] - yp.front()[2], yp.back()[3] - yp.front()[3]};
        const double span = std::sqrt(dy[0]*dy[0] + dy[1]*dy[1] + dy[2]*dy[2] + dy[3]*dy[3]);
        const double u_hat[4] = {dy[0] / span, dy[1] / span, dy[2] / span, dy[3] / span};
        auto solve_xi = [&](double xi, double y[4], double sl[4]) -> bool {
            const double cur_xi = (y[0]-yp.front()[0])*u_hat[0] + (y[1]-yp.front()[1])*u_hat[1] + (y[2]-yp.front()[2])*u_hat[2] + (y[3]-yp.front()[3])*u_hat[3];
            return side_correct(sA, sB, y, u_hat, xi - cur_xi, sl);
        };
        NurbsCurve world, fa, fb;
        for (int n = 16; n <= 512; n *= 2) {
            const double h = span / n;
            std::vector<std::array<double, 4>> q(n + 1);
            std::vector<Four> d1(n + 1);
            std::vector<char> has_d(n + 1, 1);
            size_t kz = 0;
            for (int i = 0; i <= n; ++i) {
                const double xi = i == n ? span : h * i;
                auto proj = [&](size_t m) {
                    return (yp[m][0]-yp.front()[0])*u_hat[0] + (yp[m][1]-yp.front()[1])*u_hat[1] + (yp[m][2]-yp.front()[2])*u_hat[2] + (yp[m][3]-yp.front()[3])*u_hat[3];
                };
                while (kz + 2 < yp.size() && proj(kz + 1) < xi) ++kz;
                const double xi0 = proj(kz), xi1 = proj(kz + 1);
                const double af = std::clamp((xi - xi0) / std::max(1e-12, xi1 - xi0), 0.0, 1.0);
                double y[4];
                for (int d = 0; d < 4; ++d) y[d] = i == 0 ? yp.front()[d] : (i == n ? yp.back()[d] : yp[kz][d] + af * (yp[kz + 1][d] - yp[kz][d]));
                double sl[4]{};
                const bool ok = solve_xi(xi, y, sl);
                if (i == 0 || i == n) {
                    const auto& end = i == 0 ? yp.front() : yp.back();
                    const bool drifted = !ok || norm(foldA.offset(y[0], y[1]) - foldA.offset(end[0], end[1])) > 1e-9;
                    q[i] = drifted ? end : std::array<double, 4>{y[0], y[1], y[2], y[3]};
                    if (drifted) has_d[i] = 0;
                    else d1[i] = {{sl[0], sl[1], sl[2], sl[3]}};
                } else {
                    require(ok, "SideSide node solve");
                    q[i] = {y[0], y[1], y[2], y[3]};
                    d1[i] = {{sl[0], sl[1], sl[2], sl[3]}};
                }
            }
            auto bad_end = [&](int idx, int nxt, double sgn) {
                if (!has_d[idx]) return true;
                double nd2 = 0.0, ns2 = 0.0, dt = 0.0;
                for (int d = 0; d < 4; ++d) {
                    const double sv = sgn * (q[nxt][d] - q[idx][d]) / h;
                    nd2 += d1[idx].v[d] * d1[idx].v[d];
                    ns2 += sv * sv;
                    dt  += d1[idx].v[d] * sv;
                }
                const double nd = std::sqrt(nd2), ns = std::sqrt(ns2);
                return !(nd > 1e-12 && nd <= 2.2 * ns && dt >= 0.75 * nd * ns);
            };
            if (bad_end(0, 1, 1.0))
                for (int d = 0; d < 4; ++d) d1[0].v[d] = (q[1][d] - q[0][d]) / h;
            if (bad_end(n, n - 1, -1.0))
                for (int d = 0; d < 4; ++d) d1[n].v[d] = (q[n][d] - q[n - 1][d]) / h;
            const auto d2 = second(d1, h);
            std::vector<nurbs_hermite::QuinticSpan> wsp(n), asp(n), bsp(n);
            auto jet = [&](int i, Point& ap, Vector& a1, Vector& a2, Point& bp, Vector& b1, Vector& b2, Point& wp, Vector& w1, Vector& w2) {
                V3 dd[5];
                wp = pt(foldA.offset(q[i][0], q[i][1], dd));
                const double a = d1[i].v[0], bq = d1[i].v[1], a2v = d2[i].v[0], b2v = d2[i].v[1];
                w1 = vec(dd[0] * a + dd[1] * bq);
                w2 = vec(dd[2] * (a * a) + dd[3] * (2 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2v + dd[1] * b2v);
                ap = Point(q[i][0], q[i][1], 0); a1 = Vector(a, bq, 0); a2 = Vector(a2v, b2v, 0);
                bp = Point(q[i][2], q[i][3], 0); b1 = Vector(d1[i].v[2], d1[i].v[3], 0); b2 = Vector(d2[i].v[2], d2[i].v[3], 0);
            };
            for (int i = 0; i < n; ++i) {
                wsp[i].first = asp[i].first = bsp[i].first = h * i;
                wsp[i].last  = asp[i].last  = bsp[i].last  = i + 1 == n ? span : h * (i + 1);
                jet(i,     asp[i].start, asp[i].start_derivative, asp[i].start_second, bsp[i].start, bsp[i].start_derivative, bsp[i].start_second, wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                jet(i + 1, asp[i].end,   asp[i].end_derivative,   asp[i].end_second,   bsp[i].end,   bsp[i].end_derivative,   bsp[i].end_second,   wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
            }
            world = nurbs_hermite::quintic(wsp);
            fa = nurbs_hermite::quintic(asp);
            fb = nurbs_hermite::quintic(bsp);
            double worst = 0.0, worst_2d = 0.0;
            for (int i = 0; i < n; ++i) {
                const double xim = h * (i + 0.5);
                double ym[4];
                for (int d = 0; d < 4; ++d) ym[d] = 0.5 * (q[i][d] + q[i + 1][d]);
                solve_xi(xim, ym, nullptr);
                const Point pm = world.point_at(xim), pa = fa.point_at(xim), pb = fb.point_at(xim);
                worst = std::max(worst, norm(V3{pm[0], pm[1], pm[2]} - foldA.offset(ym[0], ym[1])));
                worst_2d = std::max({worst_2d, std::hypot(pa[0] - ym[0], pa[1] - ym[1]), std::hypot(pb[0] - ym[2], pb[1] - ym[3])});
            }
            if (worst <= 0.05 * tolerance && worst_2d <= 2e-6) break;
        }
        require(world.is_valid() && fa.is_valid() && fb.is_valid(), "SideSide spline invalid");
        e.brep_edge = b.add_edge(b.add_curve_3d(Curve(world)), e.v0, e.v1, tolerance);
        e.pc_a = Curve2d(fa); e.has_pca = true;
        e.pc_b = Curve2d(fb); e.has_pcb = true;
    }

    // Fit isoparametric straight grid edge on Side `side` from (u0, t0) to (u1, t1)
    int make_side_iso_edge(BRep& b, int side, double u0, double t0, double u1, double t1, int v0, int v1) const {
        const Fold fold{c, side == 0 ? r : -r, to, -1.0};
        const double du = u1 - u0, dt = t1 - t0, span = std::hypot(du, dt);
        const double eu = du / span, et = dt / span;
        auto jet = [&](double s, Point& wp, Vector& w1, Vector& w2) {
            V3 dd[5];
            wp = pt(fold.offset(u0 + eu * s, t0 + et * s, dd));
            w1 = vec(dd[0] * eu + dd[1] * et);
            w2 = vec(dd[2] * (eu * eu) + dd[3] * (2 * eu * et) + dd[4] * (et * et));
        };
        std::vector<double> sn = {0.0, span};
        NurbsCurve world;
        for (int round = 0; round < 18; ++round) {
            const int n = int(sn.size()) - 1;
            std::vector<nurbs_hermite::QuinticSpan> wsp(n);
            for (int i = 0; i < n; ++i) {
                wsp[i].first = sn[i]; wsp[i].last = sn[i + 1];
                jet(sn[i],     wsp[i].start, wsp[i].start_derivative, wsp[i].start_second);
                jet(sn[i + 1], wsp[i].end,   wsp[i].end_derivative,   wsp[i].end_second);
            }
            world = nurbs_hermite::quintic(wsp);
            std::vector<double> nxt;
            bool split = false;
            for (int i = 0; i < n; ++i) {
                nxt.push_back(sn[i]);
                const double sm = 0.5 * (sn[i] + sn[i + 1]);
                const Point pm = world.point_at(sm);
                if (norm(V3{pm[0], pm[1], pm[2]} - fold.offset(u0 + eu * sm, t0 + et * sm)) > 0.08 * tolerance) {
                    nxt.push_back(sm);
                    split = true;
                }
            }
            nxt.push_back(sn.back());
            if (!split) break;
            sn = std::move(nxt);
        }
        require(world.is_valid(), "iso edge invalid");
        return b.add_edge(b.add_curve_3d(Curve(world)), v0, v1, tolerance);
    }

    // Fit NurbsSurface on Side `side` over [u_lo, u_hi] x [t_lo, t_hi]
    NurbsSurface fit_side_patch(int side, double u_lo, double u_hi, double t_lo, double t_hi) const {
        const double sr = side == 0 ? r : -r;
        std::vector<double> un, tn;
        const int nu0 = std::max(1, int(std::ceil((u_hi - u_lo) / (PI / 5))));
        const int nt0 = std::max(1, int(std::ceil((t_hi - t_lo) / (PI / 5))));
        for (int i = 0; i <= nu0; ++i) un.push_back(i == nu0 ? u_hi : u_lo + (u_hi - u_lo) * i / nu0);
        for (int j = 0; j <= nt0; ++j) tn.push_back(j == nt0 ? t_hi : t_lo + (t_hi - t_lo) * j / nt0);
        std::vector<Carried::Frame> frames;
        for (int round = 0;; ++round) {
            require(round < 20 && un.size() <= 512 && tn.size() <= 512, "side patch refine overflow");
            const int na = int(un.size()) - 1, nv = int(tn.size()) - 1;
            frames.assign(size_t(na + 1) * (nv + 1), {});
            for (int a = 0; a <= na; ++a)
                for (int bq = 0; bq <= nv; ++bq) {
                    frames[size_t(a) * (nv + 1) + bq] = c.frame(un[a], tn[bq]);
                    require(frames[size_t(a) * (nv + 1) + bq].area > 1e-8, "side patch hit umbilic pole");
                }
            std::vector<char> su(na, 0), st(nv, 0);
            auto offset = [&](double u, double v) {
                const auto d = c.derivatives(u, v);
                const V3 nn = cross(d[1], d[2]);
                return d[0] + nn * (sr / norm(nn));
            };
            auto jet = [&](int a, int bq, int i, int j) {
                const Carried::Frame& f = frames[size_t(a) * (nv + 1) + bq];
                return V3{f.s[0].c[i][j] + sr * f.n[0].c[i][j], f.s[1].c[i][j] + sr * f.n[1].c[i][j], f.s[2].c[i][j] + sr * f.n[2].c[i][j]};
            };
            auto skip_pt = [&](double u, double v) {
                for (const auto& br : bridges)
                    if (std::hypot(std::remainder(u - br.ths, 2 * PI), v - br.ts) < 0.35) {
                        auto [av, bv] = eval_ab(u, v);
                        if (std::hypot(av, bv) < 0.95 * br.s0) return true;
                    }
                return false;
            };
            for (int a = 0; a < na; ++a)
                for (int bq = 0; bq <= nv && !su[a]; ++bq) {
                    const double h = un[a + 1] - un[a], um = 0.5 * (un[a] + un[a + 1]);
                    if (skip_pt(un[a], tn[bq]) && skip_pt(um, tn[bq]) && skip_pt(un[a + 1], tn[bq])) continue;
                    const V3 mid = (jet(a, bq, 0, 0) + jet(a + 1, bq, 0, 0)) * 0.5 + (jet(a, bq, 1, 0) - jet(a + 1, bq, 1, 0)) * (5.0 * h / 32.0) + (jet(a, bq, 2, 0) + jet(a + 1, bq, 2, 0)) * (h * h / 32.0);
                    su[a] = norm(mid - offset(um, tn[bq])) > 0.25 * tolerance;
                }
            for (int bq = 0; bq < nv; ++bq)
                for (int a = 0; a <= na && !st[bq]; ++a) {
                    const double h = tn[bq + 1] - tn[bq], vm = 0.5 * (tn[bq] + tn[bq + 1]);
                    if (skip_pt(un[a], tn[bq]) && skip_pt(un[a], vm) && skip_pt(un[a], tn[bq + 1])) continue;
                    const V3 mid = (jet(a, bq, 0, 0) + jet(a, bq + 1, 0, 0)) * 0.5 + (jet(a, bq, 0, 1) - jet(a, bq + 1, 0, 1)) * (5.0 * h / 32.0) + (jet(a, bq, 0, 2) + jet(a, bq + 1, 0, 2)) * (h * h / 32.0);
                    st[bq] = norm(mid - offset(un[a], vm)) > 0.25 * tolerance;
                }
            if (std::find(su.begin(), su.end(), 1) == su.end() && std::find(st.begin(), st.end(), 1) == st.end())
                break;
            std::vector<double> nu, nt;
            for (int a = 0; a <= na; ++a) { nu.push_back(un[a]); if (a < na && su[a]) nu.push_back(0.5 * (un[a] + un[a + 1])); }
            for (int bq = 0; bq <= nv; ++bq) { nt.push_back(tn[bq]); if (bq < nv && st[bq]) nt.push_back(0.5 * (tn[bq] + tn[bq + 1])); }
            un = std::move(nu); tn = std::move(nt);
        }
        const int na = int(un.size()) - 1, nv = int(tn.size()) - 1;
        auto data = [&](int a, int bq, int i, int j) {
            const Carried::Frame& f = frames[size_t(a) * (nv + 1) + bq];
            const double scale = (i == 2 ? 2.0 : 1.0) * (j == 2 ? 2.0 : 1.0);
            return V3{(f.s[0].c[i][j] + sr * f.n[0].c[i][j]) * scale, (f.s[1].c[i][j] + sr * f.n[1].c[i][j]) * scale, (f.s[2].c[i][j] + sr * f.n[2].c[i][j]) * scale};
        };
        std::vector<std::array<NurbsCurve, 3>> along(na + 1);
        for (int a = 0; a <= na; ++a)
            for (int i = 0; i < 3; ++i) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                for (int bq = 0; bq < nv; ++bq)
                    spans[bq] = {tn[bq], tn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                along[a][i] = nurbs_hermite::quintic(spans);
                require(along[a][i].is_valid(), "side patch along invalid");
            }
        const int cvs = along[0][0].cv_count();
        std::vector<NurbsCurve> across(cvs);
        for (int j = 0; j < cvs; ++j) {
            std::vector<nurbs_hermite::QuinticSpan> spans(na);
            for (int a = 0; a < na; ++a) {
                auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                auto as_v = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                spans[a] = {un[a], un[a + 1], at(a, 0), at(a + 1, 0), as_v(a, 1), as_v(a + 1, 1), as_v(a, 2), as_v(a + 1, 2)};
            }
            across[j] = nurbs_hermite::quintic(spans);
            require(across[j].is_valid(), "side patch across invalid");
        }
        NurbsSurface surf;
        surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
        for (int k = 0; k < across[0].nurbsknot_count(); ++k) surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
        for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
        for (int i = 0; i < across[0].cv_count(); ++i)
            for (int j = 0; j < cvs; ++j)
                surf.set_cv(i, j, across[j].get_cv(i));
        return surf;
    }

    // Fit NurbsSurface on Bridge `bk` over [phi_lo, phi_hi] x [-s0, +s0]
    NurbsSurface fit_bridge_patch(int bk, double phi_lo, double phi_hi) const {
        const double s_lo = -bridges[bk].s0, s_hi = +bridges[bk].s0;
        const int chart = 4 + bk;
        std::vector<double> un, vn;
        for (int i = 0; i <= 8; ++i) un.push_back(i == 8 ? phi_hi : phi_lo + (phi_hi - phi_lo) * i / 8);
        for (int j = 0; j <= 4; ++j) vn.push_back(j == 4 ? s_hi : s_lo + (s_hi - s_lo) * j / 4);
        auto jet9 = [&](double u, double v, V3 out[3][3]) {
            const double eu = 1e-5, ev = 1e-5;
            V3 p, pu, pv, n; double tp;
            eval_chart(chart, u, v, p, pu, pv, n, tp);
            out[0][0] = p; out[1][0] = pu; out[0][1] = pv;
            V3 pp, pup, pvp, pm, pum, pvm;
            eval_chart(chart, u + eu, v, pp, pup, pvp, n, tp);
            eval_chart(chart, u - eu, v, pm, pum, pvm, n, tp);
            out[2][0] = (pup - pum) * (0.5 / eu);
            eval_chart(chart, u, v + ev, pp, pup, pvp, n, tp);
            eval_chart(chart, u, v - ev, pm, pum, pvm, n, tp);
            out[0][2] = (pvp - pvm) * (0.5 / ev);
            out[1][1] = (pup - pum) * (0.5 / ev);
            V3 pupp, pupm, pump, pumm, pvpp, pvpm, pvmp, pvmm;
            eval_chart(chart, u + eu, v + ev, pp, pupp, pvpp, n, tp);
            eval_chart(chart, u + eu, v - ev, pp, pupm, pvpm, n, tp);
            eval_chart(chart, u - eu, v + ev, pp, pump, pvmp, n, tp);
            eval_chart(chart, u - eu, v - ev, pp, pumm, pvmm, n, tp);
            out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
            out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
            out[2][2] = ((pupp + pumm - pupm - pump)) * (0.25 / (eu * ev)); // unused or small, better: d2v of d2u!
            // Exact central diff of out[2][0] in v for out[2][2]:
            V3 u2_vp = (pupp - pump) * (0.5 / eu), u2_vm = (pupm - pumm) * (0.5 / eu);
            out[2][2] = (u2_vp - u2_vm) * (1.0 / (ev * ev)); // wait: need u2 at v=0 too!
            const V3 u2_v0 = out[2][0];
            out[2][2] = (u2_vp + u2_vm - u2_v0 * 2.0) * (1.0 / (ev * ev));
        };
        std::vector<std::array<std::array<V3, 3>, 3>> grid;
        for (int round = 0;; ++round) {
            require(round < 16 && un.size() <= 256 && vn.size() <= 128, "bridge refine overflow");
            const int na = int(un.size()) - 1, nv = int(vn.size()) - 1;
            grid.assign(size_t(na + 1) * (nv + 1), {});
            for (int a = 0; a <= na; ++a)
                for (int bq = 0; bq <= nv; ++bq) {
                    V3 j9[3][3];
                    jet9(un[a], vn[bq], j9);
                    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) grid[size_t(a) * (nv + 1) + bq][i][j] = j9[i][j];
                }
            std::vector<char> su(na, 0), sv_sp(nv, 0);
            for (int a = 0; a < na; ++a)
                for (int bq = 0; bq <= nv && !su[a]; ++bq) {
                    const double h = un[a + 1] - un[a], um = 0.5 * (un[a] + un[a + 1]);
                    const auto &g0 = grid[size_t(a) * (nv + 1) + bq], &g1 = grid[size_t(a + 1) * (nv + 1) + bq];
                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[1][0] - g1[1][0]) * (5 * h / 32) + (g0[2][0] + g1[2][0]) * (h * h / 64);
                    V3 pe, pu, pv, n; double tp;
                    eval_chart(chart, um, vn[bq], pe, pu, pv, n, tp);
                    su[a] = norm(mid - pe) > 10.0 * fit;
                }
            for (int bq = 0; bq < nv; ++bq)
                for (int a = 0; a <= na && !sv_sp[bq]; ++a) {
                    const double h = vn[bq + 1] - vn[bq], vm = 0.5 * (vn[bq] + vn[bq + 1]);
                    const auto &g0 = grid[size_t(a) * (nv + 1) + bq], &g1 = grid[size_t(a) * (nv + 1) + bq + 1];
                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[0][1] - g1[0][1]) * (5 * h / 32) + (g0[0][2] + g1[0][2]) * (h * h / 64);
                    V3 pe, pu, pv, n; double tp;
                    eval_chart(chart, un[a], vm, pe, pu, pv, n, tp);
                    sv_sp[bq] = norm(mid - pe) > 10.0 * fit;
                }
            if (std::find(su.begin(), su.end(), 1) == su.end() && std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                break;
            std::vector<double> nu, nvv;
            for (int a = 0; a <= na; ++a) { nu.push_back(un[a]); if (a < na && su[a]) nu.push_back(0.5 * (un[a] + un[a + 1])); }
            for (int bq = 0; bq <= nv; ++bq) { nvv.push_back(vn[bq]); if (bq < nv && sv_sp[bq]) nvv.push_back(0.5 * (vn[bq] + vn[bq + 1])); }
            un = std::move(nu); vn = std::move(nvv);
        }
        const int na = int(un.size()) - 1, nv = int(vn.size()) - 1;
        auto data = [&](int a, int bq, int i, int j) { return grid[size_t(a) * (nv + 1) + bq][i][j]; };
        std::vector<std::array<NurbsCurve, 3>> along(na + 1);
        for (int a = 0; a <= na; ++a)
            for (int i = 0; i < 3; ++i) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                for (int bq = 0; bq < nv; ++bq)
                    spans[bq] = {vn[bq], vn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                along[a][i] = nurbs_hermite::quintic(spans);
                require(along[a][i].is_valid(), "bridge along invalid");
            }
        const int cvs = along[0][0].cv_count();
        std::vector<NurbsCurve> across(cvs);
        for (int j = 0; j < cvs; ++j) {
            std::vector<nurbs_hermite::QuinticSpan> spans(na);
            for (int a = 0; a < na; ++a) {
                auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                auto as_v = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                spans[a] = {un[a], un[a + 1], at(a, 0), at(a + 1, 0), as_v(a, 1), as_v(a + 1, 1), as_v(a, 2), as_v(a + 1, 2)};
            }
            across[j] = nurbs_hermite::quintic(spans);
            require(across[j].is_valid(), "bridge across invalid");
        }
        NurbsSurface surf;
        surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
        for (int k = 0; k < across[0].nurbsknot_count(); ++k) surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
        for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
        for (int i = 0; i < across[0].cv_count(); ++i)
            for (int j = 0; j < cvs; ++j)
                surf.set_cv(i, j, across[j].get_cv(i));
        return surf;
    }

    NurbsSurface fit_polar_umbilic_patch(double uz, double tz, double phi_lo, double phi_hi, double s_lo, double s_hi) const {
        std::vector<double> un, vn;
        const int nu0 = std::max(2, int(std::ceil((phi_hi - phi_lo) / 0.35)));
        const int nv0 = std::max(2, int(std::ceil((s_hi - s_lo) / 0.08)));
        for (int i = 0; i <= nu0; ++i) un.push_back(i == nu0 ? phi_hi : phi_lo + (phi_hi - phi_lo) * i / nu0);
        for (int j = 0; j <= nv0; ++j) vn.push_back(j == nv0 ? s_hi   : s_lo   + (s_hi   - s_lo)   * j / nv0);
        auto jet9 = [&](double u, double v, V3 out[3][3]) {
            const double eu = 1e-5, ev = 1e-5;
            V3 p, pu, pv;
            require(eval_umbilic_pt(uz, tz, u, v, p, pu, pv), "polar jet center");
            out[0][0] = p; out[1][0] = pu; out[0][1] = pv;
            V3 pp, pup, pvp, pm, pum, pvm;
            require(eval_umbilic_pt(uz, tz, u + eu, v, pp, pup, pvp), "polar jet +u");
            require(eval_umbilic_pt(uz, tz, u - eu, v, pm, pum, pvm), "polar jet -u");
            out[2][0] = (pup - pum) * (0.5 / eu);
            require(eval_umbilic_pt(uz, tz, u, v + ev, pp, pup, pvp), "polar jet +v");
            require(eval_umbilic_pt(uz, tz, u, v - ev, pm, pum, pvm), "polar jet -v");
            out[0][2] = (pvp - pvm) * (0.5 / ev);
            out[1][1] = (pup - pum) * (0.5 / ev);
            V3 pupp, pupm, pump, pumm, pvpp, pvpm, pvmp, pvmm;
            require(eval_umbilic_pt(uz, tz, u + eu, v + ev, pp, pupp, pvpp), "polar jet ++");
            require(eval_umbilic_pt(uz, tz, u + eu, v - ev, pp, pupm, pvpm), "polar jet +-");
            require(eval_umbilic_pt(uz, tz, u - eu, v + ev, pp, pump, pvmp), "polar jet -+");
            require(eval_umbilic_pt(uz, tz, u - eu, v - ev, pp, pumm, pvmm), "polar jet --");
            out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
            out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
            const V3 u2_vp = (pupp - pump) * (0.5 / eu), u2_vm = (pupm - pumm) * (0.5 / eu);
            out[2][2] = (u2_vp + u2_vm - out[2][0] * 2.0) * (1.0 / (ev * ev));
        };
        std::vector<std::array<std::array<V3, 3>, 3>> grid;
        for (int round = 0;; ++round) {
            require(round < 14 && un.size() <= 256 && vn.size() <= 128, "polar side refine overflow");
            const int na = int(un.size()) - 1, nv = int(vn.size()) - 1;
            grid.assign(size_t(na + 1) * (nv + 1), {});
            for (int a = 0; a <= na; ++a)
                for (int bq = 0; bq <= nv; ++bq) {
                    V3 j9[3][3];
                    jet9(un[a], vn[bq], j9);
                    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) grid[size_t(a) * (nv + 1) + bq][i][j] = j9[i][j];
                }
            std::vector<char> su(na, 0), sv_sp(nv, 0);
            for (int a = 0; a < na; ++a)
                for (int bq = 0; bq <= nv && !su[a]; ++bq) {
                    const double h = un[a + 1] - un[a], um = 0.5 * (un[a] + un[a + 1]);
                    const auto &g0 = grid[size_t(a) * (nv + 1) + bq], &g1 = grid[size_t(a + 1) * (nv + 1) + bq];
                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[1][0] - g1[1][0]) * (5 * h / 32) + (g0[2][0] + g1[2][0]) * (h * h / 64);
                    V3 pe, pu, pv;
                    require(eval_umbilic_pt(uz, tz, um, vn[bq], pe, pu, pv), "polar mid u");
                    su[a] = norm(mid - pe) > 0.2 * tolerance;
                }
            for (int bq = 0; bq < nv; ++bq)
                for (int a = 0; a <= na && !sv_sp[bq]; ++a) {
                    const double h = vn[bq + 1] - vn[bq], vm = 0.5 * (vn[bq] + vn[bq + 1]);
                    const auto &g0 = grid[size_t(a) * (nv + 1) + bq], &g1 = grid[size_t(a) * (nv + 1) + bq + 1];
                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[0][1] - g1[0][1]) * (5 * h / 32) + (g0[0][2] + g1[0][2]) * (h * h / 64);
                    V3 pe, pu, pv;
                    require(eval_umbilic_pt(uz, tz, un[a], vm, pe, pu, pv), "polar mid v");
                    sv_sp[bq] = norm(mid - pe) > 0.2 * tolerance;
                }
            if (std::find(su.begin(), su.end(), 1) == su.end() && std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                break;
            std::vector<double> nu, nvv;
            for (int a = 0; a <= na; ++a) { nu.push_back(un[a]); if (a < na && su[a]) nu.push_back(0.5 * (un[a] + un[a + 1])); }
            for (int bq = 0; bq <= nv; ++bq) { nvv.push_back(vn[bq]); if (bq < nv && sv_sp[bq]) nvv.push_back(0.5 * (vn[bq] + vn[bq + 1])); }
            un = std::move(nu); vn = std::move(nvv);
        }
        const int na = int(un.size()) - 1, nv = int(vn.size()) - 1;
        auto data = [&](int a, int bq, int i, int j) { return grid[size_t(a) * (nv + 1) + bq][i][j]; };
        std::vector<std::array<NurbsCurve, 3>> along(na + 1);
        for (int a = 0; a <= na; ++a)
            for (int i = 0; i < 3; ++i) {
                std::vector<nurbs_hermite::QuinticSpan> spans(nv);
                for (int bq = 0; bq < nv; ++bq)
                    spans[bq] = {vn[bq], vn[bq + 1], pt(data(a, bq, i, 0)), pt(data(a, bq + 1, i, 0)), vec(data(a, bq, i, 1)), vec(data(a, bq + 1, i, 1)), vec(data(a, bq, i, 2)), vec(data(a, bq + 1, i, 2))};
                along[a][i] = nurbs_hermite::quintic(spans);
                require(along[a][i].is_valid(), "polar along invalid");
            }
        const int cvs = along[0][0].cv_count();
        std::vector<NurbsCurve> across(cvs);
        for (int j = 0; j < cvs; ++j) {
            std::vector<nurbs_hermite::QuinticSpan> spans(na);
            for (int a = 0; a < na; ++a) {
                auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                auto as_v = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                spans[a] = {un[a], un[a + 1], at(a, 0), at(a + 1, 0), as_v(a, 1), as_v(a + 1, 1), as_v(a, 2), as_v(a + 1, 2)};
            }
            across[j] = nurbs_hermite::quintic(spans);
            require(across[j].is_valid(), "polar across invalid");
        }
        NurbsSurface surf;
        surf.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
        for (int k = 0; k < across[0].nurbsknot_count(); ++k) surf.set_nurbsknot(0, k, across[0].nurbsknot(k));
        for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
        for (int i = 0; i < across[0].cv_count(); ++i)
            for (int j = 0; j < cvs; ++j)
                surf.set_cv(i, j, across[j].get_cv(i));
        return surf;
    }

    BRep build_brep() {
        build_stage1();

        // 0. Subdivide any SideSide edge with sw endpoint so rho <= 0.18 on the SW piece, and split any edge turning > 75 deg in parameter chord!
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (edges[ei].kind == EKind::SideSide && (edges[ei].sw_v0 || edges[ei].sw_v1)) {
                if (edges[ei].sw_v0 && edges[ei].sw_v1 && edges[ei].y_path.size() > 4) {
                    Edge tail = split_edge_at(edges[ei], edges[ei].y_path.size() / 2, 0.0);
                    edges.push_back(std::move(tail));
                }
                const auto& yp = edges[ei].y_path;
                auto rho_at = [&](size_t k) { return 0.5 * std::hypot(std::remainder(yp[k][2] - yp[k][0], 2 * PI), yp[k][3] - yp[k][1]); };
                if (edges[ei].sw_v0 && rho_at(yp.size() - 1) > 0.18) {
                    for (size_t k = 1; k + 1 < yp.size(); ++k)
                        if (rho_at(k) >= 0.14) {
                            Edge tail = split_edge_at(edges[ei], k, 0.0);
                            edges.push_back(std::move(tail));
                            break;
                        }
                } else if (edges[ei].sw_v1 && rho_at(0) > 0.18) {
                    for (size_t k = yp.size() - 2; k >= 1; --k)
                        if (rho_at(k) >= 0.14) {
                            Edge tail = split_edge_at(edges[ei], k, 0.0);
                            edges.push_back(std::move(tail));
                            break;
                        }
                }
            }
        }

        // 1. Build grid lines (U[side], T[side]) for Side 0 & Side 1, and meridian cuts A[e] for Cap 0 & Cap 1
        std::array<std::vector<double>, 2> U, T, A;
        for (int side = 0; side < 2; ++side) {
            std::vector<double> special_u;
            auto clean_sort = [](std::vector<double>& vec, double tol_merge) {
                std::sort(vec.begin(), vec.end());
                std::vector<double> out;
                for (double x : vec)
                    if (out.empty() || x - out.back() > tol_merge) out.push_back(x);
                vec = std::move(out);
            };
            for (const auto& v : verts)
                if (v.is_sw && v.sw_side == side)
                    special_u.push_back(wrap_to(v.sw_uv[0], 0.0));
            for (const auto& br : bridges)
                special_u.push_back(wrap_to(br.ths, 0.0));
            for (const auto& ed : edges)
                for (const HalfEdge* he : {&ed.ha, &ed.hb})
                    if (he->chart == side) {
                        special_u.push_back(wrap_to(he->uv.front()[0], 0.0));
                        special_u.push_back(wrap_to(he->uv.back()[0], 0.0));
                    }
            std::sort(special_u.begin(), special_u.end());
            double u_base = 0.0, best_gap = -1.0;
            if (special_u.empty()) {
                u_base = 0.0;
            } else {
                for (size_t i = 0; i < special_u.size(); ++i) {
                    const double nxt = (i + 1 < special_u.size()) ? special_u[i + 1] : (special_u[0] + 2 * PI);
                    if (nxt - special_u[i] > best_gap) {
                        best_gap = nxt - special_u[i];
                        u_base = wrap_to(0.5 * (special_u[i] + nxt), 0.0);
                    }
                }
            }

            std::vector<double> u_req = {u_base, u_base + 2 * PI};
            std::vector<double> t_req = {from, to};
            std::vector<double> avoid_u, avoid_t;
            for (const auto& ed : edges)
                for (const HalfEdge* he : {&ed.ha, &ed.hb})
                    if (he->chart == side) {
                        avoid_u.push_back(wrap_to(he->uv.front()[0], u_base));
                        avoid_u.push_back(wrap_to(he->uv.back()[0], u_base));
                        avoid_t.push_back(he->uv.front()[1]);
                        avoid_t.push_back(he->uv.back()[1]);
                    }
            auto nudge_away = [](double cand, const std::vector<double>& avoid) {
                for (int nudge = 0; nudge < 20; ++nudge) {
                    bool clash = false;
                    for (double av : avoid)
                        if (std::abs(cand - av) < 3e-3) { clash = true; break; }
                    if (!clash) break;
                    cand += ((nudge % 2 == 0) ? 1 : -1) * (nudge / 2 + 1) * 4e-3;
                }
                return cand;
            };
            auto add_aux = [](std::vector<double>& req, double val, double min_sep) {
                for (double x : req)
                    if (std::abs(x - val) < min_sep) return;
                req.push_back(val);
            };
            for (const auto& v : verts)
                if (v.is_sw && v.sw_side == side) {
                    u_req.push_back(wrap_to(v.sw_uv[0], u_base));
                    t_req.push_back(v.sw_uv[1]);
                }
            for (const auto& br : bridges) {
                u_req.push_back(wrap_to(br.ths, u_base));
                if (br.ts > from + 1e-3 && br.ts < to - 1e-3) t_req.push_back(br.ts);
            }
            for (const auto& uz : all_umbilics) {
                bool is_br = false;
                for (const auto& br : bridges)
                    if (std::hypot(std::remainder(uz[0] - br.ths, 2 * PI), uz[1] - br.ts) < 1e-3) is_br = true;
                if (is_br) continue;
                const double uc = nudge_away(wrap_to(uz[0], u_base), avoid_u);
                if (uc > u_base + 5e-3 && uc < u_base + 2 * PI - 5e-3) add_aux(u_req, uc, 0.03);
                const double tc = nudge_away(uz[1], avoid_t);
                if (tc > from + 5e-3 && tc < to - 5e-3) add_aux(t_req, tc, 0.03);
            }
            clean_sort(u_req, 1e-4);
            clean_sort(t_req, 1e-4);
            for (const auto& br : bridges) {
                double du_out = 0.03, dt_out = 0.03;
                for (const auto& ed : edges)
                    if ((ed.kind == EKind::BrSeam || ed.kind == EKind::BrSide) && ed.hb.chart == side)
                        for (const auto& p : ed.hb.uv) {
                            du_out = std::max(du_out, 1.35 * std::abs(std::remainder(p[0] - br.ths, 2 * PI)));
                            dt_out = std::max(dt_out, 1.35 * std::abs(p[1] - br.ts));
                        }
                for (double sgn : {-1.0, 1.0}) {
                    const double uc = nudge_away(wrap_to(br.ths + sgn * du_out, u_base), avoid_u);
                    if (uc > u_base + 5e-3 && uc < u_base + 2 * PI - 5e-3) add_aux(u_req, uc, 0.04);
                    const double tc = nudge_away(br.ts + sgn * dt_out, avoid_t);
                    if (tc > from + 5e-3 && tc < to - 5e-3) add_aux(t_req, tc, 0.04);
                }
            }
            for (const auto& ed : edges) {
                if (!(ed.ha.chart == side && ed.hb.chart == side)) continue;
                for (const HalfEdge* he : {&ed.ha, &ed.hb})
                    for (size_t k = 1; k + 1 < he->uv.size(); ++k) {
                        const double du0 = std::remainder(he->uv[k][0] - he->uv[k - 1][0], 2 * PI);
                        const double du1 = std::remainder(he->uv[k + 1][0] - he->uv[k][0], 2 * PI);
                        if ((du0 > 1e-6 && du1 < -1e-6) || (du0 < -1e-6 && du1 > 1e-6)) {
                            const double sgn = du0 > 0.0 ? 1.0 : -1.0;
                            const double uc = nudge_away(wrap_to(he->uv[k][0] + sgn * 0.025, u_base), avoid_u);
                            if (uc > u_base + 5e-3 && uc < u_base + 2 * PI - 5e-3) add_aux(u_req, uc, 0.04);
                        }
                        const double dt0 = he->uv[k][1] - he->uv[k - 1][1];
                        const double dt1 = he->uv[k + 1][1] - he->uv[k][1];
                        if ((dt0 > 1e-6 && dt1 < -1e-6) || (dt0 < -1e-6 && dt1 > 1e-6)) {
                            const double sgn = dt0 > 0.0 ? 1.0 : -1.0;
                            const double tc = nudge_away(he->uv[k][1] + sgn * 0.025, avoid_t);
                            if (tc > from + 5e-3 && tc < to - 5e-3) add_aux(t_req, tc, 0.04);
                        }
                    }
            }
            if (from < -1e-2 && to > 1e-2) {
                bool clash0 = false;
                for (double av : avoid_t)
                    if (std::abs(av) < 2e-3) clash0 = true;
                if (!clash0) {
                    t_req.erase(std::remove_if(t_req.begin(), t_req.end(), [](double v) { return std::abs(v) < 2e-3; }), t_req.end());
                    t_req.push_back(0.0);
                }
            }
            clean_sort(u_req, 1e-4);
            clean_sort(t_req, 1e-4);
            auto fill_gaps = [](std::vector<double>& grid, double max_step, const std::vector<double>& avoid) {
                std::vector<double> full;
                for (size_t i = 0; i + 1 < grid.size(); ++i) {
                    full.push_back(grid[i]);
                    const double span = grid[i + 1] - grid[i];
                    const int m = std::max(1, int(std::ceil(span / max_step)));
                    for (int k = 1; k < m; ++k) {
                        double cand = grid[i] + span * k / m;
                        for (int nudge = 0; nudge < 20; ++nudge) {
                            bool clash = false;
                            for (double av : avoid)
                                if (std::abs(cand - av) < 3e-3) { clash = true; break; }
                            if (!clash) break;
                            cand += ((nudge % 2 == 0) ? 1 : -1) * (nudge / 2 + 1) * 4e-3;
                        }
                        if (cand > grid[i] + 2e-3 && cand < grid[i + 1] - 2e-3)
                            full.push_back(cand);
                    }
                }
                full.push_back(grid.back());
                grid = std::move(full);
            };
            if (u_req.size() < 4) fill_gaps(u_req, PI / 1.9, avoid_u);
            else                  fill_gaps(u_req, 1.85, avoid_u);
            fill_gaps(t_req, 1.45, avoid_t);

            // Strict-interior self-crease separation: ensure no single cell contains well-separated interior points of BOTH ha and hb
            for (int iter = 0; iter < 3; ++iter) {
                std::vector<double> add_u, add_t;
                for (const auto& ed : edges) {
                    if (!(ed.ha.chart == side && ed.hb.chart == side)) continue;
                    for (size_t i = 0; i + 1 < u_req.size(); ++i)
                        for (size_t j = 0; j + 1 < t_req.size(); ++j) {
                            bool has_a = false, has_b = false;
                            for (size_t k = 0; k < ed.ha.uv.size(); ++k) {
                                const double rho = 0.5 * std::hypot(std::remainder(ed.hb.uv[k][0] - ed.ha.uv[k][0], 2 * PI), ed.hb.uv[k][1] - ed.ha.uv[k][1]);
                                if (rho < 2e-3) continue;
                                const double ua = wrap_to(ed.ha.uv[k][0], u_base), ta = ed.ha.uv[k][1];
                                const double ub = wrap_to(ed.hb.uv[k][0], u_base), tb = ed.hb.uv[k][1];
                                if (ua > u_req[i] + 1e-3 && ua < u_req[i + 1] - 1e-3 && ta > t_req[j] + 1e-3 && ta < t_req[j + 1] - 1e-3) has_a = true;
                                if (ub > u_req[i] + 1e-3 && ub < u_req[i + 1] - 1e-3 && tb > t_req[j] + 1e-3 && tb < t_req[j + 1] - 1e-3) has_b = true;
                            }
                            if (has_a && has_b) {
                                if (u_req[i + 1] - u_req[i] > 0.12) add_u.push_back(0.5 * (u_req[i] + u_req[i + 1]));
                                if (t_req[j + 1] - t_req[j] > 0.12) add_t.push_back(0.5 * (t_req[j] + t_req[j + 1]));
                            }
                        }
                }
                if (add_u.empty() && add_t.empty()) break;
                u_req.insert(u_req.end(), add_u.begin(), add_u.end());
                t_req.insert(t_req.end(), add_t.begin(), add_t.end());
                clean_sort(u_req, 1e-4);
                clean_sort(t_req, 1e-4);
            }
            U[side] = std::move(u_req);
            T[side] = std::move(t_req);
        }

        // Choose 4 clean meridian angles A[e] for Cap 0 and Cap 1
        for (int e_idx = 0; e_idx < 2; ++e_idx) {
            const int c_chart = 2 + e_idx;
            std::vector<double> avoid_a;
            for (const auto& ed : edges)
                for (const HalfEdge* he : {&ed.ha, &ed.hb})
                    if (he->chart == c_chart) {
                        avoid_a.push_back(wrap_to(he->uv.front()[0], 0.0));
                        avoid_a.push_back(wrap_to(he->uv.back()[0], 0.0));
                    }
            double a0 = 0.13;
            for (int try_k = 0; try_k < 90; ++try_k) {
                double cand = 2 * PI * try_k / 360.0;
                bool ok = true;
                for (int q = 0; q < 4 && ok; ++q) {
                    const double cq = wrap_to(cand + q * (PI / 2), 0.0);
                    for (double av : avoid_a)
                        if (std::abs(std::remainder(cq - av, 2 * PI)) < 0.03) { ok = false; break; }
                }
                if (ok) { a0 = cand; break; }
            }
            A[e_idx] = {a0, a0 + PI / 2, a0 + PI, a0 + 3 * PI / 2, a0 + 2 * PI};
        }

        // 2. Split all Stage-1 edges at all grid lines of Side0, Side1, Cap0, Cap1!
        for (int side = 0; side < 2; ++side) {
            for (size_t i = 0; i + 1 < U[side].size(); ++i)
                split_all_at_line(side, 0, U[side][i], true);
            for (size_t j = 1; j + 1 < T[side].size(); ++j)
                split_all_at_line(side, 1, T[side][j], false);
        }
        for (int e_idx = 0; e_idx < 2; ++e_idx)
            for (size_t q = 0; q + 1 < A[e_idx].size(); ++q)
                split_all_at_line(2 + e_idx, 0, A[e_idx][q], true);

        // Also split any non-SW edge whose parameter chord turns > 65 deg so projection parameter xi is strictly monotone!
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (edges[ei].kind == EKind::CapCut && edges[ei].x_path.size() > 6) {
                const auto& xp = edges[ei].x_path;
                double dx[3] = {xp.back()[0]-xp.front()[0], xp.back()[1]-xp.front()[1], xp.back()[2]-xp.front()[2]};
                const double n_dx = std::hypot(std::hypot(dx[0], dx[1]), dx[2]);
                bool turns = n_dx < 1e-4;
                for (size_t k = 0; k + 1 < xp.size() && !turns; ++k) {
                    double s[3] = {xp[k+1][0]-xp[k][0], xp[k+1][1]-xp[k][1], xp[k+1][2]-xp[k][2]};
                    const double ns = std::hypot(std::hypot(s[0], s[1]), s[2]);
                    if (ns > 1e-9 && (s[0]*dx[0]+s[1]*dx[1]+s[2]*dx[2]) / (ns * n_dx) < 0.4) turns = true;
                }
                if (turns) edges.push_back(split_edge_at(edges[ei], xp.size() / 2, 0.0));
            } else if (edges[ei].kind == EKind::SideSide && !edges[ei].sw_v0 && !edges[ei].sw_v1 && edges[ei].y_path.size() > 6) {
                const auto& yp = edges[ei].y_path;
                double dy[4] = {yp.back()[0]-yp.front()[0], yp.back()[1]-yp.front()[1], yp.back()[2]-yp.front()[2], yp.back()[3]-yp.front()[3]};
                const double n_dy = std::sqrt(dy[0]*dy[0]+dy[1]*dy[1]+dy[2]*dy[2]+dy[3]*dy[3]);
                bool turns = n_dy < 1e-4;
                for (size_t k = 0; k + 1 < yp.size() && !turns; ++k) {
                    double s[4] = {yp[k+1][0]-yp[k][0], yp[k+1][1]-yp[k][1], yp[k+1][2]-yp[k][2], yp[k+1][3]-yp[k][3]};
                    const double ns = std::sqrt(s[0]*s[0]+s[1]*s[1]+s[2]*s[2]+s[3]*s[3]);
                    if (ns > 1e-9 && (s[0]*dy[0]+s[1]*dy[1]+s[2]*dy[2]+s[3]*dy[3]) / (ns * n_dy) < 0.4) turns = true;
                }
                if (turns) edges.push_back(split_edge_at(edges[ei], yp.size() / 2, 0.0));
            }
        }

        // Normalize any SW SideSide edge with sw_v1 && !sw_v0 so SW is always at v0 (analytic crease_exact + swallowtail_exact)
        for (Edge& e : edges) {
            if (e.kind == EKind::SideSide && e.sw_v1 && !e.sw_v0) {
                std::swap(e.v0, e.v1);
                std::swap(e.sw_v0, e.sw_v1);
                std::reverse(e.y_path.begin(), e.y_path.end());
                std::reverse(e.pts.begin(), e.pts.end());
                e.ha.forward = !e.ha.forward;
                std::reverse(e.ha.uv.begin(), e.ha.uv.end());
                e.hb.forward = !e.hb.forward;
                std::reverse(e.hb.uv.begin(), e.hb.uv.end());
            }
        }

        // 3. Create BRep vertices and fit all Stage-1 3D edges!
        BRep b;
        b.name = "tumble";
        std::vector<int> brep_vid(verts.size(), -1);
        for (size_t i = 0; i < verts.size(); ++i)
            brep_vid[i] = b.add_vertex(pt(verts[i].pos), tolerance);
        // Map Edge::v0/v1 to brep_vid (they match 1-to-1 unless add_vertex merged within tolerance, so store mapped index!)
        for (Edge& e : edges) {
            e.v0 = brep_vid[e.v0];
            e.v1 = brep_vid[e.v1];
            fit_stage1_edge(b, e);
        }

        std::vector<BRepRef> all_faces;

        // 4. Emit Bridge faces (Chart 4 + bk)
        require(!bridges.empty(), FOLDED);
        for (int bk = 0; bk < int(bridges.size()); ++bk) {
            const int b_chart = 4 + bk;
            struct BSeg {
                int brep_edge;
                bool fwd;
                int v0, v1;
                std::array<double, 2> uv0, uv1;
                bool straight;
                const Curve2d* pc;
                bool used = false;
            };
            std::vector<BSeg> segs;
            double phi_lo = 1e300, phi_hi = -1e300;
            for (const Edge& e : edges) {
                for (int w = 0; w < 2; ++w) {
                    const HalfEdge& he = w == 0 ? e.ha : e.hb;
                    if (he.chart != b_chart) continue;
                    for (const auto& uv : he.uv) { phi_lo = std::min(phi_lo, uv[0]); phi_hi = std::max(phi_hi, uv[0]); }
                    const bool fw = he.forward;
                    const bool has_pc = w == 0 ? e.has_pca : e.has_pcb;
                    const Curve2d* pc = has_pc ? (w == 0 ? &e.pc_a : &e.pc_b) : nullptr;
                    const bool st = w == 0 ? e.straight_a : e.straight_b;
                    segs.push_back({e.brep_edge, fw, fw ? e.v0 : e.v1, fw ? e.v1 : e.v0,
                                    fw ? he.uv.front() : he.uv.back(),
                                    fw ? he.uv.back()  : he.uv.front(), st, pc, false});
                }
            }
            NurbsSurface bsurf = fit_bridge_patch(bk, phi_lo - 0.02, phi_hi + 0.02);
            const int surf_id = b.add_surface(Surface(bsurf));
            std::vector<brep_make::Use> loop;
            size_t cur = 0;
            for (size_t step = 0; step < segs.size(); ++step) {
                segs[cur].used = true;
                loop.push_back({segs[cur].brep_edge, segs[cur].fwd ? F : R,
                                Point(segs[cur].uv0[0], segs[cur].uv0[1], 0),
                                Point(segs[cur].uv1[0], segs[cur].uv1[1], 0),
                                segs[cur].straight, segs[cur].pc});
                if (step + 1 == segs.size()) break;
                int nxt = -1; double bd = 1e9;
                for (size_t j = 0; j < segs.size(); ++j)
                    if (!segs[j].used && segs[j].v0 == segs[cur].v1) {
                        const double d = std::hypot(segs[j].uv0[0] - segs[cur].uv1[0], segs[j].uv0[1] - segs[cur].uv1[1]);
                        if (d < bd) { bd = d; nxt = int(j); }
                    }
                require(nxt >= 0 && bd < 1e-4, "Bridge loop broken");
                cur = size_t(nxt);
            }
            all_faces.push_back(brep_make::face(b, surf_id, {loop}, tolerance));
        }

        // 5. Emit Side0 and Side1 faces across grid cells (U[side], T[side])!
        for (int side = 0; side < 2; ++side) {
            const auto& ug = U[side];
            const auto& tg = T[side];
            const int nu = int(ug.size()) - 1, nt = int(tg.size()) - 1;
            const double u_base = ug.front();

            struct SSeg {
                int cell_i = -1, cell_j = -1;
                int brep_edge = -1;
                bool fwd = true;
                int v0 = -1, v1 = -1;
                std::array<double, 2> uv0{}, uv1{};
                std::array<double, 2> dir_in{}, dir_out{};
                bool straight = false;
                Curve2d pc_shifted;
                bool has_pc = false;
                std::vector<std::array<double, 2>> poly;
                bool used = false;
            };
            std::vector<SSeg> boundary_segs;

            // Place all Stage-1 half-edges on `side` into their unique grid cell (i, j)
            for (const Edge& e : edges) {
                for (int w = 0; w < 2; ++w) {
                    const HalfEdge& he = w == 0 ? e.ha : e.hb;
                    if (he.chart != side) continue;
                    const auto& raw = he.uv;
                    const auto mid_raw = raw[raw.size() / 2];
                    const double um_init = raw.size() == 2 ? 0.5 * (raw[0][0] + raw[1][0]) : mid_raw[0];
                    const double tm_init = raw.size() == 2 ? 0.5 * (raw[0][1] + raw[1][1]) : mid_raw[1];
                    const double um = wrap_to(um_init, u_base);
                    const double shift = um - um_init;

                    int ci = int(std::upper_bound(ug.begin(), ug.end(), um) - ug.begin()) - 1;
                    ci = std::clamp(ci, 0, nu - 1);
                    int cj = int(std::upper_bound(tg.begin(), tg.end(), tm_init) - tg.begin()) - 1;
                    if (e.kind == EKind::Rim) cj = (std::abs(e.fixed_param - from) < 1e-9) ? 0 : (nt - 1);
                    cj = std::clamp(cj, 0, nt - 1);

                    SSeg sg;
                    sg.cell_i = ci; sg.cell_j = cj;
                    sg.brep_edge = e.brep_edge;
                    sg.fwd = he.forward;
                    sg.v0 = sg.fwd ? e.v0 : e.v1;
                    sg.v1 = sg.fwd ? e.v1 : e.v0;
                    for (const auto& p : raw) sg.poly.push_back({p[0] + shift, p[1]});
                    if (!sg.fwd) std::reverse(sg.poly.begin(), sg.poly.end());
                    // Snap endpoints within 1e-7 of cell grid lines
                    for (auto* ep : {&sg.poly.front(), &sg.poly.back()}) {
                        if (std::abs((*ep)[0] - ug[ci]) < 1e-6) (*ep)[0] = ug[ci];
                        if (std::abs((*ep)[0] - ug[ci + 1]) < 1e-6) (*ep)[0] = ug[ci + 1];
                        if (std::abs((*ep)[1] - tg[cj]) < 1e-6) (*ep)[1] = tg[cj];
                        if (std::abs((*ep)[1] - tg[cj + 1]) < 1e-6) (*ep)[1] = tg[cj + 1];
                    }
                    sg.uv0 = sg.poly.front();
                    sg.uv1 = sg.poly.back();
                    sg.straight = w == 0 ? e.straight_a : e.straight_b;
                    const bool hpc = w == 0 ? e.has_pca : e.has_pcb;
                    if (hpc) {
                        const Curve2d& orig_pc = w == 0 ? e.pc_a : e.pc_b;
                        const auto [t0, t1] = orig_pc.domain();
                        const Point p_st = orig_pc.point_at(sg.fwd ? t0 : t1);
                        const double pc_shift = std::round(((sg.uv0[0]) - p_st[0]) / (2 * PI)) * (2 * PI);
                        sg.pc_shifted = orig_pc.shifted(pc_shift, 0.0);
                        sg.has_pc = true;
                    }
                    boundary_segs.push_back(std::move(sg));
                }
            }

            // 2D Inside-surviving-region oracle by vertical downward ray-casting against boundary_segs!
            auto inside_2d = [&](double uq, double tq) -> bool {
                // Slight deterministic irrational jitter on uq to never hit a polyline vertex!
                double u_test = uq + 1.37e-9;
                if (u_test <= ug.front()) u_test = ug.front() + 1.37e-8;
                if (u_test >= ug.back())  u_test = ug.back() - 1.37e-8;
                int winding = 0;
                for (const SSeg& sg : boundary_segs) {
                    for (size_t k = 0; k + 1 < sg.poly.size(); ++k) {
                        const double u0 = sg.poly[k][0], t0 = sg.poly[k][1];
                        const double u1 = sg.poly[k + 1][0], t1 = sg.poly[k + 1][1];
                        if ((u0 <= u_test && u_test < u1) || (u1 <= u_test && u_test < u0)) {
                            const double thit = t0 + (t1 - t0) * (u_test - u0) / (u1 - u0);
                            if (thit < tq) {
                                if (side == 0) winding += (u0 < u1) ? 1 : -1;
                                else           winding += (u1 < u0) ? 1 : -1;
                            }
                        }
                    }
                }
                return winding > 0;
            };

            // Find or create BRep vertex at grid / boundary point (u, t) on `side`
            struct GridVert { double u, v; int vid; };
            std::vector<GridVert> side_grid_verts;
            auto side_vertex_at = [&](double u_val, double t_val) -> int {
                const double u_mod = wrap_to(u_val, u_base);
                for (const SSeg& sg : boundary_segs) {
                    if (std::hypot(std::remainder(sg.uv0[0] - u_mod, 2 * PI), sg.uv0[1] - t_val) < 2e-6) return sg.v0;
                    if (std::hypot(std::remainder(sg.uv1[0] - u_mod, 2 * PI), sg.uv1[1] - t_val) < 2e-6) return sg.v1;
                }
                for (const auto& [gu, gt, gvid] : side_grid_verts)
                    if (std::hypot(std::remainder(gu - u_mod, 2 * PI), gt - t_val) < 2e-6) return gvid;
                V3 pk, pu, pv, n; double tp;
                eval_chart(side, u_mod, t_val, pk, pu, pv, n, tp);
                const int gvid = b.add_vertex(pt(pk), tolerance);
                side_grid_verts.push_back({u_mod, t_val, gvid});
                return gvid;
            };

            std::vector<std::vector<SSeg>> cell_segs(size_t(nu) * nt);
            auto set_dirs = [](SSeg& sg) {
                const size_t m = sg.poly.size();
                size_t k1 = 1;
                while (k1 + 1 < m && std::hypot(sg.poly[k1][0] - sg.uv0[0], sg.poly[k1][1] - sg.uv0[1]) < 1e-8) ++k1;
                size_t k2 = m - 2;
                while (k2 > 0 && std::hypot(sg.uv1[0] - sg.poly[k2][0], sg.uv1[1] - sg.poly[k2][1]) < 1e-8) --k2;
                sg.dir_out = {sg.poly[k1][0] - sg.uv0[0], sg.poly[k1][1] - sg.uv0[1]};
                sg.dir_in  = {sg.uv1[0] - sg.poly[k2][0], sg.uv1[1] - sg.poly[k2][1]};
            };
            for (SSeg sg : boundary_segs) {
                set_dirs(sg);
                cell_segs[size_t(sg.cell_i) * nt + sg.cell_j].push_back(std::move(sg));
            }

            // Coalesce maximal rectangular blocks of untouched regular interior cells
            const double sr_side = side == 0 ? r : -r;
            std::vector<std::array<double, 2>> all_self_pts;
            for (const Edge& ed : edges) {
                if (!(ed.ha.chart == side && ed.hb.chart == side)) continue;
                for (size_t z = 0; z < ed.ha.uv.size(); ++z) {
                    const double rho = 0.5 * std::hypot(std::remainder(ed.hb.uv[z][0] - ed.ha.uv[z][0], 2 * PI), ed.hb.uv[z][1] - ed.ha.uv[z][1]);
                    if (rho < 1e-4) continue;
                    all_self_pts.push_back({ed.ha.uv[z][0], ed.ha.uv[z][1]});
                    all_self_pts.push_back({ed.hb.uv[z][0], ed.hb.uv[z][1]});
                }
            }
            std::vector<char> mergeable(size_t(nu) * nt, 0);
            for (int ci = 0; ci < nu; ++ci)
                for (int cj = 0; cj < nt; ++cj) {
                    bool only_full_rim = true;
                    for (const SSeg& sg : cell_segs[size_t(ci) * nt + cj]) {
                        const bool on_rim = sg.straight && ((std::abs(sg.uv0[1] - from) < 1e-6 && std::abs(sg.uv1[1] - from) < 1e-6) ||
                                                            (std::abs(sg.uv0[1] - to)   < 1e-6 && std::abs(sg.uv1[1] - to)   < 1e-6));
                        const bool full_w = std::abs(std::abs(sg.uv1[0] - sg.uv0[0]) - (ug[ci + 1] - ug[ci])) < 1e-5;
                        if (!(on_rim && full_w)) { only_full_rim = false; break; }
                    }
                    if (!only_full_rim) continue;
                    const double um = 0.5 * (ug[ci] + ug[ci + 1]), tm = 0.5 * (tg[cj] + tg[cj + 1]);
                    if (!inside_2d(um, tm)) continue;
                    bool ok = true;
                    for (int a = 0; a <= 4 && ok; ++a)
                        for (int bq = 0; bq <= 4 && ok; ++bq) {
                            const double uq = (ug[ci] - 1e-3) + (ug[ci + 1] - ug[ci] + 2e-3) * a / 4.0;
                            const double tq = std::clamp((tg[cj] - 1e-3) + (tg[cj + 1] - tg[cj] + 2e-3) * bq / 4.0, from, to);
                            const auto f = c.frame(uq, tq);
                            if (!(f.area > 1e-2 && regular(f, sr_side) > 2e-2)) ok = false;
                        }
                    const double hu = 0.5 * (ug[ci + 1] - ug[ci]) + 0.025;
                    for (const auto& sp : all_self_pts)
                        if (std::abs(std::remainder(sp[0] - um, 2 * PI)) <= hu && sp[1] >= tg[cj] - 0.025 && sp[1] <= tg[cj + 1] + 0.025) {
                            ok = false;
                            break;
                        }
                    mergeable[size_t(ci) * nt + cj] = ok ? 1 : 0;
                }
            struct YSplit { int ci, j0; double uc; };
            std::vector<YSplit> y_splits;
            for (int j = 1; j < nt; ++j) {
                if (std::abs(tg[j]) >= 1e-7) continue;
                for (double uc0 : {0.0, PI}) {
                    const double uc = wrap_to(uc0, u_base);
                    int ci = int(std::upper_bound(ug.begin(), ug.end(), uc) - ug.begin()) - 1;
                    ci = std::clamp(ci, 0, nu - 1);
                    if (uc <= ug[ci] + 2e-3 || uc >= ug[ci + 1] - 2e-3) continue;
                    if (!mergeable[size_t(ci) * nt + (j - 1)] || !mergeable[size_t(ci) * nt + j]) continue;
                    if (!cell_segs[size_t(ci) * nt + (j - 1)].empty() || !cell_segs[size_t(ci) * nt + j].empty()) continue;
                    mergeable[size_t(ci) * nt + (j - 1)] = 0;
                    mergeable[size_t(ci) * nt + j] = 0;
                    y_splits.push_back({ci, j, uc});
                }
            }
            std::vector<int> block_id(size_t(nu) * nt, -1);
            std::vector<size_t> rep_cell;
            for (int ci = 0; ci < nu; ++ci)
                for (int cj = 0; cj < nt; ++cj) {
                    if (!mergeable[size_t(ci) * nt + cj] || block_id[size_t(ci) * nt + cj] >= 0) continue;
                    int i1 = ci + 1;
                    while (i1 < nu && std::abs(std::remainder(ug[i1], PI)) > 1e-7 && mergeable[size_t(i1) * nt + cj] && block_id[size_t(i1) * nt + cj] < 0 && ug[i1 + 1] - ug[ci] <= 2.15)
                        ++i1;
                    int j1 = cj + 1;
                    while (j1 < nt && std::abs(tg[j1]) > 1e-7 && tg[j1 + 1] - tg[cj] <= 1.85) {
                        bool row_ok = true;
                        for (int ii = ci; ii < i1 && row_ok; ++ii)
                            row_ok = mergeable[size_t(ii) * nt + j1] && block_id[size_t(ii) * nt + j1] < 0;
                        if (!row_ok) break;
                        ++j1;
                    }
                    const int bid = int(rep_cell.size());
                    const size_t rep_idx = size_t(ci) * nt + cj;
                    rep_cell.push_back(rep_idx);
                    for (int ii = ci; ii < i1; ++ii)
                        for (int jj = cj; jj < j1; ++jj) {
                            const size_t cur_idx = size_t(ii) * nt + jj;
                            block_id[cur_idx] = bid;
                            if (cur_idx != rep_idx && !cell_segs[cur_idx].empty()) {
                                for (auto& rseg : cell_segs[cur_idx])
                                    cell_segs[rep_idx].push_back(std::move(rseg));
                                cell_segs[cur_idx].clear();
                            }
                        }
                }
            auto target_cell = [&](int ii, int jj) -> size_t {
                const int bid = block_id[size_t(ii) * nt + jj];
                return bid >= 0 ? rep_cell[size_t(bid)] : (size_t(ii) * nt + jj);
            };

            // Build vertical grid edges along ug[i] for i = 0 .. nu-1 (i=0 also emits twin on ug[nu] in cell nu-1!)
            for (int i = 0; i < nu; ++i) {
                std::vector<double> ts(tg.begin(), tg.end());
                for (const SSeg& sg : boundary_segs) {
                    for (const auto& ep : {sg.uv0, sg.uv1}) {
                        if (std::abs(ep[0] - ug[i]) < 2e-6 || (i == 0 && std::abs(ep[0] - ug[nu]) < 2e-6))
                            ts.push_back(ep[1]);
                    }
                }
                std::sort(ts.begin(), ts.end());
                std::vector<double> tu;
                for (double tv : ts) if (tu.empty() || tv - tu.back() > 2e-6) tu.push_back(tv);

                for (size_t k = 0; k + 1 < tu.size(); ++k) {
                    const double ta = tu[k], tb = tu[k + 1], tm = 0.5 * (ta + tb);
                    int cj = int(std::upper_bound(tg.begin(), tg.end(), tm) - tg.begin()) - 1;
                    cj = std::clamp(cj, 0, nt - 1);
                    if (i > 0 && block_id[size_t(i) * nt + cj] >= 0 && block_id[size_t(i) * nt + cj] == block_id[size_t(i - 1) * nt + cj])
                        continue;
                    const double u_left = (i == 0 ? ug[nu] : ug[i]);
                    const bool in_right = inside_2d(ug[i] + 1e-6, tm);
                    const bool in_left  = inside_2d(u_left - 1e-6, tm);
                    if (!in_right && !in_left) continue;
                    // Check that both cells share this interior cut (if only one side is inside, a Stage-1 vertical boundary edge would already exist—skip if coincident!)
                    if (!(in_right && in_left)) continue;
                    const int v_lo = side_vertex_at(ug[i], ta);
                    const int v_hi = side_vertex_at(ug[i], tb);
                    const int eid = make_side_iso_edge(b, side, ug[i], ta, ug[i], tb, v_lo, v_hi);
                    // On Side 0 (CCW interior on left): cell `i` (to the right, u > ug[i]) goes DOWN (tb -> ta, R); cell `i-1` (to the left, u < u_left) goes UP (ta -> tb, F)!
                    // On Side 1 (CW interior on right): cell `i` (u > ug[i]) goes UP (ta -> tb, F); cell `i-1` (u < u_left) goes DOWN (tb -> ta, R)!
                    const bool right_up = (side == 1);
                    {
                        SSeg sr;
                        sr.cell_i = i; sr.cell_j = cj; sr.brep_edge = eid;
                        sr.fwd = right_up;
                        sr.v0 = right_up ? v_lo : v_hi; sr.v1 = right_up ? v_hi : v_lo;
                        sr.uv0 = {ug[i], right_up ? ta : tb}; sr.uv1 = {ug[i], right_up ? tb : ta};
                        sr.poly = {sr.uv0, sr.uv1}; sr.straight = true;
                        set_dirs(sr);
                        cell_segs[target_cell(i, cj)].push_back(std::move(sr));
                    }
                    {
                        const int li = (i == 0 ? nu - 1 : i - 1);
                        const bool left_up = !right_up;
                        SSeg sl;
                        sl.cell_i = li; sl.cell_j = cj; sl.brep_edge = eid;
                        sl.fwd = left_up;
                        sl.v0 = left_up ? v_lo : v_hi; sl.v1 = left_up ? v_hi : v_lo;
                        sl.uv0 = {u_left, left_up ? ta : tb}; sl.uv1 = {u_left, left_up ? tb : ta};
                        sl.poly = {sl.uv0, sl.uv1}; sl.straight = true;
                        set_dirs(sl);
                        cell_segs[target_cell(li, cj)].push_back(std::move(sl));
                    }
                }
            }

            // Build horizontal grid edges along tg[j] for j = 1 .. nt-1
            for (int j = 1; j < nt; ++j) {
                std::vector<double> us(ug.begin(), ug.end());
                for (const auto& ys : y_splits)
                    if (ys.j0 == j) us.push_back(ys.uc);
                for (const SSeg& sg : boundary_segs)
                    for (const auto& ep : {sg.uv0, sg.uv1})
                        if (std::abs(ep[1] - tg[j]) < 2e-6) us.push_back(ep[0]);
                std::sort(us.begin(), us.end());
                std::vector<double> uu;
                for (double uv : us) if (uu.empty() || uv - uu.back() > 2e-6) uu.push_back(uv);

                for (size_t k = 0; k + 1 < uu.size(); ++k) {
                    const double ua = uu[k], ub = uu[k + 1], um = 0.5 * (ua + ub);
                    int ci = int(std::upper_bound(ug.begin(), ug.end(), um) - ug.begin()) - 1;
                    ci = std::clamp(ci, 0, nu - 1);
                    if (block_id[size_t(ci) * nt + j] >= 0 && block_id[size_t(ci) * nt + j] == block_id[size_t(ci) * nt + (j - 1)])
                        continue;
                    const bool in_above = inside_2d(um, tg[j] + 1e-6);
                    const bool in_below = inside_2d(um, tg[j] - 1e-6);
                    if (!(in_above && in_below)) continue;
                    const int v_lo = side_vertex_at(ua, tg[j]);
                    const int v_hi = side_vertex_at(ub, tg[j]);
                    const int eid = make_side_iso_edge(b, side, ua, tg[j], ub, tg[j], v_lo, v_hi);
                    // On Side 0 (CCW): cell `j` (above, t > tg[j]) goes RIGHT (ua -> ub, F); cell `j-1` (below, t < tg[j]) goes LEFT (ub -> ua, R)!
                    // On Side 1 (CW):  cell `j` (above) goes LEFT (ub -> ua, R); cell `j-1` (below) goes RIGHT (ua -> ub, F)!
                    const bool above_right = (side == 0);
                    {
                        SSeg sa;
                        sa.cell_i = ci; sa.cell_j = j; sa.brep_edge = eid;
                        sa.fwd = above_right;
                        sa.v0 = above_right ? v_lo : v_hi; sa.v1 = above_right ? v_hi : v_lo;
                        sa.uv0 = {above_right ? ua : ub, tg[j]}; sa.uv1 = {above_right ? ub : ua, tg[j]};
                        sa.poly = {sa.uv0, sa.uv1}; sa.straight = true;
                        set_dirs(sa);
                        cell_segs[target_cell(ci, j)].push_back(std::move(sa));
                    }
                    {
                        const bool below_right = !above_right;
                        SSeg sb;
                        sb.cell_i = ci; sb.cell_j = j - 1; sb.brep_edge = eid;
                        sb.fwd = below_right;
                        sb.v0 = below_right ? v_lo : v_hi; sb.v1 = below_right ? v_hi : v_lo;
                        sb.uv0 = {below_right ? ua : ub, tg[j]}; sb.uv1 = {below_right ? ub : ua, tg[j]};
                        sb.poly = {sb.uv0, sb.uv1}; sb.straight = true;
                        set_dirs(sb);
                        cell_segs[target_cell(ci, j - 1)].push_back(std::move(sb));
                    }
                }
            }

            for (const auto& ys : y_splits) {
                auto add_chord = [&](int cj, double ua, double ta, double ub, double tb) {
                    const int va = side_vertex_at(ua, ta), vb = side_vertex_at(ub, tb);
                    const int eid = make_side_iso_edge(b, side, ua, ta, ub, tb, va, vb);
                    for (bool fw : {true, false}) {
                        SSeg s;
                        s.cell_i = ys.ci; s.cell_j = cj; s.brep_edge = eid; s.fwd = fw;
                        s.v0 = fw ? va : vb; s.v1 = fw ? vb : va;
                        s.uv0 = fw ? std::array<double, 2>{ua, ta} : std::array<double, 2>{ub, tb};
                        s.uv1 = fw ? std::array<double, 2>{ub, tb} : std::array<double, 2>{ua, ta};
                        s.poly = {s.uv0, s.uv1}; s.straight = true;
                        set_dirs(s);
                        cell_segs[size_t(ys.ci) * nt + cj].push_back(std::move(s));
                    }
                };
                for (int cj : {ys.j0 - 1, ys.j0}) {
                    const double t_far = (cj == ys.j0) ? tg[ys.j0 + 1] : tg[ys.j0 - 1];
                    const double t_mid = 0.5 * t_far;
                    add_chord(cj, ys.uc, 0.0, ys.uc, t_mid);
                    add_chord(cj, ys.uc, t_mid, ug[ys.ci], t_far);
                    add_chord(cj, ys.uc, t_mid, ug[ys.ci + 1], t_far);
                }
            }

            // Trace minimal planar cycles in each cell (ci, cj) and fit a compact single-sheeted NurbsSurface per sub-face!
            for (int ci = 0; ci < nu; ++ci) {
                for (int cj = 0; cj < nt; ++cj) {
                    auto& segs = cell_segs[size_t(ci) * nt + cj];
                    if (segs.empty()) continue;
                    for (size_t s0 = 0; s0 < segs.size(); ++s0) {
                        if (segs[s0].used) continue;
                        std::vector<size_t> cyc;
                        size_t cur = s0;
                        for (size_t step = 0; step <= segs.size(); ++step) {
                            segs[cur].used = true;
                            cyc.push_back(cur);
                            // Find outgoing unused (or s0) segment at (v1, uv1) turning sharpest toward interior!
                            const double ang_back = std::atan2(-segs[cur].dir_in[1], -segs[cur].dir_in[0]);
                            int best = -1; double best_turn = 1e9;
                            for (size_t j = 0; j < segs.size(); ++j) {
                                if ((segs[j].used && j != s0) || segs[j].v0 != segs[cur].v1 || segs[j].brep_edge == segs[cur].brep_edge) continue;
                                if (std::hypot(segs[j].uv0[0] - segs[cur].uv1[0], segs[j].uv0[1] - segs[cur].uv1[1]) > 5e-5) continue;
                                const double ang_out = std::atan2(segs[j].dir_out[1], segs[j].dir_out[0]);
                                // Side 0 (CCW, interior on left): turn clockwise from ang_back to ang_out is smallest positive (ang_back - ang_out) mod 2pi!
                                // Side 1 (CW, interior on right): turn counter-clockwise from ang_back to ang_out is smallest positive (ang_out - ang_back) mod 2pi!
                                double turn = side == 0 ? (ang_back - ang_out) : (ang_out - ang_back);
                                turn -= std::floor(turn / (2 * PI)) * (2 * PI);
                                if (turn < 1e-9) turn += 2 * PI;
                                if (turn < best_turn) { best_turn = turn; best = int(j); }
                            }
                            require(best >= 0, "Side cell loop open");
                            if (size_t(best) == s0) break;
                            cur = size_t(best);
                        }
                        // Dense 2D sample along cyc for exact bounding box and sheared envelope
                        std::vector<std::array<double, 2>> dense;
                        double ulo = 1e300, uhi = -1e300, tlo = 1e300, thi = -1e300;
                        const size_t kc = cyc.size();
                        std::vector<std::array<double, 2>> corners(kc);
                        for (size_t k = 0; k < kc; ++k) {
                            const auto& prev_uv = segs[cyc[(k + kc - 1) % kc]].uv1;
                            const auto& curr_uv = segs[cyc[k]].uv0;
                            corners[k] = {0.5 * (prev_uv[0] + curr_uv[0]), 0.5 * (prev_uv[1] + curr_uv[1])};
                        }
                        for (size_t k = 0; k < kc; ++k) {
                            const SSeg& sg = segs[cyc[k]];
                            const auto c0 = corners[k], c1 = corners[(k + 1) % kc];
                            constexpr int NS = 64;
                            if (sg.has_pc) {
                                const auto [d0, d1] = sg.pc_shifted.domain();
                                for (int s = 0; s <= NS; ++s) {
                                    const double f = double(s) / NS;
                                    const Point p = sg.pc_shifted.point_at(sg.fwd ? (d0 + (d1 - d0) * f) : (d1 - (d1 - d0) * f));
                                    const std::array<double, 2> uv = s == 0 ? c0 : (s == NS ? c1 : std::array<double, 2>{p[0], p[1]});
                                    if (s < NS) dense.push_back(uv);
                                    ulo = std::min(ulo, uv[0]); uhi = std::max(uhi, uv[0]);
                                    tlo = std::min(tlo, uv[1]); thi = std::max(thi, uv[1]);
                                }
                            } else {
                                for (int s = 0; s <= NS; ++s) {
                                    const double f = double(s) / NS;
                                    const std::array<double, 2> uv = {c0[0] + (c1[0] - c0[0]) * f, c0[1] + (c1[1] - c0[1]) * f};
                                    if (s < NS) dense.push_back(uv);
                                    ulo = std::min(ulo, uv[0]); uhi = std::max(uhi, uv[0]);
                                    tlo = std::min(tlo, uv[1]); thi = std::max(thi, uv[1]);
                                }
                            }
                        }

                        const double sr = side == 0 ? r : -r;
                        const double pad_u = std::min(5e-4, 0.05 * std::max(1e-3, uhi - ulo));
                        const double pad_t = std::min(5e-4, 0.05 * std::max(1e-3, thi - tlo));
                        const bool at_t0 = from < -1e-2 && to > 1e-2 && (std::abs(tlo) < 1e-7 || std::abs(thi) < 1e-7);
                        const double t_clamp_lo = (from < -1e-2 && to > 1e-2 && tlo >= -1e-9) ? 0.0 : from;
                        const double t_clamp_hi = (from < -1e-2 && to > 1e-2 && thi <=  1e-9) ? 0.0 : to;
                        const double s_ulo = (at_t0 && std::abs(std::remainder(ulo, PI)) < 1e-7) ? ulo : (ulo - pad_u);
                        const double s_uhi = (at_t0 && std::abs(std::remainder(uhi, PI)) < 1e-7) ? uhi : (uhi + pad_u);
                        const double s_tlo = std::max(t_clamp_lo, tlo - pad_t);
                        const double s_thi = std::min(t_clamp_hi, thi + pad_t);

                        // Collect all self-crease sample pairs on `side` and identify forbidden twin preimages geometrically from `dense`
                        struct TwinPair { std::array<double, 2> a, b; };
                        std::vector<TwinPair> self_pairs;
                        const double u_mid_cell = 0.5 * (s_ulo + s_uhi);
                        for (const Edge& ed : edges) {
                            if (!(ed.ha.chart == side && ed.hb.chart == side)) continue;
                            for (size_t z = 0; z < ed.ha.uv.size(); ++z) {
                                const double rho = 0.5 * std::hypot(std::remainder(ed.hb.uv[z][0] - ed.ha.uv[z][0], 2 * PI), ed.hb.uv[z][1] - ed.ha.uv[z][1]);
                                if (rho < 1e-4) continue;
                                self_pairs.push_back({{u_mid_cell + std::remainder(ed.ha.uv[z][0] - u_mid_cell, 2 * PI), ed.ha.uv[z][1]},
                                                      {u_mid_cell + std::remainder(ed.hb.uv[z][0] - u_mid_cell, 2 * PI), ed.hb.uv[z][1]}});
                            }
                        }
                        std::vector<std::array<double, 2>> twin_pts;
                        for (const auto& sp : self_pairs) {
                            double da2 = 1e300, db2 = 1e300;
                            for (const auto& dp : dense) {
                                const double dua = dp[0] - sp.a[0], dta = dp[1] - sp.a[1];
                                const double dub = dp[0] - sp.b[0], dtb = dp[1] - sp.b[1];
                                da2 = std::min(da2, dua * dua + dta * dta);
                                db2 = std::min(db2, dub * dub + dtb * dtb);
                            }
                            if (da2 < 2.5e-3 * 2.5e-3 && da2 < db2) twin_pts.push_back(sp.b);
                            if (db2 < 2.5e-3 * 2.5e-3 && db2 < da2) twin_pts.push_back(sp.a);
                        }

                        // Check if plain rectangular fit_side_patch is 100% regular, umbilic-free, and twin-free
                        auto in_rect = [&](const std::array<double, 2>& p) {
                            return p[0] >= s_ulo - 2e-4 && p[0] <= s_uhi + 2e-4 && p[1] >= s_tlo - 2e-4 && p[1] <= s_thi + 2e-4;
                        };
                        bool rect_ok = true;
                        double min_rect_area = 1e300;
                        for (int a = 0; a <= 16; ++a)
                            for (int bq = 0; bq <= 16; ++bq) {
                                const double uq = s_ulo + (s_uhi - s_ulo) * a / 16.0;
                                const double tq = s_tlo + (s_thi - s_tlo) * bq / 16.0;
                                const auto f = c.frame(uq, tq);
                                min_rect_area = std::min(min_rect_area, f.area);
                                if (!(f.area > 5e-3 && regular(f, sr) > 1e-2)) rect_ok = false;
                            }
                        for (const auto& tp : twin_pts)
                            if (in_rect(tp)) rect_ok = false;
                        for (const auto& sp : self_pairs)
                            if (in_rect(sp.a) && in_rect(sp.b)) rect_ok = false;

                        if (rect_ok) {
                            NurbsSurface patch = fit_side_patch(side, s_ulo, s_uhi, s_tlo, s_thi);
                            const int sid = b.add_surface(Surface(patch));
                            std::vector<brep_make::Use> loop;
                            for (size_t k = 0; k < kc; ++k) {
                                const SSeg& sg = segs[cyc[k]];
                                loop.push_back({sg.brep_edge, sg.fwd ? F : R,
                                                Point(corners[k][0], corners[k][1], 0),
                                                Point(corners[(k + 1) % kc][0], corners[(k + 1) % kc][1], 0),
                                                sg.straight, sg.has_pc ? &sg.pc_shifted : nullptr});
                            }
                            all_faces.push_back(brep_make::face(b, sid, {loop}, tolerance));
                            continue;
                        }

                        // Un-sheared hybrid meridian-roll arc-length (u, psi) / (psi, t) bi-quintic Hermite chart for near-umbilic cells
                        if (min_rect_area < 2e-2) {
                            const double w_ulo = ulo - pad_u, w_uhi = uhi + pad_u;
                            const double w_tlo = tlo - pad_t, w_thi = thi + pad_t;
                            auto raw_phi = [&](double uq, double tq) {
                                const auto [av, bv] = eval_ab(uq, tq);
                                return side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                            };
                            auto try_meridian_warp = [&](int dir, double ext) -> bool {
                                const double x0 = dir == 0 ? w_ulo : w_tlo, x1 = dir == 0 ? w_uhi : w_thi;
                                const double y0 = (dir == 0 ? w_tlo : w_ulo) - ext, y1 = (dir == 0 ? w_thi : w_uhi) + ext;
                                for (const auto& br : bridges) {
                                    const double bu = u_mid_cell + std::remainder(br.ths - u_mid_cell, 2 * PI);
                                    const double bx = dir == 0 ? bu : br.ts, by = dir == 0 ? br.ts : bu;
                                    if (bx >= x0 - 2e-3 && bx <= x1 + 2e-3 && by >= y0 - 2e-3 && by <= y1 + 2e-3)
                                        return false;
                                }
                                constexpr int NB_TAB = 64, K_SUB = 256;
                                std::array<double, NB_TAB + 1> phi_base{};
                                for (int m = 0; m <= NB_TAB; ++m) {
                                    const double xm = x0 + (x1 - x0) * m / NB_TAB;
                                    const double u_ev = dir == 0 ? xm : y0, t_ev = dir == 0 ? y0 : xm;
                                    const auto [av, bv] = eval_ab(u_ev, t_ev);
                                    if (std::hypot(av, bv) <= 2e-5) return false;
                                    const double rp = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                    phi_base[m] = m == 0 ? rp : (phi_base[m - 1] + std::remainder(rp - phi_base[m - 1], 2 * PI));
                                }
                                auto base_phi_at = [&](double xq) {
                                    const int m = std::clamp(int(std::lround((xq - x0) / std::max(1e-12, x1 - x0) * NB_TAB)), 0, NB_TAB);
                                    const double rp = dir == 0 ? raw_phi(xq, y0) : raw_phi(y0, xq);
                                    return phi_base[m] + std::remainder(rp - phi_base[m], 2 * PI);
                                };
                                auto col_profile = [&](double xq, double sgn_p, std::array<double, K_SUB + 1>& phis, std::array<double, K_SUB + 1>& psis) -> bool {
                                    phis[0] = base_phi_at(xq);
                                    psis[0] = y0 + sgn_p * r * phis[0];
                                    const double hy = (y1 - y0) / K_SUB;
                                    for (int k = 1; k <= K_SUB; ++k) {
                                        const double yk = k == K_SUB ? y1 : (y0 + hy * k);
                                        const double u_ev = dir == 0 ? xq : yk, t_ev = dir == 0 ? yk : xq;
                                        const auto [av, bv] = eval_ab(u_ev, t_ev);
                                        if (std::hypot(av, bv) <= 2e-5) return false;
                                        const double rp = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                        const double dp = std::remainder(rp - phis[k - 1], 2 * PI);
                                        if (std::abs(dp) > 1.9) return false;
                                        phis[k] = phis[k - 1] + dp;
                                        psis[k] = yk + sgn_p * r * phis[k];
                                        if (psis[k] - psis[k - 1] <= 0.1 * hy) return false;
                                    }
                                    return true;
                                };
                                double sgn_p = 1.0;
                                {
                                    double p_cur = base_phi_at(0.5 * (x0 + x1));
                                    for (int k = 1; k <= K_SUB; ++k) {
                                        const double yk = y0 + (y1 - y0) * k / K_SUB;
                                        const double rp = dir == 0 ? raw_phi(0.5 * (x0 + x1), yk) : raw_phi(yk, 0.5 * (x0 + x1));
                                        p_cur += std::remainder(rp - p_cur, 2 * PI);
                                    }
                                    sgn_p = (p_cur >= base_phi_at(0.5 * (x0 + x1))) ? 1.0 : -1.0;
                                }
                                auto psi_of_ut = [&](double uq, double tq, double& psi_out) -> bool {
                                    const double xq = dir == 0 ? uq : tq, yq = dir == 0 ? tq : uq;
                                    if (yq < y0 || yq > y1) return false;
                                    std::array<double, K_SUB + 1> ph{}, ps{};
                                    if (!col_profile(xq, sgn_p, ph, ps)) return false;
                                    const int k = std::clamp(int((yq - y0) / std::max(1e-12, y1 - y0) * K_SUB), 0, K_SUB);
                                    const double pc = ph[k] + std::remainder(raw_phi(uq, tq) - ph[k], 2 * PI);
                                    psi_out = yq + sgn_p * r * pc;
                                    return true;
                                };
                                double psi_min = 1e300, psi_max = -1e300;
                                for (const auto& dp : dense) {
                                    double pv = 0.0;
                                    if (!psi_of_ut(dp[0], dp[1], pv)) return false;
                                    psi_min = std::min(psi_min, pv);
                                    psi_max = std::max(psi_max, pv);
                                }
                                const double psi_lo = psi_min - 2e-3, psi_hi = psi_max + 2e-3;
                                std::array<double, K_SUB + 1> ph_m{}, ps_m{};
                                for (int a = 0; a <= 16; ++a) {
                                    if (!col_profile(x0 - 2e-4 + (x1 - x0 + 4e-4) * a / 16.0, sgn_p, ph_m, ps_m)) return false;
                                    if (!(ps_m[0] <= psi_lo - 5e-4 && ps_m[K_SUB] >= psi_hi + 5e-4)) return false;
                                }

                                const Fold fold_w{c, sr, to, -1.0};
                                auto solve_y_at = [&](double xq, double target, double& y_out) -> bool {
                                    std::array<double, K_SUB + 1> ph{}, ps{};
                                    if (!col_profile(xq, sgn_p, ph, ps)) return false;
                                    int k = int(std::lower_bound(ps.begin(), ps.end(), target) - ps.begin()) - 1;
                                    k = std::clamp(k, 0, K_SUB - 1);
                                    const double hy = (y1 - y0) / K_SUB;
                                    double lo_y = y0 + hy * k, hi_y = k + 1 == K_SUB ? y1 : (y0 + hy * (k + 1));
                                    const double p_ref = ph[k];
                                    double y_cur = lo_y + (hi_y - lo_y) * std::clamp((target - ps[k]) / std::max(1e-14, ps[k + 1] - ps[k]), 0.0, 1.0);
                                    for (int it = 0; it < 20; ++it) {
                                        const double u_ev = dir == 0 ? xq : y_cur, t_ev = dir == 0 ? y_cur : xq;
                                        double jab[2][2];
                                        const auto [av, bv] = eval_ab(u_ev, t_ev, jab);
                                        const double rp = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                        const double pc = p_ref + std::remainder(rp - p_ref, 2 * PI);
                                        const double fv = (y_cur + sgn_p * r * pc) - target;
                                        if (fv < 0.0) lo_y = y_cur; else hi_y = y_cur;
                                        if (std::abs(fv) < 1e-14 || hi_y - lo_y < 1e-14) break;
                                        const double a1 = dir == 0 ? jab[0][1] : jab[0][0];
                                        const double b1 = dir == 0 ? jab[1][1] : jab[1][0];
                                        const double dphi = (av * b1 - bv * a1) / std::max(1e-16, av * av + bv * bv);
                                        const double df = 1.0 + sgn_p * r * dphi;
                                        if (df <= 0.05) return false;
                                        const double yn = y_cur - fv / df;
                                        y_cur = (yn > lo_y && yn < hi_y) ? yn : 0.5 * (lo_y + hi_y);
                                    }
                                    y_out = y_cur;
                                    return true;
                                };
                                auto eval_warp_jet1 = [&](double u_arg, double v_arg, V3& P_o, V3& Pu_o, V3& Pv_o, double* u_ev_o = nullptr, double* t_ev_o = nullptr) -> bool {
                                    const double xq = dir == 0 ? u_arg : v_arg, target = dir == 0 ? v_arg : u_arg;
                                    double y_cur = 0.0;
                                    if (!solve_y_at(xq, target, y_cur)) return false;
                                    const double u_ev = dir == 0 ? xq : y_cur, t_ev = dir == 0 ? y_cur : xq;
                                    if (u_ev_o) *u_ev_o = u_ev;
                                    if (t_ev_o) *t_ev_o = t_ev;
                                    V3 dd[5];
                                    P_o = fold_w.offset(u_ev, t_ev, dd);
                                    double jab[2][2];
                                    const auto [av, bv] = eval_ab(u_ev, t_ev, jab);
                                    const double rho2 = std::max(1e-16, av * av + bv * bv);
                                    const double dphi_du = (av * jab[1][0] - bv * jab[0][0]) / rho2;
                                    const double dphi_dt = (av * jab[1][1] - bv * jab[0][1]) / rho2;
                                    if (dir == 0) {
                                        const double dpsi_dt = 1.0 + sgn_p * r * dphi_dt;
                                        if (dpsi_dt <= 0.05) return false;
                                        const double dpsi_du = sgn_p * r * dphi_du;
                                        Pu_o = dd[0] + dd[1] * (-dpsi_du / dpsi_dt);
                                        Pv_o = dd[1] * (1.0 / dpsi_dt);
                                    } else {
                                        const double dpsi_du = 1.0 + sgn_p * r * dphi_du;
                                        if (dpsi_du <= 0.05) return false;
                                        const double dpsi_dt = sgn_p * r * dphi_dt;
                                        Pu_o = dd[0] * (1.0 / dpsi_du);
                                        Pv_o = dd[1] + dd[0] * (-dpsi_dt / dpsi_du);
                                    }
                                    return true;
                                };

                                const double dom_u0 = dir == 0 ? w_ulo : psi_lo, dom_u1 = dir == 0 ? w_uhi : psi_hi;
                                const double dom_v0 = dir == 0 ? psi_lo : w_tlo, dom_v1 = dir == 0 ? psi_hi : w_thi;
                                // Verify 100% regularity on the actual warped [dom_u0, dom_u1] x [dom_v0, dom_v1] rectangle!
                                for (int a = 0; a <= 16; ++a)
                                    for (int bq = 0; bq <= 16; ++bq) {
                                        const double u_a = dom_u0 + (dom_u1 - dom_u0) * a / 16.0;
                                        const double v_b = dom_v0 + (dom_v1 - dom_v0) * bq / 16.0;
                                        V3 p_t, pu_t, pv_t; double u_ev = 0.0, t_ev = 0.0;
                                        if (!eval_warp_jet1(u_a, v_b, p_t, pu_t, pv_t, &u_ev, &t_ev)) return false;
                                        if (!(norm(cross(pu_t, pv_t)) > 1e-3 && regular(c.frame(u_ev, t_ev), sr) > 1e-2)) return false;
                                    }
                                auto in_wbox = [&](const std::array<double, 2>& ut) {
                                    const double xq = dir == 0 ? ut[0] : ut[1];
                                    if (xq < x0 - 1e-3 || xq > x1 + 1e-3) return false;
                                    double pv = 0.0;
                                    if (!psi_of_ut(ut[0], ut[1], pv)) return false;
                                    return pv >= psi_lo - 1e-3 && pv <= psi_hi + 1e-3;
                                };
                                for (const auto& tp : twin_pts)
                                    if (in_wbox(tp)) return false;
                                for (const auto& sp : self_pairs)
                                    if (in_wbox(sp.a) && in_wbox(sp.b)) return false;

                                // Fit compact bi-quintic Hermite NurbsSurface in (u, psi) / (psi, t)!
                                auto jet9_w = [&](double ua, double vb, V3 out[3][3]) -> bool {
                                    const double eu = 2e-5, ev = 2e-5;
                                    V3 p, pu, pv, pp, pup, pvp, pm, pum, pvm;
                                    if (!eval_warp_jet1(ua, vb, p, pu, pv)) return false;
                                    out[0][0] = p; out[1][0] = pu; out[0][1] = pv;
                                    if (!eval_warp_jet1(ua + eu, vb, pp, pup, pvp) || !eval_warp_jet1(ua - eu, vb, pm, pum, pvm)) return false;
                                    out[2][0] = (pup - pum) * (0.5 / eu);
                                    if (!eval_warp_jet1(ua, vb + ev, pp, pup, pvp) || !eval_warp_jet1(ua, vb - ev, pm, pum, pvm)) return false;
                                    out[0][2] = (pvp - pvm) * (0.5 / ev);
                                    out[1][1] = (pup - pum) * (0.5 / ev);
                                    V3 pupp, pupm, pump, pumm, pvpp, pvpm, pvmp, pvmm;
                                    if (!eval_warp_jet1(ua + eu, vb + ev, pp, pupp, pvpp) || !eval_warp_jet1(ua + eu, vb - ev, pp, pupm, pvpm) ||
                                        !eval_warp_jet1(ua - eu, vb + ev, pp, pump, pvmp) || !eval_warp_jet1(ua - eu, vb - ev, pp, pumm, pvmm))
                                        return false;
                                    out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
                                    out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
                                    const V3 u2_vp = (pupp - pump) * (0.5 / eu), u2_vm = (pupm - pumm) * (0.5 / eu);
                                    out[2][2] = (u2_vp + u2_vm - out[2][0] * 2.0) * (1.0 / (ev * ev));
                                    return true;
                                };
                                std::vector<double> un_w, vn_w;
                                const int nu_w0 = std::max(2, int(std::ceil((dom_u1 - dom_u0) / 0.25)));
                                const int nv_w0 = std::max(2, int(std::ceil((dom_v1 - dom_v0) / 0.25)));
                                for (int i = 0; i <= nu_w0; ++i) un_w.push_back(i == nu_w0 ? dom_u1 : dom_u0 + (dom_u1 - dom_u0) * i / nu_w0);
                                for (int j = 0; j <= nv_w0; ++j) vn_w.push_back(j == nv_w0 ? dom_v1 : dom_v0 + (dom_v1 - dom_v0) * j / nv_w0);
                                std::vector<std::array<std::array<V3, 3>, 3>> wgrid;
                                for (int round = 0;; ++round) {
                                    if (round >= 12 || un_w.size() > 128 || vn_w.size() > 128) return false;
                                    const int na = int(un_w.size()) - 1, nb = int(vn_w.size()) - 1;
                                    wgrid.assign(size_t(na + 1) * (nb + 1), {});
                                    for (int a = 0; a <= na; ++a)
                                        for (int bq = 0; bq <= nb; ++bq) {
                                            V3 j9[3][3];
                                            if (!jet9_w(un_w[a], vn_w[bq], j9)) return false;
                                            for (int z1 = 0; z1 < 3; ++z1) for (int z2 = 0; z2 < 3; ++z2) wgrid[size_t(a) * (nb + 1) + bq][z1][z2] = j9[z1][z2];
                                        }
                                    std::vector<char> su(na, 0), sv_sp(nb, 0);
                                    for (int a = 0; a < na; ++a)
                                        for (int bq = 0; bq <= nb && !su[a]; ++bq) {
                                            const double h = un_w[a + 1] - un_w[a], um = 0.5 * (un_w[a] + un_w[a + 1]);
                                            const auto &g0 = wgrid[size_t(a) * (nb + 1) + bq], &g1 = wgrid[size_t(a + 1) * (nb + 1) + bq];
                                            const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[1][0] - g1[1][0]) * (5 * h / 32) + (g0[2][0] + g1[2][0]) * (h * h / 64);
                                            V3 pe, pu, pv;
                                            if (!eval_warp_jet1(um, vn_w[bq], pe, pu, pv)) return false;
                                            su[a] = norm(mid - pe) > 0.2 * tolerance;
                                        }
                                    for (int bq = 0; bq < nb; ++bq)
                                        for (int a = 0; a <= na && !sv_sp[bq]; ++a) {
                                            const double h = vn_w[bq + 1] - vn_w[bq], vm = 0.5 * (vn_w[bq] + vn_w[bq + 1]);
                                            const auto &g0 = wgrid[size_t(a) * (nb + 1) + bq], &g1 = wgrid[size_t(a) * (nb + 1) + bq + 1];
                                            const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[0][1] - g1[0][1]) * (5 * h / 32) + (g0[0][2] + g1[0][2]) * (h * h / 64);
                                            V3 pe, pu, pv;
                                            if (!eval_warp_jet1(un_w[a], vm, pe, pu, pv)) return false;
                                            sv_sp[bq] = norm(mid - pe) > 0.2 * tolerance;
                                        }
                                    if (std::find(su.begin(), su.end(), 1) == su.end() && std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                                        break;
                                    std::vector<double> nu, nvv;
                                    for (int a = 0; a <= na; ++a) { nu.push_back(un_w[a]); if (a < na && su[a]) nu.push_back(0.5 * (un_w[a] + un_w[a + 1])); }
                                    for (int bq = 0; bq <= nb; ++bq) { nvv.push_back(vn_w[bq]); if (bq < nb && sv_sp[bq]) nvv.push_back(0.5 * (vn_w[bq] + vn_w[bq + 1])); }
                                    un_w = std::move(nu); vn_w = std::move(nvv);
                                }
                                const int na = int(un_w.size()) - 1, nb = int(vn_w.size()) - 1;
                                auto wgdata = [&](int a, int bq, int i, int j) { return wgrid[size_t(a) * (nb + 1) + bq][i][j]; };
                                std::vector<std::array<NurbsCurve, 3>> along(na + 1);
                                for (int a = 0; a <= na; ++a)
                                    for (int i = 0; i < 3; ++i) {
                                        std::vector<nurbs_hermite::QuinticSpan> spans(nb);
                                        for (int bq = 0; bq < nb; ++bq)
                                            spans[bq] = {vn_w[bq], vn_w[bq + 1], pt(wgdata(a, bq, i, 0)), pt(wgdata(a, bq + 1, i, 0)), vec(wgdata(a, bq, i, 1)), vec(wgdata(a, bq + 1, i, 1)), vec(wgdata(a, bq, i, 2)), vec(wgdata(a, bq + 1, i, 2))};
                                        along[a][i] = nurbs_hermite::quintic(spans);
                                        if (!along[a][i].is_valid()) return false;
                                    }
                                const int cvs = along[0][0].cv_count();
                                std::vector<NurbsCurve> across(cvs);
                                for (int j = 0; j < cvs; ++j) {
                                    std::vector<nurbs_hermite::QuinticSpan> spans(na);
                                    for (int a = 0; a < na; ++a) {
                                        auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                                        auto as_v = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                                        spans[a] = {un_w[a], un_w[a + 1], at(a, 0), at(a + 1, 0), as_v(a, 1), as_v(a + 1, 1), as_v(a, 2), as_v(a + 1, 2)};
                                    }
                                    across[j] = nurbs_hermite::quintic(spans);
                                    if (!across[j].is_valid()) return false;
                                }
                                NurbsSurface patch;
                                patch.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
                                for (int k = 0; k < across[0].nurbsknot_count(); ++k) patch.set_nurbsknot(0, k, across[0].nurbsknot(k));
                                for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) patch.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
                                for (int i = 0; i < across[0].cv_count(); ++i)
                                    for (int j = 0; j < cvs; ++j)
                                        patch.set_cv(i, j, across[j].get_cv(i));

                                auto to_warp_uv = [&](double uq, double tq) -> Point {
                                    double pv = 0.0;
                                    require(psi_of_ut(uq, tq, pv), "warp inv profile");
                                    return dir == 0 ? Point(uq, pv, 0) : Point(pv, tq, 0);
                                };
                                std::vector<Point> corner_w(kc);
                                for (size_t k = 0; k < kc; ++k) corner_w[k] = to_warp_uv(corners[k][0], corners[k][1]);
                                const Surface surf_w(patch);
                                std::vector<Curve2d> custom_pcs(kc);
                                for (size_t k = 0; k < kc; ++k) {
                                    const SSeg& sg = segs[cyc[k]];
                                    const Curve world = b.edge_curve(sg.brep_edge);
                                    const auto [dom0, dom1] = world.domain();
                                    const auto uv_st = sg.fwd ? corners[k] : corners[(k + 1) % kc];
                                    const auto uv_en = sg.fwd ? corners[(k + 1) % kc] : corners[k];
                                    double dev = 0.0;
                                    custom_pcs[k] = true_pcurve(surf_w, world, [&](double xv) {
                                        if (sg.has_pc) {
                                            const Point p2 = sg.pc_shifted.point_at(xv);
                                            return to_warp_uv(p2[0], p2[1]);
                                        }
                                        const double f = (xv - dom0) / (dom1 - dom0);
                                        return to_warp_uv(uv_st[0] + (uv_en[0] - uv_st[0]) * f, uv_st[1] + (uv_en[1] - uv_st[1]) * f);
                                    }, dev);
                                    if (dev > 0.5 * tolerance) return false;
                                }
                                const int sid = b.add_surface(surf_w);
                                std::vector<brep_make::Use> loop;
                                for (size_t k = 0; k < kc; ++k) {
                                    const SSeg& sg = segs[cyc[k]];
                                    loop.push_back({sg.brep_edge, sg.fwd ? F : R, corner_w[k], corner_w[(k + 1) % kc], false, &custom_pcs[k]});
                                }
                                all_faces.push_back(brep_make::face(b, sid, {loop}, tolerance));
                                return true;
                            };
                            const double dphi_t = std::abs(std::remainder(raw_phi(u_mid_cell, w_thi) - raw_phi(u_mid_cell, w_tlo), 2 * PI));
                            const double dphi_u = std::abs(std::remainder(raw_phi(w_uhi, 0.5 * (w_tlo + w_thi)) - raw_phi(w_ulo, 0.5 * (w_tlo + w_thi)), 2 * PI));
                            const int first_dir = dphi_t >= dphi_u ? 0 : 1;
                            bool warped = false;
                            for (int d_try : {first_dir, 1 - first_dir})
                                for (double ext : {0.06, 0.14, 0.25})
                                    if (!warped && try_meridian_warp(d_try, ext))
                                        warped = true;
                            if (warped) continue;
                        }

                        // Polar-umbilic (phi, sv) chart for smooth single-sheeted cells in the steep-normal neighborhood of any umbilic (uz, tz)
                        bool emitted_polar = false;
                        for (const auto& uz_raw : all_umbilics) {
                            const double uz_c = u_mid_cell + std::remainder(uz_raw[0] - u_mid_cell, 2 * PI), tz_c = uz_raw[1];
                            if (std::hypot(u_mid_cell - uz_c, 0.5 * (tlo + thi) - tz_c) > 0.38) continue;
                            bool ok_u = !dense.empty();
                            double p_min = 1e300, p_max = -1e300, sv_min = 1e300, sv_max = -1e300;
                            double phi_first = 0.0, prev_phi = 0.0;
                            for (size_t m = 0; m < dense.size() && ok_u; ++m) {
                                if (std::hypot(dense[m][0] - uz_c, dense[m][1] - tz_c) > 0.45) { ok_u = false; break; }
                                const auto [av, bv] = eval_ab(dense[m][0], dense[m][1]);
                                const double rho_ab = std::hypot(av, bv);
                                if (!(rho_ab >= 2e-4 && rho_ab <= 0.45)) { ok_u = false; break; }
                                const double raw_p = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                const double pm = m == 0 ? raw_p : (prev_phi + std::remainder(raw_p - prev_phi, 2 * PI));
                                if (m == 0) phi_first = pm;
                                prev_phi = pm;
                                const double svm = side == 0 ? rho_ab : -rho_ab;
                                p_min = std::min(p_min, pm); p_max = std::max(p_max, pm);
                                sv_min = std::min(sv_min, svm); sv_max = std::max(sv_max, svm);
                            }
                            if (!ok_u || p_max - p_min > 3.6) continue;
                            {
                                const auto [a0, b0] = eval_ab(dense[0][0], dense[0][1]);
                                const double raw0 = side == 0 ? std::atan2(-a0, b0) : std::atan2(a0, -b0);
                                if (std::abs((prev_phi + std::remainder(raw0 - prev_phi, 2 * PI)) - phi_first) > 1e-4) continue;
                            }
                            const double p_lo = p_min - 0.015, p_hi = p_max + 0.015, p_mid = 0.5 * (p_lo + p_hi);
                            const double sv_lo = sv_min - 8e-4, sv_hi = sv_max + 8e-4;
                            for (int a = 0; a <= 8 && ok_u; ++a)
                                for (int bq = 0; bq <= 8 && ok_u; ++bq) {
                                    const double pq = p_lo + (p_hi - p_lo) * a / 8.0;
                                    const double sq = sv_lo + (sv_hi - sv_lo) * bq / 8.0;
                                    V3 pp, pu, pv; double th_q = 0.0, t_q = 0.0;
                                    if (!eval_umbilic_pt(uz_c, tz_c, pq, sq, pp, pu, pv, &th_q, &t_q)) { ok_u = false; break; }
                                    if (!(norm(cross(pu, pv)) > 2e-3)) { ok_u = false; break; }
                                    if (std::abs(sq) > 2e-3 && ((side == 0 && sq > 0.0) || (side == 1 && sq < 0.0)))
                                        if (!(regular(c.frame(th_q, t_q), sr) > 3e-3)) { ok_u = false; break; }
                                }
                            if (!ok_u) continue;
                            auto to_ps = [&](const std::array<double, 2>& ut) -> std::array<double, 2> {
                                const auto [av, bv] = eval_ab(ut[0], ut[1]);
                                const double rho_ab = std::hypot(av, bv);
                                const double raw_p = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                return {p_mid + std::remainder(raw_p - p_mid, 2 * PI), side == 0 ? rho_ab : -rho_ab};
                            };
                            auto in_ps = [&](const std::array<double, 2>& ut) {
                                if (std::hypot(ut[0] - uz_c, ut[1] - tz_c) > 0.55) return false;
                                const auto ps = to_ps(ut);
                                return ps[0] >= p_lo - 1e-3 && ps[0] <= p_hi + 1e-3 && ps[1] >= sv_lo - 1e-4 && ps[1] <= sv_hi + 1e-4;
                            };
                            for (const auto& tp : twin_pts)
                                if (in_ps(tp)) { ok_u = false; break; }
                            for (const auto& sp : self_pairs)
                                if (in_ps(sp.a) && in_ps(sp.b)) { ok_u = false; break; }
                            if (!ok_u) continue;

                            NurbsSurface patch = fit_polar_umbilic_patch(uz_c, tz_c, p_lo, p_hi, sv_lo, sv_hi);
                            std::vector<Point> corner_ps(kc);
                            for (size_t k = 0; k < kc; ++k) {
                                const auto ps = to_ps(corners[k]);
                                corner_ps[k] = Point(ps[0], ps[1], 0);
                            }
                            std::vector<Curve2d> custom_pcs(kc);
                            for (size_t k = 0; k < kc; ++k) {
                                const SSeg& sg = segs[cyc[k]];
                                const Curve world = b.edge_curve(sg.brep_edge);
                                const auto [dom0, dom1] = world.domain();
                                const auto uv_st = sg.fwd ? corners[k] : corners[(k + 1) % kc];
                                const auto uv_en = sg.fwd ? corners[(k + 1) % kc] : corners[k];
                                const Point ps_st = sg.fwd ? corner_ps[k] : corner_ps[(k + 1) % kc];
                                const Point ps_en = sg.fwd ? corner_ps[(k + 1) % kc] : corner_ps[k];
                                auto eval_ut1 = [&](double x, double& u, double& t, double& u1, double& t1) {
                                    if (sg.has_pc) {
                                        const auto dv = sg.pc_shifted.evaluate(x, 1);
                                        u = dv[0][0]; t = dv[0][1];
                                        u1 = dv[1][0]; t1 = dv[1][1];
                                    } else {
                                        const double inv = 1.0 / (dom1 - dom0), f = (x - dom0) * inv;
                                        u = uv_st[0] + (uv_en[0] - uv_st[0]) * f;
                                        t = uv_st[1] + (uv_en[1] - uv_st[1]) * f;
                                        u1 = (uv_en[0] - uv_st[0]) * inv;
                                        t1 = (uv_en[1] - uv_st[1]) * inv;
                                    }
                                };
                                NurbsCurve pc_nurbs;
                                for (int n = 4; n <= 128; n *= 2) {
                                    const double hs = (dom1 - dom0) / n;
                                    std::vector<std::array<double, 2>> qps(n + 1);
                                    std::vector<V3> d1_ps(n + 1);
                                    for (int i = 0; i <= n; ++i) {
                                        const double xv = i == n ? dom1 : (dom0 + hs * i);
                                        double u, t, u1, t1, jab[2][2];
                                        eval_ut1(xv, u, t, u1, t1);
                                        const auto [av, bv] = eval_ab(u, t, jab);
                                        const double rho2 = av * av + bv * bv, rho_ab = std::sqrt(rho2);
                                        const double a1 = jab[0][0] * u1 + jab[0][1] * t1;
                                        const double b1 = jab[1][0] * u1 + jab[1][1] * t1;
                                        const double raw_p = side == 0 ? std::atan2(-av, bv) : std::atan2(av, -bv);
                                        qps[i] = {p_mid + std::remainder(raw_p - p_mid, 2 * PI), side == 0 ? rho_ab : -rho_ab};
                                        const double rho1 = (av * a1 + bv * b1) / rho_ab;
                                        d1_ps[i] = V3{(av * b1 - bv * a1) / rho2, side == 0 ? rho1 : -rho1, 0.0};
                                    }
                                    qps[0] = {ps_st[0], ps_st[1]};
                                    qps[n] = {ps_en[0], ps_en[1]};
                                    const auto d2_ps = second(d1_ps, hs);
                                    std::vector<nurbs_hermite::QuinticSpan> sp(n);
                                    for (int i = 0; i < n; ++i) {
                                        sp[i].first = dom0 + hs * i;
                                        sp[i].last  = i + 1 == n ? dom1 : (dom0 + hs * (i + 1));
                                        sp[i].start = Point(qps[i][0], qps[i][1], 0);
                                        sp[i].end   = Point(qps[i + 1][0], qps[i + 1][1], 0);
                                        sp[i].start_derivative = vec(d1_ps[i]);
                                        sp[i].end_derivative   = vec(d1_ps[i + 1]);
                                        sp[i].start_second = vec(d2_ps[i]);
                                        sp[i].end_second   = vec(d2_ps[i + 1]);
                                    }
                                    pc_nurbs = nurbs_hermite::quintic(sp);
                                    double worst = 0.0, worst_2d = 0.0;
                                    for (int i = 0; i < n; ++i) {
                                        const double xm = dom0 + hs * (i + 0.5);
                                        double um, tm, u1, t1;
                                        eval_ut1(xm, um, tm, u1, t1);
                                        const Point psm = pc_nurbs.point_at(xm);
                                        const Point ps_ex = Point(to_ps({um, tm})[0], to_ps({um, tm})[1], 0);
                                        worst = std::max(worst, patch.point_at(psm[0], psm[1]).distance(world.point_at(xm), 0.0));
                                        worst_2d = std::max(worst_2d, psm.distance(ps_ex, 0.0));
                                    }
                                    if (worst <= 0.5 * tolerance && worst_2d <= 1e-6) break;
                                }
                                require(pc_nurbs.is_valid(), "polar pcurve invalid");
                                custom_pcs[k] = Curve2d(pc_nurbs);
                            }
                            const int sid = b.add_surface(Surface(patch));
                            std::vector<brep_make::Use> loop;
                            for (size_t k = 0; k < kc; ++k) {
                                const SSeg& sg = segs[cyc[k]];
                                loop.push_back({sg.brep_edge, sg.fwd ? F : R, corner_ps[k], corner_ps[(k + 1) % kc], false, &custom_pcs[k]});
                            }
                            all_faces.push_back(brep_make::face(b, sid, {loop}, tolerance));
                            emitted_polar = true;
                            break;
                        }
                        if (emitted_polar) continue;

                        // Swallowtail vertices on `side` for quadratic margin tapering near SW
                        std::vector<std::array<double, 2>> sw_pts;
            for (const auto& v : verts)
                            if (v.is_sw && v.sw_side == side) {
                                const double u_mid = 0.5 * (s_ulo + s_uhi);
                                sw_pts.push_back({u_mid + std::remainder(v.sw_uv[0] - u_mid, 2 * PI), v.sw_uv[1]});
                            }
                        bool has_sw = false;
                        for (const auto& c_uv : corners)
                            for (const auto& sp : sw_pts)
                                if (std::hypot(c_uv[0] - sp[0], c_uv[1] - sp[1]) < 1e-4)
                                    has_sw = true;
                        auto margin_at = [&](double uq, double tq, double base_m) {
                            if (!has_sw) return base_m;
                            double d2 = 1e300;
                            for (const auto& sp : sw_pts) {
                                const double du = uq - sp[0], dt = tq - sp[1];
                                d2 = std::min(d2, du * du + dt * dt);
                            }
                            if (d2 >= 0.03 * 0.03) return base_m;
                            return 3e-6 + base_m * (d2 / (0.03 * 0.03));
                        };

                        // Build C^infty polynomial (degree 1, 2, 4, or 6) sheared envelope candidates with w(x) >= 0.04:
                        struct Poly6 {
                            double c[7]{0, 0, 0, 0, 0, 0, 0};
                            double d0 = 0.0, inv_d = 1.0;
                            double at(double x) const {
                                const double xi = (x - d0) * inv_d;
                                double r_v = c[6];
                                for (int k = 5; k >= 0; --k) r_v = r_v * xi + c[k];
                                return r_v;
                            }
                            void jet(double x, double& v, double& v1, double& v2) const {
                                const double xi = (x - d0) * inv_d;
                                v = c[6];
                                for (int k = 5; k >= 0; --k) v = v * xi + c[k];
                                v1 = 6.0 * c[6];
                                for (int k = 5; k >= 1; --k) v1 = v1 * xi + k * c[k];
                                v1 *= inv_d;
                                v2 = 30.0 * c[6];
                                for (int k = 5; k >= 2; --k) v2 = v2 * xi + (k * (k - 1)) * c[k];
                                v2 *= (inv_d * inv_d);
                            }
                        };
                        struct EnvPair {
                            Poly6 lo, hi;
                            int mode = 0;
                            double d0 = 0.0, d1 = 1.0;
                            bool valid = false;
                            int twin_hits = 999999;
                            double score = -1e300;
                        };
                        auto build_env = [&](int mode, int deg) -> EnvPair {
                            EnvPair ep;
                            ep.mode = mode;
                            const int ax = mode == 0 ? 1 : 0;
                            const int ay = 1 - ax;
                            const double raw_lo = mode == 0 ? tlo : ulo;
                            const double raw_hi = mode == 0 ? thi : uhi;
                            double pad0 = mode == 0 ? pad_t : pad_u, pad1 = pad0;
                            if (has_sw)
                                for (const auto& sp : sw_pts) {
                                    if (std::abs(sp[ax] - raw_lo) < 1e-4) pad0 = std::min(pad0, 3e-6);
                                    if (std::abs(sp[ax] - raw_hi) < 1e-4) pad1 = std::min(pad1, 3e-6);
                                }
                            ep.d0 = mode == 0 ? std::max(t_clamp_lo, raw_lo - pad0) : (raw_lo - pad0);
                            ep.d1 = mode == 0 ? std::min(t_clamp_hi, raw_hi + pad1) : (raw_hi + pad1);
                            const double span_x = std::max(1e-6, ep.d1 - ep.d0), inv_d = 1.0 / span_x;

                            // Decide once across the cell which side (lo vs hi) is safer to expand when width < w_min
                            constexpr double w_min = 0.04;
                            auto raw_section = [&](double xi) -> std::pair<double, double> {
                                const double xq = std::clamp(ep.d0 + xi * span_x, raw_lo, raw_hi);
                                double y_min = 1e300, y_max = -1e300;
                                for (size_t p = 0; p < dense.size(); ++p) {
                                    const auto &p0 = dense[p], &p1 = dense[(p + 1) % dense.size()];
                                    if (std::abs(p0[ax] - xq) <= 0.01 * span_x) {
                                        y_min = std::min(y_min, p0[ay]);
                                        y_max = std::max(y_max, p0[ay]);
                                    }
                                    if ((p0[ax] <= xq && xq <= p1[ax]) || (p1[ax] <= xq && xq <= p0[ax])) {
                                        const double dx = p1[ax] - p0[ax];
                                        const double yhit = std::abs(dx) < 1e-14 ? 0.5 * (p0[ay] + p1[ay]) : (p0[ay] + (p1[ay] - p0[ay]) * (xq - p0[ax]) / dx);
                                        y_min = std::min(y_min, yhit);
                                        y_max = std::max(y_max, yhit);
                                    }
                                }
                                return {y_min, y_max};
                            };
                            const double raw_lo_y = mode == 0 ? ulo : tlo, raw_hi_y = mode == 0 ? uhi : thi;
                            auto build_cand = [&](int deg, bool one_const, bool expand_lo) -> EnvPair {
                                EnvPair res = ep;
                                res.lo.d0 = res.hi.d0 = res.d0;
                                res.lo.inv_d = res.hi.inv_d = inv_d;

                                double min_hi_raw = 1e300, max_lo_raw = -1e300;
                                for (int q = 0; q <= 16; ++q) {
                                    const auto [ymn, ymx] = raw_section(q / 16.0);
                                    if (ymn > 1e200) return res;
                                    min_hi_raw = std::min(min_hi_raw, ymx);
                                    max_lo_raw = std::max(max_lo_raw, ymn);
                                }
                                double const_lo = std::min(raw_lo_y - 4e-4, min_hi_raw - w_min);
                                double const_hi = std::max(raw_hi_y + 4e-4, max_lo_raw + w_min);
                                if (mode == 1) {
                                    const_lo = std::max(t_clamp_lo, const_lo);
                                    const_hi = std::min(t_clamp_hi, const_hi);
                                }

                                auto section_at = [&](double xi) -> std::pair<double, double> {
                                    const double xq = std::clamp(res.d0 + xi * span_x, raw_lo, raw_hi);
                                    const auto [y_min, y_max] = raw_section(xi);
                                    if (y_min > 1e200) return {y_min, y_max};
                                    const double u_lo_q = mode == 0 ? y_min : xq, t_lo_q = mode == 0 ? xq : y_min;
                                    const double u_hi_q = mode == 0 ? y_max : xq, t_hi_q = mode == 0 ? xq : y_max;
                                    double lo_v = (one_const && expand_lo)  ? const_lo : (y_min - margin_at(u_lo_q, t_lo_q, 2.0e-4));
                                    double hi_v = (one_const && !expand_lo) ? const_hi : (y_max + margin_at(u_hi_q, t_hi_q, 2.0e-4));
                                    if (!one_const && hi_v - lo_v < w_min) {
                                        if (expand_lo) lo_v = hi_v - w_min;
                                        else           hi_v = lo_v + w_min;
                                    }
                                    if (mode == 1) {
                                        if (lo_v < t_clamp_lo) { lo_v = t_clamp_lo; hi_v = std::max(hi_v, lo_v + w_min); }
                                        if (hi_v > t_clamp_hi) { hi_v = t_clamp_hi; lo_v = std::min(lo_v, hi_v - w_min); }
                                    }
                                    return {lo_v, hi_v};
                                };
                                auto fit_poly = [&](int N) -> bool {
                                    if (N == 1) {
                                        const auto [l0, h0] = section_at(0.0);
                                        const auto [l1, h1] = section_at(1.0);
                                        if (l0 > 1e200 || l1 > 1e200) return false;
                                        res.lo.c[0] = l0; res.lo.c[1] = l1 - l0;
                                        res.hi.c[0] = h0; res.hi.c[1] = h1 - h0;
                                        return true;
                                    }
                                    if (N == 2) {
                                        const auto [l0, h0] = section_at(0.0);
                                        const auto [lm, hm] = section_at(0.5);
                                        const auto [l1, h1] = section_at(1.0);
                                        if (l0 > 1e200 || lm > 1e200 || l1 > 1e200) return false;
                                        res.lo.c[0] = l0; res.lo.c[1] = -3.0 * l0 + 4.0 * lm - l1; res.lo.c[2] = 2.0 * l0 - 4.0 * lm + 2.0 * l1;
                                        res.hi.c[0] = h0; res.hi.c[1] = -3.0 * h0 + 4.0 * hm - h1; res.hi.c[2] = 2.0 * h0 - 4.0 * hm + 2.0 * h1;
                                        return true;
                                    }
                                    double xis[5], ls[5], hs[5], ml[5][6], mh[5][6];
                                    for (int q = 0; q < 5; ++q) {
                                        xis[q] = 0.5 * (1.0 - std::cos(PI * q / 4.0));
                                        const auto [lq, hq] = section_at(xis[q]);
                                        if (lq > 1e200) return false;
                                        ls[q] = lq; hs[q] = hq;
                                    }
                                    for (int r_i = 0; r_i < 5; ++r_i) {
                                        double pw = 1.0;
                                        for (int col = 0; col < 5; ++col) { ml[r_i][col] = mh[r_i][col] = pw; pw *= xis[r_i]; }
                                        ml[r_i][5] = ls[r_i]; mh[r_i][5] = hs[r_i];
                                    }
                                    return solve_n<5>(ml, res.lo.c) && solve_n<5>(mh, res.hi.c);
                                };
                                if (!fit_poly(deg)) return res;
                                if (one_const && expand_lo)  { res.lo.c[0] = const_lo; for (int k = 1; k < 7; ++k) res.lo.c[k] = 0.0; }
                                if (one_const && !expand_lo) { res.hi.c[0] = const_hi; for (int k = 1; k < 7; ++k) res.hi.c[k] = 0.0; }

                                double shift_lo = 0.0, shift_hi = 0.0;
                                for (const auto& p : dense) {
                                    const double req = margin_at(p[0], p[1], 1.2e-4);
                                    if (!(mode == 1 && std::abs(p[ay] - t_clamp_lo) < 1e-7))
                                        shift_lo = std::max(shift_lo, (res.lo.at(p[ax]) + req) - p[ay]);
                                    if (!(mode == 1 && std::abs(p[ay] - t_clamp_hi) < 1e-7))
                                        shift_hi = std::max(shift_hi, p[ay] - (res.hi.at(p[ax]) - req));
                                }
                                res.lo.c[0] -= shift_lo;
                                res.hi.c[0] += shift_hi;

                                double min_reg = 1e300, min_area = 1e300;
                                int out_fold = 0;
                                auto test_pt = [&](double xi, double s) -> bool {
                                    const double x = res.d0 + span_x * xi;
                                    const double lv = res.lo.at(x), hv = res.hi.at(x);
                                    if (!(hv - lv > 0.015)) return false;
                                    const double y = lv + s * (hv - lv);
                                    const double uq = mode == 0 ? y : x;
                                    const double tq = mode == 0 ? x : y;
                                    const auto f = c.frame(uq, tq);
                                    if (!(f.area > 8e-5)) return false;
                                    min_area = std::min(min_area, f.area);
                                    const double rg = regular(f, sr);
                                    min_reg = std::min(min_reg, rg);
                                    if (rg < 5e-3 && !inside_2d(wrap_to(uq, u_base), std::clamp(tq, from + 1e-6, to - 1e-6)))
                                        ++out_fold;
                                    return true;
                                };
                                for (int a = 0; a <= 16; ++a)
                                    for (int bq = 0; bq <= 16; ++bq)
                                        if (!test_pt(a / 16.0, bq / 16.0)) return res;
                                for (int k = 1; k <= 15; ++k) {
                                    const double dxi = (k / 16.0) * (k / 16.0) * 0.25;
                                    for (double xi : {dxi, 1.0 - dxi})
                                        for (double s : {0.0, 0.02, 0.98, 1.0})
                                            if (!test_pt(xi, s)) return res;
                                }
                                auto in_env = [&](const std::array<double, 2>& p) {
                                    const double x = p[ax], y = p[ay];
                                    if (x < res.d0 - 5e-5 || x > res.d1 + 5e-5) return false;
                                    const double xc = std::clamp(x, res.d0, res.d1);
                                    return y >= res.lo.at(xc) - 5e-5 && y <= res.hi.at(xc) + 5e-5;
                                };
                                int hits = 0;
                                for (const auto& tp : twin_pts)
                                    if (in_env(tp)) ++hits;
                                for (const auto& sp : self_pairs)
                                    if (in_env(sp.a) && in_env(sp.b)) ++hits;
                                res.valid = true;
                                res.twin_hits = hits + 10 * out_fold;
                                res.score = min_reg + 25.0 * std::min(5e-3, min_area) - 0.2 * (shift_lo + shift_hi) - 0.008 * deg + (one_const ? 0.01 : 0.0);
                                return res;
                            };
                            EnvPair best_ep;
                            for (bool oc : {true, false})
                                for (bool ex_lo : {true, false}) {
                                    EnvPair cand = build_cand(deg, oc, ex_lo);
                                    if (!cand.valid) continue;
                                    if (!best_ep.valid || cand.twin_hits < best_ep.twin_hits ||
                                        (cand.twin_hits == best_ep.twin_hits && cand.score > best_ep.score + 1e-5))
                                        best_ep = cand;
                                }
                            return best_ep;
                        };

                        EnvPair env;
                        for (int dg : {1, 2, 4}) {
                            for (int m : {0, 1}) {
                                if (dg == 4 && ((m == 0 ? (thi - tlo) : (uhi - ulo)) < 0.14)) continue;
                                EnvPair cand = build_env(m, dg);
                                if (!cand.valid) continue;
                                if (!env.valid || cand.twin_hits < env.twin_hits ||
                                    (cand.twin_hits == env.twin_hits && cand.score > env.score + 1e-5))
                                    env = cand;
                            }
                            if (env.valid && env.twin_hits == 0) break;
                        }
                        require(env.valid, "sheared side envelope invalid");
                        const int mode = env.mode;

                        const Fold fold{c, sr, to, -1.0};
                        const double a0 = mode == 0 ? 0.0 : env.d0, a1 = mode == 0 ? 1.0 : env.d1;
                        const double b0 = mode == 0 ? env.d0 : 0.0, b1 = mode == 0 ? env.d1 : 1.0;

                        auto eval_jet2 = [&](double al, double be, V3& P, V3& Pa, V3& Pb, V3& Paa, V3& Pab, V3& Pbb) {
                            if (mode == 0) {
                                double l, l1, l2, h, h1, h2;
                                env.lo.jet(be, l, l1, l2); env.hi.jet(be, h, h1, h2);
                                const double w = h - l, w1 = h1 - l1, w2 = h2 - l2;
                                const double u = l + al * w, ut = l1 + al * w1, utt = l2 + al * w2;
                                V3 dd[5];
                                P = fold.offset(u, be, dd);
                                Pa  = dd[0] * w;
                                Pb  = dd[0] * ut + dd[1];
                                Paa = dd[2] * (w * w);
                                Pab = dd[2] * (w * ut) + dd[3] * w + dd[0] * w1;
                                Pbb = dd[2] * (ut * ut) + dd[3] * (2 * ut) + dd[4] + dd[0] * utt;
                            } else {
                                double l, l1, l2, h, h1, h2;
                                env.lo.jet(al, l, l1, l2); env.hi.jet(al, h, h1, h2);
                                const double w = h - l, w1 = h1 - l1, w2 = h2 - l2;
                                const double t = l + be * w, tu = l1 + be * w1, tuu = l2 + be * w2;
                                V3 dd[5];
                                P = fold.offset(al, t, dd);
                                Pa  = dd[0] + dd[1] * tu;
                                Pb  = dd[1] * w;
                                Paa = dd[2] + dd[3] * (2 * tu) + dd[4] * (tu * tu) + dd[1] * tuu;
                                Pab = dd[3] * w + dd[4] * (tu * w) + dd[1] * w1;
                                Pbb = dd[4] * (w * w);
                            }
                        };
                        auto jet9 = [&](double al, double be, V3 out[3][3]) {
                            eval_jet2(al, be, out[0][0], out[1][0], out[0][1], out[2][0], out[1][1], out[0][2]);
                            const double ea = std::min(1e-5, 0.1 * (a1 - a0));
                            const double eb = std::min(1e-5, 0.1 * (b1 - b0));
                            const double eb2 = std::min(2e-4, 0.1 * (b1 - b0));
                            auto paa_at = [&](double bq) { V3 p, pa, pb, paa, pab, pbb; eval_jet2(al, bq, p, pa, pb, paa, pab, pbb); return paa; };
                            auto pbb_at = [&](double aq) { V3 p, pa, pb, paa, pab, pbb; eval_jet2(aq, be, p, pa, pb, paa, pab, pbb); return pbb; };
                            if (be - eb >= b0 && be + eb <= b1)
                                out[2][1] = (paa_at(be + eb) - paa_at(be - eb)) * (0.5 / eb);
                            else if (be - eb < b0)
                                out[2][1] = (paa_at(be) * -3.0 + paa_at(be + eb) * 4.0 - paa_at(be + 2 * eb)) * (0.5 / eb);
                            else
                                out[2][1] = (paa_at(be) * 3.0 - paa_at(be - eb) * 4.0 + paa_at(be - 2 * eb)) * (0.5 / eb);

                            if (al - ea >= a0 && al + ea <= a1)
                                out[1][2] = (pbb_at(al + ea) - pbb_at(al - ea)) * (0.5 / ea);
                            else if (al - ea < a0)
                                out[1][2] = (pbb_at(al) * -3.0 + pbb_at(al + ea) * 4.0 - pbb_at(al + 2 * ea)) * (0.5 / ea);
                            else
                                out[1][2] = (pbb_at(al) * 3.0 - pbb_at(al - ea) * 4.0 + pbb_at(al - 2 * ea)) * (0.5 / ea);

                            if (be - eb2 >= b0 && be + eb2 <= b1)
                                out[2][2] = (paa_at(be + eb2) + paa_at(be - eb2) - out[2][0] * 2.0) * (1.0 / (eb2 * eb2));
                            else if (be - eb2 < b0)
                                out[2][2] = (out[2][0] * 2.0 - paa_at(be + eb2) * 5.0 + paa_at(be + 2 * eb2) * 4.0 - paa_at(be + 3 * eb2)) * (1.0 / (eb2 * eb2));
                            else
                                out[2][2] = (out[2][0] * 2.0 - paa_at(be - eb2) * 5.0 + paa_at(be - 2 * eb2) * 4.0 - paa_at(be - 3 * eb2)) * (1.0 / (eb2 * eb2));
                        };

                        std::vector<double> an, bn;
                        const int na0 = std::max(2, int(std::ceil((mode == 0 ? (uhi - ulo) : (a1 - a0)) / 0.45)));
                        const int nb0 = std::max(2, int(std::ceil((mode == 0 ? (b1 - b0) : (thi - tlo)) / 0.45)));
                        for (int i = 0; i <= na0; ++i) an.push_back(i == na0 ? a1 : a0 + (a1 - a0) * i / na0);
                        for (int j = 0; j <= nb0; ++j) bn.push_back(j == nb0 ? b1 : b0 + (b1 - b0) * j / nb0);
                        std::vector<std::array<std::array<V3, 3>, 3>> grid;
                        const double s_tol = 0.2 * tolerance;
                        auto skip_sh = [&](double al, double be) {
                            const double uq = mode == 0 ? (env.lo.at(be) + al * (env.hi.at(be) - env.lo.at(be))) : al;
                            const double tq = mode == 0 ? be : (env.lo.at(al) + be * (env.hi.at(al) - env.lo.at(al)));
                            if (c.frame(uq, tq).area >= 4e-2) return false;
                            if (inside_2d(wrap_to(uq, u_base), std::clamp(tq, from + 1e-6, to - 1e-6))) return false;
                            for (const auto& dp : dense)
                                if ((dp[0] - uq) * (dp[0] - uq) + (dp[1] - tq) * (dp[1] - tq) < 8e-3 * 8e-3) return false;
                            return true;
                        };
                        for (int round = 0;; ++round) {
                            require(round < 18 && an.size() <= 512 && bn.size() <= 512, "sheared patch refine overflow");
                            const int na = int(an.size()) - 1, nb = int(bn.size()) - 1;
                            grid.assign(size_t(na + 1) * (nb + 1), {});
                            for (int a = 0; a <= na; ++a)
                                for (int bq = 0; bq <= nb; ++bq) {
                                    auto& g = grid[size_t(a) * (nb + 1) + bq];
                                    eval_jet2(an[a], bn[bq], g[0][0], g[1][0], g[0][1], g[2][0], g[1][1], g[0][2]);
                                }
                            std::vector<char> sa(na, 0), sb_sp(nb, 0);
                            for (int a = 0; a < na; ++a)
                                for (int bq = 0; bq <= nb && !sa[a]; ++bq) {
                                    const double h = an[a + 1] - an[a], am = 0.5 * (an[a] + an[a + 1]);
                                    if (skip_sh(an[a], bn[bq]) && skip_sh(am, bn[bq]) && skip_sh(an[a + 1], bn[bq])) continue;
                                    const auto &g0 = grid[size_t(a) * (nb + 1) + bq], &g1 = grid[size_t(a + 1) * (nb + 1) + bq];
                                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[1][0] - g1[1][0]) * (5 * h / 32) + (g0[2][0] + g1[2][0]) * (h * h / 64);
                                    V3 pe, d1, d2, d3, d4, d5;
                                    eval_jet2(am, bn[bq], pe, d1, d2, d3, d4, d5);
                                    sa[a] = norm(mid - pe) > s_tol;
                                }
                            for (int bq = 0; bq < nb; ++bq)
                                for (int a = 0; a <= na && !sb_sp[bq]; ++a) {
                                    const double h = bn[bq + 1] - bn[bq], bm = 0.5 * (bn[bq] + bn[bq + 1]);
                                    if (skip_sh(an[a], bn[bq]) && skip_sh(an[a], bm) && skip_sh(an[a], bn[bq + 1])) continue;
                                    const auto &g0 = grid[size_t(a) * (nb + 1) + bq], &g1 = grid[size_t(a) * (nb + 1) + bq + 1];
                                    const V3 mid = (g0[0][0] + g1[0][0]) * 0.5 + (g0[0][1] - g1[0][1]) * (5 * h / 32) + (g0[0][2] + g1[0][2]) * (h * h / 64);
                                    V3 pe, d1, d2, d3, d4, d5;
                                    eval_jet2(an[a], bm, pe, d1, d2, d3, d4, d5);
                                    sb_sp[bq] = norm(mid - pe) > s_tol;
                                }
                            if (std::find(sa.begin(), sa.end(), 1) == sa.end() && std::find(sb_sp.begin(), sb_sp.end(), 1) == sb_sp.end())
                                break;
                            std::vector<double> na_v, nb_v;
                            for (int a = 0; a <= na; ++a) { na_v.push_back(an[a]); if (a < na && sa[a]) na_v.push_back(0.5 * (an[a] + an[a + 1])); }
                            for (int bq = 0; bq <= nb; ++bq) { nb_v.push_back(bn[bq]); if (bq < nb && sb_sp[bq]) nb_v.push_back(0.5 * (bn[bq] + bn[bq + 1])); }
                            an = std::move(na_v); bn = std::move(nb_v);
                        }
                        NurbsSurface patch;
                        {
                            const int na = int(an.size()) - 1, nb = int(bn.size()) - 1;
                            for (int a = 0; a <= na; ++a)
                                for (int bq = 0; bq <= nb; ++bq) {
                                    V3 j9[3][3];
                                    jet9(an[a], bn[bq], j9);
                                    for (int z1 = 0; z1 < 3; ++z1) for (int z2 = 0; z2 < 3; ++z2) grid[size_t(a) * (nb + 1) + bq][z1][z2] = j9[z1][z2];
                                }
                            auto gdata = [&](int a, int bq, int i, int j) { return grid[size_t(a) * (nb + 1) + bq][i][j]; };
                            std::vector<std::array<NurbsCurve, 3>> along(na + 1);
                            for (int a = 0; a <= na; ++a)
                                for (int i = 0; i < 3; ++i) {
                                    std::vector<nurbs_hermite::QuinticSpan> spans(nb);
                                    for (int bq = 0; bq < nb; ++bq)
                                        spans[bq] = {bn[bq], bn[bq + 1], pt(gdata(a, bq, i, 0)), pt(gdata(a, bq + 1, i, 0)), vec(gdata(a, bq, i, 1)), vec(gdata(a, bq + 1, i, 1)), vec(gdata(a, bq, i, 2)), vec(gdata(a, bq + 1, i, 2))};
                                    along[a][i] = nurbs_hermite::quintic(spans);
                                    require(along[a][i].is_valid(), "sheared patch along invalid");
                                }
                            const int cvs = along[0][0].cv_count();
                            std::vector<NurbsCurve> across(cvs);
                            for (int j = 0; j < cvs; ++j) {
                                std::vector<nurbs_hermite::QuinticSpan> spans(na);
                                for (int a = 0; a < na; ++a) {
                                    auto at = [&](int node, int i) { return along[node][i].get_cv(j); };
                                    auto as_v = [&](int node, int i) { const Point p = at(node, i); return Vector(p[0], p[1], p[2]); };
                                    spans[a] = {an[a], an[a + 1], at(a, 0), at(a + 1, 0), as_v(a, 1), as_v(a + 1, 1), as_v(a, 2), as_v(a + 1, 2)};
                                }
                                across[j] = nurbs_hermite::quintic(spans);
                                require(across[j].is_valid(), "sheared patch across invalid");
                            }
                            patch.create_raw(3, false, 6, 6, across[0].cv_count(), cvs);
                            for (int k = 0; k < across[0].nurbsknot_count(); ++k) patch.set_nurbsknot(0, k, across[0].nurbsknot(k));
                            for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) patch.set_nurbsknot(1, k, along[0][0].nurbsknot(k));
                            for (int i = 0; i < across[0].cv_count(); ++i)
                                for (int j = 0; j < cvs; ++j)
                                    patch.set_cv(i, j, across[j].get_cv(i));
                        }

                        // Exact quotient-rule inverse Psi_inv: (u, t) -> (alpha, beta)
                        auto psi_inv = [&](double u, double t) -> Point {
                            if (mode == 0) {
                                const double l = env.lo.at(t), h = env.hi.at(t);
                                return Point((u - l) / (h - l), t, 0);
                            } else {
                                const double l = env.lo.at(u), h = env.hi.at(u);
                                return Point(u, (t - l) / (h - l), 0);
                            }
                        };
                        auto psi_inv_jet = [&](double u, double t, double u1, double t1, double u2, double t2, Point& P, Vector& P1, Vector& P2) {
                            const double x  = mode == 0 ? t  : u,  y  = mode == 0 ? u  : t;
                            const double x1 = mode == 0 ? t1 : u1, y1 = mode == 0 ? u1 : t1;
                            const double x2 = mode == 0 ? t2 : u2, y2 = mode == 0 ? u2 : t2;
                            double l, l1, l2, h, h1, h2;
                            env.lo.jet(x, l, l1, l2); env.hi.jet(x, h, h1, h2);
                            const double w = h - l, w1 = h1 - l1, w2 = h2 - l2;
                            const double D = y - l;
                            const double D1 = y1 - l1 * x1;
                            const double D2 = y2 - l2 * (x1 * x1) - l1 * x2;
                            const double W1 = w1 * x1;
                            const double W2 = w2 * (x1 * x1) + w1 * x2;
                            const double s = D / w;
                            const double s1 = (D1 - s * W1) / w;
                            const double s2 = (D2 - 2.0 * s1 * W1 - s * W2) / w;
                            if (mode == 0) {
                                P = Point(s, x, 0); P1 = Vector(s1, x1, 0); P2 = Vector(s2, x2, 0);
                            } else {
                                P = Point(x, s, 0); P1 = Vector(x1, s1, 0); P2 = Vector(x2, s2, 0);
                            }
                        };

                        std::vector<Point> corner_ab(kc);
                        for (size_t k = 0; k < kc; ++k) corner_ab[k] = psi_inv(corners[k][0], corners[k][1]);

                        std::vector<Curve2d> custom_pcs(kc);
                        for (size_t k = 0; k < kc; ++k) {
                            const SSeg& sg = segs[cyc[k]];
                            const Curve world = b.edge_curve(sg.brep_edge);
                            const auto [dom0, dom1] = world.domain();
                            const auto uv_st = sg.fwd ? corners[k] : corners[(k + 1) % kc];
                            const auto uv_en = sg.fwd ? corners[(k + 1) % kc] : corners[k];
                            const Point ab_st = sg.fwd ? corner_ab[k] : corner_ab[(k + 1) % kc];
                            const Point ab_en = sg.fwd ? corner_ab[(k + 1) % kc] : corner_ab[k];
                            auto eval_ut = [&](double x, double& u, double& t, double& u1, double& t1, double& u2, double& t2) {
                                if (sg.has_pc) {
                                    const auto dv = sg.pc_shifted.evaluate(x, 2);
                                    u = dv[0][0]; t = dv[0][1];
                                    u1 = dv[1][0]; t1 = dv[1][1];
                                    u2 = dv[2][0]; t2 = dv[2][1];
                                } else {
                                    const double inv = 1.0 / (dom1 - dom0), f = (x - dom0) * inv;
                                    u = uv_st[0] + (uv_en[0] - uv_st[0]) * f;
                                    t = uv_st[1] + (uv_en[1] - uv_st[1]) * f;
                                    u1 = (uv_en[0] - uv_st[0]) * inv;
                                    t1 = (uv_en[1] - uv_st[1]) * inv;
                                    u2 = 0.0; t2 = 0.0;
                                }
                            };
                            NurbsCurve pc_nurbs;
                            for (int n = 4; n <= 128; n *= 2) {
                                const double hs = (dom1 - dom0) / n;
                                std::vector<nurbs_hermite::QuinticSpan> sp(n);
                                for (int i = 0; i < n; ++i) {
                                    sp[i].first = dom0 + hs * i;
                                    sp[i].last  = i + 1 == n ? dom1 : (dom0 + hs * (i + 1));
                                    double u, t, u1, t1, u2, t2;
                                    eval_ut(sp[i].first, u, t, u1, t1, u2, t2);
                                    psi_inv_jet(u, t, u1, t1, u2, t2, sp[i].start, sp[i].start_derivative, sp[i].start_second);
                                    eval_ut(sp[i].last, u, t, u1, t1, u2, t2);
                                    psi_inv_jet(u, t, u1, t1, u2, t2, sp[i].end, sp[i].end_derivative, sp[i].end_second);
                                    if (i == 0)     sp[i].start = ab_st;
                                    if (i + 1 == n) sp[i].end   = ab_en;
                                }
                                pc_nurbs = nurbs_hermite::quintic(sp);
                                double worst = 0.0, worst_2d = 0.0;
                                for (int i = 0; i < n; ++i) {
                                    const double xm = dom0 + hs * (i + 0.5);
                                    double um, tm, u1, t1, u2, t2;
                                    eval_ut(xm, um, tm, u1, t1, u2, t2);
                                    const Point abm = pc_nurbs.point_at(xm);
                                    const Point ps = patch.point_at(abm[0], abm[1]);
                                    const Point pw = world.point_at(xm);
                                    worst = std::max(worst, ps.distance(pw, 0.0));
                                    worst_2d = std::max(worst_2d, abm.distance(psi_inv(um, tm), 0.0));
                                }
                                if (worst <= std::min(0.5 * tolerance, 2.0 * s_tol + 0.08 * tolerance) && worst_2d <= 1e-6) break;
                            }
                            require(pc_nurbs.is_valid(), "sheared pcurve invalid");
                            custom_pcs[k] = Curve2d(pc_nurbs);
                        }

                        const int sid = b.add_surface(Surface(patch));
                        std::vector<brep_make::Use> loop;
                        for (size_t k = 0; k < kc; ++k) {
                            const SSeg& sg = segs[cyc[k]];
                            loop.push_back({sg.brep_edge, sg.fwd ? F : R,
                                            corner_ab[k], corner_ab[(k + 1) % kc],
                                            false, &custom_pcs[k]});
                        }
                        all_faces.push_back(brep_make::face(b, sid, {loop}, tolerance));
                    }
                }
            }
        }

        // 6. Emit Cap0 and Cap1 faces across meridian sectors A[e_idx]!
        for (int e_idx = 0; e_idx < 2; ++e_idx) {
            const int c_chart = 2 + e_idx;
            const CapFrame& cf = caps[e_idx];
            const Surface cap_surf = Surface::torus(pt(cf.center), vec(cf.axis), vec(cf.x_dir), major, r);
            const auto& ag = A[e_idx];
            const int na = int(ag.size()) - 1;
            const double a_base = ag.front();

            // Helper: map Cap (u, v) <-> ribbon (u, w in [0, PI])
            auto v_rim0_at = [&](double u_th) { return cap_uv_from_lift(e_idx, u_th, 0.0)[1]; };
            auto w_from_uv = [&](double u_th, double v_val) {
                const double vr = v_rim0_at(u_th);
                const double raw_w = e_idx == 0 ? (vr - v_val) : (v_val - vr);
                return 0.5 * PI + std::remainder(raw_w - 0.5 * PI, 2 * PI);
            };

            struct CSeg {
                int sector = -1;
                int brep_edge = -1;
                bool fwd = true;
                int v0 = -1, v1 = -1;
                std::array<double, 2> uw0{}, uw1{}; // in (u in [a_base, a_base+2pi], w in [0, pi])
                std::array<double, 2> dir_in{}, dir_out{};
                bool straight = false;
                std::vector<std::array<double, 2>> poly_uw;
                bool used = false;
            };
            std::vector<CSeg> cap_bdy;

            for (const Edge& e : edges) {
                for (int w = 0; w < 2; ++w) {
                    const HalfEdge& he = w == 0 ? e.ha : e.hb;
                    if (he.chart != c_chart) continue;
                    const auto& raw = he.uv;
                    const double um_raw = raw.size() == 2 ? 0.5 * (raw[0][0] + raw[1][0]) : raw[raw.size() / 2][0];
                    const double um = wrap_to(um_raw, a_base);
                    const double u_shift = um - um_raw;
                    int sec = int(std::upper_bound(ag.begin(), ag.end(), um) - ag.begin()) - 1;
                    sec = std::clamp(sec, 0, na - 1);

                    CSeg cg;
                    cg.sector = sec;
                    cg.brep_edge = e.brep_edge;
                    cg.fwd = he.forward;
                    cg.v0 = cg.fwd ? e.v0 : e.v1;
                    cg.v1 = cg.fwd ? e.v1 : e.v0;
                    for (const auto& p : raw) {
                        const double uu = p[0] + u_shift;
                        double ww = w_from_uv(uu, p[1]);
                        if (e.kind == EKind::Rim) ww = (e.side_a == 0) ? 0.0 : PI;
                        cg.poly_uw.push_back({uu, std::clamp(ww, 0.0, PI)});
                    }
                    if (!cg.fwd) std::reverse(cg.poly_uw.begin(), cg.poly_uw.end());
                    for (auto* ep : {&cg.poly_uw.front(), &cg.poly_uw.back()}) {
                        if (std::abs((*ep)[0] - ag[sec]) < 1e-6) (*ep)[0] = ag[sec];
                        if (std::abs((*ep)[0] - ag[sec + 1]) < 1e-6) (*ep)[0] = ag[sec + 1];
                        if (std::abs((*ep)[1]) < 1e-6) (*ep)[1] = 0.0;
                        if (std::abs((*ep)[1] - PI) < 1e-6) (*ep)[1] = PI;
                    }
                    cg.uw0 = cg.poly_uw.front();
                    cg.uw1 = cg.poly_uw.back();
                    cg.straight = false;
                    cap_bdy.push_back(std::move(cg));
                }
            }

            // Note on Cap orientation in (u, w):
            // Surface::torus has P_u x P_v pointing outward!
            // v(u, w) = v_rim0(u) + (e_idx == 0 ? -w : +w), so det(d(u, v)/d(u, w)) = (e_idx == 0 ? -1 : +1)!
            // Therefore, in (u, w):
            //   e_idx == 1: outward normal is +du x dw -> surviving interior is on the LEFT (CCW in (u, w))!
            //   e_idx == 0: outward normal is -du x dw -> surviving interior is on the RIGHT (CW in (u, w))!
            const bool ccw_uw = (e_idx == 1);

            auto inside_cap = [&](double uq, double wq) -> bool {
                if (wq <= 0.0 || wq >= PI) return false;
                double u_test = uq + 1.19e-9;
                if (u_test <= ag.front()) u_test = ag.front() + 1.19e-8;
                if (u_test >= ag.back())  u_test = ag.back() - 1.19e-8;
                int winding = 0;
                for (const CSeg& cg : cap_bdy)
                    for (size_t k = 0; k + 1 < cg.poly_uw.size(); ++k) {
                        const double u0 = cg.poly_uw[k][0], w0 = cg.poly_uw[k][1];
                        const double u1 = cg.poly_uw[k + 1][0], w1 = cg.poly_uw[k + 1][1];
                        if ((u0 <= u_test && u_test < u1) || (u1 <= u_test && u_test < u0)) {
                            const double whit = w0 + (w1 - w0) * (u_test - u0) / (u1 - u0);
                            if (whit < wq) {
                                if (ccw_uw) winding += (u0 < u1) ? 1 : -1;
                                else        winding += (u1 < u0) ? 1 : -1;
                            }
                        }
                    }
                return winding > 0;
            };

            struct CGridVert { double u, v; int vid; };
            std::vector<CGridVert> cap_grid_verts;
            auto cap_vertex_at = [&](double u_val, double w_val) -> int {
                const double u_mod = wrap_to(u_val, a_base);
                for (const CSeg& cg : cap_bdy) {
                    if (std::hypot(std::remainder(cg.uw0[0] - u_mod, 2 * PI), cg.uw0[1] - w_val) < 2e-6) return cg.v0;
                    if (std::hypot(std::remainder(cg.uw1[0] - u_mod, 2 * PI), cg.uw1[1] - w_val) < 2e-6) return cg.v1;
                }
                for (const auto& [gu, gw, gvid] : cap_grid_verts)
                    if (std::hypot(std::remainder(gu - u_mod, 2 * PI), gw - w_val) < 2e-6) return gvid;
                const auto cv = cap_uv_from_lift(e_idx, u_mod, w_val);
                V3 pk, pu, pv, n; double tp;
                eval_chart(c_chart, cv[0], cv[1], pk, pu, pv, n, tp);
                const int gvid = b.add_vertex(pt(pk), tolerance);
                cap_grid_verts.push_back({u_mod, w_val, gvid});
                return gvid;
            };

            auto set_cdirs = [](CSeg& cg) {
                const size_t m = cg.poly_uw.size();
                size_t k1 = 1;
                while (k1 + 1 < m && std::hypot(cg.poly_uw[k1][0] - cg.uw0[0], cg.poly_uw[k1][1] - cg.uw0[1]) < 1e-8) ++k1;
                size_t k2 = m - 2;
                while (k2 > 0 && std::hypot(cg.uw1[0] - cg.poly_uw[k2][0], cg.uw1[1] - cg.poly_uw[k2][1]) < 1e-8) --k2;
                cg.dir_out = {cg.poly_uw[k1][0] - cg.uw0[0], cg.poly_uw[k1][1] - cg.uw0[1]};
                cg.dir_in  = {cg.uw1[0] - cg.poly_uw[k2][0], cg.uw1[1] - cg.poly_uw[k2][1]};
            };

            std::vector<std::vector<CSeg>> sec_segs(na);
            for (CSeg cg : cap_bdy) {
                set_cdirs(cg);
                sec_segs[cg.sector].push_back(std::move(cg));
            }

            // Build meridian Curve::circle arcs along ag[q] for q = 0 .. na-1
            for (int q = 0; q < na; ++q) {
                std::vector<double> ws = {0.0, PI};
                for (const CSeg& cg : cap_bdy)
                    for (const auto& ep : {cg.uw0, cg.uw1})
                        if (std::abs(ep[0] - ag[q]) < 2e-6 || (q == 0 && std::abs(ep[0] - ag[na]) < 2e-6))
                            ws.push_back(ep[1]);
                std::sort(ws.begin(), ws.end());
                std::vector<double> wu;
                for (double wv : ws) if (wu.empty() || wv - wu.back() > 2e-6) wu.push_back(wv);

                for (size_t k = 0; k + 1 < wu.size(); ++k) {
                    const double wa = wu[k], wb = wu[k + 1], wm = 0.5 * (wa + wb);
                    const double u_left = q == 0 ? ag[na] : ag[q];
                    const bool in_r = inside_cap(ag[q] + 1e-6, wm);
                    const bool in_l = inside_cap(u_left - 1e-6, wm);
                    if (!(in_r && in_l)) continue;
                    const int v_lo = cap_vertex_at(ag[q], wa);
                    const int v_hi = cap_vertex_at(ag[q], wb);
                    const auto d = c.derivatives(ag[q], cf.te);
                    const V3 nn = cross(d[1], d[2]), n = nn * (1.0 / norm(nn)), away = cross(n, d[1]) * ((e_idx == 0 ? -1.0 : 1.0) / norm(d[1]));
                    const int eid = b.add_edge(b.add_curve_3d(Curve::circle(pt(d[0]), vec(n), vec(away), r, wa, wb)), v_lo, v_hi, tolerance);
                    const bool right_up = !ccw_uw;
                    {
                        CSeg cr;
                        cr.sector = q; cr.brep_edge = eid; cr.fwd = right_up;
                        cr.v0 = right_up ? v_lo : v_hi; cr.v1 = right_up ? v_hi : v_lo;
                        cr.uw0 = {ag[q], right_up ? wa : wb}; cr.uw1 = {ag[q], right_up ? wb : wa};
                        cr.poly_uw = {cr.uw0, cr.uw1}; cr.straight = true;
                        set_cdirs(cr);
                        sec_segs[q].push_back(std::move(cr));
                    }
                    {
                        const int lq = q == 0 ? na - 1 : q - 1;
                        const bool left_up = !right_up;
                        CSeg cl;
                        cl.sector = lq; cl.brep_edge = eid; cl.fwd = left_up;
                        cl.v0 = left_up ? v_lo : v_hi; cl.v1 = left_up ? v_hi : v_lo;
                        cl.uw0 = {u_left, left_up ? wa : wb}; cl.uw1 = {u_left, left_up ? wb : wa};
                        cl.poly_uw = {cl.uw0, cl.uw1}; cl.straight = true;
                        set_cdirs(cl);
                        sec_segs[lq].push_back(std::move(cl));
                    }
                }
            }

            // Trace minimal cycles in each sector q and emit Surface::torus faces!
            for (int q = 0; q < na; ++q) {
                auto& segs = sec_segs[q];
                for (size_t s0 = 0; s0 < segs.size(); ++s0) {
                    if (segs[s0].used) continue;
                    std::vector<size_t> cyc;
                    size_t cur = s0;
                    for (size_t step = 0; step <= segs.size(); ++step) {
                        segs[cur].used = true;
                        cyc.push_back(cur);
                        const double ang_back = std::atan2(-segs[cur].dir_in[1], -segs[cur].dir_in[0]);
                        int best = -1; double best_turn = 1e9;
                        for (size_t j = 0; j < segs.size(); ++j) {
                            if ((segs[j].used && j != s0) || segs[j].v0 != segs[cur].v1) continue;
                            if (std::hypot(segs[j].uw0[0] - segs[cur].uw1[0], segs[j].uw0[1] - segs[cur].uw1[1]) > 5e-5) continue;
                            const double ang_out = std::atan2(segs[j].dir_out[1], segs[j].dir_out[0]);
                            double turn = ccw_uw ? (ang_back - ang_out) : (ang_out - ang_back);
                            turn -= std::floor(turn / (2 * PI)) * (2 * PI);
                            if (turn < 1e-9) turn += 2 * PI;
                            if (turn < best_turn) { best_turn = turn; best = int(j); }
                        }
                        require(best >= 0, "Cap sector loop open");
                        if (size_t(best) == s0) break;
                        cur = size_t(best);
                    }
                    // Single-valued continuous v(u, w) across sector [ag[q], ag[q+1]] x [0, PI]!
                    std::array<double, 17> v_ref;
                    for (int m = 0; m <= 16; ++m) {
                        const double um = ag[q] + (ag[q + 1] - ag[q]) * m / 16.0;
                        const double vr = v_rim0_at(um);
                        v_ref[m] = m == 0 ? vr : v_ref[m - 1] + std::remainder(vr - v_ref[m - 1], 2 * PI);
                    }
                    auto v_sec = [&](double u_th, double w_val) {
                        const int m = std::clamp(int(std::lround((u_th - ag[q]) / (ag[q + 1] - ag[q]) * 16.0)), 0, 16);
                        const double vr = v_ref[m] + std::remainder(v_rim0_at(u_th) - v_ref[m], 2 * PI);
                        return vr + (e_idx == 0 ? -w_val : w_val);
                    };
                    std::vector<brep_make::Use> loop;
                    for (size_t li = 0; li < cyc.size(); ++li) {
                        const CSeg& cg = segs[cyc[li]];
                        loop.push_back({cg.brep_edge, cg.fwd ? F : R,
                                        Point(cg.uw0[0], v_sec(cg.uw0[0], cg.uw0[1]), 0),
                                        Point(cg.uw1[0], v_sec(cg.uw1[0], cg.uw1[1]), 0),
                                        cg.straight, nullptr});
                    }
                    all_faces.push_back(brep_make::face(b, b.add_surface(cap_surf), {loop}, tolerance));
                }
            }
        }

        brep_make::solid(b, all_faces, "The tumbled torus");
        return b;
    }
};


BRep tumble_crossed(const Carried& c, double major, double r, double from, double to, double tolerance) {
    CrossedBuilder cb{c, major, r, from, to, tolerance, 0.02 * tolerance};
    return cb.build_brep();
}

}

BRep tumble(const BRep& solid, const Point& origin_a, const Vector& axis_a, double rate_a, const Point& origin_b, const Vector& axis_b, double rate_b, double from, double to, double tolerance) {
    require(solid.face_count() == 1 && solid.is_solid() && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Torus, "not built: brep_sweep::tumble sweeps a whole ring torus only");
    const Surface& ts = solid.m_surfaces[solid.m_faces[0].surface_index];
    const double major = ts.radius(), r = ts.minor();
    require(axis_a.magnitude() > 1e-12 && axis_b.magnitude() > 1e-12 && to > from, "A tumble takes two axes and a growing roll");
    require(major > 1.1 * r, "not built: brep_sweep::tumble takes a torus whose hole is wider than a tenth of its tube");
    const Carried c{v3(ts.origin()), v3(ts.x()), v3(ts.y()), major, {v3(origin_a), v3(axis_a.normalized()), rate_a}, {v3(origin_b), v3(axis_b.normalized()), rate_b}};
    try {
        // Fast coarse pre-check: where neither end has a wide lens fold and non-local sections of the roll (arc-length >= 3.5 * r along S) come within 2.05 * r, try the 3-piece splice directly.
        {
            bool wide_end_fold = false;
            const V3 wa = c.a.axis * c.a.rate, wb = c.b.axis * c.b.rate;
            for (double te : {from, to}) {
                const M3 ma = rotation(c.a.axis, c.a.rate * te), mb = rotation(c.b.axis, c.b.rate * te);
                for (int side = 0; side < 2; ++side) {
                    int neg = 0;
                    for (int i = 0; i < 180; ++i)
                        neg += regular(c.curvatures(2 * PI * i / 180, ma, mb, wa, wb), side == 0 ? r : -r) <= 0.0;
                    if (neg * (2 * PI / 180) >= 0.95)
                        wide_end_fold = true;
                }
            }
            const int nu = 48, nt_c = 64;
            std::vector<V3> g;
            bool overlap = false, strict_overlap = false;
            if (!wide_end_fold) {
                g.resize(size_t(nt_c + 1) * nu);
                for (int j = 0; j <= nt_c; ++j)
                    for (int i = 0; i < nu; ++i)
                        g[size_t(j) * nu + i] = c.at(2 * PI * i / nu, from + (to - from) * j / nt_c);
            }
            for (int j1 = 0; !wide_end_fold && j1 <= nt_c && !strict_overlap; ++j1)
                for (int j2 = j1 + 2; j2 <= nt_c && !strict_overlap; ++j2)
                    for (int i1 = 0; i1 < nu && !strict_overlap; ++i1)
                        for (int i2 = 0; i2 < nu; ++i2) {
                            const V3 d = g[size_t(j1) * nu + i1] - g[size_t(j2) * nu + i2];
                            const double d2 = dot(d, d);
                            if (d2 < (2.05 * r) * (2.05 * r)) {
                                const double ua = 2 * PI * i1 / nu, ub = ua + std::remainder(2 * PI * i2 / nu - ua, 2 * PI);
                                const double ta = from + (to - from) * j1 / nt_c, tb = from + (to - from) * j2 / nt_c;
                                double len = 0.0;
                                V3 last = g[size_t(j1) * nu + i1];
                                for (int s = 1; s <= 8; ++s) {
                                    const V3 nxt = c.at(ua + (ub - ua) * s / 8, ta + (tb - ta) * s / 8);
                                    len += norm(nxt - last), last = nxt;
                                }
                                if (len >= 3.5 * r) {
                                    overlap = true;
                                    if (d2 < (1.98 * r) * (1.98 * r)) {
                                        strict_overlap = true;
                                        break;
                                    }
                                }
                            }
                        }
            if (strict_overlap)
                return tumble_spliced(c, major, r, from, to, tolerance);
            if (overlap) {
                try {
                    return tumble_spliced(c, major, r, from, to, tolerance);
                } catch (const std::runtime_error&) {
                }
            }
        }
        try {
            return tumble_span(c, major, r, from, to, tolerance);
        } catch (const std::runtime_error& err) {
            if (std::string(err.what()).rfind(THROUGH, 0) == 0)
                return tumble_spliced(c, major, r, from, to, tolerance);
            throw;
        }
    } catch (const std::runtime_error& first_err) {
        try {
            return tumble_crossed(c, major, r, from, to, tolerance);
        } catch (const std::runtime_error&) {
            throw first_err;
        }
    }
}

}

namespace laika_cpp::brep_sweep {

BRep tumble(const BRep& solid, const Point& origin_a, const Vector& axis_a, double rate_a, const Point& origin_b, const Vector& axis_b, double rate_b, double from, double to, double tolerance) {
    return tumble_impl::tumble(solid, origin_a, axis_a, rate_a, origin_b, axis_b, rate_b, from, to, tolerance);
}

}
