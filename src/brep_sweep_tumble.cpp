#include "brep_sweep.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_make.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace laika_cpp::brep_sweep::tumble_impl {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Fixed-size 3D linear algebra and bivariate Taylor jets
// ═══════════════════════════════════════════════════════════════════════════

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;
constexpr double PI = std::numbers::pi;
constexpr int N = 4;

constexpr std::string_view FOLDED =
    "not built: brep_sweep::tumble: the envelope folds over itself (the surface of tube centers "
    "bends tighter than the tube radius) in a way whose trimming is not built";
constexpr std::string_view THROUGH =
    "not built: brep_sweep::tumble: the swept envelope passes through itself and trimming it is "
    "not built";

/// Throw std::runtime_error with message why when condition ok is false.
void require(bool ok, std::string_view why) {
    if (!ok)
        throw std::runtime_error(std::string(why));
}

/// Add two 3D coordinate triples component-wise.
std::array<double, 3> operator+(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b
) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

/// Subtract two 3D coordinate triples component-wise.
std::array<double, 3> operator-(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b
) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

/// Scale a 3D coordinate triple by scalar s.
std::array<double, 3> operator*(const std::array<double, 3>& a, double s) {
    return {a[0] * s, a[1] * s, a[2] * s};
}

/// Add two 2D coordinate pairs component-wise.
std::array<double, 2> operator+(
    const std::array<double, 2>& a,
    const std::array<double, 2>& b
) {
    return {a[0] + b[0], a[1] + b[1]};
}

/// Scale a 2D coordinate pair by scalar f.
std::array<double, 2> operator*(const std::array<double, 2>& a, double f) {
    return {a[0] * f, a[1] * f};
}

/// Compute Euclidean dot product of two 3D triples.
double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/// Compute 3D cross product a x b.
std::array<double, 3> cross(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b
) {
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
}

/// Compute Euclidean norm of a 3D triple.
double norm(const std::array<double, 3>& a) {
    return std::sqrt(dot(a, a));
}

/// Multiply a 3x3 row-major matrix m by a 3D column vector v.
std::array<double, 3> mul(
    const std::array<std::array<double, 3>, 3>& m,
    const std::array<double, 3>& v
) {
    return {dot(m[0], v), dot(m[1], v), dot(m[2], v)};
}

/// Multiply two 3x3 row-major matrices a and b.
std::array<std::array<double, 3>, 3> mul(
    const std::array<std::array<double, 3>, 3>& a,
    const std::array<std::array<double, 3>, 3>& b
) {
    std::array<std::array<double, 3>, 3> r{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k)
                r[i][j] += a[i][k] * b[k][j];
        }
    }

    return r;
}

/// Build skew-symmetric cross-product matrix [w]_x for angular velocity w.
std::array<std::array<double, 3>, 3> hat(const std::array<double, 3>& w) {
    return {{{0.0, -w[2], w[1]}, {w[2], 0.0, -w[0]}, {-w[1], w[0], 0.0}}};
}

/// Build 3x3 Rodrigues rotation matrix around unit axis by angle in radians.
std::array<std::array<double, 3>, 3> rotation(
    const std::array<double, 3>& axis,
    double angle
) {
    const std::array<std::array<double, 3>, 3> k = hat(axis);
    const std::array<std::array<double, 3>, 3> kk = mul(k, k);
    const double s = std::sin(angle);
    const double omc = 1.0 - std::cos(angle);
    std::array<std::array<double, 3>, 3> r{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double diag = 0.0;
            if (i == j)
                diag = 1.0;
            r[i][j] = diag + s * k[i][j] + omc * kk[i][j];
        }
    }

    return r;
}

/// Bivariate Taylor polynomial in (dtheta, dt) truncated to order N - 1 each way.
struct Jet {
    double c[N][N]{}; // Coefficient c[i][j] multiplying dtheta^i * dt^j.
};

/// Add two bivariate Taylor jets term-by-term.
Jet operator+(Jet a, const Jet& b) {
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j)
            a.c[i][j] += b.c[i][j];
    }

    return a;
}

/// Subtract two bivariate Taylor jets term-by-term.
Jet operator-(Jet a, const Jet& b) {
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j)
            a.c[i][j] -= b.c[i][j];
    }

    return a;
}

/// Multiply two bivariate Taylor jets truncated at degree order in each variable.
Jet mul(const Jet& a, const Jet& b, int order) {
    Jet r;
    for (int i = 0; i <= order; ++i) {
        for (int k = 0; k <= i; ++k) {
            for (int l = 0; l <= order; ++l) {
                for (int j = l; j <= order; ++j)
                    r.c[i][j] += a.c[k][l] * b.c[i - k][j - l];
            }
        }
    }

    return r;
}

/// Scale all coefficients of bivariate Taylor jet a by scalar s.
Jet operator*(Jet a, double s) {
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j)
            a.c[i][j] *= s;
    }

    return a;
}

/// Compute 3D cross product of two bivariate Taylor jet vectors up to degree order.
std::array<Jet, 3> cross(
    const std::array<Jet, 3>& a,
    const std::array<Jet, 3>& b,
    int order
) {
    return {
        mul(a[1], b[2], order) - mul(a[2], b[1], order),
        mul(a[2], b[0], order) - mul(a[0], b[2], order),
        mul(a[0], b[1], order) - mul(a[1], b[0], order),
    };
}

/// Compute dot product of two 3D bivariate Taylor jet vectors up to degree order.
Jet dot(const std::array<Jet, 3>& a, const std::array<Jet, 3>& b, int order) {
    return mul(a[0], b[0], order) + mul(a[1], b[1], order) + mul(a[2], b[2], order);
}

/// Compute reciprocal square root jet g^(-1/2) up to degree order via four Newton iterations.
Jet rsqrt(const Jet& g, int order) {
    Jet f;
    f.c[0][0] = 1.0 / std::sqrt(g.c[0][0]);
    if (order == 0)
        return f;

    Jet three;
    three.c[0][0] = 3.0;
    for (int it = 0; it < 4; ++it) {
        const Jet gff = mul(mul(g, f, order), f, order);
        f = mul(f, three - gff, order) * 0.5;
    }

    return f;
}

// ═══════════════════════════════════════════════════════════════════════════
// Two-axis carried circle kinematics and differential geometry
// ═══════════════════════════════════════════════════════════════════════════

/// Rigid rotation axis with pivot point origin, unit direction axis, and angular rate.
struct Turn {
    std::array<double, 3> origin; // Point on the rotation axis.
    std::array<double, 3> axis; // Unit direction vector of the rotation axis.
    double rate; // Angular speed per unit roll parameter t.
};

/// Compute Taylor series matrix powers R(t) * [w]_x^n / n! up to the given order for turn w.
void turn_matrix_powers(
    const Turn& w,
    double t,
    int order,
    std::array<std::array<std::array<double, 3>, 3>, N + 1>& out
) {
    out[0] = rotation(w.axis, w.rate * t);
    const std::array<std::array<double, 3>, 3> k = hat(w.axis * w.rate);
    for (int n = 1; n <= order; ++n) {
        out[n] = mul(out[n - 1], k);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j)
                out[n][i][j] /= n;
        }
    }
}

/// Spine circle carried simultaneously by turn a followed by turn b across roll t.
struct Carried {
    std::array<double, 3> center; // Spine circle center at t = 0.
    std::array<double, 3> x; // First orthonormal axis spanning the circle plane.
    std::array<double, 3> y; // Second orthonormal axis spanning the circle plane.
    double radius; // Spine circle major radius.
    Turn a; // Inner body rotation applied first.
    Turn b; // Outer world rotation applied second.

    /// Surface area element and principal curvatures at one (theta, t) sample.
    struct Curv {
        double area; // Magnitude |S_theta x S_t|.
        double k1; // Larger principal curvature toward S_theta x S_t.
        double k2; // Smaller principal curvature toward S_theta x S_t.
    };

    /// Bivariate Taylor frame of S(theta, t), unit normal n(theta, t), and principal curvatures.
    struct Frame {
        std::array<Jet, 3> s; // Surface position Taylor jet S(theta, t).
        std::array<Jet, 3> n; // Unit normal Taylor jet n = (S_theta x S_t) / |S_theta x S_t|.
        double area; // Area element |S_theta x S_t| at expansion point.
        double k1; // First principal curvature toward n.
        double k2; // Second principal curvature toward n.
    };

    /// Taylor coefficients in dt of the composed rigid motion p -> l p + g at one roll parameter.
    struct Motion {
        std::array<std::array<std::array<double, 3>, 3>, N + 1> ra{}; // Powers of the inner turn.
        std::array<std::array<std::array<double, 3>, 3>, N + 1> rb{}; // Powers of the outer turn.
        std::array<std::array<std::array<double, 3>, 3>, N + 1> l{}; // Linear part by order.
        std::array<std::array<double, 3>, N + 1> g{}; // Translation part by order.
        std::array<std::array<double, 3>, 3> m{}; // Composed rotation.
    };

    /// Direct-mapped cache entry holding a previously evaluated Motion at t up to order.
    struct MotionSlot {
        double t = NAN; // Roll parameter t.
        int order = -1; // Highest Taylor order populated in move.
        Motion move{}; // Cached composed rigid motion series.
    };

    mutable std::vector<MotionSlot> recent_motions{}; // Cached motions by hashed roll parameter.

    /// Evaluate carried spine point S(theta, t).
    std::array<double, 3> at(double theta, double t) const {
        const std::array<double, 3> p =
            center + (x * std::cos(theta) + y * std::sin(theta)) * radius;
        const std::array<double, 3> q =
            a.origin + mul(rotation(a.axis, a.rate * t), p - a.origin);
        return b.origin + mul(rotation(b.axis, b.rate * t), q - b.origin);
    }

    /// Evaluate {S, S_theta, S_t, radial_unit_vector} at (theta, t).
    std::array<std::array<double, 3>, 4> derivatives(double theta, double t) const {
        const std::array<double, 3> e = x * std::cos(theta) + y * std::sin(theta);
        const std::array<double, 3> de = y * std::cos(theta) - x * std::sin(theta);
        const std::array<std::array<double, 3>, 3> ma = rotation(a.axis, a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(b.axis, b.rate * t);
        const std::array<double, 3> q = a.origin + mul(ma, center + e * radius - a.origin);
        const std::array<double, 3> s = b.origin + mul(mb, q - b.origin);
        const std::array<double, 3> st =
            cross(b.axis * b.rate, s - b.origin) +
            mul(mb, cross(a.axis * a.rate, q - a.origin));
        return {s, mul(mb, mul(ma, de)) * radius, st, mul(mb, mul(ma, e))};
    }

    /// Evaluate carried torus center point at roll parameter t.
    std::array<double, 3> at_center(double t) const {
        const std::array<double, 3> qa =
            a.origin + mul(rotation(a.axis, a.rate * t), center - a.origin);
        return b.origin + mul(rotation(b.axis, b.rate * t), qa - b.origin);
    }

    /// Compute the composed motion's Taylor coefficients at roll t up to the given order.
    Motion motion(double t, int order = N) const {
        Motion out;
        turn_matrix_powers(
            a,
            t,
            order,
            out.ra
        );
        turn_matrix_powers(
            b,
            t,
            order,
            out.rb
        );

        for (int n = 0; n <= order; ++n) {
            for (int k = 0; k <= n; ++k) {
                const std::array<std::array<double, 3>, 3> m = mul(out.rb[k], out.ra[n - k]);
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j)
                        out.l[n][i][j] += m[i][j];
                }
            }
            out.g[n] = mul(out.rb[n], a.origin - b.origin) - mul(out.l[n], a.origin);
            if (n == 0)
                out.g[n] = out.g[n] + b.origin;
        }
        out.m = mul(out.rb[0], out.ra[0]);

        return out;
    }

    /// Return motion(t, order), reused from recent_motions when the hash slot still holds it.
    const Motion& motion_at(double t, int order = N) const {
        if (recent_motions.empty())
            recent_motions.resize(size_t{1} << 11);

        const std::uint64_t key = std::bit_cast<std::uint64_t>(t) * 0x9E3779B97F4A7C15ULL;
        MotionSlot& slot = recent_motions[static_cast<size_t>(key >> 53)];
        if (slot.t != t || slot.order < order) {
            slot.t = t;
            slot.order = order;
            slot.move = motion(t, order);
        }
        return slot.move;
    }

    /// Return the i-th Taylor coefficient in dtheta of the spine circle before the motion.
    std::array<double, 3> circle_term(double theta, int i, double fact) const {
        const double c_ang = std::cos(theta + i * 1.5707963267948966);
        const double sn = std::sin(theta + i * 1.5707963267948966);
        const std::array<double, 3> p = (x * c_ang + y * sn) * (radius / fact);
        if (i == 0)
            return p + center;
        return p;
    }

    /// Compute bivariate Taylor series coefficients of S(theta, t) up to the given order each way.
    std::array<std::array<std::array<double, 3>, N + 1>, N + 1> series(
        double theta,
        double t,
        int order = N
    ) const {
        const Motion& move = motion_at(t, order);
        std::array<std::array<std::array<double, 3>, N + 1>, N + 1> s{};
        double fact = 1.0;
        for (int i = 0; i <= order; ++i) {
            if (i != 0)
                fact *= i;
            const std::array<double, 3> p = circle_term(theta, i, fact);
            for (int j = 0; j <= order; ++j) {
                s[i][j] = mul(move.l[j], p);
                if (i == 0)
                    s[i][j] = s[i][j] + move.g[j];
            }
        }

        return s;
    }

    /// Evaluate normal-plane velocity (er . S_t, zt . S_t) of tube axis z0 under a motion.
    std::pair<double, double> normal_velocity(
        double theta,
        const Motion& move,
        const std::array<double, 3>& z0
    ) const {
        const std::array<double, 3> e = x * std::cos(theta) + y * std::sin(theta);
        const std::array<double, 3> st = mul(move.l[1], e * radius + center) + move.g[1];
        const std::array<double, 3> er = mul(move.m, e);
        const std::array<double, 3> zt = mul(move.m, z0);
        return {dot(er, st), dot(zt, st)};
    }

    /// Evaluate normal_velocity and its Jacobian by (theta, t) under a second-order motion.
    std::pair<double, double> normal_velocity(
        double theta,
        const Motion& move,
        const std::array<double, 3>& z0,
        double jab[2][2]
    ) const {
        const std::array<double, 3> e = x * std::cos(theta) + y * std::sin(theta);
        const std::array<double, 3> p0 = e * radius + center;
        const std::array<double, 3> p1 = circle_term(theta, 1, 1.0);
        const std::array<double, 3> st = mul(move.l[1], p0) + move.g[1];
        const std::array<double, 3> er = mul(move.m, e);
        const std::array<double, 3> zt = mul(move.m, z0);
        const std::array<double, 3> er_th = mul(move.l[0], p1) * (1.0 / radius);
        const std::array<double, 3> w_tot = b.axis * b.rate + mul(move.rb[0], a.axis * a.rate);
        const std::array<double, 3> er_t = cross(w_tot, er);
        const std::array<double, 3> zt_t = cross(w_tot, zt);
        const std::array<double, 3> s11 = mul(move.l[1], p1);
        const std::array<double, 3> s02 = (mul(move.l[2], p0) + move.g[2]) * 2.0;
        jab[0][0] = dot(er_th, st) + dot(er, s11);
        jab[0][1] = dot(er_t, st) + dot(er, s02);
        jab[1][0] = dot(zt, s11);
        jab[1][1] = dot(zt_t, st) + dot(zt, s02);
        return {dot(er, st), dot(zt, st)};
    }

    /// Evaluate area element and principal curvatures from precomputed circle vectors e and de.
    Curv curvatures_at_circle(
        const std::array<double, 3>& e,
        const std::array<double, 3>& de,
        const std::array<std::array<double, 3>, 3>& ma,
        const std::array<std::array<double, 3>, 3>& mb,
        const std::array<double, 3>& wa,
        const std::array<double, 3>& wb
    ) const {
        const std::array<double, 3> q = a.origin + mul(ma, center + e * radius - a.origin);
        const std::array<double, 3> s = b.origin + mul(mb, q - b.origin);
        const std::array<double, 3> qv = cross(wa, q - a.origin);
        const std::array<double, 3> mb_qv = mul(mb, qv);
        const std::array<double, 3> ma_de = mul(ma, de);
        const std::array<double, 3> sth = mul(mb, ma_de) * radius;
        const std::array<double, 3> st = cross(wb, s - b.origin) + mb_qv;
        const std::array<double, 3> nn = cross(sth, st);
        const double area2 = dot(nn, nn);
        if (!(area2 > 1e-24))
            return {0.0, 1e300, 1e300};

        const double area = std::sqrt(area2);
        const std::array<double, 3> n0 = nn * (1.0 / area);
        const std::array<double, 3> s20 = mul(mb, mul(ma, e)) * (-radius);
        const std::array<double, 3> s11 = cross(wb, sth) + mul(mb, cross(wa, ma_de)) * radius;
        const std::array<double, 3> s02 =
            cross(wb, st) + cross(wb, mb_qv) + mul(mb, cross(wa, qv));
        const double e_ff = dot(sth, sth);
        const double f_ff = dot(sth, st);
        const double g_ff = dot(st, st);
        const double l_sf = dot(s20, n0);
        const double m_sf = dot(s11, n0);
        const double n_sf = dot(s02, n0);
        const double den = e_ff * g_ff - f_ff * f_ff;
        const double gauss_k = (l_sf * n_sf - m_sf * m_sf) / den;
        const double mean_h = (e_ff * n_sf - 2.0 * f_ff * m_sf + g_ff * l_sf) / (2.0 * den);
        const double disc = std::sqrt(std::max(0.0, mean_h * mean_h - gauss_k));
        return {area, mean_h + disc, mean_h - disc};
    }

    /// Evaluate area element and principal curvatures at theta for precomputed rotations.
    Curv curvatures(
        double theta,
        const std::array<std::array<double, 3>, 3>& ma,
        const std::array<std::array<double, 3>, 3>& mb,
        const std::array<double, 3>& wa,
        const std::array<double, 3>& wb
    ) const {
        const std::array<double, 3> e = x * std::cos(theta) + y * std::sin(theta);
        const std::array<double, 3> de = y * std::cos(theta) - x * std::sin(theta);
        return curvatures_at_circle(
            e,
            de,
            ma,
            mb,
            wa,
            wb
        );
    }

    /// Evaluate area element and principal curvatures at (theta, t).
    Curv curvatures(double theta, double t) const {
        return curvatures(
            theta,
            rotation(a.axis, a.rate * t),
            rotation(b.axis, b.rate * t),
            a.axis * a.rate,
            b.axis * b.rate
        );
    }

    /// Build jet frame of S, unit normal n, and curvatures at (theta, t) up to degree order.
    Frame frame(double theta, double t, int order = N - 1) const {
        const std::array<std::array<std::array<double, 3>, N + 1>, N + 1> s =
            series(theta, t, std::max(order + 1, 2));
        Frame f{};
        std::array<Jet, 3> st{};
        std::array<Jet, 3> sth{};
        for (int d = 0; d < 3; ++d) {
            for (int i = 0; i <= order; ++i) {
                for (int j = 0; j <= order; ++j) {
                    f.s[d].c[i][j] = s[i][j][d];
                    sth[d].c[i][j] = (i + 1) * s[i + 1][j][d];
                    st[d].c[i][j] = (j + 1) * s[i][j + 1][d];
                }
            }
        }

        const std::array<Jet, 3> nn = cross(sth, st, order);
        const Jet g = dot(nn, nn, order);
        f.area = std::sqrt(g.c[0][0]);
        if (!(f.area > 1e-12)) {
            f.k1 = 1e300;
            f.k2 = 1e300;
            return f;
        }

        const Jet inv = rsqrt(g, order);
        for (int d = 0; d < 3; ++d)
            f.n[d] = mul(nn[d], inv, order);

        const std::array<double, 3> n0{f.n[0].c[0][0], f.n[1].c[0][0], f.n[2].c[0][0]};
        const double e_ff = dot(s[1][0], s[1][0]);
        const double f_ff = dot(s[1][0], s[0][1]);
        const double g_ff = dot(s[0][1], s[0][1]);
        const double l_sf = 2.0 * dot(s[2][0], n0);
        const double m_sf = dot(s[1][1], n0);
        const double n_sf = 2.0 * dot(s[0][2], n0);
        const double den = e_ff * g_ff - f_ff * f_ff;
        const double gauss_k = (l_sf * n_sf - m_sf * m_sf) / den;
        const double mean_h = (e_ff * n_sf - 2.0 * f_ff * m_sf + g_ff * l_sf) / (2.0 * den);
        const double disc = std::sqrt(std::max(0.0, mean_h * mean_h - gauss_k));
        f.k1 = mean_h + disc;
        f.k2 = mean_h - disc;
        return f;
    }
};

/// Convert Point p into std::array<double, 3>.
std::array<double, 3> v3(const Point& p) {
    return {p[0], p[1], p[2]};
}

/// Convert Vector p into std::array<double, 3>.
std::array<double, 3> v3(const Vector& p) {
    return {p[0], p[1], p[2]};
}

/// Convert std::array<double, 3> p into Point.
Point pt(const std::array<double, 3>& p) {
    return Point(p[0], p[1], p[2]);
}

/// Convert std::array<double, 3> p into Vector.
Vector vec(const std::array<double, 3>& p) {
    return Vector(p[0], p[1], p[2]);
}

/// Extract constant (0, 0) Taylor coefficient triple from 3D jet j.
std::array<double, 3> value(const std::array<Jet, 3>& j) {
    return {j[0].c[0][0], j[1].c[0][0], j[2].c[0][0]};
}

/// Extract (a, b) Taylor coefficient triple from 3D jet j.
std::array<double, 3> part(const std::array<Jet, 3>& j, int a, int b) {
    return {j[0].c[a][b], j[1].c[a][b], j[2].c[a][b]};
}

/// Return minimum principal offset regularity factor min(1 - sigma * k1, 1 - sigma * k2).
double regular(const Carried::Frame& f, double sigma) {
    return std::min(1.0 - sigma * f.k1, 1.0 - sigma * f.k2);
}

/// Return minimum principal offset regularity factor min(1 - sigma * k1, 1 - sigma * k2).
double regular(const Carried::Curv& f, double sigma) {
    return std::min(1.0 - sigma * f.k1, 1.0 - sigma * f.k2);
}

/// Solve an n x n linear system (n <= 3) stored in augmented matrix m[3][4] with partial pivoting.
bool solve(double m[3][4], double x[3], int n = 3) {
    for (int i = 0; i < n; ++i) {
        int p = i;
        for (int q = i + 1; q < n; ++q) {
            if (std::abs(m[q][i]) > std::abs(m[p][i]))
                p = q;
        }
        std::swap(m[i], m[p]);
        if (!(std::abs(m[i][i]) > 1e-300))
            return false;
        for (int q = i + 1; q < n; ++q) {
            for (int z = n; z >= i; --z)
                m[q][z] -= m[q][i] / m[i][i] * m[i][z];
        }
    }

    for (int i = n - 1; i >= 0; --i) {
        x[i] = m[i][n];
        for (int q = i + 1; q < n; ++q)
            x[i] -= m[i][q] * x[q];
        x[i] /= m[i][i];
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// End-rim swallowtail fold notches and spline grid refinement
// ═══════════════════════════════════════════════════════════════════════════

/// Trimmed swallowtail crease and end-torus cut notch exiting through one roll end rim.
struct Notch {
    int end = 0; // Roll end index (0 for start, 1 for end).
    int side = 0; // Offset sheet side (0 for +r, 1 for -r).
    double ua = 0.0; // Torus rim angle at self-intersection point Q.
    double uw = 0.0; // Torus rim angle at far cut endpoint W.
    std::vector<std::array<double, 2>> a; // (theta, t) samples along -rho crease branch.
    std::vector<std::array<double, 2>> b; // (theta, t) samples along +rho crease branch.
    std::vector<std::array<double, 2>> k; // (theta, t) samples along Q-to-W torus cut.
    std::vector<double> lift; // Tube angle samples along torus cut from ua to uw.
    std::vector<std::array<double, 2>> outline; // Closed UV polygon excised from offset sheet.
    int crease = -1; // BRep edge index of the swallowtail crease.
    int cut = -1; // BRep edge index of the primary torus cut.
    int vq = -1; // BRep vertex index at rim self-intersection Q.
    int vs = -1; // BRep vertex index at swallowtail tip S.
    int vw = -1; // BRep vertex index at far rim cut endpoint W.
    NurbsCurve world_c; // 3D NURBS curve of the crease parameterized by rho.
    NurbsCurve world_k; // 3D NURBS curve of the torus cut parameterized past Q.
    Curve2d flat_a; // 2D UV pcurve of the -rho crease branch.
    Curve2d flat_b; // 2D UV pcurve of the +rho crease branch.
    Curve2d flat_k; // 2D UV pcurve of the torus cut.
    int slit = -1; // Iso-theta slit edge index parting the strip at vs.
    int vf = -1; // Far-end BRep vertex index of the iso-theta slit.
    bool crossed = false; // True when the torus cut crosses the iso-theta slit line.
    double tk = 0.0; // Roll parameter t where the torus cut crosses the slit line.
    double uk_cap = 0.0; // End-torus major angle at the slit crossing point.
    double wk = 0.0; // End-torus tube angle at the slit crossing point.
    int cut2 = -1; // Second BRep edge index when torus cut is split at slit crossing.
    int slit2 = -1; // Second BRep edge index when slit is split by torus cut.
    int vk = -1; // BRep vertex index where torus cut crosses slit line.
    int vr = -1; // BRep vertex index where split slit meets near rim.
    NurbsCurve world_k0; // First 3D half of split torus cut.
    NurbsCurve world_k1; // Second 3D half of split torus cut.
    Curve2d flat_k0; // First 2D pcurve half of split torus cut.
    Curve2d flat_k1; // Second 2D pcurve half of split torus cut.
    NurbsCurve line; // Full iso-theta 3D curve through swallowtail angle.
    std::array<NurbsSurface, 2> half; // Two sub-strip NURBS surfaces parted along line.
    double u_lo = -1e300; // Minimum unwrapped u coordinate of outline.
    double u_hi = 1e300; // Maximum unwrapped u coordinate of outline.
    double t_lo = -1e300; // Minimum roll t coordinate of outline.
    double t_hi = 1e300; // Maximum roll t coordinate of outline.

    /// Return true when (theta, t) lies inside the excised notch UV polygon outline.
    bool inside(double theta, double t) const {
        if (t < t_lo || t > t_hi || theta < u_lo || theta > u_hi)
            return false;
        bool in = false;
        for (size_t i = 0, j = outline.size() - 1; i < outline.size(); j = i++) {
            const bool straddles = (outline[i][1] > t) != (outline[j][1] > t);
            if (straddles) {
                const double x_cross =
                    outline[i][0] +
                    (outline[j][0] - outline[i][0]) * (t - outline[i][1]) /
                        (outline[j][1] - outline[i][1]);
                if (theta < x_cross)
                    in = !in;
            }
        }

        return in;
    }
};

/// Offset sheet S + sigma * n paired with end torus at roll parameter at for fold solving.
struct Fold {
    const Carried& c; // Carried spine circle kinematics.
    double sigma; // Signed tube offset (+r or -r).
    double at; // End roll parameter (from or to).
    double inward; // Roll direction pointing into the sweep interior (+1 or -1).

    /// Evaluate offset point S + sigma * n at (theta, t) and optional 1st/2nd partials d[5].
    std::array<double, 3> offset(
        double theta,
        double t,
        std::array<std::array<double, 3>, 5>* d = nullptr
    ) const {
        if (d == nullptr) {
            const Carried::Motion& move = c.motion_at(t, 1);
            const double cs = std::cos(theta);
            const double sn = std::sin(theta);
            const std::array<double, 3> e = c.x * cs + c.y * sn;
            const std::array<double, 3> de = c.y * cs - c.x * sn;
            const std::array<double, 3> p0 = c.center + e * c.radius;
            const std::array<double, 3> s = mul(move.l[0], p0) + move.g[0];
            const std::array<double, 3> sth = mul(move.l[0], de) * c.radius;
            const std::array<double, 3> st = mul(move.l[1], p0) + move.g[1];
            const std::array<double, 3> nn = cross(sth, st);
            const double area = norm(nn);
            if (!(area > 1e-12))
                return s;
            return s + nn * (sigma / area);
        }

        const Carried::Frame f = c.frame(theta, t, 2);
        (*d)[0] = part(f.s, 1, 0) + part(f.n, 1, 0) * sigma;
        (*d)[1] = part(f.s, 0, 1) + part(f.n, 0, 1) * sigma;
        (*d)[2] = (part(f.s, 2, 0) + part(f.n, 2, 0) * sigma) * 2.0;
        (*d)[3] = part(f.s, 1, 1) + part(f.n, 1, 1) * sigma;
        (*d)[4] = (part(f.s, 0, 2) + part(f.n, 0, 2) * sigma) * 2.0;
        return value(f.s) + value(f.n) * sigma;
    }

    /// Evaluate residual f[2] and 2x3 Jacobian j[2][3] of offset point lying on end torus at phi.
    void on_torus(const double x[3], double f[2], double j[2][3]) const {
        const Carried::Frame fr = c.frame(x[0], x[1], 1);
        const std::array<std::array<double, 3>, 4> y = c.derivatives(x[2], at);
        const std::array<double, 3> n = value(fr.n);
        const std::array<double, 3> w = y[0] - value(fr.s);
        const std::array<double, 3> st = part(fr.s, 0, 1);
        const std::array<double, 3> nt = part(fr.n, 0, 1);
        const std::array<double, 3> sth = part(fr.s, 1, 0);
        const std::array<double, 3> nth = part(fr.n, 1, 0);

        f[0] = dot(w, w) - 2.0 * sigma * dot(w, n);
        f[1] = dot(w - n * sigma, y[1]);
        j[0][0] = -2.0 * dot(w, sth) - 2.0 * sigma * dot(w, nth);
        j[1][0] = -dot(sth + nth * sigma, y[1]);
        j[0][1] = -2.0 * dot(w, st) - 2.0 * sigma * dot(w, nt);
        j[1][1] = -dot(st + nt * sigma, y[1]);
        j[0][2] = 2.0 * dot(w, y[1]) - 2.0 * sigma * dot(y[1], n);
        j[1][2] = dot(y[1], y[1]) - dot(w - n * sigma, y[3]) * c.radius;
    }

    /// Solve on_torus for two free coordinates of x[3] with coordinate held fixed.
    bool cut(double x[3], int held, double slope[2] = nullptr) const {
        int p = 0;
        if (held == 0)
            p = 1;
        int q = 2;
        if (held == 2)
            q = 1;

        double last = 1.0;
        for (int it = 0; it < 40; ++it) {
            double f[2] = {};
            double j[2][3] = {};
            on_torus(x, f, j);
            const double det = j[0][p] * j[1][q] - j[0][q] * j[1][p];
            if (!(std::abs(det) > 1e-300))
                return false;

            const double dp = -(f[0] * j[1][q] - j[0][q] * f[1]) / det;
            const double dq = -(j[0][p] * f[1] - j[1][p] * f[0]) / det;
            if (slope != nullptr) {
                slope[0] = -(j[0][held] * j[1][q] - j[0][q] * j[1][held]) / det;
                slope[1] = -(j[0][p] * j[1][held] - j[1][p] * j[0][held]) / det;
            }
            last = std::abs(dp) + std::abs(dq);
            if (last < 1e-11)
                return true;
            if (!(std::abs(dp) < 1.0 && std::abs(dq) < 1.0))
                return false;
            x[p] += dp;
            x[q] += dq;
        }

        double f[2] = {};
        double j[2][3] = {};
        on_torus(x, f, j);
        return last < 1e-8 && std::abs(f[0]) + std::abs(f[1]) < 1e-12;
    }

    /// Return signed tube angle offset from this sheet's own rim at end torus angle x[2].
    double beyond_rim(const double x[3]) const {
        const std::array<std::array<double, 3>, 4> y = c.derivatives(x[2], at);
        const std::array<double, 3> ny = cross(y[1], y[2]);
        const std::array<double, 3> n = ny * (1.0 / norm(ny));
        const std::array<double, 3> away = cross(n, y[1]) * (-inward / norm(y[1]));
        const std::array<double, 3> w = offset(x[0], x[1]) - y[0];
        double rim_angle = PI;
        if (sigma > 0.0)
            rim_angle = 0.0;
        return std::remainder(std::atan2(dot(w, away), dot(w, n)) - rim_angle, 2.0 * PI);
    }

    /// Solve self-intersection crease midpoint and angle x[3] at half-separation rho.
    bool crease(double rho, double x[3], double slope[3] = nullptr) const {
        for (int it = 0; it < 40; ++it) {
            const double e[2] = {std::cos(x[2]), std::sin(x[2])};
            const Carried::Frame fm = c.frame(x[0], x[1], 1);
            std::array<std::array<double, 3>, 5> da{};
            std::array<std::array<double, 3>, 5> db{};
            const std::array<double, 3> pos_b =
                offset(x[0] + rho * e[0], x[1] + rho * e[1], &db);
            const std::array<double, 3> pos_a =
                offset(x[0] - rho * e[0], x[1] - rho * e[1], &da);
            const std::array<double, 3> gap = pos_b - pos_a;
            const std::array<double, 3> rows[3] = {
                part(fm.s, 1, 0) * (1.0 / rho),
                part(fm.s, 0, 1) * (1.0 / rho),
                value(fm.n) * (1.0 / (rho * rho * rho)),
            };
            const std::array<double, 3> cols[4] = {
                db[0] - da[0],
                db[1] - da[1],
                (db[1] + da[1]) * (rho * e[0]) - (db[0] + da[0]) * (rho * e[1]),
                (db[0] + da[0]) * e[0] + (db[1] + da[1]) * e[1],
            };

            double m[3][4] = {};
            double step[3] = {};
            for (int i = 0; i < 3; ++i) {
                for (int k = 0; k < 3; ++k)
                    m[i][k] = dot(rows[i], cols[k]);
                m[i][3] = dot(rows[i], gap * -1.0);
            }
            if (slope != nullptr) {
                double ms[3][4] = {};
                for (int i = 0; i < 3; ++i) {
                    for (int k = 0; k < 3; ++k)
                        ms[i][k] = dot(rows[i], cols[k]);
                    ms[i][3] = dot(rows[i], cols[3] * -1.0);
                }
                if (!solve(ms, slope))
                    return false;
            }
            if (!solve(m, step))
                return false;

            const double step_sum = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
            if (step_sum < 1e-10)
                return true;
            if (!(step_sum < 1.0))
                return false;
            for (int i = 0; i < 3; ++i)
                x[i] += step[i];
        }

        const double c_ang = std::cos(x[2]);
        const double s_ang = std::sin(x[2]);
        const std::array<double, 3> diff =
            offset(x[0] + rho * c_ang, x[1] + rho * s_ang) -
            offset(x[0] - rho * c_ang, x[1] - rho * s_ang);
        return norm(diff) < 1e-13;
    }

    /// Evaluate swallowtail singularity residual out[3] at state y = (theta, t, psi).
    void swallowtail_residual(const double y[3], double out[3]) const {
        const Carried::Frame f = c.frame(y[0], y[1]);
        const double e[2] = {std::cos(y[2]), std::sin(y[2])};
        std::array<double, 3> first{0.0, 0.0, 0.0};
        std::array<double, 3> third{0.0, 0.0, 0.0};
        for (int i = 0; i <= 3; ++i) {
            for (int k = 0; i + k <= 3; ++k) {
                if ((i + k) % 2 != 0) {
                    const std::array<double, 3> term =
                        (part(f.s, i, k) + part(f.n, i, k) * sigma) *
                        (std::pow(e[0], i) * std::pow(e[1], k));
                    if (i + k == 1)
                        first = first + term;
                    else
                        third = third + term;
                }
            }
        }
        out[0] = dot(first, part(f.s, 1, 0));
        out[1] = dot(first, part(f.s, 0, 1));
        out[2] = dot(third, value(f.n));
    }

    /// Refine swallowtail point and kernel angle x[3] via finite-difference Newton steps.
    bool swallowtail(double x[3]) const {
        double last = 1.0;
        for (int it = 0; it < 30; ++it) {
            double base[3] = {};
            double m[3][4] = {};
            double step[3] = {};
            swallowtail_residual(x, base);
            for (int k = 0; k < 3; ++k) {
                double y[3] = {x[0], x[1], x[2]};
                double moved[3] = {};
                y[k] += 1e-6;
                swallowtail_residual(y, moved);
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

        double base[3] = {};
        swallowtail_residual(x, base);
        return last < 1e-9 && std::abs(base[0]) + std::abs(base[1]) + std::abs(base[2]) < 1e-11;
    }
};

/// Estimate second derivatives from 5-point finite differences of uniformly spaced firsts d.
template <class Value>
std::vector<Value> second(
    const std::vector<Value>& d,
    double h,
    const Value* before = nullptr
) {
    static constexpr double W[5][5] = {
        {-25.0, 48.0, -36.0, 16.0, -3.0},
        {-3.0, -10.0, 18.0, -6.0, 1.0},
        {1.0, -8.0, 0.0, 8.0, -1.0},
        {-1.0, 6.0, -18.0, 10.0, 3.0},
        {3.0, -16.0, 36.0, -48.0, 25.0},
    };
    const int n = static_cast<int>(d.size()) - 1;
    std::vector<Value> out(static_cast<size_t>(n + 1));
    for (int i = 0; i <= n; ++i) {
        int lo = std::clamp(i - 2, 0, n - 4);
        if (before != nullptr)
            lo = std::min(i - 2, n - 4);
        const int k = i - lo;

        const Value* v0_ptr = nullptr;
        if (lo < 0)
            v0_ptr = &before[-lo - 1];
        else
            v0_ptr = &d[static_cast<size_t>(lo)];
        out[static_cast<size_t>(i)] = (*v0_ptr) * (W[k][0] / (12.0 * h));
        for (int z = 1; z < 5; ++z) {
            const int idx = lo + z;
            const Value* vz_ptr = nullptr;
            if (idx < 0)
                vz_ptr = &before[-idx - 1];
            else
                vz_ptr = &d[static_cast<size_t>(idx)];
            out[static_cast<size_t>(i)] =
                out[static_cast<size_t>(i)] + (*vz_ptr) * (W[k][z] / (12.0 * h));
        }
    }

    return out;
}

/// Find ordered pairs of theta roots bounding folded stretches along one end rim.
std::vector<double> find_fold_rim_roots(const Carried& c, const Fold& fold) {
    constexpr int STEPS = 1440;
    std::vector<double> roots;
    const double g0 = regular(c.frame(0.0, fold.at, 0), fold.sigma);
    double before = g0;

    for (int i = 1; i <= STEPS; ++i) {
        const double now = regular(c.frame(2.0 * PI * i / STEPS, fold.at, 0), fold.sigma);
        if ((before > 0.0) != (now > 0.0)) {
            double lo = 2.0 * PI * (i - 1) / STEPS;
            double hi = 2.0 * PI * i / STEPS;
            for (int k = 0; k < 60; ++k) {
                const double mid = 0.5 * (lo + hi);
                const double g_mid = regular(c.frame(mid, fold.at, 0), fold.sigma);
                if ((g_mid > 0.0) == (before > 0.0))
                    lo = mid;
                else
                    hi = mid;
            }
            roots.push_back(0.5 * (lo + hi));
        }
        before = now;
    }

    require(roots.size() % 2 == 0 && (!roots.empty() || g0 > 0.0), FOLDED);
    if (g0 <= 0.0 && !roots.empty()) {
        roots.push_back(roots.front() + 2.0 * PI);
        roots.erase(roots.begin());
    }

    return roots;
}

/// Evaluate signed squared distance proxy of fold.offset(middle, t) relative to end torus.
double fold_torus_depth(
    const Carried& c,
    const Fold& fold,
    double middle,
    double t,
    double& phi
) {
    for (int it = 0; it < 30; ++it) {
        const std::array<std::array<double, 3>, 4> y = c.derivatives(phi, fold.at);
        const std::array<double, 3> w = y[0] - fold.offset(middle, t);
        const double step = -dot(w, y[1]) / (dot(y[1], y[1]) - dot(w, y[3]) * c.radius);
        phi += step;
        if (std::abs(step) < 1e-15)
            break;
    }

    const Carried::Frame f = c.frame(middle, t, 0);
    const std::array<double, 3> w = c.derivatives(phi, fold.at)[0] - value(f.s);
    return dot(w, w) - 2.0 * fold.sigma * dot(w, value(f.n));
}

/// Trace full (theta, t, phi) intersection loop of folded offset sheet against end torus.
std::vector<std::array<double, 3>> trace_fold_torus_loop(
    const Carried& c,
    const Fold& fold,
    double u1,
    double u2,
    double from,
    double to
) {
    const double middle = 0.5 * (u1 + u2);
    double in = 0.0;
    double outside = 0.0;
    for (double h = 1e-4 * (to - from); h < to - from && outside == 0.0; h *= 1.25) {
        double p = middle;
        const double d_val = fold_torus_depth(
            c,
            fold,
            middle,
            fold.at + fold.inward * h,
            p
        );
        if (d_val < 0.0)
            in = h;
        else
            outside = h;
    }
    require(in > 0.0 && outside > in, FOLDED);

    for (int k = 0; k < 60; ++k) {
        double p = middle;
        const double mid_h = 0.5 * (in + outside);
        const double d_val = fold_torus_depth(
            c,
            fold,
            middle,
            fold.at + fold.inward * mid_h,
            p
        );
        if (d_val < 0.0)
            in = mid_h;
        else
            outside = mid_h;
    }

    double start[3] = {middle, fold.at + fold.inward * 0.5 * (in + outside), middle};
    (void)fold_torus_depth(
        c,
        fold,
        middle,
        start[1],
        start[2]
    );
    require(fold.cut(start, 0), FOLDED);

    const double ds = (u2 - u1) / 400.0;
    std::array<std::vector<std::array<double, 3>>, 2> way;
    for (int dir = 0; dir < 2; ++dir) {
        double x[3] = {start[0], start[1], start[2]};
        double t_init = -1.0;
        if (dir == 0)
            t_init = 1.0;
        double tangent[3] = {t_init, 0.0, 0.0};

        for (int k = 0; k < 4000 && (x[1] - fold.at) * fold.inward > 0.0; ++k) {
            way[static_cast<size_t>(dir)].push_back({x[0], x[1], x[2]});
            double f[2] = {};
            double j[2][3] = {};
            fold.on_torus(x, f, j);
            const double t3[3] = {
                j[0][1] * j[1][2] - j[0][2] * j[1][1],
                j[0][2] * j[1][0] - j[0][0] * j[1][2],
                j[0][0] * j[1][1] - j[0][1] * j[1][0],
            };
            double orient_sign = 1.0;
            if (t3[0] * tangent[0] + t3[1] * tangent[1] + t3[2] * tangent[2] < 0.0)
                orient_sign = -1.0;
            const double size =
                std::sqrt(t3[0] * t3[0] + t3[1] * t3[1] + t3[2] * t3[2]) * orient_sign;
            require(std::abs(size) > 1e-300, FOLDED);
            for (int i = 0; i < 3; ++i) {
                tangent[i] = t3[i] / size;
                x[i] += ds * tangent[i];
            }
            for (int it = 0; it < 20; ++it) {
                fold.on_torus(x, f, j);
                double m[3][4] = {
                    {j[0][0], j[0][1], j[0][2], -f[0]},
                    {j[1][0], j[1][1], j[1][2], -f[1]},
                    {tangent[0], tangent[1], tangent[2], 0.0},
                };
                double step[3] = {};
                require(solve(m, step), FOLDED);
                for (int i = 0; i < 3; ++i)
                    x[i] += step[i];
                if (std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) < 1e-12)
                    break;
            }
        }

        const std::vector<std::array<double, 3>>& branch = way[static_cast<size_t>(dir)];
        require((branch.back()[1] - fold.at) * fold.inward < 4.0 * ds && branch.size() > 8, FOLDED);
    }

    std::vector<std::array<double, 3>> loop(way[1].rbegin(), way[1].rend());
    loop.insert(loop.end(), way[0].begin() + 1, way[0].end());
    if (std::abs(loop.front()[0] - u2) < std::abs(loop.front()[0] - u1))
        std::reverse(loop.begin(), loop.end());
    require(
        std::abs(loop.front()[0] - u1) < 8.0 * ds && std::abs(loop.back()[0] - u2) < 8.0 * ds,
        FOLDED
    );
    return loop;
}

/// Locate and refine rim self-intersection point Q and extract kept Q-to-W torus cut polyline.
void solve_fold_rim_self_intersection(
    const Fold& fold,
    const std::vector<std::array<double, 3>>& loop,
    double u1,
    double u2,
    double ds,
    Notch& notch,
    double q[3],
    std::vector<std::array<double, 3>>& kept
) {
    std::vector<double> beyond(loop.size());
    for (size_t i = 0; i < loop.size(); ++i)
        beyond[i] = fold.beyond_rim(loop[i].data());

    std::vector<size_t> through;
    for (size_t i = 8; i + 9 < loop.size(); ++i) {
        if ((beyond[i] > 0.0) != (beyond[i + 1] > 0.0) && std::abs(beyond[i]) < 1.0)
            through.push_back(i);
    }
    require(through.size() == 1, FOLDED);
    const size_t iq = through[0];

    q[0] = loop[iq][2];
    q[1] = loop[iq][0];
    q[2] = loop[iq][1];
    for (int it = 0; it <= 30; ++it) {
        require(it < 30, FOLDED);
        std::array<std::array<double, 3>, 5> da{};
        std::array<std::array<double, 3>, 5> db{};
        const std::array<double, 3> gap =
            fold.offset(q[1], q[2], &db) - fold.offset(q[0], fold.at, &da);
        double m[3][4] = {};
        double step[3] = {};
        for (int i = 0; i < 3; ++i) {
            m[i][0] = -da[0][i];
            m[i][1] = db[0][i];
            m[i][2] = db[1][i];
            m[i][3] = -gap[i];
        }
        const bool solve_ok = solve(m, step);
        double sn = 1.0;
        if (solve_ok)
            sn = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
        require(solve_ok && sn < 0.1, FOLDED);
        for (int i = 0; i < 3; ++i)
            q[i] += step[i];
        if (sn < 1e-13 || (it == 29 && sn < 1e-10 && norm(gap) < 1e-12))
            break;
    }

    const bool onward = (beyond[iq + 1] > 0.0) == (fold.sigma > 0.0);
    for (size_t i = 8; i + 9 < loop.size(); ++i) {
        const bool side_ok = ((beyond[i + 1] > 0.0) == (fold.sigma > 0.0)) == (onward == (i > iq));
        require(i == iq || side_ok, FOLDED);
    }

    notch.ua = q[0];
    if (onward)
        notch.uw = u2;
    else
        notch.uw = u1;
    require(
        std::abs(notch.uw - notch.ua) > 16.0 * ds &&
            (notch.ua < u1) == onward &&
            (notch.ua > u2) == !onward,
        FOLDED
    );

    if (onward) {
        kept.assign(loop.begin() + static_cast<std::ptrdiff_t>(iq), loop.end());
    } else {
        const std::ptrdiff_t rev_off = static_cast<std::ptrdiff_t>(loop.size() - 1 - iq);
        kept.assign(loop.rbegin() + rev_off, loop.rend());
    }
    for (size_t i = 0; i + 1 < kept.size(); ++i)
        require((kept[i + 1][2] > kept[i][2]) == (notch.uw > notch.ua), FOLDED);
}

/// Populate 2nd-order UV and 3D Hermite endpoint data at sample i along the Q-to-W torus cut.
void eval_torus_cut_hermite_node(
    const Fold& fold,
    const std::vector<std::array<double, 2>>& p,
    const std::vector<std::array<double, 2>>& d,
    const std::vector<std::array<double, 2>>& d2,
    double sgn,
    int i,
    Point& uv,
    Vector& uv1,
    Vector& uv2,
    Point& x,
    Vector& x1,
    Vector& x2
) {
    const size_t idx = static_cast<size_t>(i);
    std::array<std::array<double, 3>, 5> dd{};
    x = pt(fold.offset(p[idx][0], p[idx][1], &dd));
    const double a = d[idx][0] * sgn;
    const double bq = d[idx][1] * sgn;
    const double a2 = d2[idx][0];
    const double b2 = d2[idx][1];
    x1 = vec(dd[0] * a + dd[1] * bq);
    x2 = vec(
        dd[2] * (a * a) + dd[3] * (2.0 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2
    );
    uv = Point(p[idx][0], p[idx][1], 0.0);
    uv1 = Vector(a, bq, 0.0);
    uv2 = Vector(a2, b2, 0.0);
}

/// Adaptively fit quintic Hermite 3D and UV curves to the Q-to-W torus cut of notch.
void fit_notch_torus_cut(
    const Fold& fold,
    const double q[3],
    const std::vector<std::array<double, 3>>& kept,
    double fit,
    Notch& notch,
    std::vector<NurbsCurve>& made
) {
    std::vector<double> phis;
    for (int i = 0; i <= 64; ++i) {
        if (i == 64)
            phis.push_back(notch.uw);
        else
            phis.push_back(notch.ua + (notch.uw - notch.ua) * i / 64.0);
    }

    for (int round = 0; round <= 18; ++round) {
        require(round < 18 && phis.size() <= 1024, FOLDED);
        const int n = static_cast<int>(phis.size()) - 1;
        double sgn = -1.0;
        if (notch.uw > notch.ua)
            sgn = 1.0;
        const double h_end = phis[static_cast<size_t>(n)] - phis[static_cast<size_t>(n - 1)];
        std::vector<std::array<double, 2>> p(static_cast<size_t>(n + 4));
        std::vector<std::array<double, 2>> d(static_cast<size_t>(n + 4));
        std::vector<std::array<double, 2>> d2(static_cast<size_t>(n + 1));
        bool ok = true;
        size_t z = 0;

        for (int i = 0; i <= n + 3 && ok; ++i) {
            const size_t idx = static_cast<size_t>(i);
            double phi_i = notch.uw + h_end * (i - n);
            if (i <= n)
                phi_i = phis[idx];

            double x[3] = {0.0, 0.0, phi_i};
            double slope[2] = {0.0, 0.0};
            if (i == 0) {
                x[0] = q[1];
                x[1] = q[2];
            } else if (i == n) {
                p[idx] = {notch.uw, fold.at};
                continue;
            } else if (i > n) {
                int slope_idx = i - 1;
                if (i == n + 1)
                    slope_idx = n - 1;
                x[0] = p[idx - 1][0] + h_end * d[static_cast<size_t>(slope_idx)][0];
                x[1] = p[idx - 1][1] + h_end * d[static_cast<size_t>(slope_idx)][1];
            } else {
                while (z + 2 < kept.size() && (kept[z + 1][2] - x[2]) * sgn < 0.0)
                    ++z;
                const double f = (x[2] - kept[z][2]) / (kept[z + 1][2] - kept[z][2]);
                x[0] = kept[z][0] + (kept[z + 1][0] - kept[z][0]) * f;
                x[1] = kept[z][1] + (kept[z + 1][1] - kept[z][1]) * f;
            }

            ok = fold.cut(x, 2, slope) &&
                 ((x[1] - fold.at) * fold.inward > 0.0) == (i < n) &&
                 std::abs(x[1] - fold.at) > 1e-9;
            p[idx] = {x[0], x[1]};
            d[idx] = {slope[0], slope[1]};
            if (ok && i < n) {
                const double eps = 1e-6 * sgn;
                double xm[3] = {x[0] - eps * slope[0], x[1] - eps * slope[1], phi_i - eps};
                double xp[3] = {x[0] + eps * slope[0], x[1] + eps * slope[1], phi_i + eps};
                double sm[2] = {};
                double sp[2] = {};
                ok = fold.cut(xm, 2, sm) && fold.cut(xp, 2, sp);
                d2[idx] = {(sp[0] - sm[0]) / (2.0 * eps), (sp[1] - sm[1]) / (2.0 * eps)};
            }
        }
        require(ok, FOLDED);

        const size_t un = static_cast<size_t>(n);
        for (int zc = 0; zc < 2; ++zc) {
            d[un][zc] = (d[un - 3][zc] - 6.0 * d[un - 2][zc] + 15.0 * d[un - 1][zc] +
                         15.0 * d[un + 1][zc] - 6.0 * d[un + 2][zc] + d[un + 3][zc]) /
                        20.0;
            d2[un][zc] =
                (d[un - 2][zc] - 8.0 * d[un - 1][zc] + 8.0 * d[un + 1][zc] - d[un + 2][zc]) /
                (12.0 * h_end);
        }

        std::vector<nurbs_hermite::QuinticSpan> world_spans(un);
        std::vector<nurbs_hermite::QuinticSpan> flat_spans(un);
        std::vector<char> split(un, 0);
        for (int i = 0; i < n; ++i) {
            const size_t idx = static_cast<size_t>(i);
            const double hi = phis[idx + 1] - phis[idx];
            const double ds_i = std::abs(hi);
            nurbs_hermite::QuinticSpan& w = world_spans[idx];
            nurbs_hermite::QuinticSpan& f = flat_spans[idx];
            w.first = std::abs(phis[idx] - notch.ua);
            f.first = w.first;
            if (i + 1 == n)
                w.last = std::abs(notch.uw - notch.ua);
            else
                w.last = std::abs(phis[idx + 1] - notch.ua);
            f.last = w.last;

            eval_torus_cut_hermite_node(
                fold,
                p,
                d,
                d2,
                sgn,
                i,
                f.start,
                f.start_derivative,
                f.start_second,
                w.start,
                w.start_derivative,
                w.start_second
            );
            eval_torus_cut_hermite_node(
                fold,
                p,
                d,
                d2,
                sgn,
                i + 1,
                f.end,
                f.end_derivative,
                f.end_second,
                w.end,
                w.end_derivative,
                w.end_second
            );

            double x[3] = {
                0.5 * (p[idx][0] + p[idx + 1][0]) +
                    (d[idx][0] - d[idx + 1][0]) * (5.0 * hi / 32.0) +
                    (d2[idx][0] + d2[idx + 1][0]) * (hi * hi / 64.0),
                0.5 * (p[idx][1] + p[idx + 1][1]) +
                    (d[idx][1] - d[idx + 1][1]) * (5.0 * hi / 32.0) +
                    (d2[idx][1] + d2[idx + 1][1]) * (hi * hi / 64.0),
                0.5 * (phis[idx] + phis[idx + 1]),
            };
            const std::array<double, 3> guess = fold.offset(x[0], x[1]);
            double err = 1.0;
            if (fold.cut(x, 2))
                err = norm(fold.offset(x[0], x[1]) - guess);
            if (err > fit && ds_i > 1e-7)
                split[idx] = 1;
            else
                require(err <= 10.0 * fit, FOLDED);
        }

        if (std::find(split.begin(), split.end(), 1) != split.end()) {
            if (split[un - 1] || split[un - 2] || split[un - 3] || split[un - 4]) {
                split[un - 1] = 1;
                split[un - 2] = 1;
                split[un - 3] = 1;
                split[un - 4] = 1;
            }
            std::vector<double> next_phis;
            for (int i = 0; i < n; ++i) {
                const size_t idx = static_cast<size_t>(i);
                next_phis.push_back(phis[idx]);
                if (split[idx])
                    next_phis.push_back(0.5 * (phis[idx] + phis[idx + 1]));
            }
            next_phis.push_back(phis[un]);
            phis = std::move(next_phis);
            continue;
        }

        made = {nurbs_hermite::quintic(world_spans), nurbs_hermite::quintic(flat_spans)};
        notch.k.assign(p.begin(), p.begin() + n + 1);
        const int nlift = std::max(64, n);
        double rim_base = PI;
        if (fold.sigma > 0.0)
            rim_base = 0.0;
        for (int i = 0; i <= nlift; ++i) {
            const double s_val = std::abs(notch.uw - notch.ua) * i / nlift;
            const Point uv = made[1].point_at(s_val);
            const double x[3] = {uv[0], uv[1], notch.ua + sgn * s_val};
            if (i == nlift)
                notch.lift.push_back(rim_base);
            else
                notch.lift.push_back(fold.beyond_rim(x) + rim_base);
        }
        break;
    }
}

/// Populate 2nd-order UV and 3D Hermite endpoint data at sample i along one crease branch.
void eval_crease_hermite_node(
    const Fold& fold,
    const std::vector<std::array<double, 3>>& x,
    const std::vector<std::array<double, 3>>& d,
    const std::vector<std::array<double, 3>>& seconds,
    double h,
    int i,
    double sign,
    Point& uv,
    Vector& uv1,
    Vector& uv2,
    Point& w,
    Vector& w1,
    Vector& w2
) {
    const size_t idx = static_cast<size_t>(i);
    const double rho = h * i;
    const double e[2] = {std::cos(x[idx][2]), std::sin(x[idx][2])};
    const double t[2] = {-e[1], e[0]};
    const double s1 = d[idx][2];
    const double s2 = seconds[idx][2];
    double p[2] = {};
    double p1[2] = {};
    double p2[2] = {};
    for (int z = 0; z < 2; ++z) {
        p[z] = x[idx][z] + sign * rho * e[z];
        p1[z] = d[idx][z] + sign * (e[z] + rho * t[z] * s1);
        p2[z] = seconds[idx][z] + sign * (2.0 * t[z] * s1 + rho * (t[z] * s2 - e[z] * s1 * s1));
    }

    std::array<std::array<double, 3>, 5> dd{};
    w = pt(fold.offset(p[0], p[1], &dd));
    w1 = vec(dd[0] * p1[0] + dd[1] * p1[1]);
    w2 = vec(
        dd[2] * (p1[0] * p1[0]) +
        dd[3] * (2.0 * p1[0] * p1[1]) +
        dd[4] * (p1[1] * p1[1]) +
        dd[0] * p2[0] +
        dd[1] * p2[1]
    );
    uv = Point(p[0], p[1], 0.0);
    uv1 = Vector(p1[0], p1[1], 0.0);
    uv2 = Vector(p2[0], p2[1], 0.0);
}

/// Fit quintic Hermite 3D and paired UV pcurves along swallowtail-to-Q self-intersection crease.
void fit_notch_crease(
    const Fold& fold,
    const double q[3],
    double fit,
    Notch& notch,
    std::vector<NurbsCurve>& made
) {
    const double rho_q = 0.5 * std::hypot(q[1] - q[0], q[2] - fold.at);
    for (int n = 16; n <= 65536; n *= 2) {
        require(rho_q / n > 1e-3, FOLDED);
        const double h = rho_q / n;
        const size_t un = static_cast<size_t>(n);
        std::vector<std::array<double, 3>> x(un + 1);
        std::vector<std::array<double, 3>> d(un + 1);
        x[un] = {
            0.5 * (q[0] + q[1]),
            0.5 * (fold.at + q[2]),
            std::atan2(q[2] - fold.at, q[1] - q[0]),
        };

        bool ok = true;
        for (int i = n; i >= 1 && ok; --i) {
            const size_t idx = static_cast<size_t>(i);
            if (i < n) {
                for (int z = 0; z < 3; ++z)
                    x[idx][z] = x[idx + 1][z] - h * d[idx + 1][z];
            }
            ok = fold.crease(h * i, x[idx].data(), d[idx].data());
        }
        require(ok, FOLDED);

        for (int z = 0; z < 3; ++z)
            x[0][z] = (4.0 * x[1][z] - x[2][z]) / 3.0;
        require(
            fold.swallowtail(x[0].data()) && std::hypot(x[0][0] - x[1][0], x[0][1] - x[1][1]) < h,
            FOLDED
        );
        d[0] = {0.0, 0.0, 0.0};

        const std::array<double, 3> mirrored[2] = {d[1] * -1.0, d[2] * -1.0};
        const std::vector<std::array<double, 3>> seconds = second(d, h, mirrored);

        std::vector<nurbs_hermite::QuinticSpan> world_spans(un);
        std::vector<nurbs_hermite::QuinticSpan> flat_a(un);
        std::vector<nurbs_hermite::QuinticSpan> flat_b(un);
        double worst = 0.0;

        for (int i = 0; i < n; ++i) {
            const size_t idx = static_cast<size_t>(i);
            Point unused;
            Vector unused1;
            Vector unused2;
            const double first_rho = h * i;
            double last_rho = h * (i + 1);
            if (i + 1 == n)
                last_rho = rho_q;

            world_spans[idx].first = first_rho;
            flat_a[idx].first = first_rho;
            flat_b[idx].first = first_rho;
            world_spans[idx].last = last_rho;
            flat_a[idx].last = last_rho;
            flat_b[idx].last = last_rho;

            eval_crease_hermite_node(
                fold,
                x,
                d,
                seconds,
                h,
                i,
                1.0,
                flat_b[idx].start,
                flat_b[idx].start_derivative,
                flat_b[idx].start_second,
                world_spans[idx].start,
                world_spans[idx].start_derivative,
                world_spans[idx].start_second
            );
            eval_crease_hermite_node(
                fold,
                x,
                d,
                seconds,
                h,
                i + 1,
                1.0,
                flat_b[idx].end,
                flat_b[idx].end_derivative,
                flat_b[idx].end_second,
                world_spans[idx].end,
                world_spans[idx].end_derivative,
                world_spans[idx].end_second
            );
            eval_crease_hermite_node(
                fold,
                x,
                d,
                seconds,
                h,
                i,
                -1.0,
                flat_a[idx].start,
                flat_a[idx].start_derivative,
                flat_a[idx].start_second,
                unused,
                unused1,
                unused2
            );
            eval_crease_hermite_node(
                fold,
                x,
                d,
                seconds,
                h,
                i + 1,
                -1.0,
                flat_a[idx].end,
                flat_a[idx].end_derivative,
                flat_a[idx].end_second,
                unused,
                unused1,
                unused2
            );

            double mid[3] = {};
            for (int z = 0; z < 3; ++z) {
                mid[z] =
                    0.5 * (x[idx][z] + x[idx + 1][z]) +
                    (d[idx][z] - d[idx + 1][z]) * (5.0 * h / 32.0) +
                    (seconds[idx][z] + seconds[idx + 1][z]) * (h * h / 64.0);
            }
            const double rho = h * (i + 0.5);
            const std::array<double, 3> guess =
                fold.offset(mid[0] + rho * std::cos(mid[2]), mid[1] + rho * std::sin(mid[2]));
            double err = 1.0;
            if (fold.crease(rho, mid)) {
                const std::array<double, 3> refined =
                    fold.offset(mid[0] + rho * std::cos(mid[2]), mid[1] + rho * std::sin(mid[2]));
                err = norm(refined - guess);
            }
            worst = std::max(worst, err);
        }

        if (worst > 10.0 * fit && rho_q / (2 * n) > 1e-3)
            continue;

        require(worst <= 10.0 * fit, FOLDED);
        made.push_back(nurbs_hermite::quintic(world_spans));
        made.push_back(nurbs_hermite::quintic(flat_a));
        made.push_back(nurbs_hermite::quintic(flat_b));
        for (int i = 0; i <= n; ++i) {
            const size_t idx = static_cast<size_t>(i);
            notch.a.push_back({
                x[idx][0] - h * i * std::cos(x[idx][2]),
                x[idx][1] - h * i * std::sin(x[idx][2]),
            });
            notch.b.push_back({
                x[idx][0] + h * i * std::cos(x[idx][2]),
                x[idx][1] + h * i * std::sin(x[idx][2]),
            });
        }
        break;
    }
}

/// Extract all end-rim swallowtail fold notches on one offset sheet side at one roll end.
std::vector<Notch> notches(
    const Carried& c,
    double r,
    int end,
    int side,
    double from,
    double to,
    double fit
) {
    double sigma = -r;
    if (side == 0)
        sigma = r;
    double at = to;
    double inward = -1.0;
    if (end == 0) {
        at = from;
        inward = 1.0;
    }

    const Fold fold{c, sigma, at, inward};
    const std::vector<double> roots = find_fold_rim_roots(c, fold);
    std::vector<Notch> out;

    for (size_t stretch = 0; stretch + 1 < roots.size(); stretch += 2) {
        const double u1 = roots[stretch];
        const double u2 = roots[stretch + 1];
        require(u2 - u1 < 1.0, FOLDED);

        const std::vector<std::array<double, 3>> loop = trace_fold_torus_loop(
            c,
            fold,
            u1,
            u2,
            from,
            to
        );

        Notch notch;
        notch.end = end;
        notch.side = side;
        double q[3] = {};
        std::vector<std::array<double, 3>> kept;
        solve_fold_rim_self_intersection(
            fold,
            loop,
            u1,
            u2,
            (u2 - u1) / 400.0,
            notch,
            q,
            kept
        );

        std::vector<NurbsCurve> made;
        fit_notch_torus_cut(
            fold,
            q,
            kept,
            fit,
            notch,
            made
        );
        fit_notch_crease(
            fold,
            q,
            fit,
            notch,
            made
        );

        for (const NurbsCurve& curve : made)
            require(curve.is_valid(), FOLDED);

        notch.world_k = made[0];
        notch.flat_k = Curve2d(made[1]);
        notch.world_c = made[2];
        notch.flat_a = Curve2d(made[3]);
        notch.flat_b = Curve2d(made[4]);
        notch.outline.assign(notch.a.rbegin(), notch.a.rend());
        notch.outline.insert(notch.outline.end(), notch.b.begin() + 1, notch.b.end());
        notch.outline.insert(notch.outline.end(), notch.k.begin() + 1, notch.k.end());
        out.push_back(std::move(notch));
    }

    return out;
}

/// Reverse a chain of brep_make::Use edge uses in place and flip each orientation and UV span.
std::vector<brep_make::Use> turned(std::vector<brep_make::Use> uses) {
    std::reverse(uses.begin(), uses.end());
    for (brep_make::Use& use : uses) {
        if (use.orientation == F)
            use.orientation = R;
        else
            use.orientation = F;
        std::swap(use.from, use.to);
    }

    return uses;
}

/// Evaluate exact offset point S(u, v) + sr * n(u, v) from first derivatives of c.
std::array<double, 3> exact_carried_offset(
    const Carried& c,
    double u,
    double v,
    double sr
) {
    const std::array<std::array<double, 3>, 4> d = c.derivatives(u, v);
    const std::array<double, 3> nn = cross(d[1], d[2]);
    return d[0] + nn * (sr / norm(nn));
}

/// Extract (i, j) Taylor coefficient of offset S + sr * n from precomputed grid frames.
std::array<double, 3> frame_offset_jet(
    const std::vector<Carried::Frame>& frames,
    int na,
    int nv,
    bool periodic_u,
    int a,
    int bq,
    double sr,
    int i,
    int j
) {
    int row = a;
    if (periodic_u)
        row = a % na;
    const Carried::Frame& f =
        frames[static_cast<size_t>(row) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq)];
    return {
        f.s[0].c[i][j] + sr * f.n[0].c[i][j],
        f.s[1].c[i][j] + sr * f.n[1].c[i][j],
        f.s[2].c[i][j] + sr * f.n[2].c[i][j],
    };
}

/// Return order-2 Carried::Frame at (u, t), memoized across adaptive grid refinement rounds.
const Carried::Frame& cached_order2_frame(
    const Carried& c,
    double u,
    double t,
    std::map<std::array<double, 2>, Carried::Frame>& cache
) {
    const std::array<double, 2> key{u, t};
    std::map<std::array<double, 2>, Carried::Frame>::iterator it = cache.find(key);
    if (it == cache.end())
        it = cache.emplace(key, c.frame(u, t, 2)).first;
    return it->second;
}

/// Extract 3 offset Taylor terms (0, ord, 2*ord) at grid index (a, b) along one axis.
void load_grid_endpoint_jet(
    const std::vector<Carried::Frame>& frames,
    int na,
    int nv,
    bool periodic_u,
    int a,
    int b,
    int ord_u,
    int ord_t,
    double sr,
    std::array<double, 3>& p,
    std::array<double, 3>& d,
    std::array<double, 3>& s
) {
    p = frame_offset_jet(
        frames,
        na,
        nv,
        periodic_u,
        a,
        b,
        sr,
        0,
        0
    );
    d = frame_offset_jet(
        frames,
        na,
        nv,
        periodic_u,
        a,
        b,
        sr,
        ord_u,
        ord_t
    );
    s = frame_offset_jet(
        frames,
        na,
        nv,
        periodic_u,
        a,
        b,
        sr,
        2 * ord_u,
        2 * ord_t
    );
}

/// Evaluate quintic Hermite midpoint prediction between grid indices (a0, b0) and (a1, b1).
std::array<double, 3> predict_grid_step_mid(
    const std::vector<Carried::Frame>& frames,
    int na,
    int nv,
    bool periodic_u,
    int a0,
    int b0,
    int a1,
    int b1,
    int ord_u,
    int ord_t,
    double sr,
    double h
) {
    std::array<double, 3> p0{};
    std::array<double, 3> d0{};
    std::array<double, 3> s0{};
    std::array<double, 3> p1{};
    std::array<double, 3> d1{};
    std::array<double, 3> s1{};
    load_grid_endpoint_jet(
        frames,
        na,
        nv,
        periodic_u,
        a0,
        b0,
        ord_u,
        ord_t,
        sr,
        p0,
        d0,
        s0
    );
    load_grid_endpoint_jet(
        frames,
        na,
        nv,
        periodic_u,
        a1,
        b1,
        ord_u,
        ord_t,
        sr,
        p1,
        d1,
        s1
    );
    return (p0 + p1) * 0.5 + (d0 - d1) * (5.0 * h / 32.0) + (s0 + s1) * (h * h / 32.0);
}

/// Mark split_u intervals exceeding 0.5 * fit along u for offset sr.
void mark_grid_u_splits(
    const Carried& c,
    const std::vector<Carried::Frame>& frames,
    const std::vector<double>& un,
    const std::vector<double>& tn,
    bool periodic_u,
    int s_idx,
    double sr,
    double fit,
    const std::function<bool(int, double, double)>& skip,
    std::vector<char>& split_u
) {
    const int na = static_cast<int>(un.size()) - 1;
    const int nv = static_cast<int>(tn.size()) - 1;
    for (int a = 0; a < na; ++a) {
        const size_t ua = static_cast<size_t>(a);
        const double h = un[ua + 1] - un[ua];
        const double um = 0.5 * (un[ua] + un[ua + 1]);
        for (int bq = 0; bq <= nv && !split_u[ua]; ++bq) {
            const size_t ub = static_cast<size_t>(bq);
            if (skip && skip(s_idx, un[ua], tn[ub]) &&
                skip(s_idx, um, tn[ub]) && skip(s_idx, un[ua + 1], tn[ub]))
                continue;
            const std::array<double, 3> mid = predict_grid_step_mid(
                frames,
                na,
                nv,
                periodic_u,
                a,
                bq,
                a + 1,
                bq,
                1,
                0,
                sr,
                h
            );
            if (norm(mid - exact_carried_offset(
                    c,
                    um,
                    tn[ub],
                    sr
                )) > 0.5 * fit)
                split_u[ua] = 1;
        }
    }
}

/// Mark split_t intervals exceeding 0.5 * fit along t for offset sr.
void mark_grid_t_splits(
    const Carried& c,
    const std::vector<Carried::Frame>& frames,
    const std::vector<double>& un,
    const std::vector<double>& tn,
    bool periodic_u,
    int nu_eval,
    int s_idx,
    double sr,
    double fit,
    const std::function<bool(int, double, double)>& skip,
    std::vector<char>& split_t
) {
    const int na = static_cast<int>(un.size()) - 1;
    const int nv = static_cast<int>(tn.size()) - 1;
    for (int bq = 0; bq < nv; ++bq) {
        const size_t ub = static_cast<size_t>(bq);
        const double h = tn[ub + 1] - tn[ub];
        const double vm = 0.5 * (tn[ub] + tn[ub + 1]);
        for (int a = 0; a < nu_eval && !split_t[ub]; ++a) {
            const size_t ua = static_cast<size_t>(a);
            if (skip && skip(s_idx, un[ua], tn[ub]) &&
                skip(s_idx, un[ua], vm) && skip(s_idx, un[ua], tn[ub + 1]))
                continue;
            const std::array<double, 3> mid = predict_grid_step_mid(
                frames,
                na,
                nv,
                periodic_u,
                a,
                bq,
                a,
                bq + 1,
                0,
                1,
                sr,
                h
            );
            if (norm(mid - exact_carried_offset(
                    c,
                    un[ua],
                    vm,
                    sr
                )) > 0.5 * fit)
                split_t[ub] = 1;
        }
    }
}

/// Mark split_u and split_t intervals exceeding 0.5 * fit for offset srs[s_idx].
void mark_grid_splits_for_offset(
    const Carried& c,
    const std::vector<Carried::Frame>& frames,
    const std::vector<double>& un,
    const std::vector<double>& tn,
    bool periodic_u,
    int nu_eval,
    int s_idx,
    double sr,
    double fit,
    const std::function<bool(int, double, double)>& skip,
    std::vector<char>& split_u,
    std::vector<char>& split_t
) {
    mark_grid_u_splits(
        c,
        frames,
        un,
        tn,
        periodic_u,
        s_idx,
        sr,
        fit,
        skip,
        split_u
    );
    mark_grid_t_splits(
        c,
        frames,
        un,
        tn,
        periodic_u,
        nu_eval,
        s_idx,
        sr,
        fit,
        skip,
        split_t
    );
}

/// Refine parameter grids un and tn until quintic Hermite offset error stays within 0.5 * fit.
void refine_grid(
    const Carried& c,
    const std::vector<double>& srs,
    double fit,
    std::vector<double>& un,
    std::vector<double>& tn,
    bool periodic_u,
    std::vector<Carried::Frame>& frames,
    const std::function<bool(int, double, double)>& skip = {}
) {
    std::map<std::array<double, 2>, Carried::Frame> frame_cache;
    for (int round = 0; round <= 24; ++round) {
        require(
            round < 24 && un.size() <= 1024 && tn.size() <= 4096,
            "not built: brep_sweep::tumble: the envelope did not fit a spline within the tolerance"
        );
        const int na = static_cast<int>(un.size()) - 1;
        const int nv = static_cast<int>(tn.size()) - 1;
        int nu_eval = na + 1;
        if (periodic_u)
            nu_eval = na;

        frames.resize(static_cast<size_t>(nu_eval) * static_cast<size_t>(nv + 1));
        for (int bq = 0; bq <= nv; ++bq) {
            const double tb = tn[static_cast<size_t>(bq)];
            for (int a = 0; a < nu_eval; ++a) {
                const size_t idx =
                    static_cast<size_t>(a) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq);
                frames[idx] = cached_order2_frame(
                    c,
                    un[static_cast<size_t>(a)],
                    tb,
                    frame_cache
                );
            }
        }

        std::vector<char> split_u(static_cast<size_t>(na), 0);
        std::vector<char> split_t(static_cast<size_t>(nv), 0);
        for (int s_idx = 0; s_idx < static_cast<int>(srs.size()); ++s_idx) {
            mark_grid_splits_for_offset(
                c,
                frames,
                un,
                tn,
                periodic_u,
                nu_eval,
                s_idx,
                srs[static_cast<size_t>(s_idx)],
                fit,
                skip,
                split_u,
                split_t
            );
        }

        const bool any_u = std::find(split_u.begin(), split_u.end(), 1) != split_u.end();
        const bool any_t = std::find(split_t.begin(), split_t.end(), 1) != split_t.end();
        if (!any_u && !any_t)
            break;

        std::vector<double> nu;
        std::vector<double> nt;
        for (int a = 0; a <= na; ++a) {
            const size_t ua = static_cast<size_t>(a);
            nu.push_back(un[ua]);
            if (a < na && split_u[ua])
                nu.push_back(0.5 * (un[ua] + un[ua + 1]));
        }
        for (int bq = 0; bq <= nv; ++bq) {
            const size_t ub = static_cast<size_t>(bq);
            nt.push_back(tn[ub]);
            if (bq < nv && split_t[ub])
                nt.push_back(0.5 * (tn[ub] + tn[ub + 1]));
        }
        un = std::move(nu);
        tn = std::move(nt);
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Tensor-product quintic spline helpers and D-lens tumble builder
// ═══════════════════════════════════════════════════════════════════════════

/// Wind angle theta into the half-open interval [base, base + 2 * PI).
double wind_angle_from(double theta, double base) {
    return theta - std::floor((theta - base) / (2.0 * PI)) * 2.0 * PI;
}

/// Extract scaled (i, j) Hermite derivative triple of S + sr * n at frame index (row, bq).
std::array<double, 3> scaled_frame_offset_data(
    const std::vector<Carried::Frame>& frames,
    int nv,
    int row,
    int bq,
    double sr,
    int i,
    int j
) {
    const size_t idx =
        static_cast<size_t>(row) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq);
    const Carried::Frame& f = frames[idx];
    double scale_i = 1.0;
    if (i == 2)
        scale_i = 2.0;
    double scale_j = 1.0;
    if (j == 2)
        scale_j = 2.0;
    const double scale = scale_i * scale_j;
    return {
        (f.s[0].c[i][j] + sr * f.n[0].c[i][j]) * scale,
        (f.s[1].c[i][j] + sr * f.n[1].c[i][j]) * scale,
        (f.s[2].c[i][j] + sr * f.n[2].c[i][j]) * scale,
    };
}

/// Build longitudinal quintic Hermite curves along t for value, u-slope, and u-curvature.
std::vector<std::array<NurbsCurve, 3>> build_longitudinal_hermite_curves(
    const std::vector<Carried::Frame>& frames,
    const std::vector<double>& tn,
    int na,
    bool periodic_u,
    double sr,
    std::string_view err_msg
) {
    const int nv = static_cast<int>(tn.size()) - 1;
    std::vector<std::array<NurbsCurve, 3>> along(static_cast<size_t>(na + 1));
    for (int a = 0; a <= na; ++a) {
        int row = a;
        if (periodic_u)
            row = a % na;
        const size_t ua = static_cast<size_t>(a);
        for (int i = 0; i < 3; ++i) {
            std::vector<nurbs_hermite::QuinticSpan> spans(static_cast<size_t>(nv));
            for (int bq = 0; bq < nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                const Point p0 = pt(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq,
                    sr,
                    i,
                    0
                ));
                const Point p1 = pt(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq + 1,
                    sr,
                    i,
                    0
                ));
                const Vector d0 = vec(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq,
                    sr,
                    i,
                    1
                ));
                const Vector d1 = vec(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq + 1,
                    sr,
                    i,
                    1
                ));
                const Vector s0 = vec(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq,
                    sr,
                    i,
                    2
                ));
                const Vector s1 = vec(scaled_frame_offset_data(
                    frames,
                    nv,
                    row,
                    bq + 1,
                    sr,
                    i,
                    2
                ));
                spans[ub] = {tn[ub], tn[ub + 1], p0, p1, d0, d1, s0, s1};
            }
            along[ua][static_cast<size_t>(i)] = nurbs_hermite::quintic(spans);
            require(along[ua][static_cast<size_t>(i)].is_valid(), err_msg);
        }
    }

    return along;
}

/// Assemble a degree-(5, 5) Hermite NURBS surface over u-indices [first_u, first_u + count_u].
NurbsSurface build_tensor_quintic_surface(
    const std::vector<std::array<NurbsCurve, 3>>& along,
    const std::vector<double>& un,
    int first_u,
    int count_u,
    int cvs,
    std::string_view err_msg,
    std::array<NurbsCurve, 2>& rims_out
) {
    std::vector<NurbsCurve> across(static_cast<size_t>(cvs));
    for (int j = 0; j < cvs; ++j) {
        std::vector<nurbs_hermite::QuinticSpan> spans(static_cast<size_t>(count_u));
        for (int a = 0; a < count_u; ++a) {
            const size_t g0 = static_cast<size_t>(first_u + a);
            const size_t g1 = g0 + 1;
            const Point p0 = along[g0][0].get_cv(j);
            const Point p1 = along[g1][0].get_cv(j);
            const Point d0_pt = along[g0][1].get_cv(j);
            const Point d1_pt = along[g1][1].get_cv(j);
            const Point s0_pt = along[g0][2].get_cv(j);
            const Point s1_pt = along[g1][2].get_cv(j);
            spans[static_cast<size_t>(a)] = {
                un[g0],
                un[g1],
                p0,
                p1,
                Vector(d0_pt[0], d0_pt[1], d0_pt[2]),
                Vector(d1_pt[0], d1_pt[1], d1_pt[2]),
                Vector(s0_pt[0], s0_pt[1], s0_pt[2]),
                Vector(s1_pt[0], s1_pt[1], s1_pt[2]),
            };
        }
        across[static_cast<size_t>(j)] = nurbs_hermite::quintic(spans);
        require(across[static_cast<size_t>(j)].is_valid(), err_msg);
    }

    NurbsSurface surf;
    const bool created = surf.create_raw(
        3,
        false,
        6,
        6,
        across[0].cv_count(),
        cvs
    );
    require(created, err_msg);
    for (int k = 0; k < across[0].nurbsknot_count(); ++k)
        require(surf.set_nurbsknot(0, k, across[0].nurbsknot(k)), err_msg);
    for (int k = 0; k < along[0][0].nurbsknot_count(); ++k)
        require(surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k)), err_msg);
    for (int i = 0; i < across[0].cv_count(); ++i) {
        for (int j = 0; j < cvs; ++j)
            require(surf.set_cv(i, j, across[static_cast<size_t>(j)].get_cv(i)), err_msg);
    }

    rims_out = {across.front(), across.back()};
    return surf;
}

/// Pack 3 non-negative 21-bit cell coordinates into a single 64-bit spatial hash key.
std::uint64_t pack_spatial_cell_key(std::int64_t x, std::int64_t y, std::int64_t z) {
    return (static_cast<std::uint64_t>(x) << 42) |
           (static_cast<std::uint64_t>(y) << 21) |
           static_cast<std::uint64_t>(z);
}

/// Compute 1-based spatial grid index of p[axis] relative to origin lo[axis] and cell size rho.
std::int64_t spatial_cell_coord(
    const std::array<double, 3>& p,
    const std::array<double, 3>& lo,
    double rho,
    int axis
) {
    const size_t idx = static_cast<size_t>(axis);
    return static_cast<std::int64_t>(std::floor((p[idx] - lo[idx]) / rho)) + 1;
}

/// Surviving D-shaped inner offset lens trimmed against one end torus.
struct LensPatch {
    double u1 = 0.0; // Lower regular rim angle of the surviving lens.
    double u2 = 0.0; // Upper regular rim angle of the surviving lens.
    double phi_mid = 0.0; // Split angle on the end torus along the back cut.
    double u_mid = 0.0; // Offset theta coordinate at the back-cut split point.
    double t_mid = 0.0; // Offset roll t coordinate at the back-cut split point.
    double w_mid = 0.0; // End-torus tube angle at the back-cut split point.
    double t_ext = 0.0; // Farthest interior roll t reached by the lens cut.
    std::vector<std::array<double, 2>> k; // Monotone (theta, t) cut samples from u2 down to u1.
    std::vector<double> lift; // End-torus tube angles along the back cut.
    NurbsCurve world_k0; // First 3D half of the lens back cut.
    NurbsCurve world_k1; // Second 3D half of the lens back cut.
    NurbsCurve rim_curve; // Full 3D inner rim curve from u1 to u2.
    NurbsCurve slit_curve; // Iso-theta 3D slit curve at u_mid.
    Curve2d flat_k0; // First 2D UV pcurve half of the lens back cut.
    Curve2d flat_k1; // Second 2D UV pcurve half of the lens back cut.
    std::array<NurbsSurface, 2> half; // Two sub-patch NURBS surfaces parted at u_mid.
};

/// Split outer rim edge segment on one quarter and roll end in tumble_lenses.
struct LensOuterPiece {
    int edge; // BRep edge index of the outer rim segment.
    double u0; // Start angle on the outer quarter rim.
    double u1; // End angle on the outer quarter rim.
};

/// Unwound outer rim edge interval for sorting around an end-torus cap in tumble_lenses.
struct LensCapOut {
    int edge; // BRep edge index.
    double u0; // Unwound start angle in [u_base, u_base + 2 * PI].
    double u1; // Unwound end angle in [u_base, u_base + 2 * PI].
};

/// Comparator ordering LensCapOut intervals by ascending unwound start angle u0.
struct LensCapOutLess {

    /// Return true when interval x precedes interval y along u0.
    bool operator()(const LensCapOut& x, const LensCapOut& y) const {
        return x.u0 < y.u0;
    }
};

/// Return true when (theta, t) lies inside surviving D-lens l shifted by margin_t.
bool point_in_lens(
    const LensPatch& l,
    int end_idx,
    double theta,
    double t,
    double margin_t
) {
    double rem = std::remainder(theta - l.u1, 2.0 * PI);
    if (rem < 0.0)
        rem += 2.0 * PI;
    const double u = l.u1 + rem;
    if (!(u > l.u1 && u < l.u2))
        return false;

    size_t lo = 0;
    size_t hi = l.k.size() - 1;
    while (lo + 1 < hi) {
        const size_t mid = (lo + hi) / 2;
        if (l.k[mid][0] > u)
            lo = mid;
        else
            hi = mid;
    }

    const double f = (u - l.k[lo][0]) / (l.k[hi][0] - l.k[lo][0]);
    const double t_cut = l.k[lo][1] + (l.k[hi][1] - l.k[lo][1]) * f;
    if (end_idx == 0)
        return t < t_cut + margin_t;

    return t > t_cut - margin_t;
}

/// Refinement skip predicate ignoring UV samples outside a D-shaped inner lens.
struct LensOutsideSkip {
    const LensPatch* lens = nullptr; // Surviving D-lens definition.
    int end_idx = 0; // Roll end index (0 or 1).

    /// Return true when (u_m, v_m) falls outside the surviving lens domain.
    bool operator()(int, double u_m, double v_m) const {
        return !point_in_lens(
            *lens,
            end_idx,
            u_m,
            v_m,
            0.0
        );
    }
};

/// Identify which offset sheet side (0 for +r, 1 for -r) stays globally regular over the sweep.
int find_outer_regular_side(
    const Carried& c,
    double r,
    double from,
    double to
) {
    for (int side = 0; side < 2; ++side) {
        bool ok = true;
        double sigma = -r;
        if (side == 0)
            sigma = r;
        for (int i = 0; i < 96 && ok; ++i) {
            for (int j = 0; j <= 64 && ok; ++j) {
                const Carried::Frame fr =
                    c.frame(2.0 * PI * i / 96.0, from + (to - from) * j / 64.0, 0);
                ok = regular(fr, sigma) > 1e-2;
            }
        }
        if (ok)
            return side;
    }

    require(false, FOLDED);
    return -1;
}

/// Evaluate signed back-torus depth of fold.offset(middle, t) over back arc [u2, u1 + 2 * PI].
double lens_back_torus_depth(
    const Carried& c,
    const Fold& fold,
    double u1,
    double u2,
    double middle,
    double t,
    double& phi
) {
    const std::array<double, 3> target = fold.offset(middle, t);
    double best_d2 = 1e300;
    double best_phi = phi;
    for (int m = 0; m < 72; ++m) {
        const double cand = u2 + (u1 + 2.0 * PI - u2) * (m + 0.5) / 72.0;
        const std::array<double, 3> w = c.derivatives(cand, fold.at)[0] - target;
        const double d2 = dot(w, w);
        if (d2 < best_d2) {
            best_d2 = d2;
            best_phi = cand;
        }
    }

    phi = best_phi;
    for (int it = 0; it < 30; ++it) {
        const std::array<std::array<double, 3>, 4> y = c.derivatives(phi, fold.at);
        const std::array<double, 3> w = y[0] - target;
        const double denom = dot(y[1], y[1]) - dot(w, y[3]) * c.radius;
        if (!(std::abs(denom) > 1e-12))
            break;
        const double step = -dot(w, y[1]) / denom;
        phi += step;
        if (std::abs(step) < 1e-15)
            break;
    }

    const Carried::Frame f = c.frame(middle, t, 0);
    const std::array<double, 3> w = c.derivatives(phi, fold.at)[0] - value(f.s);
    return dot(w, w) - 2.0 * fold.sigma * dot(w, value(f.n));
}

/// Populate 2nd-order UV and 3D Hermite node data for one lens back-cut sample index.
void eval_lens_cut_hermite_node(
    const Fold& fold,
    const std::vector<std::array<double, 2>>& p,
    const std::vector<std::array<double, 2>>& d,
    const std::vector<std::array<double, 2>>& seconds,
    size_t slot,
    Point& uv,
    Vector& uv1,
    Vector& uv2,
    Point& x,
    Vector& x1,
    Vector& x2
) {
    std::array<std::array<double, 3>, 5> dd{};
    x = pt(fold.offset(p[slot][0], p[slot][1], &dd));
    const double a = d[slot][0];
    const double bq = d[slot][1];
    const double a2 = seconds[slot][0];
    const double b2 = seconds[slot][1];
    x1 = vec(dd[0] * a + dd[1] * bq);
    x2 = vec(
        dd[2] * (a * a) + dd[3] * (2.0 * a * bq) + dd[4] * (bq * bq) + dd[0] * a2 + dd[1] * b2
    );
    uv = Point(p[slot][0], p[slot][1], 0.0);
    uv1 = Vector(a, bq, 0.0);
    uv2 = Vector(a2, b2, 0.0);
}

/// Trace and fit quintic Hermite curves for one candidate D-lens back cut over [u2, u1 + 2 * PI].
bool try_fit_lens_back_cut(
    const Carried& c,
    const Fold& fold,
    int end_idx,
    double u1,
    double u2,
    const double start[3],
    double fit,
    LensPatch& lens
) {
    lens.u1 = u1;
    lens.u2 = u2;
    const double span_phi = u1 + 2.0 * PI - u2;

    for (int n = 64; n <= 1024; n *= 2) {
        const double h = span_phi / n;
        std::vector<std::array<double, 2>> p(static_cast<size_t>(n + 7));
        std::vector<std::array<double, 2>> d(static_cast<size_t>(n + 7));
        const int mid_i = std::clamp(static_cast<int>(std::lround((start[2] - u2) / h)), 1, n - 1);
        double x0[3] = {start[0], start[1], u2 + h * mid_i};
        double sl0[2] = {};
        bool ok = fold.cut(x0, 2, sl0);
        p[static_cast<size_t>(mid_i + 3)] = {x0[0], x0[1]};
        d[static_cast<size_t>(mid_i + 3)] = {sl0[0], sl0[1]};

        for (int dir : {1, -1}) {
            for (int i = mid_i + dir; ok; i += dir) {
                if (dir > 0 && i > n + 3)
                    break;
                if (dir < 0 && i < -3)
                    break;

                const size_t slot = static_cast<size_t>(i + 3);
                if (i == 0) {
                    p[slot] = {u2, fold.at};
                    continue;
                }
                if (i == n) {
                    p[slot] = {u1, fold.at};
                    continue;
                }

                double x[3] = {0.0, 0.0, u2 + h * i};
                double sl[2] = {};
                const size_t prev_slot = static_cast<size_t>(i - dir + 3);
                if ((dir > 0 && i == n + 1) || (dir < 0 && i == -1)) {
                    const size_t p1 = static_cast<size_t>(i - 2 * dir + 3);
                    const size_t p2 = static_cast<size_t>(i - 3 * dir + 3);
                    x[0] = p[prev_slot][0] + dir * h * (2.0 * d[p1][0] - d[p2][0]);
                    x[1] = p[prev_slot][1] + dir * h * (2.0 * d[p1][1] - d[p2][1]);
                } else {
                    x[0] = p[prev_slot][0] + dir * h * d[prev_slot][0];
                    x[1] = p[prev_slot][1] + dir * h * d[prev_slot][1];
                }

                ok = fold.cut(x, 2, sl) &&
                     ((x[1] - fold.at) * fold.inward > 0.0) == (i > 0 && i < n) &&
                     std::abs(x[1] - fold.at) > 1e-10;
                if (ok && i > 0 && i < n) {
                    ok = (fold.beyond_rim(x) < 0.0) == (fold.sigma < 0.0) &&
                         regular(c.frame(x[0], x[1], 0), fold.sigma) > 1e-6 &&
                         x[0] > u1 &&
                         x[0] < u2;
                }
                p[slot] = {x[0], x[1]};
                d[slot] = {sl[0], sl[1]};
            }
        }
        if (!ok)
            return false;

        for (int end_i : {0, n}) {
            const size_t es = static_cast<size_t>(end_i + 3);
            for (int z = 0; z < 2; ++z) {
                d[es][z] = (d[es - 3][z] - 6.0 * d[es - 2][z] + 15.0 * d[es - 1][z] +
                            15.0 * d[es + 1][z] - 6.0 * d[es + 2][z] + d[es + 3][z]) /
                           20.0;
            }
        }
        for (int i = 0; i < n && ok; ++i)
            ok = p[static_cast<size_t>(i + 4)][0] < p[static_cast<size_t>(i + 3)][0];
        if (!ok)
            return false;

        const std::vector<std::array<double, 2>> seconds = second(d, h);
        const size_t un = static_cast<size_t>(n);
        std::vector<nurbs_hermite::QuinticSpan> world_spans(un);
        std::vector<nurbs_hermite::QuinticSpan> flat_spans(un);
        double worst = 0.0;

        for (int i = 0; i < n; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const size_t s0 = ui + 3;
            const size_t s1 = ui + 4;
            nurbs_hermite::QuinticSpan& w = world_spans[ui];
            nurbs_hermite::QuinticSpan& fl = flat_spans[ui];
            w.first = h * i;
            fl.first = w.first;
            if (i + 1 == n)
                w.last = span_phi;
            else
                w.last = h * (i + 1);
            fl.last = w.last;

            eval_lens_cut_hermite_node(
                fold,
                p,
                d,
                seconds,
                s0,
                fl.start,
                fl.start_derivative,
                fl.start_second,
                w.start,
                w.start_derivative,
                w.start_second
            );
            eval_lens_cut_hermite_node(
                fold,
                p,
                d,
                seconds,
                s1,
                fl.end,
                fl.end_derivative,
                fl.end_second,
                w.end,
                w.end_derivative,
                w.end_second
            );

            double xm[3] = {
                0.5 * (p[s0][0] + p[s1][0]) +
                    (d[s0][0] - d[s1][0]) * (5.0 * h / 32.0) +
                    (seconds[s0][0] + seconds[s1][0]) * (h * h / 64.0),
                0.5 * (p[s0][1] + p[s1][1]) +
                    (d[s0][1] - d[s1][1]) * (5.0 * h / 32.0) +
                    (seconds[s0][1] + seconds[s1][1]) * (h * h / 64.0),
                u2 + h * (i + 0.5),
            };
            const std::array<double, 3> guess = fold.offset(xm[0], xm[1]);
            double err = 1.0;
            if (fold.cut(xm, 2))
                err = norm(fold.offset(xm[0], xm[1]) - guess);
            worst = std::max(worst, err);
        }
        if (worst > fit)
            continue;

        const NurbsCurve wk = nurbs_hermite::quintic(world_spans);
        const NurbsCurve fk = nurbs_hermite::quintic(flat_spans);
        require(wk.is_valid() && fk.is_valid(), FOLDED);

        int split_i = n / 2;
        for (int off = 0; off < n / 4; ++off) {
            int cand = n / 2 + off;
            if (off % 2 != 0)
                cand = n / 2 - off;
            const double pc = u2 + h * cand;
            const double uc = p[static_cast<size_t>(cand + 3)][0];
            if (std::abs(std::remainder(pc, PI / 2.0)) > 1e-2 &&
                std::abs(std::remainder(uc, PI / 2.0)) > 1e-2) {
                split_i = cand;
                break;
            }
        }

        const double s_split = h * split_i;
        const size_t split_slot = static_cast<size_t>(split_i + 3);
        lens.phi_mid = u2 + s_split;
        lens.u_mid = p[split_slot][0];
        lens.t_mid = p[split_slot][1];
        const double xm_split[3] = {lens.u_mid, lens.t_mid, lens.phi_mid};
        double rim_base = PI;
        if (fold.sigma > 0.0)
            rim_base = 0.0;
        lens.w_mid = fold.beyond_rim(xm_split) + rim_base;

        lens.world_k0 = wk;
        lens.world_k1 = wk;
        NurbsCurve fk0 = fk;
        NurbsCurve fk1 = fk;
        require(
            lens.world_k0.trim(0.0, s_split) &&
                lens.world_k1.trim(s_split, span_phi) &&
                fk0.trim(0.0, s_split) &&
                fk1.trim(s_split, span_phi),
            FOLDED
        );
        lens.flat_k0 = Curve2d(fk0);
        lens.flat_k1 = Curve2d(fk1);
        lens.k.clear();
        lens.lift.clear();
        lens.t_ext = fold.at;
        for (int i = 0; i <= n; ++i) {
            const std::array<double, 2>& pi = p[static_cast<size_t>(i + 3)];
            lens.k.push_back(pi);
            if (end_idx == 0)
                lens.t_ext = std::max(lens.t_ext, pi[1]);
            else
                lens.t_ext = std::min(lens.t_ext, pi[1]);
            const double xi[3] = {pi[0], pi[1], u2 + h * i};
            if (i == 0 || i == n)
                lens.lift.push_back(rim_base);
            else
                lens.lift.push_back(fold.beyond_rim(xi) + rim_base);
        }
        return true;
    }

    return false;
}

/// Find and fit the unique surviving D-lens on the inner offset sheet at roll end end_idx.
LensPatch solve_end_lens(
    const Carried& c,
    double sigma,
    int end_idx,
    double from,
    double to,
    double fit
) {
    double at = to;
    double inward = -1.0;
    if (end_idx == 0) {
        at = from;
        inward = 1.0;
    }
    const Fold fold{c, sigma, at, inward};
    constexpr int STEPS = 2880;
    std::vector<double> roots;
    const double g0 = regular(c.frame(0.0, at, 0), sigma);
    double before = g0;
    for (int i = 1; i <= STEPS; ++i) {
        const double now = regular(c.frame(2.0 * PI * i / STEPS, at, 0), sigma);
        if ((before > 0.0) != (now > 0.0)) {
            double lo = 2.0 * PI * (i - 1) / STEPS;
            double hi = 2.0 * PI * i / STEPS;
            for (int k = 0; k < 60; ++k) {
                const double mid = 0.5 * (lo + hi);
                if ((regular(c.frame(mid, at, 0), sigma) > 0.0) == (before > 0.0))
                    lo = mid;
                else
                    hi = mid;
            }
            roots.push_back(0.5 * (lo + hi));
        }
        before = now;
    }
    require(roots.size() >= 2 && roots.size() % 2 == 0, FOLDED);
    if (g0 > 0.0) {
        roots.push_back(roots.front() + 2.0 * PI);
        roots.erase(roots.begin());
    }

    LensPatch result;
    bool found = false;
    for (size_t s_idx = 0; s_idx + 1 < roots.size(); s_idx += 2) {
        const double u1 = roots[s_idx];
        const double u2 = roots[s_idx + 1];
        const double middle = 0.5 * (u1 + u2);
        if (!(u2 - u1 > 0.2 && u2 - u1 < 2.0 * PI - 0.2))
            continue;

        double clear_h = 0.0;
        double hit_h = 0.0;
        constexpr int NSCAN = 128;
        for (int m = 1; m <= NSCAN; ++m) {
            const double h = (to - from) * m / NSCAN;
            double p = u2 + 0.5 * (u1 + 2.0 * PI - u2);
            const double dv = lens_back_torus_depth(
                c,
                fold,
                u1,
                u2,
                middle,
                at + inward * h,
                p
            );
            if (dv > 0.0 && hit_h == 0.0) {
                clear_h = h;
            } else if (dv <= 0.0 && clear_h > 0.0) {
                hit_h = h;
                break;
            } else {
                break;
            }
        }
        if (!(clear_h > 0.0 && hit_h > clear_h))
            continue;

        for (int k = 0; k < 60; ++k) {
            double p = 0.0;
            const double mid_h = 0.5 * (clear_h + hit_h);
            const double dv = lens_back_torus_depth(
                c,
                fold,
                u1,
                u2,
                middle,
                at + inward * mid_h,
                p
            );
            if (dv > 0.0)
                clear_h = mid_h;
            else
                hit_h = mid_h;
        }

        double start[3] = {middle, at + inward * 0.5 * (clear_h + hit_h), 0.0};
        (void)lens_back_torus_depth(
            c,
            fold,
            u1,
            u2,
            middle,
            start[1],
            start[2]
        );
        start[2] = u2 + std::remainder(start[2] - u2, 2.0 * PI);
        if (start[2] < u2)
            start[2] += 2.0 * PI;
        if (!(start[2] > u2 + 1e-3 && start[2] < u1 + 2.0 * PI - 1e-3 && fold.cut(start, 0)))
            continue;
        if (!((fold.beyond_rim(start) < 0.0) == (sigma < 0.0)))
            continue;

        LensPatch candidate;
        const bool built = try_fit_lens_back_cut(
            c,
            fold,
            end_idx,
            u1,
            u2,
            start,
            fit,
            candidate
        );
        if (built) {
            require(!found, FOLDED);
            result = std::move(candidate);
            found = true;
        }
    }

    require(found, FOLDED);
    return result;
}

/// Return true when 8-segment spine chord length between samples a and k is under 3 * r.
bool lens_samples_close(
    const Carried& c,
    const std::vector<std::array<double, 3>>& s,
    int nth,
    int nt,
    double from,
    double to,
    double r,
    size_t a,
    size_t k
) {
    const size_t stride = static_cast<size_t>(nt + 1);
    const int ia = static_cast<int>(a / stride);
    const int ja = static_cast<int>(a % stride);
    const int ik = static_cast<int>(k / stride);
    const int jk = static_cast<int>(k % stride);
    const int di = std::min(std::abs(ia - ik), nth - std::abs(ia - ik));
    const int dj = std::abs(ja - jk);
    if (di * (2.0 * PI * c.radius / nth) < 2.9 * r && dj == 0)
        return true;

    const double ua = 2.0 * PI * ia / nth;
    const double uk = 2.0 * PI * ik / nth;
    const double ub = ua + std::remainder(uk - ua, 2.0 * PI);
    const double ta = from + (to - from) * ja / nt;
    const double tb = from + (to - from) * jk / nt;
    double length = 0.0;
    std::array<double, 3> last = s[a];
    for (int i = 1; i <= 8; ++i) {
        const std::array<double, 3> next_pt =
            c.at(ua + (ub - ua) * i / 8.0, ta + (tb - ta) * i / 8.0);
        length += norm(next_pt - last);
        last = next_pt;
    }

    return length < 3.0 * r;
}

/// Return true when ball of squared radius rad2 around y contains no non-local spine sample.
bool lens_ball_empty(
    const Carried& c,
    const std::vector<std::array<double, 3>>& s,
    const std::vector<std::pair<std::uint64_t, std::uint32_t>>& cells,
    const std::array<double, 3>& lo,
    double rho,
    int nth,
    int nt,
    double from,
    double to,
    double r,
    const std::array<double, 3>& y,
    double rad2,
    bool beside,
    size_t self
) {
    const std::int64_t cx = spatial_cell_coord(
        y,
        lo,
        rho,
        0
    );
    const std::int64_t cy = spatial_cell_coord(
        y,
        lo,
        rho,
        1
    );
    const std::int64_t cz = spatial_cell_coord(
        y,
        lo,
        rho,
        2
    );
    for (std::int64_t x = cx - 1; x <= cx + 1; ++x) {
        for (std::int64_t yy = cy - 1; yy <= cy + 1; ++yy) {
            for (std::int64_t z = cz - 1; z <= cz + 1; ++z) {
                if (x < 0 || yy < 0 || z < 0)
                    continue;
                const std::uint64_t want = pack_spatial_cell_key(x, yy, z);
                const std::pair<std::uint64_t, std::uint32_t> probe{want, 0};
                for (std::vector<std::pair<std::uint64_t, std::uint32_t>>::const_iterator it =
                         std::lower_bound(cells.begin(), cells.end(), probe);
                     it != cells.end() && it->first == want;
                     ++it) {
                    const std::array<double, 3> d = s[it->second] - y;
                    if (dot(d, d) < rad2) {
                        bool conflict = false;
                        if (beside)
                            conflict = it->second != self;
                        else
                            conflict = !lens_samples_close(
                                c,
                                s,
                                nth,
                                nt,
                                from,
                                to,
                                r,
                                self,
                                it->second
                            );
                        if (conflict)
                            return false;
                    }
                }
            }
        }
    }

    return true;
}

/// Certify global reach on outer sheet, surviving end lenses, and end tori, and burial elsewhere.
void verify_lenses_reach(
    const Carried& c,
    const std::array<LensPatch, 2>& lenses,
    int outer_side,
    int inner_side,
    double outer_sr,
    double sigma,
    double major,
    double r,
    double rho,
    double from,
    double to,
    double speed,
    int nth,
    int nt
) {
    const size_t stride = static_cast<size_t>(nt + 1);
    const size_t total = static_cast<size_t>(nth) * stride;
    std::vector<std::array<double, 3>> s(total);
    std::vector<std::array<double, 3>> n(total);
    std::vector<std::array<double, 3>> out(total);
    std::array<double, 3> lo{1e300, 1e300, 1e300};

    for (int i = 0; i < nth; ++i) {
        for (int j = 0; j <= nt; ++j) {
            const std::array<std::array<double, 3>, 4> d =
                c.derivatives(2.0 * PI * i / nth, from + (to - from) * j / nt);
            const size_t k = static_cast<size_t>(i) * stride + static_cast<size_t>(j);
            s[k] = d[0];
            const std::array<double, 3> nn = cross(d[1], d[2]);
            n[k] = nn * (1.0 / norm(nn));
            double end_sign = 1.0;
            if (j == 0)
                end_sign = -1.0;
            out[k] = cross(n[k], d[1]) * (end_sign / norm(d[1]));
            for (int a = 0; a < 3; ++a)
                lo[static_cast<size_t>(a)] = std::min(lo[static_cast<size_t>(a)], d[0][a]);
        }
    }

    std::vector<std::pair<std::uint64_t, std::uint32_t>> cells(total);
    for (size_t k = 0; k < total; ++k) {
        const std::uint64_t ck = pack_spatial_cell_key(
            spatial_cell_coord(
                s[k],
                lo,
                rho,
                0
            ),
            spatial_cell_coord(
                s[k],
                lo,
                rho,
                1
            ),
            spatial_cell_coord(
                s[k],
                lo,
                rho,
                2
            )
        );
        cells[k] = {ck, static_cast<std::uint32_t>(k)};
    }
    std::sort(cells.begin(), cells.end());

    const double margin_t = 2.5 * (to - from) / nt;
    for (size_t k = 0; k < total; ++k) {
        const int j = static_cast<int>(k % stride);
        int e = 1;
        if (j == 0)
            e = 0;
        const double theta = 2.0 * PI * static_cast<double>(k / stride) / nth;
        const double t = from + (to - from) * j / nt;
        const Carried::Frame f = c.frame(theta, t, 0);
        require(f.area > 1e-6 * major * speed && regular(f, outer_sr) > 1e-3, FOLDED);

        double out_dir = -1.0;
        if (outer_side == 0)
            out_dir = 1.0;
        const std::array<double, 3> n_out = n[k] * out_dir;
        const std::array<double, 3> n_in = n_out * -1.0;

        if (j != 0 && j != nt) {
            const bool out_ok = lens_ball_empty(
                c,
                s,
                cells,
                lo,
                rho,
                nth,
                nt,
                from,
                to,
                r,
                s[k] + n_out * rho,
                rho * rho * (1.0 - 1e-9),
                false,
                k
            );
            require(out_ok, THROUGH);

            if (point_in_lens(
                    lenses[0],
                    0,
                    theta,
                    t,
                    -margin_t
                ) ||
                point_in_lens(
                    lenses[1],
                    1,
                    theta,
                    t,
                    -margin_t
                )) {
                require(regular(f, sigma) > 1e-4, FOLDED);
                const bool in_ok = lens_ball_empty(
                    c,
                    s,
                    cells,
                    lo,
                    rho,
                    nth,
                    nt,
                    from,
                    to,
                    r,
                    s[k] + n_in * r,
                    r * r * (1.0 - 5e-4),
                    true,
                    k
                );
                require(in_ok, THROUGH);
            } else if (!point_in_lens(
                lenses[0],
                0,
                theta,
                t,
                margin_t
            ) &&
                       !point_in_lens(
                           lenses[1],
                           1,
                           theta,
                           t,
                           margin_t
                       )) {
                const bool buried = !lens_ball_empty(
                    c,
                    s,
                    cells,
                    lo,
                    rho,
                    nth,
                    nt,
                    from,
                    to,
                    r,
                    s[k] + n_in * r,
                    r * r * (1.0 + 5e-3),
                    true,
                    k
                );
                require(buried, FOLDED);
            }
            continue;
        }

        const LensPatch& l = lenses[static_cast<size_t>(e)];
        double u_back = l.u2 + std::remainder(theta - l.u2, 2.0 * PI);
        if (u_back < l.u2)
            u_back += 2.0 * PI;
        double low = -1.0;
        double high = 4.0;
        if (u_back > l.u2 && u_back < l.u1 + 2.0 * PI) {
            const double x =
                (u_back - l.u2) / (l.u1 + 2.0 * PI - l.u2) *
                static_cast<double>(l.lift.size() - 1);
            const size_t i = std::min(static_cast<size_t>(x), l.lift.size() - 2);
            const double lift =
                l.lift[i] + (l.lift[i + 1] - l.lift[i]) * (x - static_cast<double>(i));
            if (inner_side == 0)
                low = lift + 0.04;
            else
                high = lift - 0.04;
        }

        for (int w = 0; w <= 16; ++w) {
            const double ang = PI * w / 16.0;
            if (ang > low && ang < high) {
                const std::array<double, 3> cap_pt =
                    s[k] + (n[k] * std::cos(ang) + out[k] * std::sin(ang)) * r;
                const bool cap_ok = lens_ball_empty(
                    c,
                    s,
                    cells,
                    lo,
                    rho,
                    nth,
                    nt,
                    from,
                    to,
                    r,
                    cap_pt,
                    r * r * (1.0 - 5e-4),
                    true,
                    k
                );
                require(cap_ok, THROUGH);
            }
        }
    }
}

/// Fit the four periodic quarter NURBS patches, rails, and rims of the regular outer sheet.
void fit_lenses_outer_quarters(
    const Carried& c,
    double outer_sr,
    double major,
    double from,
    double to,
    double speed,
    double fit,
    std::vector<NurbsSurface>& outer_patch,
    std::vector<NurbsCurve>& outer_rail,
    std::vector<std::array<NurbsCurve, 2>>& outer_rim
) {
    constexpr int QUARTERS = 4;
    std::vector<double> un;
    std::vector<double> tn;
    for (int a = 0; a <= 4 * QUARTERS; ++a)
        un.push_back(2.0 * PI * a / (4 * QUARTERS));
    const int nv0 = std::max(4, static_cast<int>(std::ceil(speed * (to - from) / (0.4 * major))));
    for (int bq = 0; bq <= nv0; ++bq) {
        if (bq == nv0)
            tn.push_back(to);
        else
            tn.push_back(from + (to - from) * bq / nv0);
    }

    std::vector<Carried::Frame> frames;
    refine_grid(
        c,
        {outer_sr},
        fit,
        un,
        tn,
        true,
        frames
    );
    const int na = static_cast<int>(un.size()) - 1;
    std::vector<int> starts;
    for (int a = 0; a <= na; ++a) {
        if (std::abs(std::remainder(un[static_cast<size_t>(a)], 2.0 * PI / QUARTERS)) < 1e-12)
            starts.push_back(a);
    }

    const std::vector<std::array<NurbsCurve, 3>> along = build_longitudinal_hermite_curves(
        frames,
        tn,
        na,
        true,
        outer_sr,
        FOLDED
    );
    const int cvs = along[0][0].cv_count();
    for (int q = 0; q < QUARTERS; ++q) {
        const int st = starts[static_cast<size_t>(q)];
        const int nu = starts[static_cast<size_t>(q + 1)] - st;
        std::array<NurbsCurve, 2> rims;
        NurbsSurface surf = build_tensor_quintic_surface(
            along,
            un,
            st,
            nu,
            cvs,
            FOLDED,
            rims
        );
        outer_patch.push_back(std::move(surf));
        outer_rail.push_back(along[static_cast<size_t>(st)][0]);
        outer_rim.push_back(std::move(rims));
    }
}

/// Fit the two slit-parted NURBS sub-patches, rim curve, and slit curve of one inner D-lens.
void fit_lens_inner_halves(
    const Carried& c,
    double sigma,
    double major,
    int end_idx,
    double end_t,
    double speed,
    double fit,
    LensPatch& l
) {
    const double t_lo = std::min(end_t, l.t_ext);
    const double t_hi = std::max(end_t, l.t_ext);
    std::vector<double> un;
    std::vector<double> tn;
    for (int a = 0; a <= 4; ++a)
        un.push_back(l.u1 + (l.u_mid - l.u1) * a / 4.0);
    for (int a = 1; a <= 4; ++a)
        un.push_back(l.u_mid + (l.u2 - l.u_mid) * a / 4.0);

    const int nv0 =
        std::max(4, static_cast<int>(std::ceil(speed * (t_hi - t_lo) / (0.3 * major))));
    for (int bq = 0; bq <= nv0; ++bq) {
        if (bq == nv0)
            tn.push_back(t_hi);
        else
            tn.push_back(t_lo + (t_hi - t_lo) * bq / nv0);
    }

    std::vector<Carried::Frame> frames;
    const LensOutsideSkip skip_fn{&l, end_idx};
    refine_grid(
        c,
        {sigma},
        fit,
        un,
        tn,
        false,
        frames,
        skip_fn
    );

    const int na = static_cast<int>(un.size()) - 1;
    const std::vector<std::array<NurbsCurve, 3>> along = build_longitudinal_hermite_curves(
        frames,
        tn,
        na,
        false,
        sigma,
        FOLDED
    );
    const int cvs = along[0][0].cv_count();
    const int g_mid = static_cast<int>(std::find(un.begin(), un.end(), l.u_mid) - un.begin());
    require(g_mid > 0 && g_mid < na, FOLDED);
    l.slit_curve = along[static_cast<size_t>(g_mid)][0];

    std::array<NurbsCurve, 2> full_rims;
    (void)build_tensor_quintic_surface(
        along,
        un,
        0,
        na,
        cvs,
        FOLDED,
        full_rims
    );
    if (end_idx == 0)
        l.rim_curve = full_rims[0];
    else
        l.rim_curve = full_rims[1];

    std::array<NurbsCurve, 2> unused_rims;
    l.half[0] = build_tensor_quintic_surface(
        along,
        un,
        0,
        g_mid,
        cvs,
        FOLDED,
        unused_rims
    );
    l.half[1] = build_tensor_quintic_surface(
        along,
        un,
        g_mid,
        na - g_mid,
        cvs,
        FOLDED,
        unused_rims
    );
}

/// Evaluate end-torus UV coordinates (u - u_base, v_tube) at angle u and tube lift angle w.
Point eval_lens_cap_uv(
    const Carried& c,
    const std::vector<double>& turn_v,
    const std::array<double, 3>& ax,
    double u_base,
    double end_t,
    int end_idx,
    int csteps,
    double u,
    double w
) {
    const std::array<std::array<double, 3>, 4> d = c.derivatives(u, end_t);
    const std::array<double, 3> nn = cross(d[1], d[2]);
    const int slot =
        std::clamp(static_cast<int>(std::lround((u - u_base) / (2.0 * PI) * csteps)), 0, csteps);
    const double near_v = turn_v[static_cast<size_t>(slot)];
    const double v = std::atan2(dot(nn, ax), dot(nn, d[3]));
    double signed_w = w;
    if (end_idx == 0)
        signed_w = -w;
    return Point(u - u_base, near_v + std::remainder(v - near_v, 2.0 * PI) + signed_w, 0.0);
}

/// Emit one half-torus end-cap face bounded by outer rim, inner lens chain, and two tube arcs.
void emit_lens_cap_half_face(
    BRep& b,
    const Surface& cap_s,
    int end_idx,
    int outer_side,
    const std::vector<brep_make::Use>& out_up,
    const std::vector<brep_make::Use>& in_up,
    const brep_make::Use& arc_lo,
    const brep_make::Use& arc_hi,
    double tolerance,
    std::vector<BRepRef>& faces
) {
    std::vector<brep_make::Use> cl;
    if ((end_idx == 1) == (outer_side == 0)) {
        cl.insert(cl.end(), out_up.begin(), out_up.end());
        cl.push_back(arc_hi);
        const std::vector<brep_make::Use> rev_in = turned(in_up);
        cl.insert(cl.end(), rev_in.begin(), rev_in.end());
        cl.push_back(turned({arc_lo})[0]);
    } else {
        cl.insert(cl.end(), in_up.begin(), in_up.end());
        cl.push_back(turned({arc_hi})[0]);
        const std::vector<brep_make::Use> rev_out = turned(out_up);
        cl.insert(cl.end(), rev_out.begin(), rev_out.end());
        cl.push_back(arc_lo);
    }
    faces.push_back(brep_make::face(
        b,
        b.add_surface(cap_s),
        {cl},
        tolerance
    ));
}

/// Build the two inner lens sub-faces and two half-torus cap faces for roll end e.
void append_lens_end_faces(
    BRep& b,
    const Carried& c,
    const LensPatch& l,
    const std::vector<LensOuterPiece> (&out_rim)[4][2],
    int e,
    const double ends[2],
    int outer_side,
    int inner_side,
    double major,
    double r,
    int e_in_rim0,
    int e_in_rim1,
    int e_cut0,
    int e_cut1,
    int e_slit,
    int e_arc_front,
    int e_arc_back,
    double tolerance,
    std::vector<BRepRef>& faces
) {
    const Point p_w1(l.u1, ends[e], 0.0);
    const Point p_rf(l.u_mid, ends[e], 0.0);
    const Point p_w2(l.u2, ends[e], 0.0);
    const Point p_cm(l.u_mid, l.t_mid, 0.0);
    BRepOrientation slit_ori = R;
    if (e == 1)
        slit_ori = F;
    const brep_make::Use slit_to_rim{e_slit, slit_ori, p_cm, p_rf, true};

    std::vector<brep_make::Use> h0;
    std::vector<brep_make::Use> h1;
    if (e == 1) {
        h0 = {
            {e_cut1, R, p_w1, p_cm, false, &l.flat_k1},
            slit_to_rim,
            {e_in_rim0, R, p_rf, p_w1, true},
        };
        h1 = {
            {e_cut0, R, p_cm, p_w2, false, &l.flat_k0},
            {e_in_rim1, R, p_w2, p_rf, true},
            turned({slit_to_rim})[0],
        };
    } else {
        h0 = {
            {e_in_rim0, F, p_w1, p_rf, true},
            turned({slit_to_rim})[0],
            {e_cut1, F, p_cm, p_w1, false, &l.flat_k1},
        };
        h1 = {
            {e_in_rim1, F, p_rf, p_w2, true},
            {e_cut0, F, p_w2, p_cm, false, &l.flat_k0},
            slit_to_rim,
        };
    }

    if (inner_side != 0) {
        h0 = turned(h0);
        h1 = turned(h1);
    }
    faces.push_back(brep_make::face(
        b,
        b.add_surface(Surface(l.half[0])),
        {h0},
        tolerance
    ));
    faces.push_back(brep_make::face(
        b,
        b.add_surface(Surface(l.half[1])),
        {h1},
        tolerance
    ));

    const double u_base = l.u_mid;
    const std::array<std::array<double, 3>, 4> d0 = c.derivatives(u_base, ends[e]);
    const std::array<double, 3> ax = cross(d0[3], d0[1]) * (1.0 / major);
    const Surface cap_s = Surface::torus(
        pt(c.at_center(ends[e])),
        vec(ax),
        vec(d0[3]),
        major,
        r
    );
    constexpr int CSTEPS = 1024;
    std::vector<double> turn_v;
    for (int i = 0; i <= CSTEPS; ++i) {
        const std::array<std::array<double, 3>, 4> di =
            c.derivatives(u_base + 2.0 * PI * i / CSTEPS, ends[e]);
        const std::array<double, 3> nn = cross(di[1], di[2]);
        const double v = std::atan2(dot(nn, ax), dot(nn, di[3]));
        if (i == 0)
            turn_v.push_back(v);
        else
            turn_v.push_back(turn_v.back() + std::remainder(v - turn_v.back(), 2.0 * PI));
    }

    double w_out = PI;
    double w_in = 0.0;
    BRepOrientation arc_ori = R;
    if (outer_side == 0) {
        w_out = 0.0;
        w_in = PI;
        arc_ori = F;
    }

    std::vector<LensCapOut> all_out;
    for (int q = 0; q < 4; ++q) {
        for (const LensOuterPiece& op : out_rim[q][e]) {
            const double mid = 0.5 * (op.u0 + op.u1);
            double shift = u_base + std::remainder(mid - u_base, 2.0 * PI) - mid;
            if (mid + shift < u_base)
                shift += 2.0 * PI;
            all_out.push_back({op.edge, op.u0 + shift, op.u1 + shift});
        }
    }
    std::sort(all_out.begin(), all_out.end(), LensCapOutLess{});

    std::vector<brep_make::Use> out0;
    std::vector<brep_make::Use> out1;
    for (const LensCapOut& co : all_out) {
        const Point uv0 = eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            co.u0,
            w_out
        );
        const Point uv1 = eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            co.u1,
            w_out
        );
        if (0.5 * (co.u0 + co.u1) < l.phi_mid)
            out0.push_back({co.edge, F, uv0, uv1, false});
        else
            out1.push_back({co.edge, F, uv0, uv1, false});
    }

    const Point uv_umid_in =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u_mid,
            w_in
        );
    const Point uv_u2_in =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u2,
            w_in
        );
    const Point uv_phi_mid =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.phi_mid,
            l.w_mid
        );
    const Point uv_umid_out =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u_mid,
            w_out
        );
    const Point uv_phi_out =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.phi_mid,
            w_out
        );
    const Point uv_u1_2pi_in =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u1 + 2.0 * PI,
            w_in
        );
    const Point uv_umid_2pi_in =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u_mid + 2.0 * PI,
            w_in
        );
    const Point uv_umid_2pi_out =
        eval_lens_cap_uv(
            c,
            turn_v,
            ax,
            u_base,
            ends[e],
            e,
            CSTEPS,
            l.u_mid + 2.0 * PI,
            w_out
        );

    const std::vector<brep_make::Use> in0 = {
        {e_in_rim1, F, uv_umid_in, uv_u2_in, false},
        {e_cut0, F, uv_u2_in, uv_phi_mid, false},
    };
    const brep_make::Use af0{e_arc_front, arc_ori, uv_umid_out, uv_umid_in, true};
    const brep_make::Use ab0{e_arc_back, arc_ori, uv_phi_out, uv_phi_mid, true};

    const std::vector<brep_make::Use> in1 = {
        {e_cut1, F, uv_phi_mid, uv_u1_2pi_in, false},
        {e_in_rim0, F, uv_u1_2pi_in, uv_umid_2pi_in, false},
    };
    const brep_make::Use af1{e_arc_front, arc_ori, uv_umid_2pi_out, uv_umid_2pi_in, true};

    emit_lens_cap_half_face(
        b,
        cap_s,
        e,
        outer_side,
        out0,
        in0,
        af0,
        ab0,
        tolerance,
        faces
    );
    emit_lens_cap_half_face(
        b,
        cap_s,
        e,
        outer_side,
        out1,
        in1,
        ab0,
        af1,
        tolerance,
        faces
    );
}

/// Assemble the 12-face closed BRep for a tumble whose inner tube collapses to two end D-lenses.
BRep assemble_lenses_brep(
    const Carried& c,
    const std::array<LensPatch, 2>& lenses,
    const std::vector<NurbsSurface>& outer_patch,
    const std::vector<NurbsCurve>& outer_rail,
    const std::vector<std::array<NurbsCurve, 2>>& outer_rim,
    int outer_side,
    int inner_side,
    double outer_sr,
    double sigma,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    constexpr int QUARTERS = 4;
    const double ends[2] = {from, to};
    BRep b;
    b.name = "tumble";

    int v_out[QUARTERS][2] = {};
    int e_rail[QUARTERS] = {};
    for (int q = 0; q < QUARTERS; ++q) {
        for (int e = 0; e < 2; ++e) {
            const Point p =
                pt(exact_carried_offset(
                    c,
                    2.0 * PI * q / QUARTERS,
                    ends[e],
                    outer_sr
                ));
            v_out[q][e] = b.add_vertex(p, tolerance);
        }
    }
    for (int q = 0; q < QUARTERS; ++q) {
        const int cid = b.add_curve_3d(Curve(outer_rail[static_cast<size_t>(q)]));
        e_rail[q] = b.add_edge(
            cid,
            v_out[q][0],
            v_out[q][1],
            tolerance
        );
    }

    std::vector<LensOuterPiece> out_rim[QUARTERS][2];
    int e_in_rim0[2] = {};
    int e_in_rim1[2] = {};
    int e_cut0[2] = {};
    int e_cut1[2] = {};
    int e_slit[2] = {};
    int e_arc_front[2] = {};
    int e_arc_back[2] = {};

    for (int e = 0; e < 2; ++e) {
        const LensPatch& l = lenses[static_cast<size_t>(e)];
        const double af = wind_angle_from(l.u_mid, 0.0);
        const double ab = wind_angle_from(l.phi_mid, 0.0);
        const int v_out_front =
            b.add_vertex(pt(exact_carried_offset(
                c,
                af,
                ends[e],
                outer_sr
            )), tolerance);
        const int v_out_back =
            b.add_vertex(pt(exact_carried_offset(
                c,
                ab,
                ends[e],
                outer_sr
            )), tolerance);

        for (int q = 0; q < QUARTERS; ++q) {
            const double q0 = 2.0 * PI * q / QUARTERS;
            const double q1 = 2.0 * PI * (q + 1) / QUARTERS;
            std::vector<std::pair<double, int>> splits;
            if (af > q0 + 1e-6 && af < q1 - 1e-6)
                splits.push_back({af, v_out_front});
            if (ab > q0 + 1e-6 && ab < q1 - 1e-6)
                splits.push_back({ab, v_out_back});
            std::sort(splits.begin(), splits.end());

            const int cid =
                b.add_curve_3d(Curve(outer_rim[static_cast<size_t>(q)][static_cast<size_t>(e)]));
            double u = q0;
            int v = v_out[q][e];
            for (const std::pair<double, int>& sp : splits) {
                const int eid = b.add_edge(
                    cid,
                    v,
                    sp.second,
                    tolerance,
                    {u, sp.first}
                );
                out_rim[q][e].push_back({eid, u, sp.first});
                u = sp.first;
                v = sp.second;
            }
            std::array<double, 2> tail_range{0.0, 0.0};
            if (!splits.empty())
                tail_range = {u, q1};
            const int tail_eid = b.add_edge(
                cid,
                v,
                v_out[(q + 1) % QUARTERS][e],
                tolerance,
                tail_range
            );
            out_rim[q][e].push_back({tail_eid, u, q1});
        }

        const int v_in_w1 =
            b.add_vertex(pt(exact_carried_offset(
                c,
                l.u1,
                ends[e],
                sigma
            )), tolerance);
        const int v_in_w2 =
            b.add_vertex(pt(exact_carried_offset(
                c,
                l.u2,
                ends[e],
                sigma
            )), tolerance);
        const int v_in_front =
            b.add_vertex(pt(exact_carried_offset(
                c,
                l.u_mid,
                ends[e],
                sigma
            )), tolerance);
        const int v_cut_mid =
            b.add_vertex(pt(exact_carried_offset(
                c,
                l.u_mid,
                l.t_mid,
                sigma
            )), tolerance);

        const int rcid = b.add_curve_3d(Curve(l.rim_curve));
        e_in_rim0[e] = b.add_edge(
            rcid,
            v_in_w1,
            v_in_front,
            tolerance,
            {l.u1, l.u_mid}
        );
        e_in_rim1[e] = b.add_edge(
            rcid,
            v_in_front,
            v_in_w2,
            tolerance,
            {l.u_mid, l.u2}
        );
        e_cut0[e] = b.add_edge(
            b.add_curve_3d(Curve(l.world_k0)),
            v_in_w2,
            v_cut_mid,
            tolerance
        );
        e_cut1[e] = b.add_edge(
            b.add_curve_3d(Curve(l.world_k1)),
            v_cut_mid,
            v_in_w1,
            tolerance
        );

        const int scid = b.add_curve_3d(Curve(l.slit_curve));
        if (e == 1) {
            e_slit[e] = b.add_edge(
                scid,
                v_cut_mid,
                v_in_front,
                tolerance,
                {l.t_mid, ends[1]}
            );
        } else {
            e_slit[e] = b.add_edge(
                scid,
                v_in_front,
                v_cut_mid,
                tolerance,
                {ends[0], l.t_mid}
            );
        }

        double away_sign = 1.0;
        if (e == 0)
            away_sign = -1.0;

        {
            const std::array<std::array<double, 3>, 4> d = c.derivatives(l.u_mid, ends[e]);
            const std::array<double, 3> nn = cross(d[1], d[2]);
            const std::array<double, 3> n = nn * (1.0 / norm(nn));
            const std::array<double, 3> away = cross(n, d[1]) * (away_sign / norm(d[1]));
            const Curve arc_crv = Curve::circle(
                pt(d[0]),
                vec(n),
                vec(away),
                r,
                0.0,
                PI
            );
            if (outer_side == 0) {
                e_arc_front[e] = b.add_edge(
                    b.add_curve_3d(arc_crv),
                    v_out_front,
                    v_in_front,
                    tolerance
                );
            } else {
                e_arc_front[e] = b.add_edge(
                    b.add_curve_3d(arc_crv),
                    v_in_front,
                    v_out_front,
                    tolerance
                );
            }
        }
        {
            const std::array<std::array<double, 3>, 4> d = c.derivatives(l.phi_mid, ends[e]);
            const std::array<double, 3> nn = cross(d[1], d[2]);
            const std::array<double, 3> n = nn * (1.0 / norm(nn));
            const std::array<double, 3> away = cross(n, d[1]) * (away_sign / norm(d[1]));
            if (outer_side == 0) {
                const Curve arc_crv = Curve::circle(
                    pt(d[0]),
                    vec(n),
                    vec(away),
                    r,
                    0.0,
                    l.w_mid
                );
                e_arc_back[e] = b.add_edge(
                    b.add_curve_3d(arc_crv),
                    v_out_back,
                    v_cut_mid,
                    tolerance
                );
            } else {
                const Curve arc_crv = Curve::circle(
                    pt(d[0]),
                    vec(n),
                    vec(away),
                    r,
                    l.w_mid,
                    PI
                );
                e_arc_back[e] = b.add_edge(
                    b.add_curve_3d(arc_crv),
                    v_cut_mid,
                    v_out_back,
                    tolerance
                );
            }
        }
    }

    std::vector<BRepRef> faces;
    for (int q = 0; q < QUARTERS; ++q) {
        const int p = (q + 1) % QUARTERS;
        const double q0 = 2.0 * PI * q / QUARTERS;
        const double q1 = 2.0 * PI * (q + 1) / QUARTERS;
        std::vector<brep_make::Use> loop;
        for (const LensOuterPiece& op : out_rim[q][0])
            loop.push_back({op.edge, F, Point(op.u0, from, 0.0), Point(op.u1, from, 0.0), true});
        loop.push_back({e_rail[p], F, Point(q1, from, 0.0), Point(q1, to, 0.0), true});
        std::vector<brep_make::Use> top;
        for (const LensOuterPiece& op : out_rim[q][1])
            top.push_back({op.edge, F, Point(op.u0, to, 0.0), Point(op.u1, to, 0.0), true});
        top = turned(top);
        loop.insert(loop.end(), top.begin(), top.end());
        loop.push_back({e_rail[q], R, Point(q0, to, 0.0), Point(q0, from, 0.0), true});
        if (outer_side != 0)
            loop = turned(loop);
        faces.push_back(brep_make::face(
            b,
            b.add_surface(Surface(outer_patch[static_cast<size_t>(q)])),
            {loop},
            tolerance
        ));
    }

    for (int e = 0; e < 2; ++e) {
        append_lens_end_faces(
            b,
            c,
            lenses[static_cast<size_t>(e)],
            out_rim,
            e,
            ends,
            outer_side,
            inner_side,
            major,
            r,
            e_in_rim0[e],
            e_in_rim1[e],
            e_cut0[e],
            e_cut1[e],
            e_slit[e],
            e_arc_front[e],
            e_arc_back[e],
            tolerance,
            faces
        );
    }

    brep_make::solid(b, faces, "The tumbled torus");
    return b;
}

/// Build tumbled torus solid when one offset stays regular and the other leaves two end D-lenses.
BRep tumble_lenses(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double speed,
    double tolerance
) {
    const double rho = 1.1 * r;
    const double delta = 0.2 * r;
    const double fit = 0.01 * tolerance;
    const double ends[2] = {from, to};
    const int nth = std::max(16, static_cast<int>(std::ceil(2.0 * PI * major / delta)));
    const int nt = std::max(4, static_cast<int>(std::ceil(speed * (to - from) / delta)));
    require(
        static_cast<double>(nth) * nt < 6e6,
        "not built: brep_sweep::tumble cannot verify so thin a tube over so long a path"
    );

    const int outer_side = find_outer_regular_side(
        c,
        r,
        from,
        to
    );
    const int inner_side = 1 - outer_side;
    double outer_sr = -r;
    if (outer_side == 0)
        outer_sr = r;
    double sigma = -r;
    if (inner_side == 0)
        sigma = r;

    std::array<LensPatch, 2> lenses;
    for (int e = 0; e < 2; ++e) {
        lenses[static_cast<size_t>(e)] = solve_end_lens(
            c,
            sigma,
            e,
            from,
            to,
            fit
        );
    }

    verify_lenses_reach(
        c,
        lenses,
        outer_side,
        inner_side,
        outer_sr,
        sigma,
        major,
        r,
        rho,
        from,
        to,
        speed,
        nth,
        nt
    );

    std::vector<NurbsSurface> outer_patch;
    std::vector<NurbsCurve> outer_rail;
    std::vector<std::array<NurbsCurve, 2>> outer_rim;
    fit_lenses_outer_quarters(
        c,
        outer_sr,
        major,
        from,
        to,
        speed,
        fit,
        outer_patch,
        outer_rail,
        outer_rim
    );

    for (int e = 0; e < 2; ++e) {
        fit_lens_inner_halves(
            c,
            sigma,
            major,
            e,
            ends[e],
            speed,
            fit,
            lenses[static_cast<size_t>(e)]
        );
    }

    return assemble_lenses_brep(
        c,
        lenses,
        outer_patch,
        outer_rail,
        outer_rim,
        outer_side,
        inner_side,
        outer_sr,
        sigma,
        major,
        r,
        from,
        to,
        tolerance
    );
}

/// Choose strip count in {4, 3, 2} and base angle so each notch outline stays inside one strip.
bool pick_strips(const std::vector<Notch>& cuts, int& strips_out, double& first_out) {
    if (cuts.empty()) {
        strips_out = 4;
        first_out = 0.0;
        return true;
    }

    for (int cand : {4, 3, 2}) {
        double best_first = 0.0;
        double clear = -1.0;
        for (int k = 0; k < 64; ++k) {
            const double f0 = 2.0 * PI * k / 64.0;
            const double w = 2.0 * PI / cand;
            bool used[2][2][4]{};
            double least = 1e300;
            for (const Notch& notch : cuts) {
                const double turns = notch.ua - wind_angle_from(notch.ua, f0);
                const double us = notch.a[0][0] - turns;
                double lo = 1e300;
                double hi = -1e300;
                for (const std::array<double, 2>& p : notch.outline) {
                    lo = std::min(lo, p[0] - turns);
                    hi = std::max(hi, p[0] - turns);
                }
                const int q = static_cast<int>(std::floor((us - f0) / w));
                if (q < 0 || q >= cand || used[notch.end][notch.side][q]) {
                    least = -1.0;
                    break;
                }
                used[notch.end][notch.side][q] = true;
                const double q0 = f0 + w * q;
                const double q1 = q0 + w;
                least = std::min({least, lo - q0, q1 - hi});
                if (least <= 1e-3)
                    break;
            }
            if (least > clear) {
                clear = least;
                best_first = f0;
            }
        }
        if (clear > 1e-3) {
            strips_out = cand;
            first_out = best_first;
            return true;
        }
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Single-span and spliced multi-span tumble builders
// ═══════════════════════════════════════════════════════════════════════════

/// Fitted NURBS patches, longitudinal rails, and end rims for one offset sheet side.
struct SpanSheet {
    std::vector<NurbsSurface> patch; // Strip NURBS surfaces around the tube.
    std::vector<NurbsCurve> rail; // Longitudinal 3D rail curves along roll t.
    std::vector<std::array<NurbsCurve, 2>> rim; // Start and end 3D rim curves per strip.
};

/// Rim edge segment or excised notch gap placeholder along one strip end rim.
struct SpanRimLink {
    int edge; // BRep edge index, or -1 when this span is replaced by notch->cut.
    double u0; // Start angle along the strip rim.
    double u1; // End angle along the strip rim.
    const Notch* notch; // Associated notch pointer when edge < 0, else nullptr.
};

/// Return true when (theta, t) falls inside any excised notch outline on sheet side.
bool span_point_removed(
    const std::vector<Notch>& cuts,
    double first,
    int side,
    double theta,
    double t
) {
    bool any_t = false;
    for (const Notch& notch : cuts) {
        if (notch.side == side && t >= notch.t_lo && t <= notch.t_hi) {
            any_t = true;
            break;
        }
    }
    if (!any_t)
        return false;

    const double u = wind_angle_from(theta, first);
    for (const Notch& notch : cuts) {
        if (notch.side == side && notch.inside(u, t))
            return true;
    }

    return false;
}

/// Return true when any point in the 3x3 1e-3 UV stencil around (theta, t) is removed.
bool span_point_taken(
    const std::vector<Notch>& cuts,
    double first,
    int side,
    double theta,
    double t
) {
    for (const double du : {0.0, 1e-3, -1e-3}) {
        for (const double dv : {0.0, 1e-3, -1e-3}) {
            if (span_point_removed(
                    cuts,
                    first,
                    side,
                    theta + du,
                    t + dv
                ))
                return true;
        }
    }

    return false;
}

/// Refinement skip predicate ignoring UV samples inside excised notch outlines.
struct SpanRemovedSkip {
    const std::vector<Notch>* cuts = nullptr; // Active notch list.
    double first = 0.0; // Strip base angle.
    int side = 0; // Offset sheet side (0 or 1).

    /// Return true when (u_m, v_m) lies inside an excised notch outline on side.
    bool operator()(int, double u_m, double v_m) const {
        return span_point_removed(
            *cuts,
            first,
            side,
            u_m,
            v_m
        );
    }
};

/// Evaluate Curve2d u-offset relative to swallowtail angle us at normalized fraction f.
double pcurve_u_offset_at(const Curve2d& curve, double f, double us) {
    const std::pair<double, double> dom = curve.domain();
    return curve.point_at(dom.first + (dom.second - dom.first) * f)[0] - us;
}

/// Unwind notch UV coordinates into [first, first + 2 * PI), split crossed cuts, and bound reach.
void prepare_span_notches(
    const Carried& c,
    double r,
    const double ends[2],
    double first,
    std::vector<Notch>& cuts,
    std::vector<std::array<double, 3>>& feet,
    std::vector<double>& reach
) {
    for (Notch& notch : cuts) {
        const double turns = notch.ua - wind_angle_from(notch.ua, first);
        notch.ua -= turns;
        notch.uw -= turns;
        const std::array<std::vector<std::array<double, 2>>*, 4> lists = {
            &notch.a,
            &notch.b,
            &notch.k,
            &notch.outline,
        };
        for (std::vector<std::array<double, 2>>* list : lists) {
            for (std::array<double, 2>& p : *list)
                p[0] -= turns;
        }
        notch.flat_a = notch.flat_a.shifted(-turns, 0.0);
        notch.flat_b = notch.flat_b.shifted(-turns, 0.0);
        notch.flat_k = notch.flat_k.shifted(-turns, 0.0);

        const double us = notch.a[0][0];
        const bool rising = notch.ua < notch.uw;
        double rise_sign = -1.0;
        if (rising)
            rise_sign = 1.0;

        for (int i = 0; i <= 64; ++i) {
            const double da = pcurve_u_offset_at(notch.flat_a, i / 64.0, us);
            const double db = pcurve_u_offset_at(notch.flat_b, i / 64.0, us);
            require(-rise_sign * da > -1e-9 && rise_sign * db > -1e-9, FOLDED);
        }

        if (rising)
            notch.crossed = notch.uw < us;
        else
            notch.crossed = notch.uw > us;

        if (!notch.crossed) {
            for (int i = 0; i <= 64; ++i) {
                const double du = pcurve_u_offset_at(notch.flat_k, i / 64.0, us);
                require(rise_sign * du > -1e-9, FOLDED);
            }
        } else {
            if (rising)
                require(notch.ua < notch.uw && notch.uw < us, FOLDED);
            else
                require(us < notch.uw && notch.uw < notch.ua, FOLDED);

            const std::pair<double, double> kdom = notch.flat_k.domain();
            const double k0 = kdom.first;
            const double k1 = kdom.second;
            double lo = k0;
            double hi = k1;
            const bool k0_pos = notch.flat_k.point_at(k0)[0] > us;
            require(k0_pos != (notch.flat_k.point_at(k1)[0] > us), FOLDED);
            for (int it = 0; it < 64; ++it) {
                const double mid = 0.5 * (lo + hi);
                if ((notch.flat_k.point_at(mid)[0] > us) == k0_pos)
                    lo = mid;
                else
                    hi = mid;
            }

            const double sk = 0.5 * (lo + hi);
            for (int i = 0; i <= 64; ++i) {
                const double du0 = notch.flat_k.point_at(k0 + (sk - k0) * i / 64.0)[0] - us;
                const double du1 = notch.flat_k.point_at(sk + (k1 - sk) * i / 64.0)[0] - us;
                require(rise_sign * du0 > -1e-9 && -rise_sign * du1 > -1e-9, FOLDED);
            }

            notch.tk = notch.flat_k.point_at(sk)[1];
            notch.uk_cap = notch.ua + rise_sign * sk;
            double sigma = -r;
            double rim_base = PI;
            if (notch.side == 0) {
                sigma = r;
                rim_base = 0.0;
            }
            double inward = -1.0;
            if (notch.end == 0)
                inward = 1.0;
            const Fold fold{c, sigma, ends[notch.end], inward};
            const double xk[3] = {us, notch.tk, notch.uk_cap};
            notch.wk = fold.beyond_rim(xk) + rim_base;
            notch.world_k0 = notch.world_k;
            notch.world_k1 = notch.world_k;
            NurbsCurve fk0 = notch.flat_k.nurbs();
            NurbsCurve fk1 = fk0;
            require(
                notch.world_k0.trim(k0, sk) &&
                    notch.world_k1.trim(sk, k1) &&
                    fk0.trim(k0, sk) &&
                    fk1.trim(sk, k1),
                FOLDED
            );
            notch.flat_k0 = Curve2d(fk0);
            notch.flat_k1 = Curve2d(fk1);
        }

        std::array<double, 3> mean{0.0, 0.0, 0.0};
        notch.u_lo = 1e300;
        notch.u_hi = -1e300;
        notch.t_lo = 1e300;
        notch.t_hi = -1e300;
        const double inv_count = 1.0 / static_cast<double>(notch.outline.size());
        for (const std::array<double, 2>& p : notch.outline) {
            mean = mean + c.at(p[0], p[1]) * inv_count;
            notch.u_lo = std::min(notch.u_lo, p[0]);
            notch.u_hi = std::max(notch.u_hi, p[0]);
            notch.t_lo = std::min(notch.t_lo, p[1]);
            notch.t_hi = std::max(notch.t_hi, p[1]);
        }
        double far = 0.0;
        for (const std::array<double, 2>& p : notch.outline)
            far = std::max(far, norm(c.at(p[0], p[1]) - mean));
        feet.push_back(mean);
        reach.push_back(far + 3.5 * r);
    }
}

/// Verify 9x9 local sub-cell regularity when a coarse curvature sample dips below 0.1.
void verify_curvature_subcell(
    const Carried& c,
    const std::vector<Notch>& cuts,
    double first,
    int side,
    double sr,
    double theta,
    double t,
    double from,
    double to,
    int kth,
    int kt
) {
    for (int a = -4; a <= 4; ++a) {
        for (int bq = -4; bq <= 4; ++bq) {
            const double u = theta + 2.0 * PI / kth * a / 9.0;
            const double v = std::clamp(t + (to - from) / kt * bq / 9.0, from, to);
            const bool ok =
                regular(c.curvatures(u, v), sr) > 1e-3 ||
                span_point_taken(
                    cuts,
                    first,
                    side,
                    u,
                    v
                );
            require(ok, FOLDED);
        }
    }
}

/// Verify both offset sides at one spine sample f, refining locally when regular(f, sr) <= 0.1.
void verify_sample_sides_regularity(
    const Carried& c,
    const std::vector<Notch>& cuts,
    const Carried::Curv& f,
    double first,
    double r,
    double theta,
    double t,
    double from,
    double to,
    int kth,
    int kt
) {
    for (int side = 0; side < 2; ++side) {
        double sr = -r;
        if (side == 0)
            sr = r;
        if (regular(f, sr) > 0.1)
            continue;
        if (span_point_taken(
                cuts,
                first,
                side,
                theta,
                t
            ))
            continue;
        verify_curvature_subcell(
            c,
            cuts,
            first,
            side,
            sr,
            theta,
            t,
            from,
            to,
            kth,
            kt
        );
    }
}

/// Verify spine area regularity and principal-curvature offset regularity outside excised notches.
void verify_span_curvature_regularity(
    const Carried& c,
    const std::vector<Notch>& cuts,
    double first,
    double major,
    double r,
    double from,
    double to,
    double speed,
    int nth,
    int nt
) {
    const int kth = std::max(16, nth / 2);
    const int kt = std::max(4, nt / 2);
    const std::array<double, 3> wa = c.a.axis * c.a.rate;
    const std::array<double, 3> wb = c.b.axis * c.b.rate;
    std::vector<std::array<double, 3>> e_vec(static_cast<size_t>(kth));
    std::vector<std::array<double, 3>> de_vec(static_cast<size_t>(kth));
    for (int i = 0; i < kth; ++i) {
        const size_t ui = static_cast<size_t>(i);
        const double ang = 2.0 * PI * i / kth;
        e_vec[ui] = c.x * std::cos(ang) + c.y * std::sin(ang);
        de_vec[ui] = c.y * std::cos(ang) - c.x * std::sin(ang);
    }
    for (int j = 0; j <= kt; ++j) {
        const double t = from + (to - from) * j / kt;
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
        for (int i = 0; i < kth; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const Carried::Curv f =
                c.curvatures_at_circle(
                    e_vec[ui],
                    de_vec[ui],
                    ma,
                    mb,
                    wa,
                    wb
                );
            require(
                f.area > 1e-6 * major * speed,
                "not built: brep_sweep::tumble: a point of the torus's center circle moves along "
                "the circle, so the swept envelope has a singular point"
            );
            verify_sample_sides_regularity(
                c,
                cuts,
                f,
                first,
                r,
                2.0 * PI * i / kth,
                t,
                from,
                to,
                kth,
                kt
            );
        }
    }
}

/// Return true when spine chord distance between grid indices (ia, ja) and (ik, jk) is < 3 * r.
bool span_samples_close_ij(
    const Carried& c,
    const std::array<double, 3>& sa,
    double major,
    double r,
    double from,
    double to,
    double speed,
    int nth,
    int nt,
    int ia,
    int ja,
    int ik,
    int jk
) {
    const int di = std::min(std::abs(ia - ik), nth - std::abs(ia - ik));
    const int dj = std::abs(ja - jk);
    if (di * (2.0 * PI * major / nth) + dj * (speed * (to - from) / nt) < 2.9 * r)
        return true;

    const double ua = 2.0 * PI * ia / nth;
    const double ub = ua + std::remainder(2.0 * PI * ik / nth - ua, 2.0 * PI);
    const double ta = from + (to - from) * ja / nt;
    const double tb = from + (to - from) * jk / nt;
    double length = 0.0;
    std::array<double, 3> last = sa;
    for (int i = 1; i <= 8; ++i) {
        const std::array<double, 3> next_p =
            c.at(ua + (ub - ua) * i / 8.0, ta + (tb - ta) * i / 8.0);
        length += norm(next_p - last);
        last = next_p;
    }

    return length < 3.0 * r;
}

/// Precomputed affine circle basis for spine S, S_theta, and S_t at one roll sample j.
struct SpanRowKin {
    std::array<double, 3> p0{}; // Center position term at roll sample j.
    std::array<double, 3> px{}; // Cosine position vector term.
    std::array<double, 3> py{}; // Sine position vector term.
    std::array<double, 3> v0{}; // Center velocity term.
    std::array<double, 3> vx{}; // Cosine velocity vector term.
    std::array<double, 3> vy{}; // Sine velocity vector term.

    /// Evaluate spine position sv at circle trig pair (cs_i, sn_i).
    std::array<double, 3> spine_at(double cs_i, double sn_i) const {
        return p0 + px * cs_i + py * sn_i;
    }

    /// Evaluate spine position, unit normal, and optional end-rim vector at (cs_i, sn_i).
    void frame_at(
        double cs_i,
        double sn_i,
        int j,
        int nt,
        std::array<double, 3>& sv,
        std::array<double, 3>& n_unit,
        std::array<double, 3>& rim_out
    ) const {
        sv = p0 + px * cs_i + py * sn_i;
        const std::array<double, 3> d1 = py * cs_i - px * sn_i;
        const std::array<double, 3> d2 = v0 + vx * cs_i + vy * sn_i;
        const std::array<double, 3> nn = cross(d1, d2);
        n_unit = nn * (1.0 / norm(nn));
        if (j == 0 || j == nt) {
            double end_sign = 1.0;
            if (j == 0)
                end_sign = -1.0;
            rim_out = cross(n_unit, d1) * (end_sign / norm(d1));
        }
    }
};

/// Build affine circle kinematics rows[0..nt] across [from, to].
std::vector<SpanRowKin> build_span_row_kinematics(
    const Carried& c,
    double from,
    double to,
    int nt
) {
    const std::array<double, 3> wa = c.a.axis * c.a.rate;
    const std::array<double, 3> wb = c.b.axis * c.b.rate;
    std::vector<SpanRowKin> rows(static_cast<size_t>(nt + 1));
    for (int j = 0; j <= nt; ++j) {
        const double t = from + (to - from) * j / nt;
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
        const std::array<double, 3> qa0 = mul(ma, c.center - c.a.origin);
        const std::array<double, 3> qax = mul(ma, c.x * c.radius);
        const std::array<double, 3> qay = mul(ma, c.y * c.radius);
        const std::array<double, 3> sb0 = mul(mb, c.a.origin + qa0 - c.b.origin);
        SpanRowKin& row = rows[static_cast<size_t>(j)];
        row.p0 = c.b.origin + sb0;
        row.px = mul(mb, qax);
        row.py = mul(mb, qay);
        row.v0 = cross(wb, sb0) + mul(mb, cross(wa, qa0));
        row.vx = cross(wb, row.px) + mul(mb, cross(wa, qax));
        row.vy = cross(wb, row.py) + mul(mb, cross(wa, qay));
    }
    return rows;
}

/// 4x4 parameter-grid tile storing oriented disc-slab bounds of spine samples and offset probes.
struct SpanTile {
    std::array<double, 3> n_ref{0.0, 0.0, 1.0}; // Reference unit normal of first tile sample.
    std::array<double, 3> s_ref{}; // First spine sample in tile.
    std::array<double, 3> s_center{}; // Centered spine disc origin.
    double sh_lo = 1e300; // Minimum normal offset of spine samples from s_ref.
    double sh_hi = -1e300; // Maximum normal offset of spine samples from s_ref.
    double sh_half = 0.0; // Spine slab half-thickness along n_ref.
    double st_rad = 0.0; // Maximum tangent radius of spine samples orthogonal to n_ref.
    double s_rad = 0.0; // Bounding-sphere radius of spine samples around s_center.
    std::array<std::array<double, 3>, 2> p_ref{}; // First probe sample per side.
    std::array<std::array<double, 3>, 2> p_center{}; // Centered probe disc origin per side.
    std::array<double, 2> ph_lo{1e300, 1e300}; // Minimum probe normal offset per side.
    std::array<double, 2> ph_hi{-1e300, -1e300}; // Maximum probe normal offset per side.
    std::array<double, 2> ph_half{0.0, 0.0}; // Probe slab half-thickness per side.
    std::array<double, 2> pt_rad{0.0, 0.0}; // Probe tangent radius per side.
    std::array<double, 2> p_rad{0.0, 0.0}; // Probe bounding-sphere radius per side.
    std::array<std::array<double, 3>, 2> p_lo{
        {{1e300, 1e300, 1e300}, {1e300, 1e300, 1e300}}
    }; // Minimum probe coordinates per side.
    std::array<std::array<double, 3>, 2> p_hi{
        {{-1e300, -1e300, -1e300}, {-1e300, -1e300, -1e300}}
    }; // Maximum probe coordinates per side.
    bool has_spine = false; // True once first spine sample is recorded.
    std::array<bool, 2> has_probes{false, false}; // True when side has active probes.
    bool any_beside = false; // True when any sample in tile lies near an excised notch.
};

/// Expand 3D bounding box [lo, hi] to enclose point p.
void expand_span_box(
    std::array<double, 3>& lo,
    std::array<double, 3>& hi,
    const std::array<double, 3>& p
) {
    for (int d = 0; d < 3; ++d) {
        const size_t ud = static_cast<size_t>(d);
        lo[ud] = std::min(lo[ud], p[ud]);
        hi[ud] = std::max(hi[ud], p[ud]);
    }
}

/// Accumulate spine point sv and unit normal n_unit into oriented disc-slab bounds of tile.
void record_tile_spine_sample(
    SpanTile& tile,
    const std::array<double, 3>& sv,
    const std::array<double, 3>& n_unit
) {
    if (!tile.has_spine) {
        tile.has_spine = true;
        tile.n_ref = n_unit;
        tile.s_ref = sv;
        tile.sh_lo = 0.0;
        tile.sh_hi = 0.0;
        return;
    }
    const std::array<double, 3> d = sv - tile.s_ref;
    const double h = dot(d, tile.n_ref);
    const double t2 = std::max(0.0, dot(d, d) - h * h);
    tile.sh_lo = std::min(tile.sh_lo, h);
    tile.sh_hi = std::max(tile.sh_hi, h);
    tile.st_rad = std::max(tile.st_rad, t2);
}

/// Accumulate probe point py on side us into oriented disc-slab and AABB bounds of tile.
void record_tile_probe_sample(
    SpanTile& tile,
    size_t us,
    const std::array<double, 3>& py
) {
    expand_span_box(tile.p_lo[us], tile.p_hi[us], py);
    if (!tile.has_probes[us]) {
        tile.has_probes[us] = true;
        tile.p_ref[us] = py;
        tile.ph_lo[us] = 0.0;
        tile.ph_hi[us] = 0.0;
        return;
    }
    const std::array<double, 3> d = py - tile.p_ref[us];
    const double h = dot(d, tile.n_ref);
    const double t2 = std::max(0.0, dot(d, d) - h * h);
    tile.ph_lo[us] = std::min(tile.ph_lo[us], h);
    tile.ph_hi[us] = std::max(tile.ph_hi[us], h);
    tile.pt_rad[us] = std::max(tile.pt_rad[us], t2);
}

/// Finalize centered disc-slab origins and radii for all tiles and compute global bounds.
void finalize_span_tiles(
    std::vector<SpanTile>& tiles,
    std::array<double, 3>& global_lo,
    double& max_s_rad
) {
    max_s_rad = 0.0;
    for (SpanTile& tile : tiles) {
        const double sh_mid = 0.5 * (tile.sh_lo + tile.sh_hi);
        tile.sh_half = 0.5 * (tile.sh_hi - tile.sh_lo);
        tile.s_center = tile.s_ref + tile.n_ref * sh_mid;
        const double st2 = tile.st_rad;
        tile.st_rad = std::sqrt(st2);
        tile.s_rad = std::sqrt(tile.sh_half * tile.sh_half + st2);
        max_s_rad = std::max(max_s_rad, tile.s_rad);
        for (size_t d = 0; d < 3; ++d)
            global_lo[d] = std::min(global_lo[d], tile.s_center[d]);
        for (size_t us = 0; us < 2; ++us) {
            if (!tile.has_probes[us])
                continue;
            const double ph_mid = 0.5 * (tile.ph_lo[us] + tile.ph_hi[us]);
            tile.ph_half[us] = 0.5 * (tile.ph_hi[us] - tile.ph_lo[us]);
            tile.p_center[us] = tile.p_ref[us] + tile.n_ref * ph_mid;
            const double pt2 = tile.pt_rad[us];
            tile.pt_rad[us] = std::sqrt(pt2);
            tile.p_rad[us] = std::sqrt(tile.ph_half[us] * tile.ph_half[us] + pt2);
        }
    }
}

/// Compute end-cap angular probe window (low, high) at rim index e and angle theta.
void compute_span_cap_window(
    const std::vector<Notch>& cuts,
    double first,
    int e,
    double theta,
    double& low,
    double& high
) {
    low = -1.0;
    high = 4.0;
    if (cuts.empty())
        return;

    const double w_theta = wind_angle_from(theta, first);
    for (const Notch& notch : cuts) {
        if (notch.end == e && (w_theta - notch.ua) * (w_theta - notch.uw) < 0.0) {
            const double x =
                (w_theta - notch.ua) / (notch.uw - notch.ua) *
                static_cast<double>(notch.lift.size() - 1);
            const size_t i = std::min(static_cast<size_t>(x), notch.lift.size() - 2);
            const double lift =
                notch.lift[i] +
                (notch.lift[i + 1] - notch.lift[i]) * (x - static_cast<double>(i));
            if (notch.side == 0)
                low = lift + 0.03;
            else
                high = lift - 0.03;
        }
    }
}

/// Shared read-only kinematics and grid geometry for tile-pruned span clearance checks.
struct SpanReachCtx {
    const Carried& c; // Swept circle motion.
    const std::vector<Notch>& cuts; // Excised rim notches.
    const std::vector<std::array<double, 3>>& feet; // 3D centers of excised notches.
    const std::vector<double>& reach; // Reach radii around feet.
    std::vector<double> reach_sq{}; // Squared reach radii around feet.
    std::vector<SpanRowKin> rows{}; // Affine circle kinematics per roll row j.
    std::vector<double> cs{}; // Cosines of major-circle sample angles.
    std::vector<double> sn{}; // Sines of major-circle sample angles.
    double first = 0.0; // Unwrapped base angle of strips.
    double major = 1.0; // Major torus radius.
    double r = 0.1; // Minor tube radius.
    double rho = 0.11; // Expanded clearance probe radius.
    double from = 0.0; // Roll start parameter.
    double to = 1.0; // Roll end parameter.
    double speed = 1.0; // Upper bound on spine roll speed.
    double du_step = 0.0; // Arc-length step along u per grid sample.
    double dt_step = 0.0; // Arc-length step along t per grid sample.
    double max_s_rad = 0.0; // Maximum spine disc-slab bounding radius across tiles.
    int nth = 16; // Sample count around major circle.
    int nt = 4; // Interval count along roll parameter.
    int tile_sz = 4; // Grid samples per tile axis.
    int nti = 4; // Tile count around major circle.
    int ntj = 2; // Tile count along roll parameter.
};

/// Return true when point p lies within reach_sq[i] of any notch center feet[i].
bool span_point_near_notch_sq(
    const std::vector<std::array<double, 3>>& feet,
    const std::vector<double>& reach_sq,
    const std::array<double, 3>& p
) {
    for (size_t i = 0; i < feet.size(); ++i) {
        const std::array<double, 3> d = p - feet[i];
        if (dot(d, d) < reach_sq[i])
            return true;
    }
    return false;
}

/// Emit end-cap semi-circle probe points at rim index e and angle theta into fixed stack buffers.
void collect_span_cap_probes(
    const SpanReachCtx& ctx,
    const std::array<double, 3>& sv,
    const std::array<double, 3>& n_unit,
    const std::array<double, 3>& rim,
    double theta,
    double probe_rad,
    int e,
    std::array<std::array<std::array<double, 3>, 17>, 2>& probes,
    std::array<int, 2>& n_probes
) {
    double low = -1.0;
    double high = 4.0;
    compute_span_cap_window(
        ctx.cuts,
        ctx.first,
        e,
        theta,
        low,
        high
    );
    for (int w = 0; w <= 16; ++w) {
        const double ang = PI * w / 16.0;
        if (ang > low && ang < high) {
            const std::array<double, 3> cap_pt =
                sv + (n_unit * std::cos(ang) + rim * std::sin(ang)) * probe_rad;
            size_t us = 0;
            if (w > 8)
                us = 1;
            probes[us][static_cast<size_t>(n_probes[us])] = cap_pt;
            ++n_probes[us];
        }
    }
}

/// Emit interior-row offset probes for sample (i, j) when j lies strictly between 0 and nt.
void collect_span_interior_probes(
    const SpanReachCtx& ctx,
    const std::array<double, 3>& sv,
    const std::array<double, 3>& n_unit,
    const std::array<bool, 2>& row_has_notch,
    double probe_rad,
    int i,
    int j,
    std::array<std::array<std::array<double, 3>, 17>, 2>& probes,
    std::array<int, 2>& n_probes
) {
    if (!row_has_notch[0] && !row_has_notch[1]) {
        const std::array<double, 3> off_v = n_unit * probe_rad;
        probes[0][0] = sv + off_v;
        probes[1][0] = sv - off_v;
        n_probes = {1, 1};
        return;
    }
    const double theta = 2.0 * PI * i / ctx.nth;
    const double t = ctx.from + (ctx.to - ctx.from) * j / ctx.nt;
    for (int side = 0; side < 2; ++side) {
        const size_t us = static_cast<size_t>(side);
        if (row_has_notch[us] &&
            span_point_removed(
                ctx.cuts,
                ctx.first,
                side,
                theta,
                t
            ))
            continue;
        double sgn = -1.0;
        if (side == 0)
            sgn = 1.0;
        probes[us][0] = sv + n_unit * (sgn * probe_rad);
        n_probes[us] = 1;
    }
}

/// Emit active probe points for sample (i, j) into fixed stack buffers without heap allocation.
void collect_span_sample_probes_fast(
    const SpanReachCtx& ctx,
    int i,
    int j,
    bool row_near_feet,
    const std::array<bool, 2>& row_has_notch,
    std::array<double, 3>& sv_out,
    std::array<double, 3>& n_out,
    bool& beside_out,
    std::array<std::array<std::array<double, 3>, 17>, 2>& probes,
    std::array<int, 2>& n_probes
) {
    n_probes = {0, 0};
    const size_t ui = static_cast<size_t>(i);
    std::array<double, 3> rim_out{};
    ctx.rows[static_cast<size_t>(j)].frame_at(
        ctx.cs[ui],
        ctx.sn[ui],
        j,
        ctx.nt,
        sv_out,
        n_out,
        rim_out
    );
    beside_out = row_near_feet && span_point_near_notch_sq(ctx.feet, ctx.reach_sq, sv_out);
    double probe_rad = ctx.rho;
    if (beside_out)
        probe_rad = ctx.r;
    if (j == 0 || j == ctx.nt) {
        int e = 1;
        if (j == 0)
            e = 0;
        collect_span_cap_probes(
            ctx,
            sv_out,
            n_out,
            rim_out,
            2.0 * PI * i / ctx.nth,
            probe_rad,
            e,
            probes,
            n_probes
        );
        return;
    }
    collect_span_interior_probes(
        ctx,
        sv_out,
        n_out,
        row_has_notch,
        probe_rad,
        i,
        j,
        probes,
        n_probes
    );
}

/// Accumulate spine and probe samples across circle row j into 4x4 SpanTile disc-slabs.
void populate_span_tile_row(
    const SpanReachCtx& ctx,
    int j,
    bool row_near_feet,
    const std::array<bool, 2>& row_has_notch,
    std::vector<SpanTile>& tiles
) {
    const int tj = j / ctx.tile_sz;
    std::array<std::array<std::array<double, 3>, 17>, 2> probes{};
    std::array<int, 2> n_probes{0, 0};
    for (int i = 0; i < ctx.nth; ++i) {
        SpanTile& tile = tiles[static_cast<size_t>((i / ctx.tile_sz) * ctx.ntj + tj)];
        std::array<double, 3> sv{};
        std::array<double, 3> n_unit{};
        bool beside = false;
        collect_span_sample_probes_fast(
            ctx,
            i,
            j,
            row_near_feet,
            row_has_notch,
            sv,
            n_unit,
            beside,
            probes,
            n_probes
        );
        record_tile_spine_sample(tile, sv, n_unit);
        if (beside)
            tile.any_beside = true;
        for (size_t us = 0; us < 2; ++us) {
            for (int pk = 0; pk < n_probes[us]; ++pk)
                record_tile_probe_sample(tile, us, probes[us][static_cast<size_t>(pk)]);
        }
    }
}

/// Populate 4x4 SpanTile disc-slabs over (nth x (nt + 1)) and compute global spine radius bound.
std::vector<SpanTile> build_span_tiles(
    SpanReachCtx& ctx,
    std::array<double, 3>& global_lo
) {
    std::vector<SpanTile> tiles(
        static_cast<size_t>(ctx.nti) * static_cast<size_t>(ctx.ntj)
    );
    for (int j = 0; j <= ctx.nt; ++j) {
        const SpanRowKin& row = ctx.rows[static_cast<size_t>(j)];
        const double t = ctx.from + (ctx.to - ctx.from) * j / ctx.nt;
        bool row_near_feet = false;
        for (size_t fi = 0; fi < ctx.feet.size(); ++fi) {
            if (norm(row.p0 - ctx.feet[fi]) < ctx.reach[fi] + ctx.major * 1.05) {
                row_near_feet = true;
                break;
            }
        }
        std::array<bool, 2> row_has_notch{false, false};
        for (const Notch& notch : ctx.cuts) {
            if (t >= notch.t_lo && t <= notch.t_hi)
                row_has_notch[static_cast<size_t>(notch.side)] = true;
        }
        populate_span_tile_row(
            ctx,
            j,
            row_near_feet,
            row_has_notch,
            tiles
        );
    }
    finalize_span_tiles(tiles, global_lo, ctx.max_s_rad);
    return tiles;
}

/// Return true when every sample pair in tile_a x tile_b provably has chord bound < 2.9 * r.
bool span_tile_pair_all_close(
    const SpanReachCtx& ctx,
    int ti_a,
    int tj_a,
    int ti_b,
    int tj_b
) {
    const int ia0 = ti_a * ctx.tile_sz;
    const int ia1 = std::min(ctx.nth, ia0 + ctx.tile_sz) - 1;
    const int ib0 = ti_b * ctx.tile_sz;
    const int ib1 = std::min(ctx.nth, ib0 + ctx.tile_sz) - 1;
    const int m0 = std::max(std::abs(ia1 - ib0), std::abs(ia0 - ib1));
    const int mp = std::max(std::abs(ia1 - ib0 + ctx.nth), std::abs(ia0 - ib1 + ctx.nth));
    const int mm = std::max(std::abs(ia1 - ib0 - ctx.nth), std::abs(ia0 - ib1 - ctx.nth));
    const int di_max = std::min({m0, mp, mm});

    const int ja0 = tj_a * ctx.tile_sz;
    const int ja1 = std::min(ctx.nt + 1, ja0 + ctx.tile_sz) - 1;
    const int jb0 = tj_b * ctx.tile_sz;
    const int jb1 = std::min(ctx.nt + 1, jb0 + ctx.tile_sz) - 1;
    const int dj_max = std::max(std::abs(ja1 - jb0), std::abs(ja0 - jb1));
    return di_max * ctx.du_step + dj_max * ctx.dt_step < 2.9 * ctx.r * (1.0 - 1e-12);
}

/// Single-cell spatial hash indexing each SpanTile once by its spine center s_center.
struct SpanTileHash {
    std::array<double, 3> lo{}; // Minimum corner of tile spine centers.
    double cell_h = 1.0; // Spatial cell width >= 2 * max query radius.
    int hbits = 10; // Log2 of bucket table size.
    size_t hmask = 1023; // Bucket bitmask (hcap - 1).
    std::vector<std::uint64_t> keys{}; // Packed cell key per tile.
    std::vector<std::int32_t> head{}; // First tile index per hash bucket.
    std::vector<std::int32_t> next{}; // Next tile index per tile.

    /// Hash packed 64-bit cell key k into bucket index in [0, hmask].
    size_t slot(std::uint64_t k) const {
        return static_cast<size_t>((k * 11400714819323198485ull) >> (64 - hbits)) & hmask;
    }

    /// Insert each tile's center s_center into exactly one hash cell of width h_in.
    void build(
        const std::vector<SpanTile>& tiles,
        const std::array<double, 3>& global_lo,
        double h_in
    ) {
        lo = global_lo;
        cell_h = std::max(1e-9, h_in);
        const size_t n = tiles.size();
        size_t hcap = 1024;
        hbits = 10;
        while (hcap < n * 2) {
            hcap <<= 1;
            ++hbits;
        }
        hmask = hcap - 1;
        keys.resize(n);
        head.assign(hcap, -1);
        next.assign(n, -1);
        for (size_t tid = 0; tid < n; ++tid) {
            const std::array<double, 3>& sc = tiles[tid].s_center;
            const std::uint64_t ck = pack_spatial_cell_key(
                spatial_cell_coord(
                    sc,
                    lo,
                    cell_h,
                    0
                ),
                spatial_cell_coord(
                    sc,
                    lo,
                    cell_h,
                    1
                ),
                spatial_cell_coord(
                    sc,
                    lo,
                    cell_h,
                    2
                )
            );
            keys[tid] = ck;
            const size_t sl = slot(ck);
            next[tid] = head[sl];
            head[sl] = static_cast<std::int32_t>(tid);
        }
    }
};

/// Return true when oriented disc-slabs of (ta, us) and tb are separated by more than max_reach.
bool span_disc_slabs_separated(
    const SpanTile& ta,
    size_t us,
    const SpanTile& tb,
    double max_reach
) {
    const std::array<double, 3> dc = ta.p_center[us] - tb.s_center;
    const double d2 = dot(dc, dc);
    const double r_sum = ta.p_rad[us] + tb.s_rad + max_reach;
    if (d2 > r_sum * r_sum)
        return true;
    if (!(d2 > 1e-30))
        return false;

    const double dist_c = std::sqrt(d2);
    const std::array<double, 3> u = dc * (1.0 / dist_c);
    const double ca = std::abs(dot(ta.n_ref, u));
    const double cb = std::abs(dot(tb.n_ref, u));
    const double sa = std::sqrt(std::max(0.0, 1.0 - ca * ca));
    const double sb = std::sqrt(std::max(0.0, 1.0 - cb * cb));
    const double proj_ext =
        ta.ph_half[us] * ca + tb.sh_half * cb + ta.pt_rad[us] * sa + tb.st_rad * sb;
    return dist_c - proj_ext > max_reach;
}

/// Indexed spine point candidate collected from surviving tiles near tile_a's probe box.
struct SpanSpineCand {
    int ik = 0; // Circle index i in [0, nth).
    int jk = 0; // Roll index j in [0, nt].
    std::array<double, 3> s{}; // 3D spine point S(u_ik, t_jk).
};

/// Gather spine samples from cand_tiles lying inside pad-expanded probe box of (tile_a, side).
void gather_tile_spine_candidates(
    const SpanReachCtx& ctx,
    const SpanTile& tile_a,
    const std::vector<int>& cand_tiles,
    int side,
    std::vector<SpanSpineCand>& cands
) {
    const size_t us = static_cast<size_t>(side);
    const double pad = ctx.rho * (1.0 + 1e-6);
    const std::array<double, 3> q_lo{
        tile_a.p_lo[us][0] - pad,
        tile_a.p_lo[us][1] - pad,
        tile_a.p_lo[us][2] - pad,
    };
    const std::array<double, 3> q_hi{
        tile_a.p_hi[us][0] + pad,
        tile_a.p_hi[us][1] + pad,
        tile_a.p_hi[us][2] + pad,
    };
    for (int tid_b : cand_tiles) {
        const int ib0 = (tid_b / ctx.ntj) * ctx.tile_sz;
        const int ib1 = std::min(ctx.nth, ib0 + ctx.tile_sz);
        const int jb0 = (tid_b % ctx.ntj) * ctx.tile_sz;
        const int jb1 = std::min(ctx.nt + 1, jb0 + ctx.tile_sz);
        for (int jb = jb0; jb < jb1; ++jb) {
            const SpanRowKin& rb = ctx.rows[static_cast<size_t>(jb)];
            for (int ib = ib0; ib < ib1; ++ib) {
                const size_t uib = static_cast<size_t>(ib);
                const std::array<double, 3> sb = rb.spine_at(ctx.cs[uib], ctx.sn[uib]);
                if (sb[0] >= q_lo[0] && sb[0] <= q_hi[0] &&
                    sb[1] >= q_lo[1] && sb[1] <= q_hi[1] &&
                    sb[2] >= q_lo[2] && sb[2] <= q_hi[2])
                    cands.push_back({ib, jb, sb});
            }
        }
    }
}

/// Verify all emitted probes at sample (ia, ja) against collected spine candidates cands.
void check_probes_against_spine_cands(
    const SpanReachCtx& ctx,
    const std::array<double, 3>& sa,
    const std::array<std::array<double, 3>, 17>& side_probes,
    int count,
    bool beside,
    int ia,
    int ja,
    const std::vector<SpanSpineCand>& cands
) {
    double limit = ctx.rho * ctx.rho * (1.0 - 1e-9);
    if (beside)
        limit = ctx.r * ctx.r * (1.0 - 1e-4);
    for (int pk = 0; pk < count; ++pk) {
        const std::array<double, 3>& y = side_probes[static_cast<size_t>(pk)];
        for (const SpanSpineCand& cand : cands) {
            const std::array<double, 3> d = cand.s - y;
            if (dot(d, d) < limit) {
                const bool ok =
                    !beside &&
                    span_samples_close_ij(
                        ctx.c,
                        sa,
                        ctx.major,
                        ctx.r,
                        ctx.from,
                        ctx.to,
                        ctx.speed,
                        ctx.nth,
                        ctx.nt,
                        ia,
                        ja,
                        cand.ik,
                        cand.jk
                    );
                require(ok, THROUGH);
            }
        }
    }
}

/// Verify all active probes of (tile_a, side) against surviving candidate tiles cand_tiles.
void verify_span_tile_candidates(
    const SpanReachCtx& ctx,
    const SpanTile& tile_a,
    const std::vector<int>& cand_tiles,
    int ti_a,
    int tj_a,
    int side,
    std::vector<SpanSpineCand>& cands
) {
    cands.clear();
    gather_tile_spine_candidates(
        ctx,
        tile_a,
        cand_tiles,
        side,
        cands
    );
    if (cands.empty())
        return;

    const size_t us = static_cast<size_t>(side);
    const int ia0 = ti_a * ctx.tile_sz;
    const int ia1 = std::min(ctx.nth, ia0 + ctx.tile_sz);
    const int ja0 = tj_a * ctx.tile_sz;
    const int ja1 = std::min(ctx.nt + 1, ja0 + ctx.tile_sz);
    std::array<std::array<std::array<double, 3>, 17>, 2> probes{};
    std::array<int, 2> n_probes{0, 0};
    const std::array<bool, 2> check_notch{!ctx.cuts.empty(), !ctx.cuts.empty()};
    for (int ja = ja0; ja < ja1; ++ja) {
        for (int ia = ia0; ia < ia1; ++ia) {
            std::array<double, 3> sa{};
            std::array<double, 3> n_unused{};
            bool beside = false;
            collect_span_sample_probes_fast(
                ctx,
                ia,
                ja,
                tile_a.any_beside,
                check_notch,
                sa,
                n_unused,
                beside,
                probes,
                n_probes
            );
            check_probes_against_spine_cands(
                ctx,
                sa,
                probes[us],
                n_probes[us],
                beside,
                ia,
                ja,
                cands
            );
        }
    }
}

/// Append non-pruned tiles stored in cell ck of thash to cand_tiles.
void append_cell_tile_candidates(
    const SpanReachCtx& ctx,
    const SpanTileHash& thash,
    const std::vector<SpanTile>& tiles,
    const SpanTile& ta,
    std::uint64_t ck,
    int ti_a,
    int tj_a,
    size_t us,
    double max_reach,
    std::vector<int>& cand_tiles
) {
    for (std::int32_t tid_b = thash.head[thash.slot(ck)];
         tid_b >= 0;
         tid_b = thash.next[static_cast<size_t>(tid_b)]) {
        const size_t ub = static_cast<size_t>(tid_b);
        if (thash.keys[ub] != ck)
            continue;
        if (!ta.any_beside &&
            span_tile_pair_all_close(
                ctx,
                ti_a,
                tj_a,
                tid_b / ctx.ntj,
                tid_b % ctx.ntj
            ))
            continue;
        if (!span_disc_slabs_separated(
                ta,
                us,
                tiles[ub],
                max_reach
            ))
            cand_tiles.push_back(tid_b);
    }
}

/// Collect non-pruned candidate tile indices overlapping (tile_a, side) from thash.
void query_span_tile_candidates(
    const SpanReachCtx& ctx,
    const SpanTileHash& thash,
    const std::vector<SpanTile>& tiles,
    const SpanTile& ta,
    int ti_a,
    int tj_a,
    int side,
    std::vector<int>& cand_tiles
) {
    const size_t us = static_cast<size_t>(side);
    const double max_reach = ctx.rho * (1.0 + 1e-11);
    const double rq = ta.p_rad[us] + ctx.max_s_rad + max_reach;
    cand_tiles.clear();
    const std::array<double, 3> q0{
        ta.p_center[us][0] - rq,
        ta.p_center[us][1] - rq,
        ta.p_center[us][2] - rq,
    };
    const std::array<double, 3> q1{
        ta.p_center[us][0] + rq,
        ta.p_center[us][1] + rq,
        ta.p_center[us][2] + rq,
    };
    const std::int64_t x0 =
        std::max<std::int64_t>(0, spatial_cell_coord(
            q0,
            thash.lo,
            thash.cell_h,
            0
        ));
    const std::int64_t x1 = spatial_cell_coord(
        q1,
        thash.lo,
        thash.cell_h,
        0
    );
    const std::int64_t y0 =
        std::max<std::int64_t>(0, spatial_cell_coord(
            q0,
            thash.lo,
            thash.cell_h,
            1
        ));
    const std::int64_t y1 = spatial_cell_coord(
        q1,
        thash.lo,
        thash.cell_h,
        1
    );
    const std::int64_t z0 =
        std::max<std::int64_t>(0, spatial_cell_coord(
            q0,
            thash.lo,
            thash.cell_h,
            2
        ));
    const std::int64_t z1 = spatial_cell_coord(
        q1,
        thash.lo,
        thash.cell_h,
        2
    );
    for (std::int64_t x = x0; x <= x1; ++x) {
        for (std::int64_t y = y0; y <= y1; ++y) {
            for (std::int64_t z = z0; z <= z1; ++z)
                append_cell_tile_candidates(
                    ctx,
                    thash,
                    tiles,
                    ta,
                    pack_spatial_cell_key(x, y, z),
                    ti_a,
                    tj_a,
                    us,
                    max_reach,
                    cand_tiles
                );
        }
    }
}

/// Query and verify all active tile sides against spatial hash thash.
void verify_all_hashed_span_tiles(
    const SpanReachCtx& ctx,
    const std::vector<SpanTile>& tiles,
    const SpanTileHash& thash
) {
    std::vector<int> cand_tiles;
    std::vector<SpanSpineCand> cands;
    for (size_t tid_a = 0; tid_a < tiles.size(); ++tid_a) {
        const SpanTile& ta = tiles[tid_a];
        const int ti_a = static_cast<int>(tid_a) / ctx.ntj;
        const int tj_a = static_cast<int>(tid_a) % ctx.ntj;
        for (int side = 0; side < 2; ++side) {
            if (!ta.has_probes[static_cast<size_t>(side)])
                continue;
            query_span_tile_candidates(
                ctx,
                thash,
                tiles,
                ta,
                ti_a,
                tj_a,
                side,
                cand_tiles
            );
            if (!cand_tiles.empty())
                verify_span_tile_candidates(
                    ctx,
                    ta,
                    cand_tiles,
                    ti_a,
                    tj_a,
                    side,
                    cands
                );
        }
    }
}

/// Build tile-pruned spatial index over (nth x (nt + 1)) spine grid and verify tube clearance.
void verify_span_spatial_reach(
    const Carried& c,
    const std::vector<Notch>& cuts,
    const std::vector<std::array<double, 3>>& feet,
    const std::vector<double>& reach,
    double first,
    double major,
    double r,
    double rho,
    double from,
    double to,
    double speed,
    int nth,
    int nt
) {
    constexpr int TILE_SZ = 4;
    SpanReachCtx ctx{
        c,
        cuts,
        feet,
        reach,
        std::vector<double>(reach.size()),
        build_span_row_kinematics(
            c,
            from,
            to,
            nt
        ),
        std::vector<double>(static_cast<size_t>(nth)),
        std::vector<double>(static_cast<size_t>(nth)),
        first,
        major,
        r,
        rho,
        from,
        to,
        speed,
        2.0 * PI * major / nth,
        speed * (to - from) / nt,
        0.0,
        nth,
        nt,
        TILE_SZ,
        (nth + TILE_SZ - 1) / TILE_SZ,
        nt / TILE_SZ + 1,
    };
    for (int i = 0; i < nth; ++i) {
        const size_t ui = static_cast<size_t>(i);
        ctx.cs[ui] = std::cos(2.0 * PI * i / nth);
        ctx.sn[ui] = std::sin(2.0 * PI * i / nth);
    }
    for (size_t fi = 0; fi < reach.size(); ++fi)
        ctx.reach_sq[fi] = reach[fi] * reach[fi];

    std::array<double, 3> global_lo{1e300, 1e300, 1e300};
    const std::vector<SpanTile> tiles = build_span_tiles(ctx, global_lo);
    SpanTileHash thash;
    thash.build(tiles, global_lo, 2.0 * (ctx.max_s_rad + rho * (1.0 + 1e-9)));
    verify_all_hashed_span_tiles(ctx, tiles, thash);
}

/// Insert split angle u_val into sorted grid un, snapping non-boundary nodes closer than 1e-3.
void insert_span_grid_angle(
    std::vector<double>& un,
    double first,
    int quarters,
    double u_val
) {
    size_t best_idx = 0;
    for (size_t i = 1; i < un.size(); ++i) {
        if (std::abs(un[i] - u_val) < std::abs(un[best_idx] - u_val))
            best_idx = i;
    }

    const double near_val = un[best_idx];
    const bool on_quarter =
        std::abs(std::remainder(near_val - first, 2.0 * PI / quarters)) <= 1e-12;
    require(!on_quarter || std::abs(near_val - u_val) > 1e-3, FOLDED);
    if (std::abs(near_val - u_val) < 1e-3)
        un[best_idx] = u_val;
    else
        un.push_back(u_val);
    std::sort(un.begin(), un.end());
}

/// Initialize uniform u and t parameter grids with notch swallowtail and rim-split angles inserted.
void init_span_parameter_grid(
    const std::vector<Notch>& cuts,
    const std::array<std::array<std::vector<double>, 2>, 2>* rim_splits,
    int quarters,
    double first,
    double major,
    double from,
    double to,
    double speed,
    int only_side,
    std::vector<double>& un,
    std::vector<double>& tn
) {
    un.clear();
    tn.clear();
    for (int a = 0; a <= 4 * quarters; ++a)
        un.push_back(first + 2.0 * PI * a / (4 * quarters));

    for (const Notch& notch : cuts) {
        if (only_side < 0 || notch.side == only_side)
            insert_span_grid_angle(
                un,
                first,
                quarters,
                notch.a[0][0]
            );
    }
    if (rim_splits != nullptr) {
        for (int e = 0; e < 2; ++e) {
            for (int s_i = 0; s_i < 2; ++s_i) {
                if (only_side < 0 || s_i == only_side) {
                    const std::vector<double>& splits_es =
                        (*rim_splits)[static_cast<size_t>(e)][static_cast<size_t>(s_i)];
                    for (double us : splits_es)
                        insert_span_grid_angle(
                            un,
                            first,
                            quarters,
                            us
                        );
                }
            }
        }
    }

    const int nv = std::max(4, static_cast<int>(std::ceil(speed * (to - from) / (0.4 * major))));
    for (int bq = 0; bq <= nv; ++bq) {
        if (bq == nv)
            tn.push_back(to);
        else
            tn.push_back(from + (to - from) * bq / nv);
    }
}

/// Compute per-interval u subdivision factors so notched sub-strips match longitudinal v density.
bool compute_notched_u_multipliers(
    const std::vector<Notch>& cuts,
    const std::vector<double>& side_un,
    int side,
    int quarters,
    double first,
    int nv0,
    std::vector<int>& mult
) {
    const int na0 = static_cast<int>(side_un.size()) - 1;
    std::vector<int> starts0;
    for (int a = 0; a <= na0; ++a) {
        if (std::abs(std::remainder(side_un[static_cast<size_t>(a)] - first, 2.0 * PI / quarters)) <
            1e-12)
            starts0.push_back(a);
    }
    mult.assign(static_cast<size_t>(na0), 1);
    bool any_sub = false;
    for (const Notch& notch : cuts) {
        if (notch.side != side)
            continue;
        for (int q = 0; q < quarters; ++q) {
            const int st = starts0[static_cast<size_t>(q)];
            const int ed = starts0[static_cast<size_t>(q + 1)];
            if (notch.a[0][0] <= side_un[static_cast<size_t>(st)] ||
                notch.a[0][0] >= side_un[static_cast<size_t>(ed)])
                continue;
            const int g = static_cast<int>(
                std::find(side_un.begin(), side_un.end(), notch.a[0][0]) - side_un.begin()
            );
            const std::array<std::pair<int, int>, 2> ranges = {
                std::pair<int, int>{st, g},
                std::pair<int, int>{g, ed},
            };
            for (const std::pair<int, int>& rng : ranges) {
                const int span_len = rng.second - rng.first;
                if (span_len > 0 && span_len < nv0) {
                    const int m = (nv0 + span_len - 1) / span_len;
                    for (int a = rng.first; a < rng.second; ++a) {
                        mult[static_cast<size_t>(a)] = std::max(mult[static_cast<size_t>(a)], m);
                        any_sub = true;
                    }
                }
            }
        }
    }
    return any_sub;
}

/// Densify narrow notched sub-strips along u so u-span count matches longitudinal v-span count.
void subdivide_notched_strip_u(
    const Carried& c,
    const std::vector<Notch>& cuts,
    int side,
    int quarters,
    double first,
    const std::vector<double>& side_tn,
    std::vector<double>& side_un,
    std::vector<Carried::Frame>& side_frames
) {
    const int na0 = static_cast<int>(side_un.size()) - 1;
    const int nv0 = static_cast<int>(side_tn.size()) - 1;
    std::vector<int> mult;
    if (!compute_notched_u_multipliers(
            cuts,
            side_un,
            side,
            quarters,
            first,
            nv0,
            mult
        ))
        return;

    std::vector<double> un2;
    std::vector<Carried::Frame> frames2;
    const size_t stride = static_cast<size_t>(nv0 + 1);
    for (int a = 0; a < na0; ++a) {
        const size_t ua = static_cast<size_t>(a);
        un2.push_back(side_un[ua]);
        frames2.insert(
            frames2.end(),
            side_frames.begin() + static_cast<std::ptrdiff_t>(ua * stride),
            side_frames.begin() + static_cast<std::ptrdiff_t>((ua + 1) * stride)
        );
        for (int s = 1; s < mult[ua]; ++s) {
            const double us = side_un[ua] + (side_un[ua + 1] - side_un[ua]) * s / mult[ua];
            un2.push_back(us);
            for (int bq = 0; bq <= nv0; ++bq)
                frames2.push_back(c.frame(us, side_tn[static_cast<size_t>(bq)], 2));
        }
    }
    un2.push_back(side_un[static_cast<size_t>(na0)]);
    side_un = std::move(un2);
    side_frames = std::move(frames2);
}

/// Measure worst interior midpoint deviation of fitted strip surface surf from exact offset sr.
double measure_strip_midpoint_deviation(
    const Carried& c,
    const std::vector<Notch>& cuts,
    double first,
    int side,
    double sr,
    const NurbsSurface& surf,
    const std::vector<double>& un,
    const std::vector<double>& tn,
    int first_u,
    int nu
) {
    const int nv = static_cast<int>(tn.size()) - 1;
    double worst = 0.0;
    const int step_u = std::max(1, nu / 12);
    const int step_v = std::max(1, nv / 24);
    for (int a = 0; a < nu; a += step_u) {
        const size_t ga = static_cast<size_t>(first_u + a);
        for (int bq = 0; bq < nv; bq += step_v) {
            const size_t ub = static_cast<size_t>(bq);
            const double u = 0.5 * (un[ga] + un[ga + 1]);
            const double v = 0.5 * (tn[ub] + tn[ub + 1]);
            if (span_point_removed(
                    cuts,
                    first,
                    side,
                    u,
                    v
                ))
                continue;
            const std::array<double, 3> exact = exact_carried_offset(
                c,
                u,
                v,
                sr
            );
            worst = std::max(worst, norm(exact - v3(surf.point_at(u, v))));
        }
    }

    return worst;
}

/// Fit both offset sheet sides (+r and -r) and notched sub-strip halves within 4 * fit.
void fit_span_sheets(
    const Carried& c,
    const std::array<std::array<std::vector<double>, 2>, 2>* rim_splits,
    int quarters,
    double first,
    double major,
    double r,
    double from,
    double to,
    double speed,
    double fit,
    std::vector<Notch>& cuts,
    std::array<SpanSheet, 2>& sheets
) {
    constexpr std::string_view INVALID_SPLINE =
        "not built: brep_sweep::tumble: an envelope spline is not valid";
    double worst = 0.0;
    std::vector<double> shared_un;
    std::vector<double> shared_tn;
    std::vector<Carried::Frame> shared_frames;

    if (cuts.empty()) {
        init_span_parameter_grid(
            cuts,
            rim_splits,
            quarters,
            first,
            major,
            from,
            to,
            speed,
            -1,
            shared_un,
            shared_tn
        );
        refine_grid(
            c,
            {r, -r},
            fit,
            shared_un,
            shared_tn,
            true,
            shared_frames
        );
    }

    for (int side = 0; side < 2; ++side) {
        double sr = -r;
        if (side == 0)
            sr = r;
        std::vector<double> side_un;
        std::vector<double> side_tn;
        std::vector<Carried::Frame> side_frames;
        if (!cuts.empty()) {
            init_span_parameter_grid(
                cuts,
                rim_splits,
                quarters,
                first,
                major,
                from,
                to,
                speed,
                side,
                side_un,
                side_tn
            );
            const SpanRemovedSkip skip_fn{&cuts, first, side};
            refine_grid(
                c,
                {sr},
                fit,
                side_un,
                side_tn,
                true,
                side_frames,
                skip_fn
            );
            subdivide_notched_strip_u(
                c,
                cuts,
                side,
                quarters,
                first,
                side_tn,
                side_un,
                side_frames
            );
        }

        const std::vector<double>* un_ptr = &side_un;
        const std::vector<double>* tn_ptr = &side_tn;
        const std::vector<Carried::Frame>* frames_ptr = &side_frames;
        if (cuts.empty()) {
            un_ptr = &shared_un;
            tn_ptr = &shared_tn;
            frames_ptr = &shared_frames;
        }
        const std::vector<double>& un = *un_ptr;
        const std::vector<double>& tn = *tn_ptr;
        const std::vector<Carried::Frame>& frames = *frames_ptr;

        const int na = static_cast<int>(un.size()) - 1;
        std::vector<int> starts;
        for (int a = 0; a <= na; ++a) {
            if (std::abs(std::remainder(un[static_cast<size_t>(a)] - first, 2.0 * PI / quarters)) <
                1e-12)
                starts.push_back(a);
        }

        const std::vector<std::array<NurbsCurve, 3>> along = build_longitudinal_hermite_curves(
            frames,
            tn,
            na,
            true,
            sr,
            INVALID_SPLINE
        );
        SpanSheet& sheet = sheets[static_cast<size_t>(side)];
        const int cvs = along[0][0].cv_count();

        for (int q = 0; q < quarters; ++q) {
            const int st = starts[static_cast<size_t>(q)];
            const int nu = starts[static_cast<size_t>(q + 1)] - st;
            std::array<NurbsCurve, 2> rim;
            NurbsSurface surf = build_tensor_quintic_surface(
                along,
                un,
                st,
                nu,
                cvs,
                INVALID_SPLINE,
                rim
            );
            worst = std::max(
                worst,
                measure_strip_midpoint_deviation(
                    c,
                    cuts,
                    first,
                    side,
                    sr,
                    surf,
                    un,
                    tn,
                    st,
                    nu
                )
            );
            sheet.patch.push_back(std::move(surf));
            sheet.rail.push_back(along[static_cast<size_t>(st)][0]);
            sheet.rim.push_back(std::move(rim));

            for (Notch& notch : cuts) {
                if (notch.side == side &&
                    notch.a[0][0] > un[static_cast<size_t>(st)] &&
                    notch.a[0][0] < un[static_cast<size_t>(st + nu)]) {
                    const int g = static_cast<int>(
                        std::find(un.begin(), un.end(), notch.a[0][0]) - un.begin()
                    );
                    notch.line = along[static_cast<size_t>(g)][0];
                    std::array<NurbsCurve, 2> unused;
                    NurbsSurface h0 = build_tensor_quintic_surface(
                        along,
                        un,
                        st,
                        g - st,
                        cvs,
                        INVALID_SPLINE,
                        unused
                    );
                    worst = std::max(
                        worst,
                        measure_strip_midpoint_deviation(
                            c,
                            cuts,
                            first,
                            side,
                            sr,
                            h0,
                            un,
                            tn,
                            st,
                            g - st
                        )
                    );
                    NurbsSurface h1 = build_tensor_quintic_surface(
                        along,
                        un,
                        g,
                        st + nu - g,
                        cvs,
                        INVALID_SPLINE,
                        unused
                    );
                    worst = std::max(
                        worst,
                        measure_strip_midpoint_deviation(
                            c,
                            cuts,
                            first,
                            side,
                            sr,
                            h1,
                            un,
                            tn,
                            g,
                            st + nu - g
                        )
                    );
                    notch.half = {std::move(h0), std::move(h1)};
                }
            }
        }
    }

    require(
        worst <= 4.0 * fit,
        "not built: brep_sweep::tumble: the envelope did not fit a spline within the tolerance"
    );
}

/// Evaluate end-torus UV coordinates at angle u and tube angle w relative to strip base first.
Point eval_span_cap_uv_lift(
    const Carried& c,
    const std::array<std::vector<double>, 2>& turn,
    const std::array<std::array<double, 3>, 2>& axis,
    const double ends[2],
    double first,
    int steps,
    int e,
    double u,
    double w
) {
    const size_t ue = static_cast<size_t>(e);
    const std::array<std::array<double, 3>, 4> d = c.derivatives(u, ends[e]);
    const std::array<double, 3> nn = cross(d[1], d[2]);
    const int slot =
        std::clamp(static_cast<int>(std::lround((u - first) / (2.0 * PI) * steps)), 0, steps);
    const double near_v = turn[ue][static_cast<size_t>(slot)];
    const double v = std::atan2(dot(nn, axis[ue]), dot(nn, d[3]));
    double signed_w = w;
    if (e == 0)
        signed_w = -w;
    return Point(u - first, near_v + std::remainder(v - near_v, 2.0 * PI) + signed_w, 0.0);
}

/// Evaluate end-torus UV coordinates on rim side (0 for w = 0, 1 for w = PI) at angle u.
Point eval_span_cap_uv(
    const Carried& c,
    const std::array<std::vector<double>, 2>& turn,
    const std::array<std::array<double, 3>, 2>& axis,
    const double ends[2],
    double first,
    int steps,
    int e,
    int side,
    double u
) {
    double w = PI;
    if (side == 0)
        w = 0.0;
    return eval_span_cap_uv_lift(
        c,
        turn,
        axis,
        ends,
        first,
        steps,
        e,
        u,
        w
    );
}

/// Populate rim edge links for one strip (side, q, e), splitting around notches or extra splits.
void build_span_strip_rim_links(
    BRep& b,
    const Carried& c,
    const SpanSheet& sheet,
    const Notch* parted_notch,
    const std::array<std::array<std::vector<double>, 2>, 2>* rim_splits,
    const std::vector<std::array<int, 2>>& side_vertices,
    int side,
    int q,
    int quarters,
    int e,
    double first,
    double r,
    const double ends[2],
    double tolerance,
    std::vector<SpanRimLink>& links_out
) {
    const size_t uq = static_cast<size_t>(q);
    const size_t next_q = static_cast<size_t>((q + 1) % quarters);
    const int curve = b.add_curve_3d(Curve(sheet.rim[uq][static_cast<size_t>(e)]));
    const double q0 = first + 2.0 * PI * q / quarters;
    const double q1 = first + 2.0 * PI * (q + 1) / quarters;
    const int v_start = side_vertices[uq][static_cast<size_t>(e)];
    const int v_end = side_vertices[next_q][static_cast<size_t>(e)];

    if (parted_notch != nullptr && parted_notch->end != e) {
        const double us = parted_notch->a[0][0];
        const int e0 = b.add_edge(
            curve,
            v_start,
            parted_notch->vf,
            tolerance,
            {q0, us}
        );
        const int e1 = b.add_edge(
            curve,
            parted_notch->vf,
            v_end,
            tolerance,
            {us, q1}
        );
        links_out.push_back({e0, q0, us, nullptr});
        links_out.push_back({e1, us, q1, nullptr});
        return;
    }

    if (parted_notch != nullptr && parted_notch->end == e) {
        const Notch* n = parted_notch;
        const double us = n->a[0][0];
        const bool up = n->ua < n->uw;
        if (!n->crossed) {
            const double lo = std::min(n->ua, n->uw);
            const double hi = std::max(n->ua, n->uw);
            int v_lo = n->vw;
            int v_hi = n->vq;
            if (up) {
                v_lo = n->vq;
                v_hi = n->vw;
            }
            const int e0 = b.add_edge(
                curve,
                v_start,
                v_lo,
                tolerance,
                {q0, lo}
            );
            const int e1 = b.add_edge(
                curve,
                v_hi,
                v_end,
                tolerance,
                {hi, q1}
            );
            links_out.push_back({e0, q0, lo, nullptr});
            links_out.push_back({-1, lo, hi, n});
            links_out.push_back({e1, hi, q1, nullptr});
        } else if (up) {
            const int e0 = b.add_edge(
                curve,
                v_start,
                n->vq,
                tolerance,
                {q0, n->ua}
            );
            const int e1 = b.add_edge(
                curve,
                n->vw,
                n->vr,
                tolerance,
                {n->uw, us}
            );
            const int e2 = b.add_edge(
                curve,
                n->vr,
                v_end,
                tolerance,
                {us, q1}
            );
            links_out.push_back({e0, q0, n->ua, nullptr});
            links_out.push_back({-1, n->ua, n->uw, n});
            links_out.push_back({e1, n->uw, us, nullptr});
            links_out.push_back({e2, us, q1, nullptr});
        } else {
            const int e0 = b.add_edge(
                curve,
                v_start,
                n->vr,
                tolerance,
                {q0, us}
            );
            const int e1 = b.add_edge(
                curve,
                n->vr,
                n->vw,
                tolerance,
                {us, n->uw}
            );
            const int e2 = b.add_edge(
                curve,
                n->vq,
                v_end,
                tolerance,
                {n->ua, q1}
            );
            links_out.push_back({e0, q0, us, nullptr});
            links_out.push_back({e1, us, n->uw, nullptr});
            links_out.push_back({-1, n->uw, n->ua, n});
            links_out.push_back({e2, n->ua, q1, nullptr});
        }
        return;
    }

    std::vector<double> extra;
    if (rim_splits != nullptr) {
        for (double us : (*rim_splits)[static_cast<size_t>(e)][static_cast<size_t>(side)]) {
            if (us > q0 + 1e-9 && us < q1 - 1e-9)
                extra.push_back(us);
        }
    }
    if (!extra.empty()) {
        std::sort(extra.begin(), extra.end());
        double sr = -r;
        if (side == 0)
            sr = r;
        double u_prev = q0;
        int v_prev = v_start;
        for (double us : extra) {
            const int vm =
                b.add_vertex(pt(exact_carried_offset(
                    c,
                    us,
                    ends[e],
                    sr
                )), tolerance);
            const int eid = b.add_edge(
                curve,
                v_prev,
                vm,
                tolerance,
                {u_prev, us}
            );
            links_out.push_back({eid, u_prev, us, nullptr});
            u_prev = us;
            v_prev = vm;
        }
        const int tail_id = b.add_edge(
            curve,
            v_prev,
            v_end,
            tolerance,
            {u_prev, q1}
        );
        links_out.push_back({tail_id, u_prev, q1, nullptr});
        return;
    }

    const int full_id = b.add_edge(
        curve,
        v_start,
        v_end,
        tolerance
    );
    links_out.push_back({full_id, q0, q1, nullptr});
}

/// Append oriented rim edge uses along strip (side, q, e) onto a patch or end-torus cap loop.
void walk_span_rim_uses(
    const Carried& c,
    const std::vector<SpanRimLink>& links,
    const std::array<std::vector<double>, 2>& turn,
    const std::array<std::array<double, 3>, 2>& axis,
    const double ends[2],
    double first,
    int steps,
    int side,
    int e,
    bool up,
    bool on_patch,
    std::vector<brep_make::Use>& loop
) {
    std::vector<brep_make::Use> uses;
    for (const SpanRimLink& link : links) {
        Point p0(link.u0, ends[e], 0.0);
        Point p1(link.u1, ends[e], 0.0);
        if (!on_patch) {
            p0 = eval_span_cap_uv(
                c,
                turn,
                axis,
                ends,
                first,
                steps,
                e,
                side,
                link.u0
            );
            p1 = eval_span_cap_uv(
                c,
                turn,
                axis,
                ends,
                first,
                steps,
                e,
                side,
                link.u1
            );
        }

        if (link.notch != nullptr) {
            const Notch* n = link.notch;
            if (!n->crossed) {
                BRepOrientation cut_ori = R;
                if (n->ua < n->uw)
                    cut_ori = F;
                uses.push_back({n->cut, cut_ori, p0, p1, false});
            } else {
                const Point pm = eval_span_cap_uv_lift(
                    c,
                    turn,
                    axis,
                    ends,
                    first,
                    steps,
                    e,
                    n->uk_cap,
                    n->wk
                );
                if (n->ua < n->uw) {
                    uses.push_back({n->cut, F, p0, pm, false});
                    uses.push_back({n->cut2, F, pm, p1, false});
                } else {
                    uses.push_back({n->cut2, R, p0, pm, false});
                    uses.push_back({n->cut, R, pm, p1, false});
                }
            }
        } else {
            uses.push_back({link.edge, F, p0, p1, on_patch});
        }
    }

    if (!up)
        uses = turned(uses);
    loop.insert(loop.end(), uses.begin(), uses.end());
}

/// Build one linear patch-UV edge use for rim segment index i on strip end end_idx.
brep_make::Use make_span_patch_rim_piece(
    const std::array<std::vector<SpanRimLink>, 2>& strip_rim,
    const double ends[2],
    int end_idx,
    size_t i,
    bool forward
) {
    const SpanRimLink& link = strip_rim[static_cast<size_t>(end_idx)][i];
    const Point x(link.u0, ends[end_idx], 0.0);
    const Point y(link.u1, ends[end_idx], 0.0);
    if (forward)
        return {link.edge, F, x, y, true};

    return {link.edge, R, y, x, true};
}

/// Emit the two (or three when crossed) parted sub-strip faces around swallowtail notch n.
void append_notched_strip_faces(
    BRep& b,
    const Notch& n,
    const std::array<std::vector<SpanRimLink>, 2>& strip_rim,
    int left_rail,
    int right_rail,
    int side,
    const Point& a0,
    const Point& a1,
    const Point& c0,
    const Point& c1,
    const double ends[2],
    double tolerance,
    std::vector<BRepRef>& faces
) {
    const int e = n.end;
    const bool rising = n.ua < n.uw;
    const double us = n.a[0][0];
    const Point swallow(us, n.a[0][1], 0.0);
    const Point inner(n.b.back()[0], n.b.back()[1], 0.0);
    const Point far_pt(us, ends[1 - e], 0.0);
    const Point k_pt(us, n.tk, 0.0);
    const Point r_pt(us, ends[e], 0.0);
    const Point w_pt(n.uw, ends[e], 0.0);

    BRepOrientation slit2_ori = R;
    if (e == 1)
        slit2_ori = F;
    const brep_make::Use slit2_to_rim{n.slit2, slit2_ori, k_pt, r_pt, true};
    const std::vector<brep_make::Use> to_q = {
        {n.crease, F, swallow, Point(n.ua, ends[e], 0.0), false, &n.flat_a},
    };

    std::vector<brep_make::Use> to_w;
    if (n.crossed) {
        to_w = {
            {n.crease, F, swallow, inner, false, &n.flat_b},
            {n.cut, F, inner, k_pt, false, &n.flat_k0},
            slit2_to_rim,
        };
    } else {
        to_w = {
            {n.crease, F, swallow, inner, false, &n.flat_b},
            {n.cut, F, inner, w_pt, false, &n.flat_k},
        };
    }

    const std::vector<brep_make::Use>* low_ptr = &to_w;
    const std::vector<brep_make::Use>* high_ptr = &to_q;
    if (rising) {
        low_ptr = &to_q;
        high_ptr = &to_w;
    }

    size_t hi_piece = 2;
    if (n.crossed)
        hi_piece = 3;

    brep_make::Use slit{n.slit, F, swallow, far_pt, true};
    if (e == 1)
        slit = {n.slit, F, far_pt, swallow, true};

    const brep_make::Use left{left_rail, R, c0, a0, true};
    const brep_make::Use right{right_rail, F, a1, c1, true};

    std::vector<brep_make::Use> lower;
    std::vector<brep_make::Use> upper;
    if (e == 1) {
        lower = {left, make_span_patch_rim_piece(
            strip_rim,
            ends,
            0,
            0,
            true
        ), slit};
        lower.insert(lower.end(), low_ptr->begin(), low_ptr->end());
        lower.push_back(make_span_patch_rim_piece(
            strip_rim,
            ends,
            1,
            0,
            false
        ));

        upper = {right, make_span_patch_rim_piece(
            strip_rim,
            ends,
            1,
            hi_piece,
            false
        )};
        const std::vector<brep_make::Use> rev_high = turned(*high_ptr);
        upper.insert(upper.end(), rev_high.begin(), rev_high.end());
        upper.push_back(turned({slit})[0]);
        upper.push_back(make_span_patch_rim_piece(
            strip_rim,
            ends,
            0,
            1,
            true
        ));
    } else {
        lower = {left, make_span_patch_rim_piece(
            strip_rim,
            ends,
            0,
            0,
            true
        )};
        const std::vector<brep_make::Use> rev_low = turned(*low_ptr);
        lower.insert(lower.end(), rev_low.begin(), rev_low.end());
        lower.push_back(slit);
        lower.push_back(make_span_patch_rim_piece(
            strip_rim,
            ends,
            1,
            0,
            false
        ));

        upper = {right, make_span_patch_rim_piece(
            strip_rim,
            ends,
            1,
            1,
            false
        ), turned({slit})[0]};
        upper.insert(upper.end(), high_ptr->begin(), high_ptr->end());
        upper.push_back(make_span_patch_rim_piece(
            strip_rim,
            ends,
            0,
            hi_piece,
            true
        ));
    }

    if (side != 0) {
        lower = turned(lower);
        upper = turned(upper);
    }
    faces.push_back(brep_make::face(
        b,
        b.add_surface(Surface(n.half[0])),
        {lower},
        tolerance
    ));
    faces.push_back(brep_make::face(
        b,
        b.add_surface(Surface(n.half[1])),
        {upper},
        tolerance
    ));

    if (n.crossed) {
        std::vector<brep_make::Use> corner;
        if (rising) {
            if (e == 1) {
                corner = {
                    make_span_patch_rim_piece(
                        strip_rim,
                        ends,
                        1,
                        2,
                        false
                    ),
                    {n.cut2, R, w_pt, k_pt, false, &n.flat_k1},
                    slit2_to_rim,
                };
            } else {
                corner = {
                    make_span_patch_rim_piece(
                        strip_rim,
                        ends,
                        0,
                        2,
                        true
                    ),
                    turned({slit2_to_rim})[0],
                    {n.cut2, F, k_pt, w_pt, false, &n.flat_k1},
                };
            }
        } else {
            if (e == 1) {
                corner = {
                    make_span_patch_rim_piece(
                        strip_rim,
                        ends,
                        1,
                        1,
                        false
                    ),
                    turned({slit2_to_rim})[0],
                    {n.cut2, F, k_pt, w_pt, false, &n.flat_k1},
                };
            } else {
                corner = {
                    make_span_patch_rim_piece(
                        strip_rim,
                        ends,
                        0,
                        1,
                        true
                    ),
                    {n.cut2, R, w_pt, k_pt, false, &n.flat_k1},
                    slit2_to_rim,
                };
            }
        }

        size_t half_idx = 1;
        if (rising)
            half_idx = 0;
        NurbsSurface s_cor = n.half[half_idx];
        require(s_cor.trim(0, {std::min(n.uw, us), std::max(n.uw, us)}), FOLDED);
        require(s_cor.trim(1, {std::min(n.tk, ends[e]), std::max(n.tk, ends[e])}), FOLDED);
        if (side != 0)
            corner = turned(corner);
        faces.push_back(brep_make::face(
            b,
            b.add_surface(Surface(s_cor)),
            {corner},
            tolerance
        ));
    }
}

/// Assemble closed BRep solid from fitted SpanSheets, Notch curves, and end-torus caps.
BRep assemble_span_brep(
    const Carried& c,
    const std::array<SpanSheet, 2>& sheets,
    const std::array<std::array<std::vector<double>, 2>, 2>* rim_splits,
    int quarters,
    double first,
    double major,
    double r,
    double from,
    double to,
    double tolerance,
    std::vector<Notch>& cuts
) {
    const double ends[2] = {from, to};
    BRep b;
    b.name = "tumble";

    std::array<Surface, 2> cap;
    const int steps = 256 * quarters;
    std::array<std::vector<double>, 2> turn;
    std::array<std::array<double, 3>, 2> axis;
    for (int e = 0; e < 2; ++e) {
        const size_t ue = static_cast<size_t>(e);
        const std::array<std::array<double, 3>, 4> d = c.derivatives(first, ends[e]);
        axis[ue] = cross(d[3], d[1]) * (1.0 / major);
        cap[ue] = Surface::torus(
            pt(c.at_center(ends[e])),
            vec(axis[ue]),
            vec(d[3]),
            major,
            r
        );
        for (int i = 0; i <= steps; ++i) {
            const std::array<std::array<double, 3>, 4> di =
                c.derivatives(first + 2.0 * PI * i / steps, ends[e]);
            const std::array<double, 3> nn = cross(di[1], di[2]);
            const double v = std::atan2(dot(nn, axis[ue]), dot(nn, di[3]));
            if (i == 0)
                turn[ue].push_back(v);
            else
                turn[ue].push_back(turn[ue].back() + std::remainder(v - turn[ue].back(), 2.0 * PI));
        }
    }

    const size_t uquarters = static_cast<size_t>(quarters);
    std::vector<std::array<int, 2>> vertex[2];
    std::vector<int> rail[2];
    std::vector<int> arc[2];
    std::vector<std::array<std::vector<SpanRimLink>, 2>> rim[2];

    for (int side = 0; side < 2; ++side) {
        double sr = -r;
        if (side == 0)
            sr = r;
        vertex[side].resize(uquarters);
        rail[side].resize(uquarters);
        rim[side].resize(uquarters);
        for (int q = 0; q < quarters; ++q) {
            const double th = first + 2.0 * PI * q / quarters;
            for (int e = 0; e < 2; ++e) {
                vertex[side][static_cast<size_t>(q)][static_cast<size_t>(e)] =
                    b.add_vertex(pt(exact_carried_offset(
                        c,
                        th,
                        ends[e],
                        sr
                    )), tolerance);
            }
        }
    }
    arc[0].resize(uquarters);
    arc[1].resize(uquarters);

    for (Notch& notch : cuts) {
        double sr = -r;
        if (notch.side == 0)
            sr = r;
        notch.vq =
            b.add_vertex(pt(exact_carried_offset(
                c,
                notch.ua,
                ends[notch.end],
                sr
            )), tolerance);
        notch.vw =
            b.add_vertex(pt(exact_carried_offset(
                c,
                notch.uw,
                ends[notch.end],
                sr
            )), tolerance);
        notch.vs =
            b.add_vertex(pt(exact_carried_offset(
                c,
                notch.a[0][0],
                notch.a[0][1],
                sr
            )), tolerance);
        notch.crease = b.add_edge(
            b.add_curve_3d(Curve(notch.world_c)),
            notch.vs,
            notch.vq,
            tolerance
        );
        const int line_cid = b.add_curve_3d(Curve(notch.line));
        if (!notch.crossed) {
            notch.cut = b.add_edge(
                b.add_curve_3d(Curve(notch.world_k)),
                notch.vq,
                notch.vw,
                tolerance
            );
        } else {
            notch.vk = b.add_vertex(
                pt(exact_carried_offset(
                    c,
                    notch.a[0][0],
                    notch.tk,
                    sr
                )),
                tolerance
            );
            notch.vr = b.add_vertex(
                pt(exact_carried_offset(
                    c,
                    notch.a[0][0],
                    ends[notch.end],
                    sr
                )),
                tolerance
            );
            notch.cut = b.add_edge(
                b.add_curve_3d(Curve(notch.world_k0)),
                notch.vq,
                notch.vk,
                tolerance
            );
            notch.cut2 = b.add_edge(
                b.add_curve_3d(Curve(notch.world_k1)),
                notch.vk,
                notch.vw,
                tolerance
            );
            if (notch.end == 1)
                notch.slit2 = b.add_edge(
                    line_cid,
                    notch.vk,
                    notch.vr,
                    tolerance,
                    {notch.tk, to}
                );
            else
                notch.slit2 = b.add_edge(
                    line_cid,
                    notch.vr,
                    notch.vk,
                    tolerance,
                    {from, notch.tk}
                );
        }
        notch.vf = b.add_vertex(
            pt(exact_carried_offset(
                c,
                notch.a[0][0],
                ends[1 - notch.end],
                sr
            )),
            tolerance
        );
        if (notch.end == 1) {
            notch.slit =
                b.add_edge(
                    line_cid,
                    notch.vf,
                    notch.vs,
                    tolerance,
                    {from, notch.a[0][1]}
                );
        } else {
            notch.slit =
                b.add_edge(
                    line_cid,
                    notch.vs,
                    notch.vf,
                    tolerance,
                    {notch.a[0][1], to}
                );
        }
    }

    std::vector<const Notch*> parted[2];
    parted[0].assign(uquarters, nullptr);
    parted[1].assign(uquarters, nullptr);
    for (const Notch& notch : cuts) {
        const int q = static_cast<int>((notch.a[0][0] - first) / (2.0 * PI / quarters));
        require(
            q >= 0 && q < quarters && parted[notch.side][static_cast<size_t>(q)] == nullptr,
            FOLDED
        );
        const double q0 = first + 2.0 * PI * q / quarters;
        const double q1 = first + 2.0 * PI * (q + 1) / quarters;
        require(notch.ua > q0 && notch.ua < q1 && notch.uw > q0 && notch.uw < q1, FOLDED);
        parted[notch.side][static_cast<size_t>(q)] = &notch;
    }

    for (int side = 0; side < 2; ++side) {
        for (int q = 0; q < quarters; ++q) {
            const size_t uq = static_cast<size_t>(q);
            const int rcid = b.add_curve_3d(Curve(sheets[static_cast<size_t>(side)].rail[uq]));
            rail[side][uq] = b.add_edge(
                rcid,
                vertex[side][uq][0],
                vertex[side][uq][1],
                tolerance
            );
            for (int e = 0; e < 2; ++e) {
                build_span_strip_rim_links(
                    b,
                    c,
                    sheets[static_cast<size_t>(side)],
                    parted[side][uq],
                    rim_splits,
                    vertex[side],
                    side,
                    q,
                    quarters,
                    e,
                    first,
                    r,
                    ends,
                    tolerance,
                    rim[side][uq][static_cast<size_t>(e)]
                );
            }
        }
    }

    for (int q = 0; q < quarters; ++q) {
        const size_t uq = static_cast<size_t>(q);
        const double th = first + 2.0 * PI * q / quarters;
        for (int e = 0; e < 2; ++e) {
            const std::array<std::array<double, 3>, 4> d = c.derivatives(th, ends[e]);
            const std::array<double, 3> nn = cross(d[1], d[2]);
            const std::array<double, 3> n = nn * (1.0 / norm(nn));
            double away_sign = 1.0;
            if (e == 0)
                away_sign = -1.0;
            const std::array<double, 3> away = cross(n, d[1]) * (away_sign / norm(d[1]));
            const Curve arc_crv = Curve::circle(
                pt(d[0]),
                vec(n),
                vec(away),
                r,
                0.0,
                PI
            );
            arc[e][uq] = b.add_edge(
                b.add_curve_3d(arc_crv),
                vertex[0][uq][static_cast<size_t>(e)],
                vertex[1][uq][static_cast<size_t>(e)],
                tolerance
            );
        }
    }

    std::vector<BRepRef> faces;
    for (int q = 0; q < quarters; ++q) {
        const size_t uq = static_cast<size_t>(q);
        const size_t up_q = static_cast<size_t>((q + 1) % quarters);
        const double u0 = first + 2.0 * PI * q / quarters;
        const double u1 = first + 2.0 * PI * (q + 1) / quarters;
        const Point a0(u0, from, 0.0);
        const Point a1(u1, from, 0.0);
        const Point c1(u1, to, 0.0);
        const Point c0(u0, to, 0.0);
        std::vector<brep_make::Use> loop;

        for (int side = 0; side < 2; ++side) {
            const Notch* n = parted[side][uq];
            if (n == nullptr) {
                loop.clear();
                walk_span_rim_uses(
                    c,
                    rim[side][uq][0],
                    turn,
                    axis,
                    ends,
                    first,
                    steps,
                    side,
                    0,
                    true,
                    true,
                    loop
                );
                loop.push_back({rail[side][up_q], F, a1, c1, true});
                walk_span_rim_uses(
                    c,
                    rim[side][uq][1],
                    turn,
                    axis,
                    ends,
                    first,
                    steps,
                    side,
                    1,
                    false,
                    true,
                    loop
                );
                loop.push_back({rail[side][uq], R, c0, a0, true});
                if (side != 0)
                    loop = turned(loop);
                const NurbsSurface& patch_s = sheets[static_cast<size_t>(side)].patch[uq];
                faces.push_back(brep_make::face(
                    b,
                    b.add_surface(Surface(patch_s)),
                    {loop},
                    tolerance
                ));
                continue;
            }

            append_notched_strip_faces(
                b,
                *n,
                rim[side][uq],
                rail[side][uq],
                rail[side][up_q],
                side,
                a0,
                a1,
                c0,
                c1,
                ends,
                tolerance,
                faces
            );
        }

        loop.clear();
        walk_span_rim_uses(
            c,
            rim[1][uq][0],
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            0,
            true,
            false,
            loop
        );
        const Point cap0_u1_s1 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            1,
            u1
        );
        const Point cap0_u1_s0 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            0,
            u1
        );
        const Point cap0_u0_s0 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            0,
            u0
        );
        const Point cap0_u0_s1 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            1,
            u0
        );
        loop.push_back({arc[0][up_q], R, cap0_u1_s1, cap0_u1_s0, true});
        walk_span_rim_uses(
            c,
            rim[0][uq][0],
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            0,
            false,
            false,
            loop
        );
        loop.push_back({arc[0][uq], F, cap0_u0_s0, cap0_u0_s1, true});
        faces.push_back(brep_make::face(
            b,
            b.add_surface(cap[0]),
            {loop},
            tolerance
        ));

        loop.clear();
        walk_span_rim_uses(
            c,
            rim[0][uq][1],
            turn,
            axis,
            ends,
            first,
            steps,
            0,
            1,
            true,
            false,
            loop
        );
        const Point cap1_u1_s0 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            0,
            u1
        );
        const Point cap1_u1_s1 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            1,
            u1
        );
        const Point cap1_u0_s1 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            1,
            u0
        );
        const Point cap1_u0_s0 = eval_span_cap_uv(
            c,
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            0,
            u0
        );
        loop.push_back({arc[1][up_q], F, cap1_u1_s0, cap1_u1_s1, true});
        walk_span_rim_uses(
            c,
            rim[1][uq][1],
            turn,
            axis,
            ends,
            first,
            steps,
            1,
            1,
            false,
            false,
            loop
        );
        loop.push_back({arc[1][uq], R, cap1_u0_s1, cap1_u0_s0, true});
        faces.push_back(brep_make::face(
            b,
            b.add_surface(cap[1]),
            {loop},
            tolerance
        ));
    }

    brep_make::solid(b, faces, "The tumbled torus");
    return b;
}

/// Build single-span tumbled torus solid with optional fixed strip layout and extra rim splits.
BRep tumble_span(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance,
    int fixed_strips = 0,
    double fixed_first = 0.0,
    const std::array<std::array<std::vector<double>, 2>, 2>* rim_splits = nullptr
) {
    const double rho = 1.1 * r;
    const double delta = 0.2 * r;
    const double fit = 0.01 * tolerance;
    const double ends[2] = {from, to};

    double speed = 0.0;
    for (int i = 0; i < 64; ++i) {
        for (int j = 0; j <= 64; ++j) {
            const std::array<std::array<double, 3>, 4> d =
                c.derivatives(2.0 * PI * i / 64.0, from + (to - from) * j / 64.0);
            speed = std::max(speed, norm(d[2]));
        }
    }
    speed *= 1.05;

    for (int i = 0; i < 256; ++i) {
        for (int e = 0; e < 2; ++e) {
            require(
                c.frame(2.0 * PI * i / 256.0, ends[e], 0).area > 1e-6 * major * speed,
                "not built: brep_sweep::tumble: a point of the torus's center circle moves along "
                "the circle, so the swept envelope has a singular point"
            );
        }
    }

    std::vector<Notch> cuts;
    try {
        for (int e = 0; e < 2; ++e) {
            for (int side = 0; side < 2; ++side) {
                const std::vector<Notch> found = notches(
                    c,
                    r,
                    e,
                    side,
                    from,
                    to,
                    fit
                );
                for (const Notch& notch : found)
                    cuts.push_back(notch);
            }
        }
    } catch (const std::runtime_error& err) {
        if (fixed_strips == 0 && std::string(err.what()).rfind(FOLDED, 0) == 0) {
            return tumble_lenses(
                c,
                major,
                r,
                from,
                to,
                speed,
                tolerance
            );
        }
        throw;
    }

    int quarters = fixed_strips;
    double first = fixed_first;
    if (quarters <= 0)
        require(pick_strips(cuts, quarters, first), FOLDED);

    std::vector<std::array<double, 3>> feet;
    std::vector<double> reach;
    prepare_span_notches(
        c,
        r,
        ends,
        first,
        cuts,
        feet,
        reach
    );

    const int nth = std::max(16, static_cast<int>(std::ceil(2.0 * PI * major / delta)));
    const int nt = std::max(4, static_cast<int>(std::ceil(speed * (to - from) / delta)));
    require(
        static_cast<double>(nth) * nt < 6e6,
        "not built: brep_sweep::tumble cannot verify so thin a tube over so long a path"
    );

    verify_span_curvature_regularity(
        c,
        cuts,
        first,
        major,
        r,
        from,
        to,
        speed,
        nth,
        nt
    );
    verify_span_spatial_reach(
        c,
        cuts,
        feet,
        reach,
        first,
        major,
        r,
        rho,
        from,
        to,
        speed,
        nth,
        nt
    );

    std::array<SpanSheet, 2> sheets;
    fit_span_sheets(
        c,
        rim_splits,
        quarters,
        first,
        major,
        r,
        from,
        to,
        speed,
        fit,
        cuts,
        sheets
    );

    return assemble_span_brep(
        c,
        sheets,
        rim_splits,
        quarters,
        first,
        major,
        r,
        from,
        to,
        tolerance,
        cuts
    );
}

/// Map or copy vertex i from src into combined welding BRep all.
int map_weld_vertex(
    BRep& all,
    const BRep& src,
    std::map<int, int>& vertices,
    int i
) {
    if (!vertices.count(i))
        vertices[i] = all.add_vertex(src.m_vertices[i].point, src.m_vertices[i].tolerance);
    return vertices[i];
}

/// Append chosen faces and their referenced geometry from src into all, recording orientations.
void append_spliced_faces(
    BRep& all,
    const BRep& src,
    const std::vector<int>& chosen,
    std::vector<BRepOrientation>& face_ori
) {
    std::map<int, int> surfaces;
    std::map<int, int> vertices;
    std::map<int, int> edges;
    for (int f : chosen) {
        const BRepFace& face = src.m_faces.at(static_cast<size_t>(f));
        if (!surfaces.count(face.surface_index))
            surfaces[face.surface_index] = all.add_surface(src.m_surfaces[face.surface_index]);
        const int si = surfaces[face.surface_index];

        std::vector<BRepRef> wires;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : src.m_wires[w.index].edges) {
                const BRepEdge& e = src.m_edges[r.index];
                if (!edges.count(r.index)) {
                    int c3d = -1;
                    if (!e.degenerated)
                        c3d = all.add_curve_3d(src.m_curves_3d[e.curve_3d_index]);
                    const int vs = map_weld_vertex(
                        all,
                        src,
                        vertices,
                        e.start_vertex
                    );
                    const int ve = map_weld_vertex(
                        all,
                        src,
                        vertices,
                        e.end_vertex
                    );
                    edges[r.index] = all.add_edge(
                        c3d,
                        vs,
                        ve,
                        e.tolerance,
                        e.range
                    );
                }
                for (const BRepCurveOnSurface& pc : e.pcurves) {
                    if (pc.surface_index == face.surface_index) {
                        const int c2_1 = all.add_curve_2d(src.m_curves_2d[pc.curve_2d_index]);
                        int c2_2 = -1;
                        if (pc.curve_2d_index_2 >= 0)
                            c2_2 = all.add_curve_2d(src.m_curves_2d[pc.curve_2d_index_2]);
                        all.add_pcurve(
                            edges[r.index],
                            si,
                            c2_1,
                            c2_2,
                            pc.range,
                            pc.range_2
                        );
                    }
                }
                refs.push_back({edges[r.index], r.orientation});
            }
            wires.push_back({all.add_wire(refs), w.orientation});
        }
        all.add_face(si, wires, face.tolerance);
        face_ori.push_back(src.face_orientation(f));
    }
}

/// Linearly mapped UV guess callback for true_pcurve reparameterization in weld_spliced.
struct WeldPcurveGuess {
    const Curve2d* old_curve = nullptr; // Original 2D pcurve on the dropped edge.
    double w0 = 0.0; // Kept world curve start parameter.
    double w1 = 1.0; // Kept world curve end parameter.
    double o0 = 0.0; // Dropped pcurve start parameter.
    double o1 = 1.0; // Dropped pcurve end parameter.
    int way = 0; // 0 for same orientation, 1 for opposite orientation.

    /// Evaluate mapped UV guess on old_curve at kept world parameter t.
    Point operator()(double t) const {
        const double f = (t - w0) / (w1 - w0);
        double param = o0 + (o1 - o0) * f;
        if (way != 0)
            param = o1 - (o1 - o0) * f;
        return old_curve->point_at(param);
    }
};

/// Merge coincident vertices and edges in all within vtol and reparameterize dropped pcurves.
void merge_spliced_edges(
    BRep& all,
    double vtol,
    std::vector<int>& ekept,
    std::vector<bool>& against
) {
    const int nv = all.vertex_count();
    const int ne = all.edge_count();
    std::vector<int> vkept(static_cast<size_t>(nv));
    for (int i = 0; i < nv; ++i) {
        const size_t ui = static_cast<size_t>(i);
        vkept[ui] = i;
        for (int k = 0; k < i && vkept[ui] == i; ++k) {
            const size_t uk = static_cast<size_t>(k);
            if (vkept[uk] == k &&
                all.m_vertices[k].point.distance(all.m_vertices[i].point) <= vtol)
                vkept[ui] = k;
        }
    }
    for (BRepEdge& e : all.m_edges) {
        e.start_vertex = vkept[static_cast<size_t>(e.start_vertex)];
        e.end_vertex = vkept[static_cast<size_t>(e.end_vertex)];
    }

    ekept.resize(static_cast<size_t>(ne));
    against.assign(static_cast<size_t>(ne), false);
    for (int j = 0; j < ne; ++j) {
        const size_t uj = static_cast<size_t>(j);
        ekept[uj] = j;
        const BRepEdge& ej = all.m_edges[j];
        if (ej.degenerated)
            continue;

        const Curve cj = all.edge_curve(j);
        const std::pair<double, double> sdom = cj.domain();
        for (int i = 0; i < j && ekept[uj] == j; ++i) {
            const BRepEdge& ei = all.m_edges[i];
            if (ekept[static_cast<size_t>(i)] != i || ei.degenerated)
                continue;

            const bool along =
                ei.start_vertex == ej.start_vertex && ei.end_vertex == ej.end_vertex;
            const bool back =
                ei.start_vertex == ej.end_vertex && ei.end_vertex == ej.start_vertex;
            if (!along && !back)
                continue;

            const Curve ci = all.edge_curve(i);
            const std::pair<double, double> tdom = ci.domain();
            for (int way = 0; way < 2; ++way) {
                if (way == 0 && !along)
                    continue;
                if (way != 0 && !back)
                    continue;

                bool alike = true;
                bool on = true;
                double ahead = 0.0;
                for (double f : {0.21, 0.5, 0.83}) {
                    const double s = sdom.first + (sdom.second - sdom.first) * f;
                    const Point p = cj.point_at(s);
                    double t_prop = tdom.first + (tdom.second - tdom.first) * f;
                    if (way != 0)
                        t_prop = tdom.second - (tdom.second - tdom.first) * f;
                    alike = alike && p.distance(ci.point_at(t_prop)) <= vtol;
                    const double t =
                        std::clamp(ci.closest_parameter(p), tdom.first, tdom.second);
                    on = on && p.distance(ci.point_at(t)) <= vtol;
                    ahead += cj.tangent_at(s).dot(ci.tangent_at(t));
                }
                if (!alike && !(on && (ahead > 0.0) == (way == 0)))
                    continue;

                ekept[uj] = i;
                against[uj] = way == 1;
                const Curve world = all.edge_curve(i);
                const std::pair<double, double> wdom = world.domain();
                for (BRepCurveOnSurface& pc : all.m_edges[j].pcurves) {
                    const Surface& s_surf = all.m_surfaces[pc.surface_index];
                    int slot_count = 1;
                    if (pc.curve_2d_index_2 >= 0)
                        slot_count = 2;
                    for (int sec = 0; sec < slot_count; ++sec) {
                        Curve2d old = all.pcurve(pc, sec != 0);
                        Curve2d made;
                        if (alike) {
                            made = old;
                            if (way == 1)
                                made.reverse();
                        } else {
                            const std::pair<double, double> odom = old.domain();
                            double dev = 0.0;
                            const WeldPcurveGuess guess{
                                &old,
                                wdom.first,
                                wdom.second,
                                odom.first,
                                odom.second,
                                way,
                            };
                            made = true_pcurve(
                                s_surf,
                                world,
                                guess,
                                dev
                            );
                            require(dev <= vtol, THROUGH);
                        }
                        const int new_c2 = all.add_curve_2d(made);
                        if (sec != 0) {
                            pc.curve_2d_index_2 = new_c2;
                            pc.range_2 = {0.0, 0.0};
                        } else {
                            pc.curve_2d_index = new_c2;
                            pc.range = {0.0, 0.0};
                        }
                    }
                    if (way == 1 && pc.curve_2d_index_2 >= 0)
                        std::swap(pc.curve_2d_index, pc.curve_2d_index_2);
                }
                break;
            }
        }
    }
}

/// Descending volume comparator sorting welded shell components outer-first.
struct ShellVolumeGreater {

    /// Return true when shell component x encloses strictly larger signed volume than y.
    bool operator()(
        const std::pair<double, std::vector<BRepRef>>& x,
        const std::pair<double, std::vector<BRepRef>>& y
    ) const {
        return x.first > y.first;
    }
};

/// Weld selected end-union faces and middle-span envelope faces into a closed multi-shell solid.
BRep weld_spliced(
    const BRep& lr,
    const std::vector<int>& lr_faces,
    const BRep& mid,
    const std::vector<int>& mid_faces,
    double tolerance
) {
    BRep all;
    std::vector<BRepOrientation> face_ori;
    append_spliced_faces(
        all,
        lr,
        lr_faces,
        face_ori
    );
    append_spliced_faces(
        all,
        mid,
        mid_faces,
        face_ori
    );

    const int nf = all.face_count();
    const double vtol = std::max(tolerance, 1e-6);
    std::vector<int> ekept;
    std::vector<bool> against;
    merge_spliced_edges(
        all,
        vtol,
        ekept,
        against
    );

    BRep b;
    b.name = "tumble";
    std::map<int, int> vertices;
    std::map<int, int> edges;
    std::vector<std::vector<std::pair<int, BRepOrientation>>> uses;

    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = all.m_faces[f];
        const int si = b.add_surface(all.m_surfaces[face.surface_index]);
        std::vector<BRepRef> wires;
        std::map<int, std::array<int, 2>> slots;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : all.m_wires[w.index].edges) {
                const int keep = ekept[static_cast<size_t>(r.index)];
                const BRepEdge& e = all.m_edges[keep];
                for (int v : {e.start_vertex, e.end_vertex}) {
                    if (!vertices.count(v)) {
                        const BRepVertex& sv = all.m_vertices[v];
                        vertices[v] = b.add_vertex(sv.point, sv.tolerance);
                    }
                }
                if (!edges.count(keep)) {
                    int c3d = -1;
                    if (!e.degenerated)
                        c3d = b.add_curve_3d(all.m_curves_3d[e.curve_3d_index]);
                    edges[keep] = b.add_edge(
                        c3d,
                        vertices[e.start_vertex],
                        vertices[e.end_vertex],
                        e.tolerance,
                        e.range
                    );
                    uses.emplace_back();
                }

                BRepOrientation o = r.orientation;
                if (against[static_cast<size_t>(r.index)])
                    o = brep_reverse(r.orientation);
                const BRepOrientation in_face = brep_compose(w.orientation, o);

                for (const BRepCurveOnSurface& pc : all.m_edges[r.index].pcurves) {
                    if (pc.surface_index == face.surface_index) {
                        const bool sec = pc.curve_2d_index_2 >= 0 && in_face == R;
                        size_t slot_idx = 1;
                        if (in_face == F)
                            slot_idx = 0;
                        const std::array<int, 2> empty_pair{-1, -1};
                        std::array<int, 2>& pair_slot =
                            slots.try_emplace(edges[keep], empty_pair).first->second;
                        pair_slot[slot_idx] = b.add_curve_2d(all.pcurve(pc, sec));
                    }
                }

                const BRepOrientation mat_ori =
                    brep_compose(face_ori[static_cast<size_t>(f)], in_face);
                uses[static_cast<size_t>(edges[keep])].push_back({f, mat_ori});
                refs.push_back({edges[keep], o});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }

        for (const std::pair<const int, std::array<int, 2>>& entry : slots) {
            const std::array<int, 2>& slot = entry.second;
            if (slot[0] >= 0 && slot[1] >= 0) {
                b.add_pcurve(
                    entry.first,
                    si,
                    slot[0],
                    slot[1]
                );
            } else {
                b.add_pcurve(entry.first, si, std::max(slot[0], slot[1]));
            }
        }
        b.add_face(si, wires, face.tolerance);
    }

    for (size_t e = 0; e < uses.size(); ++e) {
        if (!b.m_edges[e].degenerated)
            require(uses[e].size() == 2 && uses[e][0].second != uses[e][1].second, THROUGH);
    }

    std::vector<int> seen(static_cast<size_t>(nf), 0);
    std::vector<std::pair<double, std::vector<BRepRef>>> comps;
    for (int f0 = 0; f0 < nf; ++f0) {
        if (seen[static_cast<size_t>(f0)] != 0)
            continue;
        std::vector<int> q{f0};
        seen[static_cast<size_t>(f0)] = 1;
        for (size_t qi = 0; qi < q.size(); ++qi) {
            for (size_t e = 0; e < uses.size(); ++e) {
                if (!b.m_edges[e].degenerated &&
                    (uses[e][0].first == q[qi] || uses[e][1].first == q[qi])) {
                    int other = uses[e][0].first;
                    if (other == q[qi])
                        other = uses[e][1].first;
                    if (seen[static_cast<size_t>(other)] == 0) {
                        seen[static_cast<size_t>(other)] = 1;
                        q.push_back(other);
                    }
                }
            }
        }

        std::vector<BRepRef> refs;
        for (int f : q)
            refs.push_back({f, face_ori[static_cast<size_t>(f)]});
        BRep tmp = b;
        tmp.m_shells.clear();
        tmp.m_solids.clear();
        tmp.add_solid({{tmp.add_shell(refs), F}});
        double vol = brep_check::solid_volume(tmp);
        if (!std::isfinite(vol))
            vol = tmp.volume_exact(1e-5);
        comps.push_back({vol, std::move(refs)});
    }

    std::sort(comps.begin(), comps.end(), ShellVolumeGreater{});
    require(!comps.empty() && comps[0].first > 0.0, THROUGH);
    for (size_t i = 1; i < comps.size(); ++i)
        require(comps[i].first < 0.0, THROUGH);

    std::vector<BRepRef> shells;
    for (const std::pair<double, std::vector<BRepRef>>& comp : comps)
        shells.push_back({b.add_shell(comp.second), F});
    b.add_solid(shells);
    b.update_tolerances();
    brep_make::checked(b, "The tumbled torus");
    return b;
}

/// Return true when 8-segment spine chord distance between scan samples exceeds 3.5 * r.
bool spliced_samples_far_along(
    const Carried& c,
    double r,
    double from,
    double to,
    int i1,
    int j1,
    int i2,
    int j2,
    int nu,
    int ntc
) {
    const double ua = 2.0 * PI * i1 / nu;
    const double ub = ua + std::remainder(2.0 * PI * i2 / nu - ua, 2.0 * PI);
    const double ta = from + (to - from) * j1 / ntc;
    const double tb = from + (to - from) * j2 / ntc;
    double len = 0.0;
    std::array<double, 3> last = c.at(ua, ta);
    for (int s = 1; s <= 8; ++s) {
        const std::array<double, 3> nxt =
            c.at(ua + (ub - ua) * s / 8.0, ta + (tb - ta) * s / 8.0);
        len += norm(nxt - last);
        last = nxt;
    }

    return len >= 3.5 * r;
}

/// Require the spine circle at roll t to stay farther than reach from the spine over [ta, tb].
void require_spine_clear(
    const Carried& c,
    double reach,
    double t,
    double ta,
    double tb
) {
    std::vector<std::array<double, 3>> swept;
    for (int j = 0; j <= 48; ++j) {
        for (int k = 0; k < 72; ++k)
            swept.push_back(c.at(2.0 * PI * k / 72.0, ta + (tb - ta) * j / 48.0));
    }

    for (int i = 0; i < 72; ++i) {
        const std::array<double, 3> p = c.at(2.0 * PI * i / 72.0, t);
        for (const std::array<double, 3>& q : swept)
            require(norm(p - q) > reach, THROUGH);
    }
}

/// Whether an offset of the spine circle by r either way comes near a fold at roll t.
bool is_fold_near(const Carried& c, double r, double t) {
    const std::array<double, 3> wa = c.a.axis * c.a.rate;
    const std::array<double, 3> wb = c.b.axis * c.b.rate;
    const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
    const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
    for (int i = 0; i < 72; ++i) {
        const Carried::Curv cv = c.curvatures(
            2.0 * PI * i / 72.0,
            ma,
            mb,
            wa,
            wb
        );
        if (regular(cv, r) <= 1e-2 || regular(cv, -r) <= 1e-2)
            return true;
    }

    return false;
}

/// Select safe interior roll split times (t1, t2) separating overlapping end spans.
std::pair<double, double> find_spliced_split_times(
    const Carried& c,
    double r,
    double from,
    double to,
    double speed
) {
    constexpr int NSCAN_U = 72;
    constexpr int NSCAN_T = 96;
    std::vector<std::array<double, 3>> grid(static_cast<size_t>(NSCAN_T + 1) * NSCAN_U);
    double t_left = from;
    double t_right = to;

    for (int j = 0; j <= NSCAN_T; ++j) {
        const double t = from + (to - from) * j / NSCAN_T;
        for (int i = 0; i < NSCAN_U; ++i)
            grid[static_cast<size_t>(j) * NSCAN_U + static_cast<size_t>(i)] =
                c.at(2.0 * PI * i / NSCAN_U, t);
        if (is_fold_near(c, r, t)) {
            if (t < 0.5 * (from + to))
                t_left = std::max(t_left, t);
            else
                t_right = std::min(t_right, t);
        }
    }

    bool any_distant = false;
    for (int j1 = 0; j1 <= NSCAN_T; ++j1) {
        for (int j2 = j1 + 2; j2 <= NSCAN_T; ++j2) {
            bool hit = false;
            for (int i1 = 0; i1 < NSCAN_U && !hit; ++i1) {
                const std::array<double, 3>& p =
                    grid[static_cast<size_t>(j1) * NSCAN_U + static_cast<size_t>(i1)];
                for (int i2 = 0; i2 < NSCAN_U; ++i2) {
                    const std::array<double, 3> d =
                        p - grid[static_cast<size_t>(j2) * NSCAN_U + static_cast<size_t>(i2)];
                    if (dot(d, d) < (2.2 * r) * (2.2 * r) &&
                        spliced_samples_far_along(
                            c,
                            r,
                            from,
                            to,
                            i1,
                            j1,
                            i2,
                            j2,
                            NSCAN_U,
                            NSCAN_T
                        )) {
                        hit = true;
                        break;
                    }
                }
            }
            if (hit) {
                any_distant = true;
                const double tj1 = from + (to - from) * j1 / NSCAN_T;
                const double tj2 = from + (to - from) * j2 / NSCAN_T;
                if (tj1 < 0.5 * (from + to))
                    t_left = std::max(t_left, tj1);
                if (tj2 > 0.5 * (from + to))
                    t_right = std::min(t_right, tj2);
            }
        }
    }
    require(any_distant, THROUGH);

    const double margin = std::max(3.5 * r / speed, 0.05 * (to - from));
    const double t1 = std::min(from + 0.42 * (to - from), t_left + margin);
    const double t2 = std::max(to - 0.42 * (to - from), t_right - margin);
    require(t2 - t1 > 0.1 * (to - from), THROUGH);

    require_spine_clear(
        c,
        2.2 * r,
        t1,
        t2,
        to
    );
    require_spine_clear(
        c,
        2.2 * r,
        t2,
        from,
        t1
    );
    return {t1, t2};
}

/// Build an end-overlapping long roll by uniting end spans and welding the untouched middle span.
BRep tumble_spliced(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    const double fit = 0.01 * tolerance;
    double speed = 0.0;
    for (int i = 0; i < 64; ++i) {
        for (int j = 0; j <= 64; ++j) {
            const std::array<std::array<double, 3>, 4> d =
                c.derivatives(2.0 * PI * i / 64.0, from + (to - from) * j / 64.0);
            speed = std::max(speed, norm(d[2]));
        }
    }
    speed = std::max(speed * 1.05, 1e-6);

    const std::pair<double, double> split_t = find_spliced_split_times(
        c,
        r,
        from,
        to,
        speed
    );
    const double t1 = split_t.first;
    const double t2 = split_t.second;

    std::vector<Notch> left_cuts;
    std::vector<Notch> right_cuts;
    std::vector<Notch> all_cuts;
    for (int side = 0; side < 2; ++side) {
        require(notches(
            c,
            r,
            1,
            side,
            from,
            t1,
            fit
        ).empty(), FOLDED);
        require(notches(
            c,
            r,
            0,
            side,
            t2,
            to,
            fit
        ).empty(), FOLDED);
        for (const Notch& n : notches(
            c,
            r,
            0,
            side,
            from,
            t1,
            fit
        )) {
            left_cuts.push_back(n);
            all_cuts.push_back(n);
        }
        for (const Notch& n : notches(
            c,
            r,
            1,
            side,
            t2,
            to,
            fit
        )) {
            right_cuts.push_back(n);
            all_cuts.push_back(n);
        }
    }

    int strips = 4;
    double first = 0.0;
    require(pick_strips(all_cuts, strips, first), FOLDED);

    std::array<std::array<std::vector<double>, 2>, 2> mid_splits;
    for (const Notch& n : left_cuts)
        mid_splits[0][static_cast<size_t>(n.side)].push_back(
            n.a[0][0] - (n.ua - wind_angle_from(n.ua, first))
        );
    for (const Notch& n : right_cuts)
        mid_splits[1][static_cast<size_t>(n.side)].push_back(
            n.a[0][0] - (n.ua - wind_angle_from(n.ua, first))
        );

    const BRep left = tumble_span(
        c,
        major,
        r,
        from,
        t1,
        tolerance,
        strips,
        first
    );
    const BRep right = tumble_span(
        c,
        major,
        r,
        t2,
        to,
        tolerance,
        strips,
        first
    );
    const BRep mid = tumble_span(
        c,
        major,
        r,
        t1,
        t2,
        tolerance,
        strips,
        first,
        &mid_splits
    );

    bop::Report rep;
    const BRep lr = bop::apply(
        left,
        right,
        bop::Operation::Union,
        0.0,
        &rep
    );
    require(rep.failure.empty() && lr.is_solid(), THROUGH);

    const Point c1 = pt(c.at_center(t1));
    const Point c2 = pt(c.at_center(t2));
    const Point c_from = pt(c.at_center(from));
    const Point c_to = pt(c.at_center(to));
    require(
        c1.distance(c_from) > 1e-3 * r &&
            c1.distance(c_to) > 1e-3 * r &&
            c2.distance(c_from) > 1e-3 * r &&
            c2.distance(c_to) > 1e-3 * r,
        THROUGH
    );

    std::vector<int> lr_keep;
    std::vector<int> mid_keep;
    int dropped_caps = 0;
    for (int f = 0; f < lr.face_count(); ++f) {
        const Surface& s = lr.m_surfaces[lr.m_faces[f].surface_index];
        const bool is_interior_cap =
            s.kind() == Surface::Kind::Torus &&
            (s.origin().distance(c1) <= 1e-4 * r || s.origin().distance(c2) <= 1e-4 * r);
        if (is_interior_cap)
            ++dropped_caps;
        else
            lr_keep.push_back(f);
    }
    require(dropped_caps == 2 * strips, THROUGH);

    for (int f = 0; f < mid.face_count(); ++f) {
        if (mid.m_surfaces[mid.m_faces[f].surface_index].kind() == Surface::Kind::Nurbs)
            mid_keep.push_back(f);
    }
    require(static_cast<int>(mid_keep.size()) == 2 * strips, THROUGH);

    return weld_spliced(
        lr,
        lr_keep,
        mid,
        mid_keep,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// High-precision dense linear solver and crossed-umbilic crease solvers
// ═══════════════════════════════════════════════════════════════════════════

/// Solve an M x M dense linear system in augmented matrix m[M][M + 1] with partial pivoting.
template <int M>
bool solve_n(double m[M][M + 1], double x[M]) {
    for (int i = 0; i < M; ++i) {
        int p = i;
        for (int q = i + 1; q < M; ++q) {
            if (std::abs(m[q][i]) > std::abs(m[p][i]))
                p = q;
        }
        for (int z = 0; z <= M; ++z)
            std::swap(m[i][z], m[p][z]);
        if (!(std::abs(m[i][i]) > 1e-300))
            return false;
        for (int q = i + 1; q < M; ++q) {
            const double f = m[q][i] / m[i][i];
            for (int z = M; z >= i; --z)
                m[q][z] -= f * m[i][z];
        }
    }

    for (int i = M - 1; i >= 0; --i) {
        x[i] = m[i][M];
        for (int q = i + 1; q < M; ++q)
            x[i] -= m[i][q] * x[q];
        x[i] /= m[i][i];
    }

    return true;
}

/// Solve a 3 x 3 linear system in augmented matrix m[3][4].
bool solve3(double m[3][4], double x[3]) {
    return solve_n<3>(m, x);
}

/// Solve self-intersection crease midpoint and angle x[3] to 1e-12 step tolerance.
bool crease_exact(
    const Fold& fold,
    double rho,
    double x[3],
    double slope[3] = nullptr
) {
    for (int it = 0; it < 40; ++it) {
        const double e[2] = {std::cos(x[2]), std::sin(x[2])};
        const Carried::Frame fm = fold.c.frame(x[0], x[1], 1);
        std::array<std::array<double, 3>, 5> da{};
        std::array<std::array<double, 3>, 5> db{};
        const std::array<double, 3> gap =
            fold.offset(x[0] + rho * e[0], x[1] + rho * e[1], &db) -
            fold.offset(x[0] - rho * e[0], x[1] - rho * e[1], &da);
        const std::array<double, 3> rows[3] = {
            part(fm.s, 1, 0) * (1.0 / rho),
            part(fm.s, 0, 1) * (1.0 / rho),
            value(fm.n) * (1.0 / (rho * rho * rho)),
        };
        const std::array<double, 3> cols[4] = {
            db[0] - da[0],
            db[1] - da[1],
            (db[1] + da[1]) * (rho * e[0]) - (db[0] + da[0]) * (rho * e[1]),
            (db[0] + da[0]) * e[0] + (db[1] + da[1]) * e[1],
        };

        double m[3][4] = {};
        double step[3] = {};
        for (int i = 0; i < 3; ++i) {
            for (int k = 0; k < 3; ++k)
                m[i][k] = dot(rows[i], cols[k]);
            m[i][3] = dot(rows[i], gap * -1.0);
        }
        if (slope != nullptr) {
            double ms[3][4] = {};
            for (int i = 0; i < 3; ++i) {
                for (int k = 0; k < 3; ++k)
                    ms[i][k] = dot(rows[i], cols[k]);
                ms[i][3] = dot(rows[i], cols[3] * -1.0);
            }
            if (!solve3(ms, slope))
                return false;
        }
        if (!solve3(m, step))
            return false;

        for (int i = 0; i < 3; ++i)
            x[i] += step[i];
        const double step_sum = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
        if (step_sum < 1e-12)
            return true;
        if (!(step_sum < 1.0))
            return false;
    }

    const double c_ang = std::cos(x[2]);
    const double s_ang = std::sin(x[2]);
    const std::array<double, 3> diff =
        fold.offset(x[0] + rho * c_ang, x[1] + rho * s_ang) -
        fold.offset(x[0] - rho * c_ang, x[1] - rho * s_ang);
    return norm(diff) < 1e-12;
}

/// Refine swallowtail singularity point and angle x[3] to 1e-13 step tolerance.
bool swallowtail_exact(const Fold& fold, double x[3]) {
    double last = 1.0;
    for (int it = 0; it < 35; ++it) {
        double base[3] = {};
        double m[3][4] = {};
        double step[3] = {};
        fold.swallowtail_residual(x, base);
        for (int k = 0; k < 3; ++k) {
            double y[3] = {x[0], x[1], x[2]};
            double moved[3] = {};
            y[k] += 1e-6;
            fold.swallowtail_residual(y, moved);
            for (int i = 0; i < 3; ++i)
                m[i][k] = (moved[i] - base[i]) / 1e-6;
        }
        for (int i = 0; i < 3; ++i)
            m[i][3] = -base[i];
        if (!solve3(m, step))
            return false;

        last = std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]);
        if (!(last < 0.25))
            return false;
        for (int i = 0; i < 3; ++i)
            x[i] += step[i];
        if (last < 1e-13)
            return true;
    }

    double base[3] = {};
    fold.swallowtail_residual(x, base);
    return last < 1e-9 && std::abs(base[0]) + std::abs(base[1]) + std::abs(base[2]) < 1e-11;
}

// ═══════════════════════════════════════════════════════════════════════════
// Crossed-umbilic two-stage grid decomposition and BRep builder
// ═══════════════════════════════════════════════════════════════════════════

/// Arithmetic 2-vector wrapper used with the cubic-spline second-derivative solver.
struct Vec2Val {
    std::array<double, 2> v{}; // Two scalar coordinates.

    /// Scale both coordinates by f.
    Vec2Val operator*(double f) const {
        return {{v[0] * f, v[1] * f}};
    }

    /// Add two 2-vector wrappers component-wise.
    Vec2Val operator+(const Vec2Val& o) const {
        return {{v[0] + o.v[0], v[1] + o.v[1]}};
    }
};

/// Arithmetic 3-vector wrapper used with the cubic-spline second-derivative solver.
struct Vec3Val {
    std::array<double, 3> v{}; // Three scalar coordinates.

    /// Scale all three coordinates by f.
    Vec3Val operator*(double f) const {
        return {{v[0] * f, v[1] * f, v[2] * f}};
    }

    /// Add two 3-vector wrappers component-wise.
    Vec3Val operator+(const Vec3Val& o) const {
        return {{v[0] + o.v[0], v[1] + o.v[1], v[2] + o.v[2]}};
    }
};

/// Arithmetic 4-vector wrapper used with the cubic-spline second-derivative solver.
struct Vec4Val {
    std::array<double, 4> v{}; // Four scalar coordinates.

    /// Scale all four coordinates by f.
    Vec4Val operator*(double f) const {
        return {{v[0] * f, v[1] * f, v[2] * f, v[3] * f}};
    }

    /// Add two 4-vector wrappers component-wise.
    Vec4Val operator+(const Vec4Val& o) const {
        return {{v[0] + o.v[0], v[1] + o.v[1], v[2] + o.v[2], v[3] + o.v[3]}};
    }
};

/// Rigid torus pose sampled along roll parameter t for signed-distance queries.
struct CrossedPose {
    double t = 0.0; // Roll parameter of this torus pose.
    std::array<double, 3> c{}; // Torus center in world space.
    std::array<double, 3> x{}; // Carried local x axis.
    std::array<double, 3> y{}; // Carried local y axis.
    std::array<double, 3> z{}; // Carried torus symmetry axis.
};

/// Polar bridge chart specification around an interior umbilic point (ths, ts).
struct CrossedBridgeSpec {
    double ths = 0.0; // Umbilic major-circle angle theta.
    double ts = 0.0; // Umbilic roll parameter t.
    double s0 = 0.0; // Half-width of the polar bridge band in normal speed s.
    double phi_sign = 1.0; // Orientation sign of (phi, s) relative to outward normal.
    double phi_lo_0 = 0.0; // Initial lower surviving meridian angle at s = 0.
    double phi_hi_0 = 0.0; // Initial upper surviving meridian angle at s = 0.
    double du_umb = 0.0; // Characteristic theta half-width of the bridge oval.
    double dt_umb = 0.0; // Characteristic t half-width of the bridge oval.
    int v_corner[4] = {-1, -1, -1, -1}; // Four bridge corner vertex indices.
    double phi_corner[4] = {0.0, 0.0, 0.0, 0.0}; // Bridge phi angles at the four corners.
    int w_side[2] = {-1, -1}; // Witness side indices (0 or 1) on the low and high limbs.
    std::array<double, 2> w_uv[4] = {}; // Witness (theta, t) coordinates at the four corners.
};

/// End-torus coordinate frame and unwrapped tube-angle lookup table at t = from or to.
struct CrossedCapFrame {
    double te = 0.0; // Roll parameter of this end cap.
    double inward = 1.0; // Inward roll sign (+1 at from, -1 at to).
    std::array<double, 3> center{}; // End-torus center point.
    std::array<double, 3> axis{}; // End-torus symmetry axis.
    std::array<double, 3> x_dir{}; // End-torus reference x direction.
    std::array<double, 3> y_dir{}; // End-torus reference y direction.
    std::vector<double> turn{}; // Unwrapped reference tube angles across [0, 2 * PI].
};

/// Stage-1 topological vertex in world space with optional swallowtail metadata.
struct CrossedVertex {
    std::array<double, 3> pos{}; // World-space vertex coordinates.
    bool is_sw = false; // True when this vertex is a swallowtail singularity.
    int sw_side = -1; // Offset side (0 or 1) hosting the swallowtail point.
    std::array<double, 2> sw_uv = {0.0, 0.0}; // Offset (theta, t) of the swallowtail point.
};

/// Stage-1 intersection or seam edge kind in CrossedBuilder.
enum class CrossedEdgeKind {
    BrSide, // Polar bridge limb intersection against a witness offset side.
    BrSeam, // Polar bridge boundary seam at s = -s0 or s = +s0.
    Rim, // Surviving rim arc between an offset side and an end-torus cap.
    CapCut, // Self-intersection cut curve between an end-torus cap and an offset side.
    SideSide, // Self-intersection crease between two offset side sheets.
};

/// Half-edge chart assignment, orientation, and 2D UV polyline along a Stage-1 edge.
struct CrossedHalfEdge {
    int chart = -1; // Chart index (0..1 side, 2..3 cap, 4+bk bridge).
    bool forward = true; // True when face interior lies to the left of edge direction.
    std::vector<std::array<double, 2>> uv{}; // Sampled chart UV coordinates along the edge.
};

/// Stage-1 topological edge with sampled parameter paths and fitted BRep curves.
struct CrossedEdge {
    int v0 = -1; // Start vertex index (Stage-1 index, later mapped to BRep vertex).
    int v1 = -1; // End vertex index (Stage-1 index, later mapped to BRep vertex).
    CrossedEdgeKind kind = CrossedEdgeKind::Rim; // Geometric classification of this edge.
    int bk_or_end = 0; // Bridge index bk or end-cap index (0 or 1).
    int side_a = 0; // Primary chart index for half-edge ha.
    int side_b = 0; // Secondary chart index for half-edge hb.
    double fixed_param = 0.0; // Constant s value for BrSeam or constant te for Rim.
    std::vector<std::array<double, 3>> x_path{}; // Sampled 3-parameter state for CapCut.
    std::vector<std::array<double, 4>> y_path{}; // Sampled 4-parameter state for non-CapCut edges.
    bool sw_v0 = false; // True when v0 is a swallowtail singularity endpoint.
    bool sw_v1 = false; // True when v1 is a swallowtail singularity endpoint.
    std::vector<std::array<double, 3>> pts{}; // Sampled 3D world points along the edge.
    CrossedHalfEdge ha{}; // Primary half-edge on chart side_a.
    CrossedHalfEdge hb{}; // Secondary half-edge on chart side_b.
    int brep_edge = -1; // Emitted BRep edge index.
    Curve2d pc_a{}; // Fitted 2D pcurve on chart side_a when non-analytic.
    Curve2d pc_b{}; // Fitted 2D pcurve on chart side_b when non-analytic.
    bool has_pca = false; // True when pc_a holds an explicit fitted 2D pcurve.
    bool has_pcb = false; // True when pc_b holds an explicit fitted 2D pcurve.
    bool straight_a = false; // True when half-edge ha is straight in chart UV.
    bool straight_b = false; // True when half-edge hb is straight in chart UV.
};

/// Rim survival transition event on an end-cap rim circle (W-point or Q-point).
struct CrossedRimEvent {
    int vid = -1; // Stage-1 vertex index at the rim transition.
    int end = 0; // End-cap index (0 at from, 1 at to).
    int rim_side = 0; // Offset side index (0 or 1) of this rim circle.
    double th_cap = 0.0; // Major-circle angle theta on the rim in [0, 2 * PI).
    bool is_w = false; // True for a local fold W-point, false for a non-local Q-point.
    bool enter_surv = false; // True when rim transitions from buried into surviving.
    int w_side = -1; // Witness offset side index at the transition.
    double th_w = 0.0; // Witness offset theta parameter in [0, 2 * PI).
    double t_w = 0.0; // Witness offset roll t parameter.
    bool cap_traced = false; // True once a CapCut curve has been connected to this event.
};

/// Comparator ordering rim event indices by ascending cap angle th_cap.
struct CrossedRimEventLess {
    const std::vector<CrossedRimEvent>* events = nullptr; // Backing rim event array.

    /// Return true when rim event a has smaller th_cap than rim event b.
    bool operator()(int a, int b) const {
        return (*events)[static_cast<size_t>(a)].th_cap <
               (*events)[static_cast<size_t>(b)].th_cap;
    }
};

/// Open side-to-side crease port seeded at a Q-point rim event or bridge corner.
struct CrossedPort {
    int vid = -1; // Stage-1 vertex index at this port.
    int sA = -1; // First offset side index (0 or 1).
    int sB = -1; // Second offset side index (0 or 1).
    double uA = 0.0; // First sheet theta coordinate.
    double tA = 0.0; // First sheet roll t coordinate.
    double uB = 0.0; // Second sheet theta coordinate.
    double tB = 0.0; // Second sheet roll t coordinate.
    bool is_rim = false; // True when seeded at an end-cap rim Q-point.
    int end_or_bk = 0; // End-cap index (when is_rim) or bridge index bk.
    bool used = false; // True once paired into a traced SideSide edge.
};

/// Directed boundary segment around a polar bridge chart (4 + bk).
struct CrossedBridgeSeg {
    int brep_edge = -1; // BRep edge index.
    bool fwd = true; // True when oriented forward along brep_edge.
    int v0 = -1; // Start BRep vertex index of the directed segment.
    int v1 = -1; // End BRep vertex index of the directed segment.
    std::array<double, 2> uv0{}; // Start (phi, s) coordinates on the bridge chart.
    std::array<double, 2> uv1{}; // End (phi, s) coordinates on the bridge chart.
    bool straight = false; // True when segment is straight in bridge (phi, s).
    const Curve2d* pc = nullptr; // Optional explicit 2D pcurve on the bridge chart.
    bool used = false; // True once consumed in the bridge boundary loop.
};

/// Directed boundary or grid segment inside one cell (cell_i, cell_j) of an offset side.
struct CrossedSideSeg {
    int cell_i = -1; // Grid column index along u.
    int cell_j = -1; // Grid row index along t.
    int brep_edge = -1; // BRep edge index.
    bool fwd = true; // True when oriented forward along brep_edge.
    int v0 = -1; // Directed start BRep vertex index.
    int v1 = -1; // Directed end BRep vertex index.
    std::array<double, 2> uv0{}; // Directed start (u, t) coordinates in cell domain.
    std::array<double, 2> uv1{}; // Directed end (u, t) coordinates in cell domain.
    std::array<double, 2> dir_in{}; // Incoming 2D tangent vector at uv1.
    std::array<double, 2> dir_out{}; // Outgoing 2D tangent vector at uv0.
    bool straight = false; // True when segment is linear in (u, t).
    Curve2d pc_shifted{}; // Period-shifted 2D pcurve matching cell u domain.
    bool has_pc = false; // True when pc_shifted holds a fitted 2D pcurve.
    std::vector<std::array<double, 2>> poly{}; // Shifted 2D UV polyline along the segment.
    bool used = false; // True once consumed in a planar cell cycle.
};

/// Cached BRep vertex created at a 2D grid point (u, v) on a side or cap chart.
struct CrossedGridVert {
    double u = 0.0; // First chart coordinate.
    double v = 0.0; // Second chart coordinate.
    int vid = -1; // Emitted BRep vertex index.
};

/// Y-shaped cell split specification across t = 0 near u = 0 or u = PI.
struct CrossedYSplit {
    int ci = 0; // Grid column index containing uc.
    int j0 = 0; // Grid row index where tg[j0] == 0.
    double uc = 0.0; // Wrapped critical angle (0 or PI) inside column ci.
};

/// Paired self-crease preimages (a, b) on the same offset side sheet.
struct CrossedTwinPair {
    std::array<double, 2> a{}; // First preimage (u, t) wrapped near cell center.
    std::array<double, 2> b{}; // Second preimage (u, t) wrapped near cell center.
};

/// Degree-6 normalized polynomial y(x) = sum_{k=0}^6 c[k] * ((x - d0) * inv_d)^k.
struct CrossedPoly6 {
    double c[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // Monomial coefficients in xi.
    double d0 = 0.0; // Domain start coordinate x0.
    double inv_d = 1.0; // Reciprocal domain width 1 / (x1 - x0).

    /// Evaluate polynomial value at x using Horner's rule.
    double at(double x) const {
        const double xi = (x - d0) * inv_d;
        double r_v = c[6];
        for (int k = 5; k >= 0; --k)
            r_v = r_v * xi + c[k];
        return r_v;
    }

    /// Evaluate polynomial value, first derivative, and second derivative at x.
    void jet(
        double x,
        double& v,
        double& v1,
        double& v2
    ) const {
        const double xi = (x - d0) * inv_d;
        v = c[6];
        for (int k = 5; k >= 0; --k)
            v = v * xi + c[k];
        v1 = 6.0 * c[6];
        for (int k = 5; k >= 1; --k)
            v1 = v1 * xi + k * c[k];
        v1 *= inv_d;
        v2 = 30.0 * c[6];
        for (int k = 5; k >= 2; --k)
            v2 = v2 * xi + (k * (k - 1)) * c[k];
        v2 *= (inv_d * inv_d);
    }
};

/// Lower and upper polynomial envelope bounding a sheared side-cell domain.
struct CrossedEnvPair {
    CrossedPoly6 lo{}; // Lower boundary polynomial along the sweep axis.
    CrossedPoly6 hi{}; // Upper boundary polynomial along the sweep axis.
    int mode = 0; // 0 for u-over-t [lo(t), hi(t)], 1 for t-over-u [lo(u), hi(u)].
    double d0 = 0.0; // Sweep-axis lower bound.
    double d1 = 1.0; // Sweep-axis upper bound.
    bool valid = false; // True when envelope is regular and width-bounded everywhere.
    int twin_hits = 999999; // Count of twin/fold penalty hits inside the envelope.
    double score = -1e300; // Regularity and compactness quality score.
};

/// Directed boundary or meridian-arc segment in sector q of an end-torus cap.
struct CrossedCapSeg {
    int sector = -1; // Meridian sector index q in [0, na - 1].
    int brep_edge = -1; // BRep edge index.
    bool fwd = true; // True when oriented forward along brep_edge.
    int v0 = -1; // Directed start BRep vertex index.
    int v1 = -1; // Directed end BRep vertex index.
    std::array<double, 2> uw0{}; // Directed start (u, w) in ribbon coordinates.
    std::array<double, 2> uw1{}; // Directed end (u, w) in ribbon coordinates.
    std::array<double, 2> dir_in{}; // Incoming 2D ribbon tangent at uw1.
    std::array<double, 2> dir_out{}; // Outgoing 2D ribbon tangent at uw0.
    bool straight = false; // True for exact meridian circle-arc cuts.
    std::vector<std::array<double, 2>> poly_uw{}; // Sampled (u, w) ribbon polyline.
    bool used = false; // True once consumed in a sector boundary cycle.
};

/// Evaluate 3 x 3 determinant formed by columns (c0, c1, c2) of a 3 x 4 Jacobian j.
double det3_cols(
    const double j[3][4],
    int c0,
    int c1,
    int c2
) {
    return j[0][c0] * (j[1][c1] * j[2][c2] - j[1][c2] * j[2][c1]) -
           j[0][c1] * (j[1][c0] * j[2][c2] - j[1][c2] * j[2][c0]) +
           j[0][c2] * (j[1][c0] * j[2][c1] - j[1][c1] * j[2][c0]);
}

/// Assemble a bi-quintic tensor-product NURBS surface from a (na + 1) x (nv + 1) 3x3 jet grid.
bool try_build_jet9_quintic_surface(
    const std::vector<double>& un,
    const std::vector<double>& vn,
    const std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>>& grid,
    NurbsSurface& surf
) {
    const int na = static_cast<int>(un.size()) - 1;
    const int nv = static_cast<int>(vn.size()) - 1;
    std::vector<std::array<NurbsCurve, 3>> along(static_cast<size_t>(na + 1));
    for (int a = 0; a <= na; ++a) {
        for (int i = 0; i < 3; ++i) {
            std::vector<nurbs_hermite::QuinticSpan> spans(static_cast<size_t>(nv));
            for (int bq = 0; bq < nv; ++bq) {
                const size_t idx0 =
                    static_cast<size_t>(a) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq);
                const size_t idx1 = idx0 + 1;
                spans[static_cast<size_t>(bq)] = {
                    vn[static_cast<size_t>(bq)],
                    vn[static_cast<size_t>(bq + 1)],
                    pt(grid[idx0][static_cast<size_t>(i)][0]),
                    pt(grid[idx1][static_cast<size_t>(i)][0]),
                    vec(grid[idx0][static_cast<size_t>(i)][1]),
                    vec(grid[idx1][static_cast<size_t>(i)][1]),
                    vec(grid[idx0][static_cast<size_t>(i)][2]),
                    vec(grid[idx1][static_cast<size_t>(i)][2]),
                };
            }
            along[static_cast<size_t>(a)][static_cast<size_t>(i)] = nurbs_hermite::quintic(spans);
            if (!along[static_cast<size_t>(a)][static_cast<size_t>(i)].is_valid())
                return false;
        }
    }

    const int cvs = along[0][0].cv_count();
    std::vector<NurbsCurve> across(static_cast<size_t>(cvs));
    for (int j = 0; j < cvs; ++j) {
        std::vector<nurbs_hermite::QuinticSpan> spans(static_cast<size_t>(na));
        for (int a = 0; a < na; ++a) {
            const size_t ua = static_cast<size_t>(a);
            const Point p0 = along[ua][0].get_cv(j);
            const Point p1 = along[ua + 1][0].get_cv(j);
            const Point d0 = along[ua][1].get_cv(j);
            const Point d1 = along[ua + 1][1].get_cv(j);
            const Point s0 = along[ua][2].get_cv(j);
            const Point s1 = along[ua + 1][2].get_cv(j);
            spans[ua] = {
                un[ua],
                un[ua + 1],
                p0,
                p1,
                Vector(d0[0], d0[1], d0[2]),
                Vector(d1[0], d1[1], d1[2]),
                Vector(s0[0], s0[1], s0[2]),
                Vector(s1[0], s1[1], s1[2]),
            };
        }
        across[static_cast<size_t>(j)] = nurbs_hermite::quintic(spans);
        if (!across[static_cast<size_t>(j)].is_valid())
            return false;
    }

    if (!surf.create_raw(
            3,
            false,
            6,
            6,
            across[0].cv_count(),
            cvs
        ))
        return false;
    for (int k = 0; k < across[0].nurbsknot_count(); ++k) {
        if (!surf.set_nurbsknot(0, k, across[0].nurbsknot(k)))
            return false;
    }
    for (int k = 0; k < along[0][0].nurbsknot_count(); ++k) {
        if (!surf.set_nurbsknot(1, k, along[0][0].nurbsknot(k)))
            return false;
    }
    for (int i = 0; i < across[0].cv_count(); ++i) {
        for (int j = 0; j < cvs; ++j) {
            if (!surf.set_cv(i, j, across[static_cast<size_t>(j)].get_cv(i)))
                return false;
        }
    }

    return true;
}

/// Return true when 2D point (uq, tq) lies inside surviving region of offset side by ray cast.
bool side_point_inside_2d(
    int side,
    const std::vector<double>& ug,
    const std::vector<CrossedSideSeg>& boundary_segs,
    double uq,
    double tq
) {
    double u_test = uq + 1.37e-9;
    if (u_test <= ug.front())
        u_test = ug.front() + 1.37e-8;
    if (u_test >= ug.back())
        u_test = ug.back() - 1.37e-8;
    int winding = 0;
    for (const CrossedSideSeg& sg : boundary_segs) {
        for (size_t k = 0; k + 1 < sg.poly.size(); ++k) {
            const double u0 = sg.poly[k][0];
            const double t0 = sg.poly[k][1];
            const double u1 = sg.poly[k + 1][0];
            const double t1 = sg.poly[k + 1][1];
            if ((u0 <= u_test && u_test < u1) || (u1 <= u_test && u_test < u0)) {
                const double thit = t0 + (t1 - t0) * (u_test - u0) / (u1 - u0);
                if (thit < tq) {
                    if (side == 0) {
                        if (u0 < u1)
                            winding += 1;
                        else
                            winding -= 1;
                    } else {
                        if (u1 < u0)
                            winding += 1;
                        else
                            winding -= 1;
                    }
                }
            }
        }
    }
    return winding > 0;
}

/// Geometric and twin-exclusion state for one traced planar cycle inside a side grid cell.
struct CrossedSideCycleCtx {
    int side = 0; // Offset side index (0 or 1).
    double sr = 0.0; // Signed tube radius (+r on side 0, -r on side 1).
    double u_base = 0.0; // Periodic u grid base of this side sheet.
    double ulo = 0.0; // Tight lower u bound of dense cycle samples.
    double uhi = 0.0; // Tight upper u bound of dense cycle samples.
    double tlo = 0.0; // Tight lower t bound of dense cycle samples.
    double thi = 0.0; // Tight upper t bound of dense cycle samples.
    double pad_u = 0.0; // Padding margin along u.
    double pad_t = 0.0; // Padding margin along t.
    double t_clamp_lo = 0.0; // Lower clamp bound along t (from or 0).
    double t_clamp_hi = 0.0; // Upper clamp bound along t (to or 0).
    double s_ulo = 0.0; // Padded rectangular lower u bound.
    double s_uhi = 0.0; // Padded rectangular upper u bound.
    double s_tlo = 0.0; // Padded rectangular lower t bound.
    double s_thi = 0.0; // Padded rectangular upper t bound.
    double u_mid_cell = 0.0; // Midpoint 0.5 * (s_ulo + s_uhi) of the cell u box.
    std::vector<std::array<double, 2>> corners{}; // Cycle vertex UV coordinates.
    std::vector<std::array<double, 2>> dense{}; // Dense boundary UV samples around the cycle.
    std::vector<CrossedTwinPair> self_pairs{}; // All unwrapped self-crease preimage pairs on side.
    std::vector<std::array<double, 2>> twin_pts{}; // Forbidden opposite twin preimages near cycle.
    std::vector<std::array<double, 2>> sw_pts{}; // Swallowtail UV coordinates on this side.
    bool has_sw = false; // True when any cycle corner coincides with a swallowtail vertex.

    /// Compute quadratically tapered boundary margin near any incident swallowtail corner.
    double margin_at(double uq, double tq, double base_m) const {
        if (!has_sw)
            return base_m;
        double d2 = 1e300;
        for (const std::array<double, 2>& sp : sw_pts) {
            const double du = uq - sp[0];
            const double dt = tq - sp[1];
            d2 = std::min(d2, du * du + dt * dt);
        }
        if (d2 >= 0.03 * 0.03)
            return base_m;
        return 3e-6 + base_m * (d2 / (0.03 * 0.03));
    }
};

/// Monotone meridian angle and warped coordinate profiles of one chart column.
struct CrossedWarpColumn {
    bool monotone = false; // True when both profiles exist and psi increases.
    std::array<double, 257> phis{}; // Unwrapped meridian angles.
    std::array<double, 257> psis{}; // Warped coordinates.
};

/// Meridian-roll arc-length warp parameterization (u, psi) or (psi, t) for near-umbilic cells.
struct CrossedWarpParams {
    const Carried* c = nullptr; // Carried major-circle trajectory.
    std::array<double, 3> z0{}; // Initial torus symmetry axis.
    double major = 0.0; // Torus major radius R.
    double r = 0.0; // Torus minor radius r.
    int side = 0; // Offset side index (0 or 1).
    int dir = 0; // 0 for (u, psi) warp along t, 1 for (psi, t) warp along u.
    double sgn_p = 1.0; // Monotone meridian-roll sign (+1 or -1).
    double x0 = 0.0; // Transverse domain start.
    double x1 = 0.0; // Transverse domain end.
    double y0 = 0.0; // Extended roll-direction start.
    double y1 = 0.0; // Extended roll-direction end.
    std::array<double, 65> phi_base{}; // Unwrapped base meridian angles along y = y0.
    mutable std::vector<Carried::Motion> row_motions; // First-order motion of each row, dir 0.
    mutable std::map<double, CrossedWarpColumn> columns; // Columns built so far by coordinate.

    /// Evaluate normal-plane velocity (a, b) and optional 2x2 Jacobian at (th, t).
    std::pair<double, double> eval_ab_local(
        double th,
        double t,
        double jab[2][2] = nullptr
    ) const {
        if (jab == nullptr)
            return c->normal_velocity(th, c->motion_at(t, 1), z0);

        return c->normal_velocity(
            th,
            c->motion_at(t, 2),
            z0,
            jab
        );
    }

    /// Compute raw meridian angle phi(uq, tq) on this offset side.
    double raw_phi(double uq, double tq) const {
        const std::pair<double, double> ab = eval_ab_local(uq, tq);
        if (side == 0)
            return std::atan2(-ab.first, ab.second);
        return std::atan2(ab.first, -ab.second);
    }

    /// Evaluate unwrapped base meridian angle along y = y0 at transverse coordinate xq.
    double base_phi_at(double xq) const {
        const int m = std::clamp(
            static_cast<int>(std::lround((xq - x0) / std::max(1e-12, x1 - x0) * 64)),
            0,
            64
        );
        double rp = 0.0;
        if (dir == 0)
            rp = raw_phi(xq, y0);
        else
            rp = raw_phi(y0, xq);
        const double base_m = phi_base[static_cast<size_t>(m)];
        return base_m + std::remainder(rp - base_m, 2.0 * PI);
    }

    /// Return the roll-direction coordinate of column row k.
    double row_y(int k) const {
        if (k == 256)
            return y1;
        return y0 + (y1 - y0) / 256 * k;
    }

    /// Build monotone unwrapped phi and psi column profiles across [y0, y1] at fixed xq.
    void build_column(double xq, CrossedWarpColumn& out) const {
        if (dir == 0 && row_motions.empty()) {
            for (int k = 0; k <= 256; ++k)
                row_motions.push_back(c->motion(row_y(k), 1));
        }

        Carried::Motion fixed;
        if (dir != 0)
            fixed = c->motion(xq, 1);

        out.phis[0] = base_phi_at(xq);
        out.psis[0] = y0 + sgn_p * r * out.phis[0];
        const double hy = (y1 - y0) / 256;
        for (int k = 1; k <= 256; ++k) {
            const size_t uk = static_cast<size_t>(k);
            const double yk = row_y(k);
            std::pair<double, double> ab;
            if (dir == 0)
                ab = c->normal_velocity(xq, row_motions[uk], z0);
            else
                ab = c->normal_velocity(yk, fixed, z0);
            if (std::hypot(ab.first, ab.second) <= 2e-5)
                return;
            double rp = 0.0;
            if (side == 0)
                rp = std::atan2(-ab.first, ab.second);
            else
                rp = std::atan2(ab.first, -ab.second);
            const double dp = std::remainder(rp - out.phis[uk - 1], 2.0 * PI);
            if (std::abs(dp) > 1.9)
                return;
            out.phis[uk] = out.phis[uk - 1] + dp;
            out.psis[uk] = yk + sgn_p * r * out.phis[uk];
            if (out.psis[uk] - out.psis[uk - 1] <= 0.1 * hy)
                return;
        }
        out.monotone = true;
    }

    /// Return the column at fixed xq, valid until the next call.
    const CrossedWarpColumn& column(double xq) const {
        const std::map<double, CrossedWarpColumn>::const_iterator found = columns.find(xq);
        if (found != columns.end())
            return found->second;

        if (columns.size() >= 1024)
            columns.clear();

        CrossedWarpColumn& made = columns[xq];
        build_column(xq, made);
        return made;
    }

    /// Map (uq, tq) to its monotone warped coordinate psi_out.
    bool psi_of_ut(double uq, double tq, double& psi_out) const {
        double xq = tq;
        double yq = uq;
        if (dir == 0) {
            xq = uq;
            yq = tq;
        }
        if (yq < y0 || yq > y1)
            return false;
        const CrossedWarpColumn& col = column(xq);
        if (!col.monotone)
            return false;
        const int k = std::clamp(
            static_cast<int>((yq - y0) / std::max(1e-12, y1 - y0) * 256),
            0,
            256
        );
        const double ph_k = col.phis[static_cast<size_t>(k)];
        const double pc = ph_k + std::remainder(raw_phi(uq, tq) - ph_k, 2.0 * PI);
        psi_out = yq + sgn_p * r * pc;
        return true;
    }

    /// Convert side coordinates (uq, tq) into 2D warped chart point (u, psi) or (psi, t).
    Point to_warp_uv(double uq, double tq) const {
        double pv = 0.0;
        require(psi_of_ut(uq, tq, pv), "warp inv profile");
        if (dir == 0)
            return Point(uq, pv, 0.0);
        return Point(pv, tq, 0.0);
    }

    /// Invert psi(xq, y) == target for y_out in [y0, y1] by bracketed Newton iteration.
    bool solve_y_at(double xq, double target, double& y_out) const {
        const CrossedWarpColumn& col = column(xq);
        if (!col.monotone)
            return false;
        const std::array<double, 257>& ps = col.psis;
        int k = static_cast<int>(std::lower_bound(ps.begin(), ps.end(), target) - ps.begin()) - 1;
        k = std::clamp(k, 0, 255);
        const size_t uk = static_cast<size_t>(k);
        const double hy = (y1 - y0) / 256;
        double lo_y = y0 + hy * k;
        double hi_y = y0 + hy * (k + 1);
        if (k + 1 == 256)
            hi_y = y1;
        const double p_ref = col.phis[uk];
        const double frac =
            std::clamp((target - ps[uk]) / std::max(1e-14, ps[uk + 1] - ps[uk]), 0.0, 1.0);
        double y_cur = lo_y + (hi_y - lo_y) * frac;
        for (int it = 0; it < 20; ++it) {
            double u_ev = y_cur;
            double t_ev = xq;
            if (dir == 0) {
                u_ev = xq;
                t_ev = y_cur;
            }
            double jab[2][2] = {};
            const std::pair<double, double> ab = eval_ab_local(u_ev, t_ev, jab);
            double rp = 0.0;
            if (side == 0)
                rp = std::atan2(-ab.first, ab.second);
            else
                rp = std::atan2(ab.first, -ab.second);
            const double pc = p_ref + std::remainder(rp - p_ref, 2.0 * PI);
            const double fv = (y_cur + sgn_p * r * pc) - target;
            if (fv < 0.0)
                lo_y = y_cur;
            else
                hi_y = y_cur;
            if (std::abs(fv) < 1e-14 || hi_y - lo_y < 1e-14)
                break;
            double a1 = jab[0][0];
            double b1 = jab[1][0];
            if (dir == 0) {
                a1 = jab[0][1];
                b1 = jab[1][1];
            }
            const double denom = std::max(1e-16, ab.first * ab.first + ab.second * ab.second);
            const double dphi = (ab.first * b1 - ab.second * a1) / denom;
            const double df = 1.0 + sgn_p * r * dphi;
            if (df <= 0.05)
                return false;
            const double yn = y_cur - fv / df;
            if (yn > lo_y && yn < hi_y)
                y_cur = yn;
            else
                y_cur = 0.5 * (lo_y + hi_y);
        }
        y_out = y_cur;
        return true;
    }

    /// Evaluate 3D position and first partials (pu_o, pv_o) of warped side chart at (u_arg, v_arg).
    bool eval_warp_jet1(
        const Fold& fold_w,
        double u_arg,
        double v_arg,
        std::array<double, 3>& p_o,
        std::array<double, 3>& pu_o,
        std::array<double, 3>& pv_o,
        double* u_ev_o = nullptr,
        double* t_ev_o = nullptr
    ) const {
        double xq = v_arg;
        double target = u_arg;
        if (dir == 0) {
            xq = u_arg;
            target = v_arg;
        }
        double y_cur = 0.0;
        if (!solve_y_at(xq, target, y_cur))
            return false;
        double u_ev = y_cur;
        double t_ev = xq;
        if (dir == 0) {
            u_ev = xq;
            t_ev = y_cur;
        }
        if (u_ev_o != nullptr)
            *u_ev_o = u_ev;
        if (t_ev_o != nullptr)
            *t_ev_o = t_ev;

        std::array<std::array<double, 3>, 5> dd{};
        p_o = fold_w.offset(u_ev, t_ev, &dd);
        double jab[2][2] = {};
        const std::pair<double, double> ab = eval_ab_local(u_ev, t_ev, jab);
        const double rho2 = std::max(1e-16, ab.first * ab.first + ab.second * ab.second);
        const double dphi_du = (ab.first * jab[1][0] - ab.second * jab[0][0]) / rho2;
        const double dphi_dt = (ab.first * jab[1][1] - ab.second * jab[0][1]) / rho2;
        if (dir == 0) {
            const double dpsi_dt = 1.0 + sgn_p * r * dphi_dt;
            if (dpsi_dt <= 0.05)
                return false;
            const double dpsi_du = sgn_p * r * dphi_du;
            pu_o = dd[0] + dd[1] * (-dpsi_du / dpsi_dt);
            pv_o = dd[1] * (1.0 / dpsi_dt);
        } else {
            const double dpsi_du = 1.0 + sgn_p * r * dphi_du;
            if (dpsi_du <= 0.05)
                return false;
            const double dpsi_dt = sgn_p * r * dphi_dt;
            pu_o = dd[0] * (1.0 / dpsi_du);
            pv_o = dd[1] + dd[0] * (-dpsi_dt / dpsi_du);
        }
        return true;
    }

    /// Evaluate 3x3 Hermite jet tensor of warped side chart at (ua, vb) via central differences.
    bool eval_warp_jet9(
        const Fold& fold_w,
        double ua,
        double vb,
        std::array<std::array<std::array<double, 3>, 3>, 3>& out
    ) const {
        const double eu = 2e-5;
        const double ev = 2e-5;
        std::array<double, 3> p{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> pp{};
        std::array<double, 3> pup{};
        std::array<double, 3> pvp{};
        std::array<double, 3> pm{};
        std::array<double, 3> pum{};
        std::array<double, 3> pvm{};
        if (!eval_warp_jet1(
                fold_w,
                ua,
                vb,
                p,
                pu,
                pv
            ))
            return false;
        out[0][0] = p;
        out[1][0] = pu;
        out[0][1] = pv;
        if (!eval_warp_jet1(
                fold_w,
                ua + eu,
                vb,
                pp,
                pup,
                pvp
            ) ||
            !eval_warp_jet1(
                fold_w,
                ua - eu,
                vb,
                pm,
                pum,
                pvm
            ))
            return false;
        out[2][0] = (pup - pum) * (0.5 / eu);
        if (!eval_warp_jet1(
                fold_w,
                ua,
                vb + ev,
                pp,
                pup,
                pvp
            ) ||
            !eval_warp_jet1(
                fold_w,
                ua,
                vb - ev,
                pm,
                pum,
                pvm
            ))
            return false;
        out[0][2] = (pvp - pvm) * (0.5 / ev);
        out[1][1] = (pup - pum) * (0.5 / ev);

        std::array<double, 3> pupp{};
        std::array<double, 3> pupm{};
        std::array<double, 3> pump{};
        std::array<double, 3> pumm{};
        std::array<double, 3> pvpp{};
        std::array<double, 3> pvpm{};
        std::array<double, 3> pvmp{};
        std::array<double, 3> pvmm{};
        if (!eval_warp_jet1(
                fold_w,
                ua + eu,
                vb + ev,
                pp,
                pupp,
                pvpp
            ) ||
            !eval_warp_jet1(
                fold_w,
                ua + eu,
                vb - ev,
                pp,
                pupm,
                pvpm
            ) ||
            !eval_warp_jet1(
                fold_w,
                ua - eu,
                vb + ev,
                pp,
                pump,
                pvmp
            ) ||
            !eval_warp_jet1(
                fold_w,
                ua - eu,
                vb - ev,
                pp,
                pumm,
                pvmm
            ))
            return false;
        out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
        out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
        const std::array<double, 3> u2_vp = (pupp - pump) * (0.5 / eu);
        const std::array<double, 3> u2_vm = (pupm - pumm) * (0.5 / eu);
        out[2][2] = (u2_vp + u2_vm - out[2][0] * 2.0) * (1.0 / (ev * ev));
        return true;
    }
};

/// UV guess callback mapping a side segment onto warped chart coordinates for true_pcurve.
struct CrossedWarpPcurveGuess {
    const CrossedWarpParams* warp = nullptr; // Active meridian-warp parameterization.
    const CrossedSideSeg* sg = nullptr; // Side boundary or grid segment being projected.
    double dom0 = 0.0; // World curve start parameter.
    double dom1 = 1.0; // World curve end parameter.
    std::array<double, 2> uv_st{}; // Start (u, t) at dom0.
    std::array<double, 2> uv_en{}; // End (u, t) at dom1.

    /// Evaluate warped 2D UV guess at world curve parameter xv.
    Point operator()(double xv) const {
        if (sg->has_pc) {
            const Point p2 = sg->pc_shifted.point_at(xv);
            return warp->to_warp_uv(p2[0], p2[1]);
        }
        const double f = (xv - dom0) / (dom1 - dom0);
        return warp->to_warp_uv(
            uv_st[0] + (uv_en[0] - uv_st[0]) * f,
            uv_st[1] + (uv_en[1] - uv_st[1]) * f
        );
    }
};

/// Jet and refinement decision of one sheared patch parameter pair, each made once.
struct CrossedShearedNode {
    std::array<std::array<std::array<double, 3>, 3>, 3> jet{}; // Derivatives [i][j], i + j <= 2.
    bool evaluated = false; // True once jet is filled.
    bool decided = false; // True once skip is filled.
    bool skip = false; // True when no refinement is asked for here.
};

/// Two-stage topological tracer and grid-decomposed BRep builder for crossed-umbilic tumbles.
struct CrossedBuilder {
    const Carried& c; // Carried major-circle trajectory under the two rotations.
    double major = 0.0; // Torus major radius R.
    double r = 0.0; // Torus tube minor radius r.
    double from = 0.0; // Roll interval start parameter.
    double to = 0.0; // Roll interval end parameter.
    double tolerance = 0.0; // Target 3D BRep sewing and edge tolerance.
    double fit = 0.0; // Fine spline fitting tolerance (0.02 * tolerance).
    std::array<double, 3> z0{}; // Initial torus symmetry axis c.x x c.y.
    std::vector<CrossedPose> poses{}; // Uniformly sampled torus poses across [from, to].
    std::vector<CrossedBridgeSpec> bridges{}; // Discovered interior polar bridge charts.
    std::vector<std::array<double, 2>> all_umbilics{}; // All discovered umbilic (theta, t) points.
    std::array<CrossedCapFrame, 2> caps{}; // End-torus cap frames at from and to.
    std::vector<CrossedVertex> verts{}; // Stage-1 topological vertices.
    std::vector<CrossedEdge> edges{}; // Stage-1 topological edges (split in Stage 2).
    mutable std::vector<CrossedPose> recent_poses{}; // Last pose made in each hash slot.

    /// Evaluate rigid torus pose at roll parameter t.
    CrossedPose make_pose(double t) const {
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
        const std::array<std::array<double, 3>, 3> m = mul(mb, ma);
        const std::array<double, 3> qa = c.a.origin + mul(ma, c.center - c.a.origin);
        return {
            t,
            c.b.origin + mul(mb, qa - c.b.origin),
            mul(m, c.x),
            mul(m, c.y),
            mul(m, z0),
        };
    }

    /// Return make_pose(t), kept from an earlier call when its hash slot still holds it.
    const CrossedPose& pose_at(double t) const {
        if (recent_poses.empty())
            recent_poses.resize(size_t{1} << 14, CrossedPose{NAN});

        const std::uint64_t key = std::bit_cast<std::uint64_t>(t) * 0x9E3779B97F4A7C15ULL;
        CrossedPose& slot = recent_poses[static_cast<size_t>(key >> 50)];
        if (slot.t != t)
            slot = make_pose(t);
        return slot;
    }

    /// Compute signed distance from point p to the torus surface at pose ps.
    double d_pose(const std::array<double, 3>& p, const CrossedPose& ps) const {
        const std::array<double, 3> v = p - ps.c;
        const double vx = dot(v, ps.x);
        const double vy = dot(v, ps.y);
        const double vz = dot(v, ps.z);
        const double dr = std::sqrt(vx * vx + vy * vy) - major;
        return std::sqrt(dr * dr + vz * vz) - r;
    }

    /// Minimize d_pose(p, make_pose(t)) over [ta, tb] by 28 steps of ternary search.
    double refine_min_pose_d(
        const std::array<double, 3>& p,
        double ta,
        double tb,
        double& tr
    ) const {
        for (int it = 0; it < 28; ++it) {
            const double m1 = ta + (tb - ta) / 3.0;
            const double m2 = tb - (tb - ta) / 3.0;
            const double d1 = d_pose(p, pose_at(m1));
            const double d2 = d_pose(p, pose_at(m2));
            if (d1 < d2)
                tb = m2;
            else
                ta = m1;
        }
        tr = 0.5 * (ta + tb);
        return d_pose(p, pose_at(tr));
    }

    /// Bound how fast the signed torus distance to p changes with the roll parameter.
    double compute_distance_speed(const std::array<double, 3>& p) const {
        const double reach_b = norm(p - c.b.origin);
        const double reach_a = reach_b + norm(c.b.origin - c.a.origin);
        return std::abs(c.b.rate) * reach_b + std::abs(c.a.rate) * reach_a;
    }

    /// Return the first sampled pose nearest p outside |tau - t_self| < exclude_dt, or -1.
    int nearest_pose(const std::array<double, 3>& p, double t_self, double exclude_dt) const {
        const int n = static_cast<int>(poses.size()) - 1;
        double bound = 1e300;
        for (int k = 0; k <= n; k += 32) {
            const CrossedPose& pose_k = poses[static_cast<size_t>(k)];
            if (std::abs(pose_k.t - t_self) >= exclude_dt)
                bound = std::min(bound, d_pose(p, pose_k));
        }

        const double step = compute_distance_speed(p) * (to - from) / n + 1e-12;
        double best = 1e300;
        int nearest = -1;
        for (int k = 0; k <= n; ++k) {
            const CrossedPose& pose_k = poses[static_cast<size_t>(k)];
            const double d = d_pose(p, pose_k);
            if (d > bound + 1e-9) {
                const double clear = std::min((d - bound - 1e-9) / step, static_cast<double>(n));
                k += std::max(0, static_cast<int>(clear) - 1);
                continue;
            }
            if (d < best && std::abs(pose_k.t - t_self) >= exclude_dt) {
                best = d;
                nearest = k;
            }
        }

        return nearest;
    }

    /// Find minimum signed torus distance to p from poses outside |tau - t_self| < exclude_dt.
    double min_other_d(
        const std::array<double, 3>& p,
        double t_self,
        double& tau_out,
        double exclude_dt = 0.02
    ) const {
        const int n = static_cast<int>(poses.size()) - 1;
        const double dt = (to - from) / n;
        const int bk = nearest_pose(p, t_self, exclude_dt);
        double best = 1e300;
        if (bk >= 0)
            best = d_pose(p, poses[static_cast<size_t>(bk)]);

        tau_out = t_self;
        if (bk >= 0) {
            double tr = 0.0;
            const double tb_center = poses[static_cast<size_t>(bk)].t;
            best = refine_min_pose_d(
                p,
                std::max(from, tb_center - dt),
                std::min(to, tb_center + dt),
                tr
            );
            tau_out = tr;
        }
        if (t_self - 1e-4 > from) {
            double tr = 0.0;
            const double dr = refine_min_pose_d(
                p,
                std::max(from, t_self - exclude_dt * 1.2),
                t_self - 2e-5,
                tr
            );
            if (dr < best && tr < t_self - 1e-4) {
                best = dr;
                tau_out = tr;
            }
        }
        if (t_self + 1e-4 < to) {
            double tr = 0.0;
            const double dr = refine_min_pose_d(
                p,
                t_self + 2e-5,
                std::min(to, t_self + exclude_dt * 1.2),
                tr
            );
            if (dr < best && tr > t_self + 1e-4) {
                best = dr;
                tau_out = tr;
            }
        }

        return best;
    }

    /// Return true if ternary search of d_pose over [ta, tb] stays >= thresh (with Lipschitz stop).
    bool collar_stays_above(
        const std::array<double, 3>& p,
        double ta,
        double tb,
        double t_self,
        int collar_dir,
        double speed_p,
        double thresh
    ) const {
        for (int it = 0; it < 28; ++it) {
            if (collar_dir < 0 && ta >= t_self - 1e-4)
                return true;
            if (collar_dir > 0 && tb <= t_self + 1e-4)
                return true;
            const double w = tb - ta;
            const double m1 = ta + w / 3.0;
            const double m2 = tb - w / 3.0;
            const double d1 = d_pose(p, pose_at(m1));
            const double d2 = d_pose(p, pose_at(m2));
            if (std::min(d1, d2) - speed_p * (w / 3.0) >= thresh)
                return true;
            if (d1 < d2) {
                if (d1 < thresh && (collar_dir == 0 || (collar_dir < 0 && m2 < t_self - 1e-4) ||
                    (collar_dir > 0 && ta > t_self + 1e-4)))
                    return false;
                tb = m2;
            } else {
                if (d2 < thresh && (collar_dir == 0 || (collar_dir < 0 && tb < t_self - 1e-4) ||
                    (collar_dir > 0 && m1 > t_self + 1e-4)))
                    return false;
                ta = m1;
            }
        }
        const double tr = 0.5 * (ta + tb);
        if (collar_dir < 0 && !(tr < t_self - 1e-4))
            return true;
        if (collar_dir > 0 && !(tr > t_self + 1e-4))
            return true;
        return d_pose(p, pose_at(tr)) >= thresh;
    }

    /// Scan sampled poses outside exclude_dt with Lipschitz skipping against thresh + step.
    bool scan_distant_poses_fast(
        const std::array<double, 3>& p,
        double t_self,
        double exclude_dt,
        double speed_p,
        double thresh,
        int& hint_k,
        int& bk_out,
        double& best_out
    ) const {
        const int n = static_cast<int>(poses.size()) - 1;
        const double step = speed_p * (to - from) / n + 1e-12;
        if (hint_k >= 0 && hint_k <= n) {
            const CrossedPose& ph = poses[static_cast<size_t>(hint_k)];
            if (std::abs(ph.t - t_self) >= exclude_dt && d_pose(p, ph) < thresh - step)
                return false;
        }
        const double upper = thresh + step + 1e-9;
        best_out = 1e300;
        bk_out = -1;
        for (int k = 0; k <= n; ++k) {
            const CrossedPose& pk = poses[static_cast<size_t>(k)];
            const double d = d_pose(p, pk);
            if (d > upper) {
                const double clear = std::min((d - upper) / step, static_cast<double>(n));
                k += std::max(0, static_cast<int>(clear) - 1);
                continue;
            }
            if (std::abs(pk.t - t_self) >= exclude_dt) {
                if (d < thresh - step) {
                    hint_k = k;
                    return false;
                }
                if (d < best_out) {
                    best_out = d;
                    bk_out = k;
                }
            }
        }
        return true;
    }

    /// Fast exact boolean test equivalent to min_other_d(p, t_self, tw, exclude_dt) >= thresh.
    bool survives_other_poses(
        const std::array<double, 3>& p,
        double t_self,
        double exclude_dt,
        double thresh,
        int& hint_k
    ) const {
        const double dt = (to - from) / static_cast<double>(poses.size() - 1);
        const double speed_p = compute_distance_speed(p);
        int bk = -1;
        double best = 1e300;
        if (!scan_distant_poses_fast(
                p,
                t_self,
                exclude_dt,
                speed_p,
                thresh,
                hint_k,
                bk,
                best
            ))
            return false;
        if (bk >= 0) {
            hint_k = bk;
            const double tb = poses[static_cast<size_t>(bk)].t;
            if (!collar_stays_above(
                    p,
                    std::max(from, tb - dt),
                    std::min(to, tb + dt),
                    t_self,
                    0,
                    speed_p,
                    thresh
                ))
                return false;
        }
        if (t_self - 1e-4 > from && !collar_stays_above(
                p,
                std::max(from, t_self - exclude_dt * 1.2),
                t_self - 2e-5,
                t_self,
                -1,
                speed_p,
                thresh
            ))
            return false;
        return !(t_self + 1e-4 < to) || collar_stays_above(
            p,
            t_self + 2e-5,
            std::min(to, t_self + exclude_dt * 1.2),
            t_self,
            1,
            speed_p,
            thresh
        );
    }

    /// Evaluate normal-plane velocity (a, b) = (er . S_t, zt . S_t) and optional 2x2 Jacobian.
    std::pair<double, double> eval_ab(
        double th,
        double t,
        double jab[2][2] = nullptr
    ) const {
        if (jab == nullptr)
            return c.normal_velocity(th, c.motion_at(t, 1), z0);

        return c.normal_velocity(
            th,
            c.motion_at(t, 2),
            z0,
            jab
        );
    }

    /// Invert polar umbilic coordinates (phi, s) near (uz, tz) into (th_out, t_out) and partials.
    bool solve_umbilic_pt(
        double uz,
        double tz,
        double phi,
        double s,
        double& th_out,
        double& t_out,
        double dth_dps[2][2] = nullptr
    ) const {
        double th = uz;
        double t = tz;
        const double ta = -s * std::sin(phi);
        const double tb = s * std::cos(phi);
        double jab[2][2] = {};
        for (int it = 0; it < 25; ++it) {
            const std::pair<double, double> ab = eval_ab(th, t, jab);
            const double f0 = ab.first - ta;
            const double f1 = ab.second - tb;
            const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
            if (!(std::abs(det) > 1e-14))
                return false;
            const double dth = -(f0 * jab[1][1] - jab[0][1] * f1) / det;
            const double dt = -(jab[0][0] * f1 - jab[1][0] * f0) / det;
            if (std::hypot(dth, dt) > 0.35)
                return false;
            th += dth;
            t += dt;
            const bool tight = std::hypot(f0, f1) < 1e-13 && std::hypot(dth, dt) < 1e-12;
            const bool last_ok =
                it == 24 && std::hypot(f0, f1) < 1e-11 && std::hypot(dth, dt) < 1e-10;
            if (tight || last_ok) {
                if (std::hypot(th - uz, t - tz) > 0.65)
                    return false;
                th_out = th;
                t_out = t;
                if (dth_dps != nullptr) {
                    const double r_p0 = -s * std::cos(phi);
                    const double r_p1 = -s * std::sin(phi);
                    const double r_s0 = -std::sin(phi);
                    const double r_s1 = std::cos(phi);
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

    /// Evaluate 3D position and first partials (pu, pv) on polar umbilic chart around (uz, tz).
    bool eval_umbilic_pt(
        double uz,
        double tz,
        double u,
        double v,
        std::array<double, 3>& p,
        std::array<double, 3>& pu,
        std::array<double, 3>& pv,
        double* th_o = nullptr,
        double* t_o = nullptr
    ) const {
        double th = 0.0;
        double t = 0.0;
        double dth[2][2] = {};
        if (!solve_umbilic_pt(
                uz,
                tz,
                u,
                v,
                th,
                t,
                dth
            ))
            return false;
        if (th_o != nullptr)
            *th_o = th;
        if (t_o != nullptr)
            *t_o = t;

        const std::array<std::array<std::array<double, 3>, 5>, 5> ser = c.series(th, t, 1);
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
        const std::array<std::array<double, 3>, 3> m = mul(mb, ma);
        const std::array<double, 3> er = mul(m, c.x * std::cos(th) + c.y * std::sin(th));
        const std::array<double, 3> zt = mul(m, z0);
        const std::array<double, 3> er_th = ser[1][0] * (1.0 / major);
        const std::array<double, 3> w_tot = c.b.axis * c.b.rate + mul(mb, c.a.axis * c.a.rate);
        const std::array<double, 3> er_t = cross(w_tot, er);
        const std::array<double, 3> zt_t = cross(w_tot, zt);
        const double cp = std::cos(u);
        const double sp = std::sin(u);
        const std::array<double, 3> n_out = er * cp + zt * sp;
        p = ser[0][0] + n_out * r;
        const std::array<double, 3> dp_dth = ser[1][0] + er_th * (r * cp);
        const std::array<double, 3> dp_dt = ser[0][1] + (er_t * cp + zt_t * sp) * r;
        const std::array<double, 3> dp_dphi_explicit = (er * (-sp) + zt * cp) * r;
        pu = dp_dth * dth[0][0] + dp_dt * dth[1][0] + dp_dphi_explicit;
        pv = dp_dth * dth[0][1] + dp_dt * dth[1][1];
        return true;
    }

    /// Invert polar bridge coordinates (phi, s) on bridge bk into (th_out, t_out) and partials.
    bool solve_bridge(
        int bk,
        double phi,
        double s,
        double& th_out,
        double& t_out,
        double dth_dps[2][2] = nullptr
    ) const {
        const CrossedBridgeSpec& br = bridges[static_cast<size_t>(bk)];
        double th = br.ths;
        double t = br.ts;
        const double ta = -s * std::sin(phi);
        const double tb = s * std::cos(phi);
        double jab[2][2] = {};
        for (int it = 0; it < 25; ++it) {
            const std::pair<double, double> ab = eval_ab(th, t, jab);
            const double f0 = ab.first - ta;
            const double f1 = ab.second - tb;
            const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
            if (!(std::abs(det) > 1e-14))
                return false;
            const double dth = -(f0 * jab[1][1] - jab[0][1] * f1) / det;
            const double dt = -(jab[0][0] * f1 - jab[1][0] * f0) / det;
            th += dth;
            t += dt;
            const bool tight = std::hypot(f0, f1) < 1e-14 && std::hypot(dth, dt) < 1e-13;
            const bool last_ok =
                it == 24 && std::hypot(f0, f1) < 1e-11 && std::hypot(dth, dt) < 1e-10;
            if (tight || last_ok) {
                th_out = th;
                t_out = t;
                if (dth_dps != nullptr) {
                    const double r_p0 = -s * std::cos(phi);
                    const double r_p1 = -s * std::sin(phi);
                    const double r_s0 = -std::sin(phi);
                    const double r_s1 = std::cos(phi);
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

    /// Evaluate point, first partials, outward normal, and pose time on chart (0..3 or 4 + bk).
    void eval_chart(
        int chart,
        double u,
        double v,
        std::array<double, 3>& p,
        std::array<double, 3>& pu,
        std::array<double, 3>& pv,
        std::array<double, 3>& n_out,
        double& t_pose
    ) const {
        if (chart == 0 || chart == 1) {
            double sigma = -r;
            if (chart == 0)
                sigma = r;
            const Carried::Frame f = c.frame(u, v, 1);
            const std::array<double, 3> n = value(f.n);
            p = value(f.s) + n * sigma;
            pu = part(f.s, 1, 0) + part(f.n, 1, 0) * sigma;
            pv = part(f.s, 0, 1) + part(f.n, 0, 1) * sigma;
            if (chart == 0)
                n_out = n;
            else
                n_out = n * -1.0;
            t_pose = v;
            return;
        }
        if (chart == 2 || chart == 3) {
            const CrossedCapFrame& cf = caps[static_cast<size_t>(chart - 2)];
            const double cu = std::cos(u);
            const double su = std::sin(u);
            const double cv = std::cos(v);
            const double sv = std::sin(v);
            const std::array<double, 3> er = cf.x_dir * cu + cf.y_dir * su;
            const std::array<double, 3> eth = cf.y_dir * cu - cf.x_dir * su;
            n_out = er * cv + cf.axis * sv;
            p = cf.center + er * (major + r * cv) + cf.axis * (r * sv);
            pu = eth * (major + r * cv);
            pv = (er * (-sv) + cf.axis * cv) * r;
            t_pose = cf.te;
            return;
        }

        const int bk = chart - 4;
        double th = 0.0;
        double t = 0.0;
        double dth[2][2] = {};
        require(solve_bridge(
            bk,
            u,
            v,
            th,
            t,
            dth
        ), "bridge solve failed");
        const std::array<std::array<std::array<double, 3>, 5>, 5> ser = c.series(th, t, 1);
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * t);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * t);
        const std::array<std::array<double, 3>, 3> m = mul(mb, ma);
        const std::array<double, 3> er = mul(m, c.x * std::cos(th) + c.y * std::sin(th));
        const std::array<double, 3> zt = mul(m, z0);
        const std::array<double, 3> er_th = ser[1][0] * (1.0 / major);
        const std::array<double, 3> w_tot = c.b.axis * c.b.rate + mul(mb, c.a.axis * c.a.rate);
        const std::array<double, 3> er_t = cross(w_tot, er);
        const std::array<double, 3> zt_t = cross(w_tot, zt);
        const double cp = std::cos(u);
        const double sp = std::sin(u);
        n_out = er * cp + zt * sp;
        p = ser[0][0] + n_out * r;
        const std::array<double, 3> dp_dth = ser[1][0] + er_th * (r * cp);
        const std::array<double, 3> dp_dt = ser[0][1] + (er_t * cp + zt_t * sp) * r;
        const std::array<double, 3> dp_dphi_explicit = (er * (-sp) + zt * cp) * r;
        pu = dp_dth * dth[0][0] + dp_dt * dth[1][0] + dp_dphi_explicit;
        pv = dp_dth * dth[0][1] + dp_dt * dth[1][1];
        t_pose = t;
    }

    /// Return bridge index bk when (th, t) lies strictly inside bridge bk's s0 oval, or -1.
    int in_bridge_oval(double th, double t) const {
        for (int k = 0; k < static_cast<int>(bridges.size()); ++k) {
            const CrossedBridgeSpec& br = bridges[static_cast<size_t>(k)];
            if (std::hypot(std::remainder(th - br.ths, 2.0 * PI), t - br.ts) < 0.35) {
                const std::pair<double, double> ab = eval_ab(th, t);
                if (std::hypot(ab.first, ab.second) < br.s0 - 1e-9)
                    return k;
            }
        }
        return -1;
    }

    /// Compute end-torus ribbon tube angle w in (-PI, PI] for CapCut state x = {th_w, t_w, th_cap}.
    double cap_w_angle(int e_idx, int w_side, const double x[3]) const {
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const double te = cf.te;
        const double inward = cf.inward;
        double sigma = -r;
        if (w_side == 0)
            sigma = r;
        const Fold fold{c, sigma, te, inward};
        const std::array<std::array<double, 3>, 4> y = c.derivatives(x[2], te);
        const std::array<double, 3> ny = cross(y[1], y[2]);
        const std::array<double, 3> n = ny * (1.0 / norm(ny));
        const std::array<double, 3> away = cross(n, y[1]) * (-inward / norm(y[1]));
        const std::array<double, 3> w = fold.offset(x[0], x[1]) - y[0];
        return std::atan2(dot(w, away), dot(w, n));
    }

    /// Map end-cap major angle u_th and ribbon angle w to continuous torus (u, v) coordinates.
    std::array<double, 2> cap_uv_from_lift(int e, double u_th, double w) const {
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e)];
        const int steps = static_cast<int>(cf.turn.size()) - 1;
        const std::array<std::array<double, 3>, 4> d = c.derivatives(u_th, cf.te);
        const std::array<double, 3> nn = cross(d[1], d[2]);
        const double u_wrapped = u_th - std::floor(u_th / (2.0 * PI)) * (2.0 * PI);
        const int idx = std::clamp(
            static_cast<int>(std::lround(u_wrapped / (2.0 * PI) * steps)),
            0,
            steps
        );
        const double near_v = cf.turn[static_cast<size_t>(idx)];
        const double v = std::atan2(dot(nn, cf.axis), dot(nn, d[3]));
        double signed_w = w;
        if (e == 0)
            signed_w = -w;
        return {u_th, near_v + std::remainder(v - near_v, 2.0 * PI) + signed_w};
    }

    /// Map rim major angle th on offset side (0 or 1) to end-cap torus (u, v) coordinates.
    std::array<double, 2> cap_uv_from_rim(int e, int side, double th) const {
        double w = PI;
        if (side == 0)
            w = 0.0;
        return cap_uv_from_lift(e, th, w);
    }

    /// Find existing Stage-1 vertex within tol of p or append a new vertex (attaching SW info).
    int add_or_find_vertex(
        const std::array<double, 3>& p,
        double tol = 1e-5,
        int sw_side = -1,
        double sw_u = 0.0,
        double sw_t = 0.0
    ) {
        for (int i = 0; i < static_cast<int>(verts.size()); ++i) {
            CrossedVertex& vi = verts[static_cast<size_t>(i)];
            if (norm(vi.pos - p) < tol) {
                if (sw_side >= 0 && !vi.is_sw) {
                    vi.is_sw = true;
                    vi.sw_side = sw_side;
                    vi.sw_uv = {sw_u, sw_t};
                }
                return i;
            }
        }
        CrossedVertex v;
        v.pos = p;
        if (sw_side >= 0) {
            v.is_sw = true;
            v.sw_side = sw_side;
            v.sw_uv = {sw_u, sw_t};
        }
        verts.push_back(v);
        return static_cast<int>(verts.size()) - 1;
    }

    /// Estimate witness offset side (0 or 1) and (th_w, t_w) near pose time tau for world point p.
    void witness_seed(
        const std::array<double, 3>& p,
        double tau,
        int& side_w,
        double& th_w,
        double& t_w
    ) const {
        t_w = std::clamp(tau, from, to);
        const CrossedPose ps = make_pose(t_w);
        const std::array<double, 3> v = p - ps.c;
        th_w = std::atan2(dot(v, ps.y), dot(v, ps.x));
        if (th_w < 0.0)
            th_w += 2.0 * PI;
        std::array<double, 3> p0{};
        std::array<double, 3> p1{};
        std::array<double, 3> u0{};
        std::array<double, 3> v0{};
        std::array<double, 3> n0{};
        double tp = 0.0;
        eval_chart(
            0,
            th_w,
            t_w,
            p0,
            u0,
            v0,
            n0,
            tp
        );
        eval_chart(
            1,
            th_w,
            t_w,
            p1,
            u0,
            v0,
            n0,
            tp
        );
        if (norm(p - p0) < norm(p - p1))
            side_w = 0;
        else
            side_w = 1;
    }

    /// Solve 3D intersection between bridge bk at fixed s_val and witness side w_side.
    bool solve_bridge_side(
        int bk,
        int w_side,
        double s_val,
        double& p_io,
        double& uw_io,
        double& tw_io,
        double slope[3] = nullptr
    ) const {
        const int b_chart = 4 + bk;
        for (int it = 0; it < 25; ++it) {
            std::array<double, 3> pb{};
            std::array<double, 3> pbu{};
            std::array<double, 3> pbv{};
            std::array<double, 3> nb{};
            std::array<double, 3> pw{};
            std::array<double, 3> pwu{};
            std::array<double, 3> pwv{};
            std::array<double, 3> nw{};
            double t1 = 0.0;
            double t2 = 0.0;
            eval_chart(
                b_chart,
                p_io,
                s_val,
                pb,
                pbu,
                pbv,
                nb,
                t1
            );
            eval_chart(
                w_side,
                uw_io,
                tw_io,
                pw,
                pwu,
                pwv,
                nw,
                t2
            );
            const std::array<double, 3> gap = pb - pw;
            double m[3][4] = {};
            for (int d = 0; d < 3; ++d) {
                const size_t ud = static_cast<size_t>(d);
                m[d][0] = pbu[ud];
                m[d][1] = -pwu[ud];
                m[d][2] = -pwv[ud];
                m[d][3] = -gap[ud];
            }
            if (norm(gap) < 1e-13 || (it == 24 && norm(gap) < 1e-11)) {
                if (slope != nullptr) {
                    double ms[3][4] = {};
                    for (int d = 0; d < 3; ++d) {
                        const size_t ud = static_cast<size_t>(d);
                        ms[d][0] = pbu[ud];
                        ms[d][1] = -pwu[ud];
                        ms[d][2] = -pwv[ud];
                        ms[d][3] = -pbv[ud];
                    }
                    if (!solve3(ms, slope))
                        return false;
                }
                return true;
            }
            double step[3] = {};
            if (!solve3(m, step))
                return false;
            p_io += step[0];
            uw_io += step[1];
            tw_io += step[2];
        }
        return false;
    }

    /// Compute unit 4D nullspace tangent vector tang[4] for side-side intersection state y[4].
    bool side_nullspace(
        int sA,
        int sB,
        const double y[4],
        double tang[4]
    ) const {
        std::array<double, 3> pa{};
        std::array<double, 3> pau{};
        std::array<double, 3> pav{};
        std::array<double, 3> na{};
        std::array<double, 3> pb{};
        std::array<double, 3> pbu{};
        std::array<double, 3> pbv{};
        std::array<double, 3> nb{};
        double tp = 0.0;
        eval_chart(
            sA,
            y[0],
            y[1],
            pa,
            pau,
            pav,
            na,
            tp
        );
        eval_chart(
            sB,
            y[2],
            y[3],
            pb,
            pbu,
            pbv,
            nb,
            tp
        );
        const double j_mat[3][4] = {
            {pau[0], pav[0], -pbu[0], -pbv[0]},
            {pau[1], pav[1], -pbu[1], -pbv[1]},
            {pau[2], pav[2], -pbu[2], -pbv[2]},
        };
        tang[0] = det3_cols(
            j_mat,
            1,
            2,
            3
        );
        tang[1] = -det3_cols(
            j_mat,
            0,
            2,
            3
        );
        tang[2] = det3_cols(
            j_mat,
            0,
            1,
            3
        );
        tang[3] = -det3_cols(
            j_mat,
            0,
            1,
            2
        );
        const double n4 = std::sqrt(
            tang[0] * tang[0] + tang[1] * tang[1] + tang[2] * tang[2] + tang[3] * tang[3]
        );
        if (!(n4 > 1e-12))
            return false;
        for (int k = 0; k < 4; ++k)
            tang[k] /= n4;
        return true;
    }

    /// Correct 4D side-side intersection state y[4] orthogonally to hyperplane normal tang[4].
    bool side_correct(
        int sA,
        int sB,
        double y[4],
        const double tang[4],
        double rhs3 = 0.0,
        double slope[4] = nullptr
    ) const {
        for (int it = 0; it < 22; ++it) {
            std::array<double, 3> pa{};
            std::array<double, 3> pau{};
            std::array<double, 3> pav{};
            std::array<double, 3> na{};
            std::array<double, 3> pb{};
            std::array<double, 3> pbu{};
            std::array<double, 3> pbv{};
            std::array<double, 3> nb{};
            double tp = 0.0;
            eval_chart(
                sA,
                y[0],
                y[1],
                pa,
                pau,
                pav,
                na,
                tp
            );
            eval_chart(
                sB,
                y[2],
                y[3],
                pb,
                pbu,
                pbv,
                nb,
                tp
            );
            const std::array<double, 3> gap = pa - pb;
            double m[4][5] = {
                {pau[0], pav[0], -pbu[0], -pbv[0], -gap[0]},
                {pau[1], pav[1], -pbu[1], -pbv[1], -gap[1]},
                {pau[2], pav[2], -pbu[2], -pbv[2], -gap[2]},
                {tang[0], tang[1], tang[2], tang[3], rhs3},
            };
            rhs3 = 0.0;
            double st[4] = {};
            if (!solve_n<4>(m, st))
                return false;
            const double sn =
                std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) + std::abs(st[3]);
            if (!(sn < 0.25))
                return false;
            for (int k = 0; k < 4; ++k)
                y[k] += st[k];
            if (sn < 1e-12 || (it == 21 && sn < 1e-9)) {
                if (slope != nullptr) {
                    std::array<double, 3> pa2{};
                    std::array<double, 3> pau2{};
                    std::array<double, 3> pav2{};
                    std::array<double, 3> na2{};
                    std::array<double, 3> pb2{};
                    std::array<double, 3> pbu2{};
                    std::array<double, 3> pbv2{};
                    std::array<double, 3> nb2{};
                    eval_chart(
                        sA,
                        y[0],
                        y[1],
                        pa2,
                        pau2,
                        pav2,
                        na2,
                        tp
                    );
                    eval_chart(
                        sB,
                        y[2],
                        y[3],
                        pb2,
                        pbu2,
                        pbv2,
                        nb2,
                        tp
                    );
                    double ms[4][5] = {
                        {pau2[0], pav2[0], -pbu2[0], -pbv2[0], 0.0},
                        {pau2[1], pav2[1], -pbu2[1], -pbv2[1], 0.0},
                        {pau2[2], pav2[2], -pbu2[2], -pbv2[2], 0.0},
                        {tang[0], tang[1], tang[2], tang[3], 1.0},
                    };
                    if (!solve_n<4>(ms, slope))
                        return false;
                }
                return true;
            }
        }
        return false;
    }

    /// Populate sampled poses across [from, to] and initialize both end-torus cap frames.
    void init_poses_and_caps() {
        z0 = cross(c.x, c.y);
        const int n_tau = 1024;
        poses.resize(static_cast<size_t>(n_tau + 1));
        for (int k = 0; k <= n_tau; ++k)
            poses[static_cast<size_t>(k)] = make_pose(from + (to - from) * k / n_tau);

        for (int e = 0; e < 2; ++e) {
            CrossedCapFrame& cf = caps[static_cast<size_t>(e)];
            if (e == 0) {
                cf.te = from;
                cf.inward = 1.0;
            } else {
                cf.te = to;
                cf.inward = -1.0;
            }
            cf.center = c.at_center(cf.te);
            const std::array<std::array<double, 3>, 4> d0 = c.derivatives(0.0, cf.te);
            cf.axis = cross(d0[3], d0[1]) * (1.0 / major);
            cf.x_dir = d0[3];
            cf.y_dir = cross(cf.axis, cf.x_dir);
            const int steps = 1024;
            cf.turn.resize(static_cast<size_t>(steps + 1));
            for (int i = 0; i <= steps; ++i) {
                const std::array<std::array<double, 3>, 4> di =
                    c.derivatives(2.0 * PI * i / steps, cf.te);
                const std::array<double, 3> nn = cross(di[1], di[2]);
                const double v = std::atan2(dot(nn, cf.axis), dot(nn, di[3]));
                const size_t ui = static_cast<size_t>(i);
                if (i == 0)
                    cf.turn[ui] = v;
                else
                    cf.turn[ui] =
                        cf.turn[ui - 1] + std::remainder(v - cf.turn[ui - 1], 2.0 * PI);
            }
        }
    }

    /// Refine candidate umbilic seed (th0, t0) by Newton iteration and register surviving bridges.
    void try_discover_umbilic_at(double th0, double t0, double v_scale) {
        double th = th0;
        double t = t0;
        const std::pair<double, double> ab0 = eval_ab(th, t);
        if (std::hypot(ab0.first, ab0.second) > 0.12 * v_scale)
            return;

        double jab[2][2] = {};
        bool conv = false;
        for (int k = 0; k < 25; ++k) {
            const std::pair<double, double> f = eval_ab(th, t, jab);
            if (std::hypot(f.first, f.second) < 1e-13) {
                conv = true;
                break;
            }
            const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
            if (!(std::abs(det) > 1e-10))
                break;
            const double dth = -(f.first * jab[1][1] - jab[0][1] * f.second) / det;
            const double dt = -(jab[0][0] * f.second - jab[1][0] * f.first) / det;
            if (std::hypot(dth, dt) > 0.25)
                break;
            th += dth;
            t += dt;
        }
        if (!conv || t <= from - 0.05 || t >= to + 0.05)
            return;

        th -= std::floor(th / (2.0 * PI)) * (2.0 * PI);
        bool udup = false;
        for (const std::array<double, 2>& uz : all_umbilics) {
            if (std::hypot(std::remainder(th - uz[0], 2.0 * PI), t - uz[1]) < 1e-3)
                udup = true;
        }
        if (!udup)
            all_umbilics.push_back({th, t});
        if (t <= from + 0.05 || t >= to - 0.05)
            return;

        for (const CrossedBridgeSpec& b : bridges) {
            if (std::hypot(std::remainder(th - b.ths, 2.0 * PI), t - b.ts) < 1e-3)
                return;
        }

        const CrossedPose ps = make_pose(t);
        const std::array<double, 3> er = ps.x * std::cos(th) + ps.y * std::sin(th);
        std::vector<int> surv(360, 0);
        int cnt = 0;
        for (int ip = 0; ip < 360; ++ip) {
            const double phi = 2.0 * PI * ip / 360;
            const std::array<double, 3> p =
                ps.c + er * major + (er * std::cos(phi) + ps.z * std::sin(phi)) * r;
            double tau_w = 0.0;
            if (min_other_d(
                    p,
                    t,
                    tau_w,
                    0.03
                ) >= -1e-6) {
                surv[static_cast<size_t>(ip)] = 1;
                ++cnt;
            }
        }
        if (cnt == 0 || cnt == 360)
            return;

        int i_enter = -1;
        int i_leave = -1;
        for (int ip = 0; ip < 360; ++ip) {
            const int nxt = (ip + 1) % 360;
            if (!surv[static_cast<size_t>(ip)] && surv[static_cast<size_t>(nxt)])
                i_enter = nxt;
            if (surv[static_cast<size_t>(ip)] && !surv[static_cast<size_t>(nxt)])
                i_leave = ip;
        }
        require(i_enter >= 0 && i_leave >= 0, "multi-arc meridian");

        double phi_lo = 2.0 * PI * i_enter / 360;
        double phi_hi = 2.0 * PI * i_leave / 360;
        if (phi_hi < phi_lo)
            phi_hi += 2.0 * PI;
        eval_ab(th, t, jab);
        const double col0_norm = std::hypot(jab[0][0], jab[1][0]);
        const double col1_norm = std::hypot(jab[0][1], jab[1][1]);
        const double s0 = 0.018 * std::clamp(col0_norm, 0.8 * v_scale, 1.5 * v_scale);

        CrossedBridgeSpec bs;
        bs.ths = th;
        bs.ts = t;
        bs.s0 = s0;
        bs.phi_sign = 1.0;
        bs.phi_lo_0 = phi_lo;
        bs.phi_hi_0 = phi_hi;
        bs.du_umb = 0.42 * s0 / col0_norm;
        bs.dt_umb = 0.42 * s0 / col1_norm;
        bridges.push_back(bs);
    }

    /// Scan (theta, t) grid to discover all umbilics and interior surviving bridge ovals.
    void discover_bridges_and_umbilics() {
        const double v_scale =
            std::max(1e-6, major * (std::abs(c.a.rate) + std::abs(c.b.rate)) / 1.7);
        for (int jt = 1; jt < 80; ++jt) {
            const double t0 = from + (to - from) * jt / 80;
            for (int it = 0; it < 120; ++it)
                try_discover_umbilic_at(2.0 * PI * it / 120, t0, v_scale);
        }
        require(!bridges.empty(), FOLDED);
    }

    /// Trace one BrSide intersection limb il (0 = low phi, 1 = high phi) of bridge bk.
    void trace_bridge_side_limb(int bk, int il) {
        CrossedBridgeSpec& br = bridges[static_cast<size_t>(bk)];
        const int b_chart = 4 + bk;
        double phi_seed = br.phi_hi_0;
        double dir = 1.0;
        if (il == 0) {
            phi_seed = br.phi_lo_0;
            dir = -1.0;
        }
        double a_p = 0.5 * (br.phi_lo_0 + br.phi_hi_0);
        double b_p = phi_seed + dir * 0.1;
        double tau_w = br.ts;
        for (int it = 0; it < 35; ++it) {
            const double mid = 0.5 * (a_p + b_p);
            std::array<double, 3> pm{};
            std::array<double, 3> u1{};
            std::array<double, 3> v1{};
            std::array<double, 3> n1{};
            double tm = 0.0;
            eval_chart(
                b_chart,
                mid,
                0.0,
                pm,
                u1,
                v1,
                n1,
                tm
            );
            if (min_other_d(
                    pm,
                    tm,
                    tau_w,
                    0.03
                ) >= 0.0)
                a_p = mid;
            else
                b_p = mid;
        }

        const double phi0 = 0.5 * (a_p + b_p);
        std::array<double, 3> pm{};
        std::array<double, 3> u1{};
        std::array<double, 3> v1{};
        std::array<double, 3> n1{};
        double tm = 0.0;
        eval_chart(
            b_chart,
            b_p,
            0.0,
            pm,
            u1,
            v1,
            n1,
            tm
        );
        min_other_d(
            pm,
            tm,
            tau_w,
            0.03
        );
        int w_side = 0;
        double th_w = 0.0;
        double t_w = 0.0;
        witness_seed(
            pm,
            tau_w,
            w_side,
            th_w,
            t_w
        );
        br.w_side[il] = w_side;

        const int ms = 24;
        std::vector<double> phis(static_cast<size_t>(ms + 1));
        std::vector<double> uws(static_cast<size_t>(ms + 1));
        std::vector<double> tws(static_cast<size_t>(ms + 1));
        const size_t mid_k = static_cast<size_t>(ms / 2);
        phis[mid_k] = phi0;
        uws[mid_k] = th_w;
        tws[mid_k] = t_w;
        require(
            solve_bridge_side(
                bk,
                w_side,
                0.0,
                phis[mid_k],
                uws[mid_k],
                tws[mid_k]
            ),
            "bridge mid failed"
        );
        for (int k = ms / 2 + 1; k <= ms; ++k) {
            const size_t uk = static_cast<size_t>(k);
            phis[uk] = phis[uk - 1];
            uws[uk] = uws[uk - 1];
            tws[uk] = tws[uk - 1];
            const double sv = -br.s0 + 2.0 * br.s0 * k / ms;
            require(
                solve_bridge_side(
                    bk,
                    w_side,
                    sv,
                    phis[uk],
                    uws[uk],
                    tws[uk]
                ),
                "bridge +s failed"
            );
        }
        for (int k = ms / 2 - 1; k >= 0; --k) {
            const size_t uk = static_cast<size_t>(k);
            phis[uk] = phis[uk + 1];
            uws[uk] = uws[uk + 1];
            tws[uk] = tws[uk + 1];
            const double sv = -br.s0 + 2.0 * br.s0 * k / ms;
            require(
                solve_bridge_side(
                    bk,
                    w_side,
                    sv,
                    phis[uk],
                    uws[uk],
                    tws[uk]
                ),
                "bridge -s failed"
            );
        }

        std::array<double, 3> p_lo{};
        std::array<double, 3> p_hi{};
        std::array<double, 3> du{};
        std::array<double, 3> dv{};
        std::array<double, 3> dn{};
        double tp = 0.0;
        const size_t end_k = static_cast<size_t>(ms);
        eval_chart(
            b_chart,
            phis[0],
            -br.s0,
            p_lo,
            du,
            dv,
            dn,
            tp
        );
        eval_chart(
            b_chart,
            phis[end_k],
            +br.s0,
            p_hi,
            du,
            dv,
            dn,
            tp
        );
        br.v_corner[0 + il] = add_or_find_vertex(p_lo);
        br.v_corner[2 + il] = add_or_find_vertex(p_hi);
        br.phi_corner[0 + il] = phis[0];
        br.phi_corner[2 + il] = phis[end_k];
        br.w_uv[0 + il] = {uws[0], tws[0]};
        br.w_uv[2 + il] = {uws[end_k], tws[end_k]};

        CrossedEdge e;
        e.v0 = br.v_corner[0 + il];
        e.v1 = br.v_corner[2 + il];
        e.kind = CrossedEdgeKind::BrSide;
        e.bk_or_end = bk;
        e.side_a = b_chart;
        e.side_b = w_side;
        e.ha.chart = b_chart;
        e.hb.chart = w_side;
        for (int k = 0; k <= ms; ++k) {
            const size_t uk = static_cast<size_t>(k);
            const double sv = -br.s0 + 2.0 * br.s0 * k / ms;
            std::array<double, 3> pk{};
            eval_chart(
                b_chart,
                phis[uk],
                sv,
                pk,
                du,
                dv,
                dn,
                tp
            );
            e.pts.push_back(pk);
            e.y_path.push_back({sv, phis[uk], uws[uk], tws[uk]});
            e.ha.uv.push_back({phis[uk], sv});
            e.hb.uv.push_back({uws[uk], tws[uk]});
        }
        std::array<double, 3> pm_a{};
        std::array<double, 3> pm_b{};
        std::array<double, 3> na{};
        std::array<double, 3> nb{};
        eval_chart(
            b_chart,
            phis[mid_k],
            0.0,
            pm_a,
            du,
            dv,
            na,
            tp
        );
        eval_chart(
            w_side,
            uws[mid_k],
            tws[mid_k],
            pm_b,
            du,
            dv,
            nb,
            tp
        );
        const std::array<double, 3> tang = e.pts[mid_k + 1] - e.pts[mid_k - 1];
        const bool a_fwd = dot(nb, cross(na, tang)) > 0.0;
        e.ha.forward = a_fwd;
        e.hb.forward = !a_fwd;
        edges.push_back(std::move(e));
    }

    /// Trace one BrSeam boundary edge is (0 = -s0 on Side 1, 1 = +s0 on Side 0) of bridge bk.
    void trace_bridge_seam(int bk, int is) {
        const CrossedBridgeSpec& br = bridges[static_cast<size_t>(bk)];
        const int b_chart = 4 + bk;
        double sv = +br.s0;
        int s_chart = 0;
        if (is == 0) {
            sv = -br.s0;
            s_chart = 1;
        }
        const double p0 = br.phi_corner[2 * is + 0];
        const double p1 = br.phi_corner[2 * is + 1];

        CrossedEdge e;
        e.v0 = br.v_corner[2 * is + 0];
        e.v1 = br.v_corner[2 * is + 1];
        e.kind = CrossedEdgeKind::BrSeam;
        e.bk_or_end = bk;
        e.side_a = b_chart;
        e.side_b = s_chart;
        e.fixed_param = sv;
        e.ha.chart = b_chart;
        e.hb.chart = s_chart;
        const int mp = 32;
        for (int k = 0; k <= mp; ++k) {
            const double phi = p0 + (p1 - p0) * k / mp;
            double th_s = 0.0;
            double t_s = 0.0;
            require(solve_bridge(
                bk,
                phi,
                sv,
                th_s,
                t_s
            ), "seam bridge solve");
            std::array<double, 3> pk{};
            std::array<double, 3> du{};
            std::array<double, 3> dv{};
            std::array<double, 3> dn{};
            double tp = 0.0;
            eval_chart(
                b_chart,
                phi,
                sv,
                pk,
                du,
                dv,
                dn,
                tp
            );
            e.pts.push_back(pk);
            e.y_path.push_back({phi, th_s, t_s, 0.0});
            e.ha.uv.push_back({phi, sv});
            e.hb.uv.push_back({th_s, t_s});
        }

        std::array<double, 3> pm{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n_out{};
        double tp = 0.0;
        eval_chart(
            b_chart,
            0.5 * (p0 + p1),
            sv,
            pm,
            pu,
            pv,
            n_out,
            tp
        );
        const size_t mid_k = static_cast<size_t>(mp / 2);
        const std::array<double, 3> tang = e.pts[mid_k + 1] - e.pts[mid_k - 1];
        double into_sgn = -1.0;
        if (is == 0)
            into_sgn = 1.0;
        const std::array<double, 3> into_br = pv * into_sgn;
        const bool a_fwd = dot(into_br, cross(n_out, tang)) > 0.0;
        e.ha.forward = a_fwd;
        e.hb.forward = !a_fwd;
        edges.push_back(std::move(e));
    }

    /// Build all BrSide and BrSeam Stage-1 edges for every discovered polar bridge.
    void build_stage1_bridges() {
        for (int bk = 0; bk < static_cast<int>(bridges.size()); ++bk) {
            CrossedBridgeSpec& br = bridges[static_cast<size_t>(bk)];
            const int b_chart = 4 + bk;
            std::array<double, 3> p_m{};
            std::array<double, 3> pu_m{};
            std::array<double, 3> pv_m{};
            std::array<double, 3> n_m{};
            double tp_m = 0.0;
            eval_chart(
                b_chart,
                0.5 * (br.phi_lo_0 + br.phi_hi_0),
                0.0,
                p_m,
                pu_m,
                pv_m,
                n_m,
                tp_m
            );
            if (dot(cross(pu_m, pv_m), n_m) > 0.0)
                br.phi_sign = 1.0;
            else
                br.phi_sign = -1.0;

            for (int il = 0; il < 2; ++il)
                trace_bridge_side_limb(bk, il);
            for (int is = 0; is < 2; ++is)
                trace_bridge_seam(bk, is);
        }
    }

    /// Return true when rim point (th, te) on offset side survives non-local torus poses.
    bool rim_survives_at(
        int side,
        double th,
        double te,
        double& tau_w
    ) const {
        std::array<double, 3> p{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            side,
            th,
            te,
            p,
            pu,
            pv,
            n,
            tp
        );
        return min_other_d(
            p,
            te,
            tau_w,
            0.015
        ) >= -1e-7;
    }

    /// Locate and polish a single rim survival transition (W-point or Q-point) in [lo_in, hi_in].
    CrossedRimEvent detect_rim_event(
        int e_idx,
        int side,
        double te,
        double sigma,
        double lo_in,
        double hi_in,
        bool prev,
        bool cur
    ) {
        double lo = lo_in;
        double hi = hi_in;
        double tw = te;
        for (int it = 0; it < 36; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (rim_survives_at(
                    side,
                    mid,
                    te,
                    tw
                ) == prev)
                lo = mid;
            else
                hi = mid;
        }
        const double th_tr = 0.5 * (lo + hi);
        double th_bur = hi + 1e-4;
        if (cur)
            th_bur = lo - 1e-4;
        rim_survives_at(
            side,
            th_bur,
            te,
            tw
        );

        const double greg = regular(c.frame(th_tr, te, 0), sigma);
        CrossedRimEvent rev;
        rev.end = e_idx;
        rev.rim_side = side;
        rev.enter_surv = cur;
        if (std::abs(greg) < 0.05 && std::abs(tw - te) < 0.05) {
            double a_w = th_tr - 0.05;
            double b_w = th_tr + 0.05;
            const bool ga = regular(c.frame(a_w, te, 0), sigma) > 0.0;
            for (int it = 0; it < 60; ++it) {
                const double mid = 0.5 * (a_w + b_w);
                if ((regular(c.frame(mid, te, 0), sigma) > 0.0) == ga)
                    a_w = mid;
                else
                    b_w = mid;
            }
            rev.is_w = true;
            rev.th_cap = 0.5 * (a_w + b_w);
            rev.w_side = side;
            rev.th_w = rev.th_cap;
            rev.t_w = te;
        } else {
            rev.is_w = false;
            rev.th_cap = th_tr;
            std::array<double, 3> p_tr{};
            std::array<double, 3> pu{};
            std::array<double, 3> pv{};
            std::array<double, 3> n{};
            double tp = 0.0;
            eval_chart(
                side,
                th_tr,
                te,
                p_tr,
                pu,
                pv,
                n,
                tp
            );
            witness_seed(
                p_tr,
                tw,
                rev.w_side,
                rev.th_w,
                rev.t_w
            );
            for (int it = 0; it < 30; ++it) {
                std::array<double, 3> pa{};
                std::array<double, 3> pau{};
                std::array<double, 3> pav{};
                std::array<double, 3> na{};
                std::array<double, 3> pb{};
                std::array<double, 3> pbu{};
                std::array<double, 3> pbv{};
                std::array<double, 3> nb{};
                eval_chart(
                    side,
                    rev.th_cap,
                    te,
                    pa,
                    pau,
                    pav,
                    na,
                    tp
                );
                eval_chart(
                    rev.w_side,
                    rev.th_w,
                    rev.t_w,
                    pb,
                    pbu,
                    pbv,
                    nb,
                    tp
                );
                const std::array<double, 3> gap = pa - pb;
                if (norm(gap) < 1e-13)
                    break;
                double m[3][4] = {};
                double step[3] = {};
                for (int d = 0; d < 3; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    m[d][0] = pau[ud];
                    m[d][1] = -pbu[ud];
                    m[d][2] = -pbv[ud];
                    m[d][3] = -gap[ud];
                }
                require(solve3(m, step), "Q-point singular");
                rev.th_cap += step[0];
                rev.th_w += step[1];
                rev.t_w += step[2];
            }
        }

        rev.th_cap -= std::floor(rev.th_cap / (2.0 * PI)) * (2.0 * PI);
        rev.th_w -= std::floor(rev.th_w / (2.0 * PI)) * (2.0 * PI);
        std::array<double, 3> pv_pos{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            side,
            rev.th_cap,
            te,
            pv_pos,
            pu,
            pv,
            n,
            tp
        );
        rev.vid = add_or_find_vertex(pv_pos);
        return rev;
    }

    /// Emit a surviving rim arc edge on (e_idx, side) spanning [th0, th1] from v0 to v1.
    void add_rim_arc(
        int e_idx,
        int side,
        double th0,
        double th1,
        int v0,
        int v1
    ) {
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const double te = cf.te;
        const double inward = cf.inward;
        const int c_chart = 2 + e_idx;
        CrossedEdge e;
        e.v0 = v0;
        e.v1 = v1;
        e.kind = CrossedEdgeKind::Rim;
        e.bk_or_end = e_idx;
        e.side_a = side;
        e.side_b = c_chart;
        e.fixed_param = te;
        e.ha.chart = side;
        e.hb.chart = c_chart;
        const int mr = 24;
        std::array<double, 2> prev_c = cap_uv_from_rim(e_idx, side, th0);
        for (int k = 0; k <= mr; ++k) {
            const double th = th0 + (th1 - th0) * k / mr;
            std::array<double, 3> pk{};
            std::array<double, 3> pu{};
            std::array<double, 3> pv{};
            std::array<double, 3> n{};
            double tp = 0.0;
            eval_chart(
                side,
                th,
                te,
                pk,
                pu,
                pv,
                n,
                tp
            );
            e.pts.push_back(pk);
            e.ha.uv.push_back({th, te});
            std::array<double, 2> ck = cap_uv_from_rim(e_idx, side, th);
            ck[1] = prev_c[1] + std::remainder(ck[1] - prev_c[1], 2.0 * PI);
            prev_c = ck;
            e.hb.uv.push_back(ck);
            e.y_path.push_back({th, te, ck[0], ck[1]});
        }

        std::array<double, 3> pm{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n_out{};
        double tp = 0.0;
        eval_chart(
            side,
            0.5 * (th0 + th1),
            te,
            pm,
            pu,
            pv,
            n_out,
            tp
        );
        const size_t mid_k = static_cast<size_t>(mr / 2);
        const std::array<double, 3> tang = e.pts[mid_k + 1] - e.pts[mid_k - 1];
        const bool a_fwd = dot(pv * inward, cross(n_out, tang)) > 0.0;
        e.ha.forward = a_fwd;
        e.hb.forward = !a_fwd;
        edges.push_back(std::move(e));
    }

    /// Fast boolean survival test on rim (side, th, te) updating witness pose index hint_k.
    bool rim_survives_fast(
        int side,
        double th,
        double te,
        int& hint_k
    ) const {
        double sigma = -r;
        if (side == 0)
            sigma = r;
        const Fold fold{c, sigma, te, 1.0};
        const std::array<double, 3> p = fold.offset(th, te);
        return survives_other_poses(
            p,
            te,
            0.015,
            -1e-7,
            hint_k
        );
    }

    /// Scan one rim circle (e_idx, side) for transition events and emit surviving Rim arcs.
    void scan_cap_rim_side(
        int e_idx,
        int side,
        std::vector<CrossedRimEvent>& rim_events
    ) {
        const double te = caps[static_cast<size_t>(e_idx)].te;
        double sigma = -r;
        if (side == 0)
            sigma = r;
        const int m_steps = 1440;
        int hint_k = -1;
        bool prev = rim_survives_fast(
            side,
            0.0,
            te,
            hint_k
        );
        std::vector<int> ev_indices;
        for (int i = 1; i <= m_steps; ++i) {
            const double th = 2.0 * PI * i / m_steps;
            const bool cur = rim_survives_fast(
                side,
                th,
                te,
                hint_k
            );
            if (cur != prev) {
                const CrossedRimEvent rev = detect_rim_event(
                    e_idx,
                    side,
                    te,
                    sigma,
                    2.0 * PI * (i - 1) / m_steps,
                    th,
                    prev,
                    cur
                );
                ev_indices.push_back(static_cast<int>(rim_events.size()));
                rim_events.push_back(rev);
            }
            prev = cur;
        }

        if (ev_indices.empty()) {
            require(prev, "entire rim buried");
            int vr[3] = {};
            for (int q = 0; q < 3; ++q) {
                std::array<double, 3> pk{};
                std::array<double, 3> pu{};
                std::array<double, 3> pv{};
                std::array<double, 3> n{};
                double tp = 0.0;
                eval_chart(
                    side,
                    2.0 * PI * q / 3,
                    te,
                    pk,
                    pu,
                    pv,
                    n,
                    tp
                );
                vr[q] = add_or_find_vertex(pk);
            }
            for (int q = 0; q < 3; ++q) {
                add_rim_arc(
                    e_idx,
                    side,
                    2.0 * PI * q / 3,
                    2.0 * PI * (q + 1) / 3,
                    vr[q],
                    vr[(q + 1) % 3]
                );
            }
            return;
        }

        std::sort(ev_indices.begin(), ev_indices.end(), CrossedRimEventLess{&rim_events});
        const int ne = static_cast<int>(ev_indices.size());
        for (int k = 0; k < ne; ++k) {
            const CrossedRimEvent& ra =
                rim_events[static_cast<size_t>(ev_indices[static_cast<size_t>(k)])];
            const CrossedRimEvent& rb =
                rim_events[static_cast<size_t>(ev_indices[static_cast<size_t>((k + 1) % ne)])];
            if (!ra.enter_surv)
                continue;
            const double th0 = ra.th_cap;
            double th1 = rb.th_cap;
            if (th1 <= th0)
                th1 += 2.0 * PI;
            if (th1 - th0 > 1.2 * PI) {
                const double thm = 0.5 * (th0 + th1);
                std::array<double, 3> pm{};
                std::array<double, 3> pu{};
                std::array<double, 3> pv{};
                std::array<double, 3> n{};
                double tp = 0.0;
                eval_chart(
                    side,
                    thm,
                    te,
                    pm,
                    pu,
                    pv,
                    n,
                    tp
                );
                const int vm = add_or_find_vertex(pm);
                add_rim_arc(
                    e_idx,
                    side,
                    th0,
                    thm,
                    ra.vid,
                    vm
                );
                add_rim_arc(
                    e_idx,
                    side,
                    thm,
                    th1,
                    vm,
                    rb.vid
                );
            } else {
                add_rim_arc(
                    e_idx,
                    side,
                    th0,
                    th1,
                    ra.vid,
                    rb.vid
                );
            }
        }
    }

    /// Advance CapCut state x[3] by one predictor-corrector step of length ds on end-torus fold.
    void step_cap_cut_march(
        const Fold& fold,
        double ds,
        double x[3],
        double tangent[3]
    ) const {
        double f[2] = {};
        double j[2][3] = {};
        fold.on_torus(x, f, j);
        const double nt[3] = {
            j[0][1] * j[1][2] - j[0][2] * j[1][1],
            j[0][2] * j[1][0] - j[0][0] * j[1][2],
            j[0][0] * j[1][1] - j[0][1] * j[1][0],
        };
        double nsz = std::sqrt(nt[0] * nt[0] + nt[1] * nt[1] + nt[2] * nt[2]);
        if (nt[0] * tangent[0] + nt[1] * tangent[1] + nt[2] * tangent[2] < 0.0)
            nsz = -nsz;
        for (int d = 0; d < 3; ++d) {
            tangent[d] = nt[d] / nsz;
            x[d] += ds * tangent[d];
        }
        for (int it = 0; it < 20; ++it) {
            fold.on_torus(x, f, j);
            double m[3][4] = {
                {j[0][0], j[0][1], j[0][2], -f[0]},
                {j[1][0], j[1][1], j[1][2], -f[1]},
                {tangent[0], tangent[1], tangent[2], 0.0},
            };
            double st[3] = {};
            if (!solve3(m, st))
                break;
            for (int d = 0; d < 3; ++d)
                x[d] += st[d];
            if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-12)
                break;
        }
    }

    /// Emit a traced CapCut Stage-1 edge connecting rim_events[ri] to rim_events[hit_ri].
    void emit_cap_cut_edge(
        int e_idx,
        int w_side,
        const Fold& fold,
        const CrossedRimEvent& src,
        const CrossedRimEvent& dst,
        const std::vector<std::array<double, 3>>& path
    ) {
        const int c_chart = 2 + e_idx;
        CrossedEdge e;
        e.v0 = src.vid;
        e.v1 = dst.vid;
        e.kind = CrossedEdgeKind::CapCut;
        e.bk_or_end = e_idx;
        e.side_a = c_chart;
        e.side_b = w_side;
        e.ha.chart = c_chart;
        e.hb.chart = w_side;
        e.x_path = path;
        std::array<double, 2> prev_c = cap_uv_from_rim(e_idx, src.rim_side, path.front()[2]);
        for (size_t k = 0; k < path.size(); ++k) {
            const std::array<double, 3> pk = fold.offset(path[k][0], path[k][1]);
            e.pts.push_back(pk);
            double wk = 0.0;
            if (k == 0) {
                if (src.rim_side != 0)
                    wk = PI;
            } else if (k + 1 == path.size()) {
                if (dst.rim_side != 0)
                    wk = PI;
            } else {
                wk = cap_w_angle(e_idx, w_side, path[k].data());
            }
            std::array<double, 2> ck = cap_uv_from_lift(e_idx, path[k][2], wk);
            ck[1] = prev_c[1] + std::remainder(ck[1] - prev_c[1], 2.0 * PI);
            prev_c = ck;
            e.ha.uv.push_back(ck);
            e.hb.uv.push_back({path[k][0], path[k][1]});
        }

        const size_t mid = path.size() / 2;
        std::array<double, 3> pm_a{};
        std::array<double, 3> pm_b{};
        std::array<double, 3> du{};
        std::array<double, 3> dv{};
        std::array<double, 3> na{};
        std::array<double, 3> nb{};
        double tp = 0.0;
        eval_chart(
            c_chart,
            e.ha.uv[mid][0],
            e.ha.uv[mid][1],
            pm_a,
            du,
            dv,
            na,
            tp
        );
        eval_chart(
            w_side,
            e.hb.uv[mid][0],
            e.hb.uv[mid][1],
            pm_b,
            du,
            dv,
            nb,
            tp
        );
        size_t i0 = 0;
        if (mid > 0)
            i0 = mid - 1;
        const std::array<double, 3> tang = e.pts[mid + 1] - e.pts[i0];
        const bool a_fwd = dot(nb, cross(na, tang)) > 0.0;
        e.ha.forward = a_fwd;
        e.hb.forward = !a_fwd;
        edges.push_back(std::move(e));
    }

    /// Trace all CapCut curves between Q-point rim events on end cap e_idx.
    void trace_cap_cuts(int e_idx, std::vector<CrossedRimEvent>& rim_events) {
        const double te = caps[static_cast<size_t>(e_idx)].te;
        const double inward = caps[static_cast<size_t>(e_idx)].inward;
        for (int ri = 0; ri < static_cast<int>(rim_events.size()); ++ri) {
            const CrossedRimEvent& src_ev = rim_events[static_cast<size_t>(ri)];
            if (src_ev.end != e_idx || src_ev.is_w || src_ev.cap_traced)
                continue;

            const int w_side = src_ev.w_side;
            double sigma = -r;
            if (w_side == 0)
                sigma = r;
            const Fold fold{c, sigma, te, inward};
            double x[3] = {src_ev.th_w, src_ev.t_w, src_ev.th_cap};
            double f[2] = {};
            double j[2][3] = {};
            fold.on_torus(x, f, j);
            double t3[3] = {
                j[0][1] * j[1][2] - j[0][2] * j[1][1],
                j[0][2] * j[1][0] - j[0][0] * j[1][2],
                j[0][0] * j[1][1] - j[0][1] * j[1][0],
            };
            const double sz = std::sqrt(t3[0] * t3[0] + t3[1] * t3[1] + t3[2] * t3[2]);
            for (int d = 0; d < 3; ++d)
                t3[d] /= sz;
            const double x_plus[3] = {
                x[0] + 1e-3 * t3[0],
                x[1] + 1e-3 * t3[1],
                x[2] + 1e-3 * t3[2],
            };
            const double wp = cap_w_angle(e_idx, w_side, x_plus);
            if (!(wp > 0.0 && wp < PI)) {
                for (int d = 0; d < 3; ++d)
                    t3[d] = -t3[d];
            }

            std::vector<std::array<double, 3>> path;
            path.push_back({x[0], x[1], x[2]});
            const double ds = 0.005;
            int hit_ri = -1;
            double tangent[3] = {t3[0], t3[1], t3[2]};
            for (int step_k = 0; step_k < 4000; ++step_k) {
                step_cap_cut_march(
                    fold,
                    ds,
                    x,
                    tangent
                );
                const double w_cur = cap_w_angle(e_idx, w_side, x);
                const std::array<double, 3> p_cur = fold.offset(x[0], x[1]);
                if (step_k > 3) {
                    for (int rj = 0; rj < static_cast<int>(rim_events.size()); ++rj) {
                        const CrossedRimEvent& cand = rim_events[static_cast<size_t>(rj)];
                        if (rj == ri || cand.end != e_idx || cand.cap_traced)
                            continue;
                        if (norm(p_cur - verts[static_cast<size_t>(cand.vid)].pos) < 1.5 * ds) {
                            hit_ri = rj;
                            break;
                        }
                    }
                }
                if (hit_ri >= 0)
                    break;
                if (!(w_cur > 0.0 && w_cur < PI) || (x[1] - te) * inward <= 0.0) {
                    double best_d = 1e9;
                    for (int rj = 0; rj < static_cast<int>(rim_events.size()); ++rj) {
                        const CrossedRimEvent& cand = rim_events[static_cast<size_t>(rj)];
                        if (rj == ri || cand.end != e_idx || cand.cap_traced)
                            continue;
                        const double d = norm(p_cur - verts[static_cast<size_t>(cand.vid)].pos);
                        if (d < best_d) {
                            best_d = d;
                            hit_ri = rj;
                        }
                    }
                    require(hit_ri >= 0 && best_d < 0.05, "cap cut missed target rim event");
                    break;
                }
                path.push_back({x[0], x[1], x[2]});
            }
            require(hit_ri >= 0, "cap cut did not terminate");

            const CrossedRimEvent& dst = rim_events[static_cast<size_t>(hit_ri)];
            const double phi_end =
                path.back()[2] + std::remainder(dst.th_cap - path.back()[2], 2.0 * PI);
            const double thw_end =
                path.back()[0] + std::remainder(dst.th_w - path.back()[0], 2.0 * PI);
            path.push_back({thw_end, dst.t_w, phi_end});
            rim_events[static_cast<size_t>(ri)].cap_traced = true;
            rim_events[static_cast<size_t>(hit_ri)].cap_traced = true;
            emit_cap_cut_edge(
                e_idx,
                w_side,
                fold,
                rim_events[static_cast<size_t>(ri)],
                dst,
                path
            );
        }
    }

    /// Collect all open side-side ports from Q-point rim events and polar bridge corners.
    std::vector<CrossedPort> collect_side_ports(
        const std::vector<CrossedRimEvent>& rim_events
    ) const {
        std::vector<CrossedPort> ports;
        for (const CrossedRimEvent& rev : rim_events) {
            if (!rev.is_w) {
                ports.push_back({
                    rev.vid,
                    rev.rim_side,
                    rev.w_side,
                    rev.th_cap,
                    caps[static_cast<size_t>(rev.end)].te,
                    rev.th_w,
                    rev.t_w,
                    true,
                    rev.end,
                    false,
                });
            }
        }
        require(!bridges.empty(), FOLDED);
        for (int bk = 0; bk < static_cast<int>(bridges.size()); ++bk) {
            const CrossedBridgeSpec& br = bridges[static_cast<size_t>(bk)];
            for (int is = 0; is < 2; ++is) {
                double sv = +br.s0;
                int s_side = 0;
                if (is == 0) {
                    sv = -br.s0;
                    s_side = 1;
                }
                for (int il = 0; il < 2; ++il) {
                    const int idx = 2 * is + il;
                    double th_s = 0.0;
                    double t_s = 0.0;
                    (void)solve_bridge(
                        bk,
                        br.phi_corner[idx],
                        sv,
                        th_s,
                        t_s
                    );
                    th_s -= std::floor(th_s / (2.0 * PI)) * (2.0 * PI);
                    double uw = br.w_uv[idx][0];
                    const double tw = br.w_uv[idx][1];
                    uw -= std::floor(uw / (2.0 * PI)) * (2.0 * PI);
                    ports.push_back({
                        br.v_corner[idx],
                        s_side,
                        br.w_side[il],
                        th_s,
                        t_s,
                        uw,
                        tw,
                        false,
                        bk,
                        false,
                    });
                }
            }
        }
        return ports;
    }

    /// Emit a SideSide Stage-1 edge from sampled 4D parameter path ypath.
    void emit_side_edge(
        int sA,
        int sB,
        int v0,
        int v1,
        bool sw0,
        bool sw1,
        const std::vector<std::array<double, 4>>& ypath
    ) {
        CrossedEdge e;
        e.v0 = v0;
        e.v1 = v1;
        e.kind = CrossedEdgeKind::SideSide;
        e.side_a = sA;
        e.side_b = sB;
        e.sw_v0 = sw0;
        e.sw_v1 = sw1;
        e.y_path = ypath;
        e.ha.chart = sA;
        e.hb.chart = sB;
        for (const std::array<double, 4>& y : ypath) {
            std::array<double, 3> pk{};
            std::array<double, 3> du{};
            std::array<double, 3> dv{};
            std::array<double, 3> dn{};
            double tp = 0.0;
            eval_chart(
                sA,
                y[0],
                y[1],
                pk,
                du,
                dv,
                dn,
                tp
            );
            e.pts.push_back(pk);
            e.ha.uv.push_back({y[0], y[1]});
            e.hb.uv.push_back({y[2], y[3]});
        }
        const size_t mid = ypath.size() / 2;
        std::array<double, 3> pma{};
        std::array<double, 3> pmb{};
        std::array<double, 3> du{};
        std::array<double, 3> dv{};
        std::array<double, 3> na{};
        std::array<double, 3> nb{};
        double tp = 0.0;
        eval_chart(
            sA,
            ypath[mid][0],
            ypath[mid][1],
            pma,
            du,
            dv,
            na,
            tp
        );
        eval_chart(
            sB,
            ypath[mid][2],
            ypath[mid][3],
            pmb,
            du,
            dv,
            nb,
            tp
        );
        size_t i0 = 0;
        if (mid > 0)
            i0 = mid - 1;
        const size_t i1 = std::min(ypath.size() - 1, mid + 1);
        const std::array<double, 3> tang = e.pts[i1] - e.pts[i0];
        const bool a_fwd = dot(nb, cross(na, tang)) > 0.0;
        e.ha.forward = a_fwd;
        e.hb.forward = !a_fwd;
        edges.push_back(std::move(e));
    }

    /// Continue a self-crease from y[4] at radius rho down to its swallowtail vertex.
    int handoff_swallowtail_crease(
        int side,
        const Fold& fold,
        const double y[4],
        double du,
        double dt,
        double rho,
        int start_i,
        std::string_view crease_err,
        std::string_view sw_err,
        std::vector<std::array<double, 4>>& out_path
    ) {
        const int n_sw = 24;
        std::vector<std::array<double, 3>> cx(static_cast<size_t>(n_sw + 1));
        cx[static_cast<size_t>(n_sw)] = {
            y[0] + 0.5 * du,
            0.5 * (y[1] + y[3]),
            std::atan2(dt, du),
        };
        for (int i = n_sw; i >= 1; --i) {
            const size_t ui = static_cast<size_t>(i);
            if (i < n_sw)
                cx[ui] = cx[ui + 1];
            require(crease_exact(fold, rho * i / n_sw, cx[ui].data()), crease_err);
        }
        cx[0] = {
            (4.0 * cx[1][0] - cx[2][0]) / 3.0,
            (4.0 * cx[1][1] - cx[2][1]) / 3.0,
            (4.0 * cx[1][2] - cx[2][2]) / 3.0,
        };
        require(swallowtail_exact(fold, cx[0].data()), sw_err);
        const double u_ref = y[0];
        for (int i = start_i; i >= 0; --i) {
            const size_t ui = static_cast<size_t>(i);
            const double rk = rho * i / n_sw;
            const double m_u = u_ref + std::remainder(cx[ui][0] - u_ref, 2.0 * PI);
            const double ua = m_u - rk * std::cos(cx[ui][2]);
            const double ta = cx[ui][1] - rk * std::sin(cx[ui][2]);
            const double ub_raw = m_u + rk * std::cos(cx[ui][2]);
            const double ub = y[2] + std::remainder(ub_raw - y[2], 2.0 * PI);
            const double tb = cx[ui][1] + rk * std::sin(cx[ui][2]);
            out_path.push_back({ua, ta, ub, tb});
        }
        return add_or_find_vertex(
            fold.offset(cx[0][0], cx[0][1]),
            1e-5,
            side,
            cx[0][0],
            cx[0][1]
        );
    }

    /// Find closest unused destination port matching (sA, sB) in parameter space to y[4].
    int find_nearest_unused_port(
        const std::vector<CrossedPort>& ports,
        int sA,
        int sB,
        const double y[4],
        bool& swapped_out,
        double& best_d_out
    ) const {
        int hit_pj = -1;
        swapped_out = false;
        best_d_out = 1e9;
        for (int pj = 0; pj < static_cast<int>(ports.size()); ++pj) {
            const CrossedPort& dp = ports[static_cast<size_t>(pj)];
            if (dp.used)
                continue;
            if (dp.sA == sA && dp.sB == sB) {
                const double d =
                    std::hypot(std::remainder(y[0] - dp.uA, 2.0 * PI), y[1] - dp.tA) +
                    std::hypot(std::remainder(y[2] - dp.uB, 2.0 * PI), y[3] - dp.tB);
                if (d < best_d_out) {
                    best_d_out = d;
                    hit_pj = pj;
                    swapped_out = false;
                }
            }
            if (dp.sB == sA && dp.sA == sB) {
                const double d =
                    std::hypot(std::remainder(y[0] - dp.uB, 2.0 * PI), y[1] - dp.tB) +
                    std::hypot(std::remainder(y[2] - dp.uA, 2.0 * PI), y[3] - dp.tA);
                if (d < best_d_out) {
                    best_d_out = d;
                    hit_pj = pj;
                    swapped_out = true;
                }
            }
        }
        return hit_pj;
    }

    /// Append matched destination port coordinates unwrapped relative to ref_y[4] onto ypath.
    void append_port_endpoint(
        const CrossedPort& dp,
        bool swapped,
        const double ref_y[4],
        std::vector<std::array<double, 4>>& ypath
    ) const {
        double target_u0 = dp.uA;
        double target_t0 = dp.tA;
        double target_u1 = dp.uB;
        double target_t1 = dp.tB;
        if (swapped) {
            target_u0 = dp.uB;
            target_t0 = dp.tB;
            target_u1 = dp.uA;
            target_t1 = dp.tA;
        }
        ypath.push_back({
            ref_y[0] + std::remainder(target_u0 - ref_y[0], 2.0 * PI),
            target_t0,
            ref_y[2] + std::remainder(target_u1 - ref_y[2], 2.0 * PI),
            target_t1,
        });
    }

    /// March one open side-side crease starting at ports[pi] until hitting another port or SW.
    void march_open_side_port(int pi, std::vector<CrossedPort>& ports) {
        const CrossedPort& sp = ports[static_cast<size_t>(pi)];
        double y[4] = {sp.uA, sp.tA, sp.uB, sp.tB};
        double tang[4] = {};
        const double init_rho =
            0.5 * std::hypot(std::remainder(y[2] - y[0], 2.0 * PI), y[3] - y[1]);
        if (!(sp.sA == sp.sB && init_rho < 0.22)) {
            require(side_nullspace(
                sp.sA,
                sp.sB,
                y,
                tang
            ), "port nullspace failed");
            if (sp.is_rim) {
                const double inward = caps[static_cast<size_t>(sp.end_or_bk)].inward;
                if (tang[1] * inward < 0.0) {
                    for (double& v : tang)
                        v = -v;
                }
            } else {
                double jab[2][2] = {};
                const std::pair<double, double> ab = eval_ab(y[0], y[1], jab);
                const double d_ab2 =
                    ab.first * (jab[0][0] * tang[0] + jab[0][1] * tang[1]) +
                    ab.second * (jab[1][0] * tang[0] + jab[1][1] * tang[1]);
                if (d_ab2 < 0.0) {
                    for (double& v : tang)
                        v = -v;
                }
            }
        }

        ports[static_cast<size_t>(pi)].used = true;
        std::vector<std::array<double, 4>> ypath;
        ypath.push_back({y[0], y[1], y[2], y[3]});
        const double ds = 0.008;
        int end_vid = -1;
        bool hit_sw = false;

        for (int step_k = 0; step_k < 5000; ++step_k) {
            if (sp.sA == sp.sB) {
                const double du = std::remainder(y[2] - y[0], 2.0 * PI);
                const double dt = y[3] - y[1];
                const double rho = 0.5 * std::hypot(du, dt);
                if (rho < 0.22) {
                    double sigma = -r;
                    if (sp.sA == 0)
                        sigma = r;
                    const Fold fold{c, sigma, to, -1.0};
                    end_vid = handoff_swallowtail_crease(
                        sp.sA,
                        fold,
                        y,
                        du,
                        dt,
                        rho,
                        23,
                        "crease handoff failed",
                        "swallowtail polish failed",
                        ypath
                    );
                    hit_sw = true;
                    break;
                }
            }

            double nt[4] = {};
            require(side_nullspace(
                sp.sA,
                sp.sB,
                y,
                nt
            ), "march nullspace failed");
            if (nt[0] * tang[0] + nt[1] * tang[1] + nt[2] * tang[2] + nt[3] * tang[3] < 0.0) {
                for (double& v : nt)
                    v = -v;
            }
            for (int k = 0; k < 4; ++k) {
                tang[k] = nt[k];
                y[k] += ds * tang[k];
            }

            if (step_k >= 1) {
                bool pre_swap = false;
                double pre_d = 1e9;
                const int pre_pj =
                    find_nearest_unused_port(
                        ports,
                        sp.sA,
                        sp.sB,
                        y,
                        pre_swap,
                        pre_d
                    );
                if (pre_pj >= 0 && pre_d < 1.6 * ds) {
                    CrossedPort& dp = ports[static_cast<size_t>(pre_pj)];
                    dp.used = true;
                    append_port_endpoint(
                        dp,
                        pre_swap,
                        ypath.back().data(),
                        ypath
                    );
                    end_vid = dp.vid;
                    break;
                }
            }

            require(side_correct(
                sp.sA,
                sp.sB,
                y,
                tang
            ), "march correct failed");
            if (step_k >= 1) {
                const bool hit_bdy =
                    step_k > 2 &&
                    (y[1] <= from || y[1] >= to || y[3] <= from || y[3] >= to ||
                     in_bridge_oval(y[0], y[1]) >= 0 || in_bridge_oval(y[2], y[3]) >= 0);
                bool swapped = false;
                double best_d = 1e9;
                const int hit_pj =
                    find_nearest_unused_port(
                        ports,
                        sp.sA,
                        sp.sB,
                        y,
                        swapped,
                        best_d
                    );
                if (hit_pj >= 0 && (best_d < 2.2 * ds || (hit_bdy && best_d < 0.1))) {
                    CrossedPort& dp = ports[static_cast<size_t>(hit_pj)];
                    dp.used = true;
                    append_port_endpoint(
                        dp,
                        swapped,
                        y,
                        ypath
                    );
                    end_vid = dp.vid;
                    break;
                }
            }
            ypath.push_back({y[0], y[1], y[2], y[3]});
        }

        require(end_vid >= 0, "open side-side march did not terminate");
        emit_side_edge(
            sp.sA,
            sp.sB,
            sp.vid,
            end_vid,
            false,
            hit_sw,
            ypath
        );
    }

    /// Return true when (th, t) lies within 0.035 in UV of an already traced edge on side.
    bool near_traced_side_uv(int side, double th, double t) const {
        for (const CrossedEdge& ed : edges) {
            for (const CrossedHalfEdge* he : {&ed.ha, &ed.hb}) {
                if (he->chart != side)
                    continue;
                for (const std::array<double, 2>& uv : he->uv) {
                    if (std::hypot(std::remainder(th - uv[0], 2.0 * PI), t - uv[1]) < 0.035)
                        return true;
                }
            }
        }
        return false;
    }

    /// Return true when point (th, t) on offset side is inside a bridge oval or survives poses.
    bool lens_survives_at(
        int side,
        double th,
        double t,
        double& tw
    ) const {
        if (in_bridge_oval(th, t) >= 0) {
            tw = t;
            return true;
        }
        std::array<double, 3> p{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            side,
            th,
            t,
            p,
            pu,
            pv,
            n,
            tp
        );
        return min_other_d(
            p,
            t,
            tw,
            0.015
        ) >= -1e-7;
    }

    /// Polish a closed-lens seed y0[4] on offset side and march both branches to swallowtails.
    void trace_closed_lens_from_seed(
        int side,
        const Fold& fold,
        double th_z,
        double t,
        double tw
    ) {
        std::array<double, 3> pz{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            side,
            th_z,
            t,
            pz,
            pu,
            pv,
            n,
            tp
        );
        int w_side = -1;
        double th_w = 0.0;
        double t_w = 0.0;
        witness_seed(
            pz,
            tw,
            w_side,
            th_w,
            t_w
        );
        require(w_side == side, "unexpected uncovered cross-side loop");

        double y0[4] = {th_z, t, th_w, t_w};
        double t0[4] = {};
        for (int it = 0; it < 25; ++it) {
            std::array<double, 3> pa{};
            std::array<double, 3> pau{};
            std::array<double, 3> pav{};
            std::array<double, 3> na{};
            std::array<double, 3> pb{};
            std::array<double, 3> pbu{};
            std::array<double, 3> pbv{};
            std::array<double, 3> nb{};
            eval_chart(
                side,
                y0[0],
                y0[1],
                pa,
                pau,
                pav,
                na,
                tp
            );
            eval_chart(
                side,
                y0[2],
                y0[3],
                pb,
                pbu,
                pbv,
                nb,
                tp
            );
            const std::array<double, 3> gap = pa - pb;
            if (norm(gap) < 1e-13)
                break;
            double m[3][4] = {};
            double st[3] = {};
            for (int d = 0; d < 3; ++d) {
                const size_t ud = static_cast<size_t>(d);
                m[d][0] = pau[ud];
                m[d][1] = -pbu[ud];
                m[d][2] = -pbv[ud];
                m[d][3] = -gap[ud];
            }
            require(solve3(m, st), "lens seed polish failed");
            y0[0] += st[0];
            y0[2] += st[1];
            y0[3] += st[2];
        }
        require(side_nullspace(
            side,
            side,
            y0,
            t0
        ), "lens nullspace failed");

        std::array<std::vector<std::array<double, 4>>, 2> ways;
        int v_end[2] = {-1, -1};
        const double ds = 0.006;
        for (int dir = 0; dir < 2; ++dir) {
            double y[4] = {y0[0], y0[1], y0[2], y0[3]};
            double dir_sgn = -1.0;
            if (dir == 0)
                dir_sgn = 1.0;
            double tang[4] = {
                dir_sgn * t0[0],
                dir_sgn * t0[1],
                dir_sgn * t0[2],
                dir_sgn * t0[3],
            };
            for (int sk = 0; sk < 3000; ++sk) {
                double nt[4] = {};
                require(side_nullspace(
                    side,
                    side,
                    y,
                    nt
                ), "lens march nullspace");
                if (nt[0] * tang[0] + nt[1] * tang[1] + nt[2] * tang[2] + nt[3] * tang[3] < 0.0) {
                    for (double& v : nt)
                        v = -v;
                }
                for (int k = 0; k < 4; ++k) {
                    tang[k] = nt[k];
                    y[k] += ds * tang[k];
                }
                require(side_correct(
                    side,
                    side,
                    y,
                    tang
                ), "lens march correct");
                const double du = std::remainder(y[2] - y[0], 2.0 * PI);
                const double dt = y[3] - y[1];
                const double rho = 0.5 * std::hypot(du, dt);
                if (rho < 0.22) {
                    v_end[dir] = handoff_swallowtail_crease(
                        side,
                        fold,
                        y,
                        du,
                        dt,
                        rho,
                        24,
                        "lens crease failed",
                        "lens swallowtail failed",
                        ways[static_cast<size_t>(dir)]
                    );
                    break;
                }
                ways[static_cast<size_t>(dir)].push_back({y[0], y[1], y[2], y[3]});
            }
            require(v_end[dir] >= 0, "lens march did not hit swallowtail");
        }

        std::vector<std::array<double, 4>> full(ways[1].rbegin(), ways[1].rend());
        full.push_back({y0[0], y0[1], y0[2], y0[3]});
        full.insert(full.end(), ways[0].begin(), ways[0].end());
        emit_side_edge(
            side,
            side,
            v_end[1],
            v_end[0],
            true,
            true,
            full
        );
    }

    /// Fast boolean survival test on side sheet (fold, th, t) updating witness pose index hint_k.
    bool lens_survives_fast(
        const Fold& fold,
        double th,
        double t,
        int& hint_k
    ) const {
        if (in_bridge_oval(th, t) >= 0)
            return true;
        const std::array<double, 3> p = fold.offset(th, t);
        return survives_other_poses(
            p,
            t,
            0.015,
            -1e-7,
            hint_k
        );
    }

    /// Bisect a lens survival transition in [lo, hi] and trace an uncovered non-local closed lens.
    void bisect_and_trace_lens_seed(
        int side,
        const Fold& fold,
        double lo,
        double hi,
        double t,
        bool p_s,
        bool c_s,
        int& hint_k
    ) {
        for (int it = 0; it < 28; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (lens_survives_fast(
                    fold,
                    mid,
                    t,
                    hint_k
                ) == p_s)
                lo = mid;
            else
                hi = mid;
        }
        const double th_z = 0.5 * (lo + hi);
        if (in_bridge_oval(lo, t) >= 0 || in_bridge_oval(hi, t) >= 0 ||
            in_bridge_oval(th_z, t) >= 0 || near_traced_side_uv(side, th_z, t))
            return;
        double probe_th = hi + 1e-4;
        if (c_s)
            probe_th = lo - 1e-4;
        double tw = t;
        lens_survives_at(
            side,
            probe_th,
            t,
            tw
        );
        if (std::abs(tw - t) >= 0.12)
            trace_closed_lens_from_seed(
                side,
                fold,
                th_z,
                t,
                tw
            );
    }

    /// Scan both offset side sheets for isolated closed self-intersection lenses between two SWs.
    void discover_closed_lenses() {
        for (int side = 0; side < 2; ++side) {
            double sigma = -r;
            if (side == 0)
                sigma = r;
            const Fold fold{c, sigma, to, -1.0};
            const int nt_s = 120;
            const int nu_s = 180;
            int hint_k = -1;
            for (int jt = 1; jt < nt_s; ++jt) {
                const double t = from + (to - from) * jt / nt_s;
                bool p_s = lens_survives_fast(
                    fold,
                    0.0,
                    t,
                    hint_k
                );
                for (int iu = 1; iu <= nu_s; ++iu) {
                    const double th = 2.0 * PI * iu / nu_s;
                    const bool c_s = lens_survives_fast(
                        fold,
                        th,
                        t,
                        hint_k
                    );
                    if (c_s != p_s)
                        bisect_and_trace_lens_seed(
                            side,
                            fold,
                            2.0 * PI * (iu - 1) / nu_s,
                            th,
                            t,
                            p_s,
                            c_s,
                            hint_k
                        );
                    p_s = c_s;
                }
            }
        }
    }

    /// Execute Stage 1 topological discovery of bridges, rims, cap cuts, and side creases.
    void build_stage1() {
        init_poses_and_caps();
        discover_bridges_and_umbilics();
        build_stage1_bridges();

        std::vector<CrossedRimEvent> rim_events;
        for (int e_idx = 0; e_idx < 2; ++e_idx) {
            for (int side = 0; side < 2; ++side)
                scan_cap_rim_side(e_idx, side, rim_events);
            trace_cap_cuts(e_idx, rim_events);
        }

        std::vector<CrossedPort> ports = collect_side_ports(rim_events);
        for (int pi = 0; pi < static_cast<int>(ports.size()); ++pi) {
            if (!ports[static_cast<size_t>(pi)].used)
                march_open_side_port(pi, ports);
        }

        discover_closed_lenses();
    }

    /// Wrap angle u into the half-open interval [u0, u0 + 2 * PI).
    static double wrap_to(double u, double u0) {
        return u - std::floor((u - u0) / (2.0 * PI)) * (2.0 * PI);
    }

    /// Polish midpoint of CapCut segment k at fractional offset alpha on its end-torus fold.
    void eval_split_cap_cut_mid(
        const CrossedEdge& e,
        size_t k,
        double alpha,
        std::array<double, 3>& p_mid,
        std::array<double, 2>& uva_mid,
        std::array<double, 2>& uvb_mid,
        std::array<double, 3>& x_mid
    ) const {
        const int e_idx = e.bk_or_end;
        const int w_side = e.side_b;
        double sigma = -r;
        if (w_side == 0)
            sigma = r;
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const Fold fold{c, sigma, cf.te, cf.inward};
        double x[3] = {};
        double tang[3] = {};
        for (int d = 0; d < 3; ++d) {
            const size_t ud = static_cast<size_t>(d);
            x[d] = e.x_path[k][ud] + alpha * (e.x_path[k + 1][ud] - e.x_path[k][ud]);
            tang[d] = e.x_path[k + 1][ud] - e.x_path[k][ud];
        }
        const double tsz = std::hypot(std::hypot(tang[0], tang[1]), tang[2]);
        for (double& v : tang)
            v /= tsz;
        for (int it = 0; it < 25; ++it) {
            double f[2] = {};
            double j[2][3] = {};
            fold.on_torus(x, f, j);
            double m[3][4] = {
                {j[0][0], j[0][1], j[0][2], -f[0]},
                {j[1][0], j[1][1], j[1][2], -f[1]},
                {tang[0], tang[1], tang[2], 0.0},
            };
            double st[3] = {};
            require(solve3(m, st), "split CapCut");
            for (int d = 0; d < 3; ++d)
                x[d] += st[d];
            if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-13)
                break;
        }
        p_mid = fold.offset(x[0], x[1]);
        const double wk = cap_w_angle(e_idx, w_side, x);
        std::array<double, 2> ck = cap_uv_from_lift(e_idx, x[2], wk);
        ck[0] = e.ha.uv[k][0] + std::remainder(ck[0] - e.ha.uv[k][0], 2.0 * PI);
        ck[1] = e.ha.uv[k][1] + std::remainder(ck[1] - e.ha.uv[k][1], 2.0 * PI);
        uva_mid = ck;
        uvb_mid = {x[0], x[1]};
        x_mid = {x[0], x[1], x[2]};
    }

    /// Polish midpoint of SideSide segment k at fractional offset alpha on both side sheets.
    void eval_split_side_side_mid(
        const CrossedEdge& e,
        size_t k,
        double alpha,
        std::array<double, 3>& p_mid,
        std::array<double, 2>& uva_mid,
        std::array<double, 2>& uvb_mid,
        std::array<double, 4>& y_mid
    ) const {
        double y[4] = {};
        double tang[4] = {};
        for (int d = 0; d < 4; ++d) {
            const size_t ud = static_cast<size_t>(d);
            y[d] = e.y_path[k][ud] + alpha * (e.y_path[k + 1][ud] - e.y_path[k][ud]);
            tang[d] = e.y_path[k + 1][ud] - e.y_path[k][ud];
        }
        const double rho_chk =
            0.5 * std::hypot(std::remainder(y[2] - y[0], 2.0 * PI), y[3] - y[1]);
        if (e.side_a == e.side_b && rho_chk < 0.16) {
            double sigma = -r;
            if (e.side_a == 0)
                sigma = r;
            const Fold fold{c, sigma, to, -1.0};
            const double du = std::remainder(y[2] - y[0], 2.0 * PI);
            const double dt = y[3] - y[1];
            const double rho = 0.5 * std::hypot(du, dt);
            double cx[3] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
            require(crease_exact(fold, rho, cx), "split SideSide crease");
            const double m_u =
                e.y_path[k][0] + std::remainder(cx[0] - e.y_path[k][0], 2.0 * PI);
            y[0] = m_u - rho * std::cos(cx[2]);
            y[1] = cx[1] - rho * std::sin(cx[2]);
            y[2] =
                e.y_path[k][2] +
                std::remainder(m_u + rho * std::cos(cx[2]) - e.y_path[k][2], 2.0 * PI);
            y[3] = cx[1] + rho * std::sin(cx[2]);
        } else {
            const double n4 = std::sqrt(
                tang[0] * tang[0] + tang[1] * tang[1] + tang[2] * tang[2] + tang[3] * tang[3]
            );
            for (double& v : tang)
                v /= n4;
            require(side_correct(
                e.side_a,
                e.side_b,
                y,
                tang
            ), "split SideSide");
        }
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            e.side_a,
            y[0],
            y[1],
            p_mid,
            pu,
            pv,
            n,
            tp
        );
        uva_mid = {y[0], y[1]};
        uvb_mid = {y[2], y[3]};
        y_mid = {y[0], y[1], y[2], y[3]};
    }

    /// Split Stage-1 edge e at fractional polyline index (k + alpha) and return the upper half.
    CrossedEdge split_edge_at(CrossedEdge& e, size_t k, double alpha) {
        CrossedEdge hi;
        hi.kind = e.kind;
        hi.bk_or_end = e.bk_or_end;
        hi.side_a = e.side_a;
        hi.side_b = e.side_b;
        hi.fixed_param = e.fixed_param;
        hi.ha.chart = e.ha.chart;
        hi.ha.forward = e.ha.forward;
        hi.hb.chart = e.hb.chart;
        hi.hb.forward = e.hb.forward;

        std::array<double, 3> p_mid{};
        std::array<double, 2> uva_mid{};
        std::array<double, 2> uvb_mid{};
        std::array<double, 3> x_mid{};
        std::array<double, 4> y_mid{};

        if (e.kind == CrossedEdgeKind::Rim) {
            const double th = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            const double te = e.fixed_param;
            std::array<double, 3> pu{};
            std::array<double, 3> pv{};
            std::array<double, 3> n{};
            double tp = 0.0;
            eval_chart(
                e.side_a,
                th,
                te,
                p_mid,
                pu,
                pv,
                n,
                tp
            );
            uva_mid = {th, te};
            std::array<double, 2> ck = cap_uv_from_rim(e.bk_or_end, e.side_a, th);
            ck[1] = e.hb.uv[k][1] + std::remainder(ck[1] - e.hb.uv[k][1], 2.0 * PI);
            uvb_mid = ck;
            y_mid = {th, te, ck[0], ck[1]};
        } else if (e.kind == CrossedEdgeKind::BrSeam) {
            const double phi = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            const double sv = e.fixed_param;
            double th_s = 0.0;
            double t_s = 0.0;
            require(solve_bridge(
                e.bk_or_end,
                phi,
                sv,
                th_s,
                t_s
            ), "split BrSeam");
            th_s = e.hb.uv[k][0] + std::remainder(th_s - e.hb.uv[k][0], 2.0 * PI);
            std::array<double, 3> pu{};
            std::array<double, 3> pv{};
            std::array<double, 3> n{};
            double tp = 0.0;
            eval_chart(
                e.side_a,
                phi,
                sv,
                p_mid,
                pu,
                pv,
                n,
                tp
            );
            uva_mid = {phi, sv};
            uvb_mid = {th_s, t_s};
            y_mid = {phi, th_s, t_s, 0.0};
        } else if (e.kind == CrossedEdgeKind::BrSide) {
            const double sv = e.y_path[k][0] + alpha * (e.y_path[k + 1][0] - e.y_path[k][0]);
            double phi = e.y_path[k][1] + alpha * (e.y_path[k + 1][1] - e.y_path[k][1]);
            double uw = e.y_path[k][2] + alpha * (e.y_path[k + 1][2] - e.y_path[k][2]);
            double tw = e.y_path[k][3] + alpha * (e.y_path[k + 1][3] - e.y_path[k][3]);
            require(solve_bridge_side(
                e.bk_or_end,
                e.side_b,
                sv,
                phi,
                uw,
                tw
            ), "split BrSide");
            uw = e.hb.uv[k][0] + std::remainder(uw - e.hb.uv[k][0], 2.0 * PI);
            std::array<double, 3> pu{};
            std::array<double, 3> pv{};
            std::array<double, 3> n{};
            double tp = 0.0;
            eval_chart(
                e.side_a,
                phi,
                sv,
                p_mid,
                pu,
                pv,
                n,
                tp
            );
            uva_mid = {phi, sv};
            uvb_mid = {uw, tw};
            y_mid = {sv, phi, uw, tw};
        } else if (e.kind == CrossedEdgeKind::CapCut) {
            eval_split_cap_cut_mid(
                e,
                k,
                alpha,
                p_mid,
                uva_mid,
                uvb_mid,
                x_mid
            );
        } else {
            eval_split_side_side_mid(
                e,
                k,
                alpha,
                p_mid,
                uva_mid,
                uvb_mid,
                y_mid
            );
        }

        verts.push_back({p_mid, false, -1, {0.0, 0.0}});
        const int v_mid = static_cast<int>(verts.size()) - 1;
        hi.v0 = v_mid;
        hi.v1 = e.v1;
        hi.sw_v0 = false;
        hi.sw_v1 = e.sw_v1;
        e.v1 = v_mid;
        e.sw_v1 = false;

        hi.pts.push_back(p_mid);
        hi.pts.insert(
            hi.pts.end(),
            e.pts.begin() + static_cast<std::ptrdiff_t>(k + 1),
            e.pts.end()
        );
        e.pts.resize(k + 1);
        e.pts.push_back(p_mid);

        hi.ha.uv.push_back(uva_mid);
        hi.ha.uv.insert(
            hi.ha.uv.end(),
            e.ha.uv.begin() + static_cast<std::ptrdiff_t>(k + 1),
            e.ha.uv.end()
        );
        e.ha.uv.resize(k + 1);
        e.ha.uv.push_back(uva_mid);

        hi.hb.uv.push_back(uvb_mid);
        hi.hb.uv.insert(
            hi.hb.uv.end(),
            e.hb.uv.begin() + static_cast<std::ptrdiff_t>(k + 1),
            e.hb.uv.end()
        );
        e.hb.uv.resize(k + 1);
        e.hb.uv.push_back(uvb_mid);

        if (e.kind == CrossedEdgeKind::CapCut) {
            hi.x_path.push_back(x_mid);
            hi.x_path.insert(
                hi.x_path.end(),
                e.x_path.begin() + static_cast<std::ptrdiff_t>(k + 1),
                e.x_path.end()
            );
            e.x_path.resize(k + 1);
            e.x_path.push_back(x_mid);
        } else {
            hi.y_path.push_back(y_mid);
            hi.y_path.insert(
                hi.y_path.end(),
                e.y_path.begin() + static_cast<std::ptrdiff_t>(k + 1),
                e.y_path.end()
            );
            e.y_path.resize(k + 1);
            e.y_path.push_back(y_mid);
        }
        return hi;
    }

    /// Compute signed coordinate distance from v to target_val (wrapped modulo 2 * PI if periodic).
    static double signed_line_diff(double v, double target_val, bool periodic_coord) {
        if (periodic_coord)
            return std::remainder(v - target_val, 2.0 * PI);
        return v - target_val;
    }

    /// Snap split UV junction on matching half-edge (h_lo, h_hi) onto exact grid line target_val.
    static void snap_split_half_edge_uv(
        CrossedHalfEdge& h_lo,
        CrossedHalfEdge& h_hi,
        int w_idx,
        int which,
        int target_chart,
        int coord,
        double target_val,
        bool periodic_coord
    ) {
        if (w_idx != which || h_lo.chart != target_chart)
            return;
        const size_t ucoord = static_cast<size_t>(coord);
        double& vlo = h_lo.uv.back()[ucoord];
        double& vhi = h_hi.uv.front()[ucoord];
        if (periodic_coord)
            vlo = vlo - std::remainder(vlo - target_val, 2.0 * PI);
        else
            vlo = target_val;
        vhi = vlo;
    }

    /// Evaluate target UV coordinate along CapCut segment k at fractional offset mid for bisection.
    double eval_bisect_cap_cut_coord(
        const CrossedEdge& e_copy,
        size_t k,
        double mid,
        int which,
        int coord
    ) const {
        const int e_idx = e_copy.bk_or_end;
        const int w_side = e_copy.side_b;
        double sigma = -r;
        if (w_side == 0)
            sigma = r;
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const Fold fold{c, sigma, cf.te, cf.inward};
        double x[3] = {};
        double tang[3] = {};
        for (int d = 0; d < 3; ++d) {
            const size_t ud = static_cast<size_t>(d);
            x[d] = e_copy.x_path[k][ud] + mid * (e_copy.x_path[k + 1][ud] - e_copy.x_path[k][ud]);
            tang[d] = e_copy.x_path[k + 1][ud] - e_copy.x_path[k][ud];
        }
        const double tsz = std::hypot(std::hypot(tang[0], tang[1]), tang[2]);
        for (double& v : tang)
            v /= tsz;
        for (int nit = 0; nit < 15; ++nit) {
            double f[2] = {};
            double j[2][3] = {};
            fold.on_torus(x, f, j);
            double mm[3][4] = {
                {j[0][0], j[0][1], j[0][2], -f[0]},
                {j[1][0], j[1][1], j[1][2], -f[1]},
                {tang[0], tang[1], tang[2], 0.0},
            };
            double st[3] = {};
            if (!solve3(mm, st))
                break;
            for (int d = 0; d < 3; ++d)
                x[d] += st[d];
            if (std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]) < 1e-11)
                break;
        }
        if (which == 0) {
            const double wk = cap_w_angle(e_idx, w_side, x);
            return cap_uv_from_lift(e_idx, x[2], wk)[static_cast<size_t>(coord)];
        }
        return x[coord];
    }

    /// Evaluate target UV coordinate along SideSide segment k at fractional offset mid.
    double eval_bisect_side_side_coord(
        const CrossedEdge& e_copy,
        size_t k,
        double mid,
        int which,
        int coord
    ) const {
        double y[4] = {};
        double tang[4] = {};
        for (int d = 0; d < 4; ++d) {
            const size_t ud = static_cast<size_t>(d);
            y[d] = e_copy.y_path[k][ud] + mid * (e_copy.y_path[k + 1][ud] - e_copy.y_path[k][ud]);
            tang[d] = e_copy.y_path[k + 1][ud] - e_copy.y_path[k][ud];
        }
        const double rho_chk =
            0.5 * std::hypot(std::remainder(y[2] - y[0], 2.0 * PI), y[3] - y[1]);
        if (e_copy.side_a == e_copy.side_b && rho_chk < 0.16) {
            double sigma = -r;
            if (e_copy.side_a == 0)
                sigma = r;
            const Fold fold{c, sigma, to, -1.0};
            const double du = std::remainder(y[2] - y[0], 2.0 * PI);
            const double dt = y[3] - y[1];
            const double rho = 0.5 * std::hypot(du, dt);
            double cx[3] = {y[0] + 0.5 * du, 0.5 * (y[1] + y[3]), std::atan2(dt, du)};
            (void)crease_exact(fold, rho, cx);
            const double m_u =
                e_copy.y_path[k][0] + std::remainder(cx[0] - e_copy.y_path[k][0], 2.0 * PI);
            y[0] = m_u - rho * std::cos(cx[2]);
            y[1] = cx[1] - rho * std::sin(cx[2]);
            y[2] =
                e_copy.y_path[k][2] +
                std::remainder(m_u + rho * std::cos(cx[2]) - e_copy.y_path[k][2], 2.0 * PI);
            y[3] = cx[1] + rho * std::sin(cx[2]);
        } else {
            const double n4 = std::sqrt(
                tang[0] * tang[0] + tang[1] * tang[1] + tang[2] * tang[2] + tang[3] * tang[3]
            );
            for (double& v : tang)
                v /= n4;
            (void)side_correct(
                e_copy.side_a,
                e_copy.side_b,
                y,
                tang
            );
        }
        return y[2 * which + coord];
    }

    /// Evaluate target UV coordinate along any Stage-1 edge segment k at fractional offset mid.
    double eval_bisect_line_coord(
        const CrossedEdge& e_copy,
        size_t k,
        double mid,
        int which,
        int coord
    ) const {
        if (e_copy.kind == CrossedEdgeKind::Rim) {
            const double th =
                e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
            if (which == 0) {
                if (coord == 0)
                    return th;
                return e_copy.fixed_param;
            }
            return cap_uv_from_rim(e_copy.bk_or_end, e_copy.side_a, th)[static_cast<size_t>(coord)];
        }
        if (e_copy.kind == CrossedEdgeKind::BrSeam) {
            const double phi =
                e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
            double th_s = 0.0;
            double t_s = 0.0;
            (void)solve_bridge(
                e_copy.bk_or_end,
                phi,
                e_copy.fixed_param,
                th_s,
                t_s
            );
            if (coord == 0)
                return th_s;
            return t_s;
        }
        if (e_copy.kind == CrossedEdgeKind::BrSide) {
            const double sv =
                e_copy.y_path[k][0] + mid * (e_copy.y_path[k + 1][0] - e_copy.y_path[k][0]);
            double phi =
                e_copy.y_path[k][1] + mid * (e_copy.y_path[k + 1][1] - e_copy.y_path[k][1]);
            double uw =
                e_copy.y_path[k][2] + mid * (e_copy.y_path[k + 1][2] - e_copy.y_path[k][2]);
            double tw =
                e_copy.y_path[k][3] + mid * (e_copy.y_path[k + 1][3] - e_copy.y_path[k][3]);
            (void)solve_bridge_side(
                e_copy.bk_or_end,
                e_copy.side_b,
                sv,
                phi,
                uw,
                tw
            );
            if (coord == 0)
                return uw;
            return tw;
        }
        if (e_copy.kind == CrossedEdgeKind::CapCut)
            return eval_bisect_cap_cut_coord(
                e_copy,
                k,
                mid,
                which,
                coord
            );
        return eval_bisect_side_side_coord(
            e_copy,
            k,
            mid,
            which,
            coord
        );
    }

    /// Split all Stage-1 edges on target_chart wherever coordinate coord crosses target_val.
    void split_all_at_line(
        int target_chart,
        int coord,
        double target_val,
        bool periodic_coord
    ) {
        const size_t ucoord = static_cast<size_t>(coord);
        for (int which = 0; which < 2; ++which) {
            for (size_t ei = 0; ei < edges.size(); ++ei) {
                const bool is_side_rim_t =
                    edges[ei].kind == CrossedEdgeKind::Rim &&
                    coord == 1 &&
                    (target_chart == 0 || target_chart == 1);
                if (is_side_rim_t)
                    continue;

                const CrossedHalfEdge* he_ptr = &edges[ei].hb;
                if (which == 0)
                    he_ptr = &edges[ei].ha;
                const CrossedHalfEdge& he = *he_ptr;
                if (he.chart != target_chart)
                    continue;

                const size_t m = he.uv.size();
                for (size_t k = 0; k + 1 < m; ++k) {
                    const double d0 =
                        signed_line_diff(he.uv[k][ucoord], target_val, periodic_coord);
                    const double d1 =
                        signed_line_diff(he.uv[k + 1][ucoord], target_val, periodic_coord);
                    if (k > 0 && std::abs(d0) <= 1e-7) {
                        double dp = 0.0;
                        double dn = 0.0;
                        for (size_t kp = k; kp-- > 0;) {
                            dp = signed_line_diff(he.uv[kp][ucoord], target_val, periodic_coord);
                            if (std::abs(dp) > 1e-7)
                                break;
                        }
                        for (size_t kn = k + 1; kn < m; ++kn) {
                            dn = signed_line_diff(he.uv[kn][ucoord], target_val, periodic_coord);
                            if (std::abs(dn) > 1e-7)
                                break;
                        }
                        const double df = std::hypot(
                            he.uv[k][0] - he.uv.front()[0],
                            he.uv[k][1] - he.uv.front()[1]
                        );
                        const double db = std::hypot(
                            he.uv[k][0] - he.uv.back()[0],
                            he.uv[k][1] - he.uv.back()[1]
                        );
                        if (dp * dn < 0.0 && df >= 1e-5 && db >= 1e-5) {
                            CrossedEdge tail = split_edge_at(edges[ei], k, 0.0);
                            snap_split_half_edge_uv(
                                edges[ei].ha,
                                tail.ha,
                                0,
                                which,
                                target_chart,
                                coord,
                                target_val,
                                periodic_coord
                            );
                            snap_split_half_edge_uv(
                                edges[ei].hb,
                                tail.hb,
                                1,
                                which,
                                target_chart,
                                coord,
                                target_val,
                                periodic_coord
                            );
                            edges.push_back(std::move(tail));
                            break;
                        }
                    }

                    if (std::abs(d0) <= 1e-7 || std::abs(d1) <= 1e-7)
                        continue;
                    if (!((d0 < 0.0 && d1 > 0.0) || (d0 > 0.0 && d1 < 0.0)) ||
                        std::abs(d1 - d0) > 1.5)
                        continue;

                    double lo = 0.0;
                    double hi_a = 1.0;
                    const bool neg0 = d0 < 0.0;
                    for (int it = 0; it < 46; ++it) {
                        const double mid = 0.5 * (lo + hi_a);
                        const double val_mid =
                            eval_bisect_line_coord(
                                edges[ei],
                                k,
                                mid,
                                which,
                                coord
                            );
                        if ((signed_line_diff(val_mid, target_val, periodic_coord) < 0.0) == neg0)
                            lo = mid;
                        else
                            hi_a = mid;
                    }
                    const double alpha = 0.5 * (lo + hi_a);
                    const double u_est = he.uv[k][0] + alpha * (he.uv[k + 1][0] - he.uv[k][0]);
                    const double t_est = he.uv[k][1] + alpha * (he.uv[k + 1][1] - he.uv[k][1]);
                    const double d_front =
                        std::hypot(u_est - he.uv.front()[0], t_est - he.uv.front()[1]);
                    const double d_back =
                        std::hypot(u_est - he.uv.back()[0], t_est - he.uv.back()[1]);
                    if (d_front < 1e-5 || d_back < 1e-5)
                        continue;

                    CrossedEdge tail = split_edge_at(edges[ei], k, alpha);
                    snap_split_half_edge_uv(
                        edges[ei].ha,
                        tail.ha,
                        0,
                        which,
                        target_chart,
                        coord,
                        target_val,
                        periodic_coord
                    );
                    snap_split_half_edge_uv(
                        edges[ei].hb,
                        tail.hb,
                        1,
                        which,
                        target_chart,
                        coord,
                        target_val,
                        periodic_coord
                    );
                    edges.push_back(std::move(tail));
                    break;
                }
            }
        }
    }

    /// Fit 3D quintic Hermite curve for a split Rim edge e.
    void fit_rim_stage1_edge(BRep& b, CrossedEdge& e) {
        const double th0 = e.ha.uv.front()[0];
        const double th1 = e.ha.uv.back()[0];
        const double te = e.fixed_param;
        double sgn = -1.0;
        if (th1 >= th0)
            sgn = 1.0;
        const double span = std::abs(th1 - th0);
        double sigma = -r;
        if (e.side_a == 0)
            sigma = r;
        const Fold fold{c, sigma, te, 1.0};
        NurbsCurve world;
        for (int n = 16; n <= 512; n *= 2) {
            const double h = span / n;
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                nurbs_hermite::QuinticSpan& sp = wsp[static_cast<size_t>(i)];
                sp.first = h * i;
                if (i + 1 == n)
                    sp.last = span;
                else
                    sp.last = h * (i + 1);
                std::array<std::array<double, 3>, 5> dd0{};
                sp.start = pt(fold.offset(th0 + sgn * sp.first, te, &dd0));
                sp.start_derivative = vec(dd0[0] * sgn);
                sp.start_second = vec(dd0[2]);
                std::array<std::array<double, 3>, 5> dd1{};
                sp.end = pt(fold.offset(th0 + sgn * sp.last, te, &dd1));
                sp.end_derivative = vec(dd1[0] * sgn);
                sp.end_second = vec(dd1[2]);
            }
            world = nurbs_hermite::quintic(wsp);
            for (int i = 0; i < n; ++i) {
                const double sm = h * (i + 0.5);
                const Point pm = world.point_at(sm);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                worst = std::max(worst, norm(p3 - fold.offset(th0 + sgn * sm, te)));
            }
            if (worst <= 0.05 * tolerance)
                break;
        }
        require(world.is_valid(), "Rim world invalid");
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.straight_a = true;
        e.straight_b = false;
    }

    /// Evaluate 3D world and 2D side-sheet second-order Hermite endpoint data for BrSeam node.
    static void eval_br_seam_node_jet(
        const Fold& fold,
        const std::array<double, 2>& uv,
        const Vec2Val& d1,
        const Vec2Val& d2,
        Point& fp,
        Vector& f1,
        Vector& f2,
        Point& wp,
        Vector& w1,
        Vector& w2
    ) {
        std::array<std::array<double, 3>, 5> dd{};
        wp = pt(fold.offset(uv[0], uv[1], &dd));
        const double a = d1.v[0];
        const double bq = d1.v[1];
        const double a2 = d2.v[0];
        const double b2 = d2.v[1];
        w1 = vec(dd[0] * a + dd[1] * bq);
        w2 = vec(
            dd[2] * (a * a) + dd[3] * (2.0 * a * bq) + dd[4] * (bq * bq) +
            dd[0] * a2 + dd[1] * b2
        );
        fp = Point(uv[0], uv[1], 0.0);
        f1 = Vector(a, bq, 0.0);
        f2 = Vector(a2, b2, 0.0);
    }

    /// Fit 3D quintic Hermite curve and 2D side pcurve for a split BrSeam edge e.
    void fit_br_seam_stage1_edge(BRep& b, CrossedEdge& e) {
        const int bk = e.bk_or_end;
        const double p0 = e.ha.uv.front()[0];
        const double p1 = e.ha.uv.back()[0];
        const double sv = e.fixed_param;
        double sgn = -1.0;
        if (p1 >= p0)
            sgn = 1.0;
        const double span = std::abs(p1 - p0);
        double sigma = -r;
        if (e.side_b == 0)
            sigma = r;
        const Fold fold{c, sigma, to, -1.0};
        const double ref_u = e.hb.uv.front()[0];
        NurbsCurve world;
        NurbsCurve flat_s;
        for (int n = 8; n <= 256; n *= 2) {
            const double h = span / n;
            std::vector<std::array<double, 2>> uv(static_cast<size_t>(n + 1));
            std::vector<Vec2Val> d1(static_cast<size_t>(n + 1));
            double prev_u = ref_u;
            for (int i = 0; i <= n; ++i) {
                double phi = p0 + sgn * h * i;
                if (i == n)
                    phi = p1;
                double th_s = 0.0;
                double t_s = 0.0;
                double dth[2][2] = {};
                require(solve_bridge(
                    bk,
                    phi,
                    sv,
                    th_s,
                    t_s,
                    dth
                ), "BrSeam fit solve");
                th_s = prev_u + std::remainder(th_s - prev_u, 2.0 * PI);
                prev_u = th_s;
                const size_t ui = static_cast<size_t>(i);
                uv[ui] = {th_s, t_s};
                d1[ui] = {{dth[0][0] * sgn, dth[1][0] * sgn}};
            }
            const std::vector<Vec2Val> d2 = second(d1, h);
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> fsp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                wsp[ui].first = h * i;
                fsp[ui].first = h * i;
                double last_s = h * (i + 1);
                if (i + 1 == n)
                    last_s = span;
                wsp[ui].last = last_s;
                fsp[ui].last = last_s;
                eval_br_seam_node_jet(
                    fold,
                    uv[ui],
                    d1[ui],
                    d2[ui],
                    fsp[ui].start,
                    fsp[ui].start_derivative,
                    fsp[ui].start_second,
                    wsp[ui].start,
                    wsp[ui].start_derivative,
                    wsp[ui].start_second
                );
                eval_br_seam_node_jet(
                    fold,
                    uv[ui + 1],
                    d1[ui + 1],
                    d2[ui + 1],
                    fsp[ui].end,
                    fsp[ui].end_derivative,
                    fsp[ui].end_second,
                    wsp[ui].end,
                    wsp[ui].end_derivative,
                    wsp[ui].end_second
                );
            }
            world = nurbs_hermite::quintic(wsp);
            flat_s = nurbs_hermite::quintic(fsp);
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                const double sm = h * (i + 0.5);
                std::array<double, 3> pk{};
                std::array<double, 3> du{};
                std::array<double, 3> dv{};
                std::array<double, 3> dn{};
                double tp = 0.0;
                eval_chart(
                    4 + bk,
                    p0 + sgn * sm,
                    sv,
                    pk,
                    du,
                    dv,
                    dn,
                    tp
                );
                const Point pm = world.point_at(sm);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                worst = std::max(worst, norm(p3 - pk));
            }
            if (worst <= 0.05 * tolerance)
                break;
        }
        require(world.is_valid() && flat_s.is_valid(), "BrSeam spline invalid");
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.straight_a = true;
        e.pc_b = Curve2d(flat_s);
        e.has_pcb = true;
    }

    /// Evaluate 3D world, 2D bridge, and 2D side Hermite endpoint data for BrSide node.
    static void eval_br_side_node_jet(
        const Fold& fold,
        double sv,
        double sgn,
        const std::array<double, 3>& qi,
        const Vec3Val& d1,
        const Vec3Val& d2,
        Point& bp,
        Vector& b1,
        Vector& b2,
        Point& sp,
        Vector& s1,
        Vector& s2,
        Point& wp,
        Vector& w1,
        Vector& w2
    ) {
        std::array<std::array<double, 3>, 5> dd{};
        wp = pt(fold.offset(qi[1], qi[2], &dd));
        const double a = d1.v[1];
        const double bq = d1.v[2];
        const double a2v = d2.v[1];
        const double b2v = d2.v[2];
        w1 = vec(dd[0] * a + dd[1] * bq);
        w2 = vec(
            dd[2] * (a * a) + dd[3] * (2.0 * a * bq) + dd[4] * (bq * bq) +
            dd[0] * a2v + dd[1] * b2v
        );
        bp = Point(qi[0], sv, 0.0);
        b1 = Vector(d1.v[0], sgn, 0.0);
        b2 = Vector(d2.v[0], 0.0, 0.0);
        sp = Point(qi[1], qi[2], 0.0);
        s1 = Vector(a, bq, 0.0);
        s2 = Vector(a2v, b2v, 0.0);
    }

    /// Fit 3D quintic Hermite curve and 2D bridge/side pcurves for a split BrSide edge e.
    void fit_br_side_stage1_edge(BRep& b, CrossedEdge& e) {
        const int bk = e.bk_or_end;
        const int w_side = e.side_b;
        const double s0_v = e.y_path.front()[0];
        const double s1_v = e.y_path.back()[0];
        double sgn = -1.0;
        if (s1_v >= s0_v)
            sgn = 1.0;
        const double span = std::abs(s1_v - s0_v);
        double sigma = -r;
        if (w_side == 0)
            sigma = r;
        const Fold fold{c, sigma, to, -1.0};
        NurbsCurve world;
        NurbsCurve flat_br;
        NurbsCurve flat_w;
        for (int n = 8; n <= 256; n *= 2) {
            const double h = span / n;
            std::vector<std::array<double, 3>> q(static_cast<size_t>(n + 1));
            std::vector<Vec3Val> d1(static_cast<size_t>(n + 1));
            for (int i = 0; i <= n; ++i) {
                double sv = s0_v + sgn * h * i;
                if (i == n)
                    sv = s1_v;
                const double f = static_cast<double>(i) / n * (e.y_path.size() - 1);
                const size_t kz = std::min(static_cast<size_t>(f), e.y_path.size() - 2);
                const double af = f - static_cast<double>(kz);
                double phi = e.y_path[kz][1] + af * (e.y_path[kz + 1][1] - e.y_path[kz][1]);
                double uw = e.y_path[kz][2] + af * (e.y_path[kz + 1][2] - e.y_path[kz][2]);
                double tw = e.y_path[kz][3] + af * (e.y_path[kz + 1][3] - e.y_path[kz][3]);
                double sl[3] = {};
                require(solve_bridge_side(
                    bk,
                    w_side,
                    sv,
                    phi,
                    uw,
                    tw,
                    sl
                ), "BrSide node solve");
                const size_t ui = static_cast<size_t>(i);
                if (i > 0)
                    uw = q[ui - 1][1] + std::remainder(uw - q[ui - 1][1], 2.0 * PI);
                else
                    uw = e.hb.uv.front()[0] + std::remainder(uw - e.hb.uv.front()[0], 2.0 * PI);
                q[ui] = {phi, uw, tw};
                d1[ui] = {{sl[0] * sgn, sl[1] * sgn, sl[2] * sgn}};
            }
            const std::vector<Vec3Val> d2 = second(d1, h);
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> bsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> ssp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                double last_s = h * (i + 1);
                double sv1 = s0_v + sgn * h * (i + 1);
                if (i + 1 == n) {
                    last_s = span;
                    sv1 = s1_v;
                }
                const double sv0 = s0_v + sgn * h * i;
                wsp[ui].first = h * i;
                bsp[ui].first = h * i;
                ssp[ui].first = h * i;
                wsp[ui].last = last_s;
                bsp[ui].last = last_s;
                ssp[ui].last = last_s;
                eval_br_side_node_jet(
                    fold,
                    sv0,
                    sgn,
                    q[ui],
                    d1[ui],
                    d2[ui],
                    bsp[ui].start,
                    bsp[ui].start_derivative,
                    bsp[ui].start_second,
                    ssp[ui].start,
                    ssp[ui].start_derivative,
                    ssp[ui].start_second,
                    wsp[ui].start,
                    wsp[ui].start_derivative,
                    wsp[ui].start_second
                );
                eval_br_side_node_jet(
                    fold,
                    sv1,
                    sgn,
                    q[ui + 1],
                    d1[ui + 1],
                    d2[ui + 1],
                    bsp[ui].end,
                    bsp[ui].end_derivative,
                    bsp[ui].end_second,
                    ssp[ui].end,
                    ssp[ui].end_derivative,
                    ssp[ui].end_second,
                    wsp[ui].end,
                    wsp[ui].end_derivative,
                    wsp[ui].end_second
                );
            }
            world = nurbs_hermite::quintic(wsp);
            flat_br = nurbs_hermite::quintic(bsp);
            flat_w = nurbs_hermite::quintic(ssp);
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                const double sm = h * (i + 0.5);
                const double svm = s0_v + sgn * sm;
                double phi = 0.5 * (q[ui][0] + q[ui + 1][0]);
                double uw = 0.5 * (q[ui][1] + q[ui + 1][1]);
                double tw = 0.5 * (q[ui][2] + q[ui + 1][2]);
                (void)solve_bridge_side(
                    bk,
                    w_side,
                    svm,
                    phi,
                    uw,
                    tw
                );
                const Point pm = world.point_at(sm);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                worst = std::max(worst, norm(p3 - fold.offset(uw, tw)));
            }
            if (worst <= 0.05 * tolerance)
                break;
        }
        require(
            world.is_valid() && flat_br.is_valid() && flat_w.is_valid(),
            "BrSide spline invalid"
        );
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.pc_a = Curve2d(flat_br);
        e.has_pca = true;
        e.pc_b = Curve2d(flat_w);
        e.has_pcb = true;
    }

    /// Solve CapCut state x[3] and optional slope sl[3] at chord projection parameter xi.
    static bool solve_cap_cut_xi(
        const Fold& fold,
        const std::array<double, 3>& xp0,
        const double u_hat[3],
        double xi,
        double x[3],
        double sl[3]
    ) {
        for (int it = 0; it < 25; ++it) {
            double f[2] = {};
            double j[2][3] = {};
            fold.on_torus(x, f, j);
            const double f2 =
                (x[0] - xp0[0]) * u_hat[0] +
                (x[1] - xp0[1]) * u_hat[1] +
                (x[2] - xp0[2]) * u_hat[2] -
                xi;
            double m[3][4] = {
                {j[0][0], j[0][1], j[0][2], -f[0]},
                {j[1][0], j[1][1], j[1][2], -f[1]},
                {u_hat[0], u_hat[1], u_hat[2], -f2},
            };
            double st[3] = {};
            if (!solve3(m, st))
                return false;
            const double sn = std::abs(st[0]) + std::abs(st[1]) + std::abs(st[2]);
            if (!(sn < 0.5))
                return false;
            for (int d = 0; d < 3; ++d)
                x[d] += st[d];
            if (sn < 1e-11 || (it == 24 && sn < 1e-5)) {
                if (sl != nullptr) {
                    fold.on_torus(x, f, j);
                    double ms[3][4] = {
                        {j[0][0], j[0][1], j[0][2], 0.0},
                        {j[1][0], j[1][1], j[1][2], 0.0},
                        {u_hat[0], u_hat[1], u_hat[2], 1.0},
                    };
                    if (!solve3(ms, sl))
                        return false;
                }
                return true;
            }
        }
        return false;
    }

    /// Return true when 3D endpoint slope d1[idx] disagrees excessively with secant to nxt.
    static bool bad_end_vec3(
        const std::vector<std::array<double, 3>>& q,
        const std::vector<Vec3Val>& d1,
        const std::vector<char>& has_d,
        double h,
        int idx,
        int nxt,
        double sgn
    ) {
        const size_t uidx = static_cast<size_t>(idx);
        const size_t unxt = static_cast<size_t>(nxt);
        if (!has_d[uidx])
            return true;
        double nd2 = 0.0;
        double ns2 = 0.0;
        double dt = 0.0;
        for (int d = 0; d < 3; ++d) {
            const size_t ud = static_cast<size_t>(d);
            const double sv = sgn * (q[unxt][ud] - q[uidx][ud]) / h;
            nd2 += d1[uidx].v[ud] * d1[uidx].v[ud];
            ns2 += sv * sv;
            dt += d1[uidx].v[ud] * sv;
        }
        const double nd = std::sqrt(nd2);
        const double ns = std::sqrt(ns2);
        return !(nd > 1e-12 && nd <= 2.2 * ns && dt >= 0.75 * nd * ns);
    }

    /// Fit 3D quintic Hermite curve and 2D witness-side pcurve for a split CapCut edge e.
    void fit_cap_cut_stage1_edge(BRep& b, CrossedEdge& e) {
        const int e_idx = e.bk_or_end;
        const int w_side = e.side_b;
        double sigma = -r;
        if (w_side == 0)
            sigma = r;
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const Fold fold{c, sigma, cf.te, cf.inward};
        const std::vector<std::array<double, 3>>& xp = e.x_path;
        const std::array<double, 3>& xp0 = xp.front();
        const double dx[3] = {
            xp.back()[0] - xp0[0],
            xp.back()[1] - xp0[1],
            xp.back()[2] - xp0[2],
        };
        const double span = std::hypot(std::hypot(dx[0], dx[1]), dx[2]);
        const double u_hat[3] = {dx[0] / span, dx[1] / span, dx[2] / span};

        NurbsCurve world;
        NurbsCurve flat_w;
        for (int n = 6; n <= 512; n *= 2) {
            const double h = span / n;
            std::vector<std::array<double, 3>> q(static_cast<size_t>(n + 1));
            std::vector<Vec3Val> d1(static_cast<size_t>(n + 1));
            std::vector<char> has_d(static_cast<size_t>(n + 1), 1);
            size_t kz = 0;
            for (int i = 0; i <= n; ++i) {
                double xi = h * i;
                if (i == n)
                    xi = span;
                while (kz + 2 < xp.size() &&
                       ((xp[kz + 1][0] - xp0[0]) * u_hat[0] +
                        (xp[kz + 1][1] - xp0[1]) * u_hat[1] +
                        (xp[kz + 1][2] - xp0[2]) * u_hat[2]) < xi) {
                    ++kz;
                }
                const double xi0 =
                    (xp[kz][0] - xp0[0]) * u_hat[0] +
                    (xp[kz][1] - xp0[1]) * u_hat[1] +
                    (xp[kz][2] - xp0[2]) * u_hat[2];
                const double xi1 =
                    (xp[kz + 1][0] - xp0[0]) * u_hat[0] +
                    (xp[kz + 1][1] - xp0[1]) * u_hat[1] +
                    (xp[kz + 1][2] - xp0[2]) * u_hat[2];
                const double af = std::clamp((xi - xi0) / std::max(1e-12, xi1 - xi0), 0.0, 1.0);
                double x[3] = {
                    xp[kz][0] + af * (xp[kz + 1][0] - xp[kz][0]),
                    xp[kz][1] + af * (xp[kz + 1][1] - xp[kz][1]),
                    xp[kz][2] + af * (xp[kz + 1][2] - xp[kz][2]),
                };
                if (i == 0) {
                    x[0] = xp.front()[0];
                    x[1] = xp.front()[1];
                    x[2] = xp.front()[2];
                }
                if (i == n) {
                    x[0] = xp.back()[0];
                    x[1] = xp.back()[1];
                    x[2] = xp.back()[2];
                }
                double sl[3] = {};
                const bool ok = solve_cap_cut_xi(
                    fold,
                    xp0,
                    u_hat,
                    xi,
                    x,
                    sl
                );
                const size_t ui = static_cast<size_t>(i);
                if (i == 0 || i == n) {
                    std::array<double, 3> end_pt = xp.back();
                    if (i == 0)
                        end_pt = xp.front();
                    const bool drifted =
                        !ok ||
                        norm(fold.offset(x[0], x[1]) - fold.offset(end_pt[0], end_pt[1])) > 1e-9;
                    if (drifted) {
                        q[ui] = end_pt;
                        has_d[ui] = 0;
                    } else {
                        q[ui] = {x[0], x[1], x[2]};
                        d1[ui] = {{sl[0], sl[1], sl[2]}};
                    }
                } else {
                    require(ok, "CapCut node solve");
                    q[ui] = {x[0], x[1], x[2]};
                    d1[ui] = {{sl[0], sl[1], sl[2]}};
                }
            }

            if (bad_end_vec3(
                    q,
                    d1,
                    has_d,
                    h,
                    0,
                    1,
                    1.0
                )) {
                for (int d = 0; d < 3; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    d1[0].v[ud] = (q[1][ud] - q[0][ud]) / h;
                }
            }
            if (bad_end_vec3(
                    q,
                    d1,
                    has_d,
                    h,
                    n,
                    n - 1,
                    -1.0
                )) {
                const size_t un = static_cast<size_t>(n);
                for (int d = 0; d < 3; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    d1[un].v[ud] = (q[un][ud] - q[un - 1][ud]) / h;
                }
            }

            const std::vector<Vec3Val> d2 = second(d1, h);
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> ssp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                double last_s = h * (i + 1);
                if (i + 1 == n)
                    last_s = span;
                wsp[ui].first = h * i;
                ssp[ui].first = h * i;
                wsp[ui].last = last_s;
                ssp[ui].last = last_s;
                eval_br_seam_node_jet(
                    fold,
                    {q[ui][0], q[ui][1]},
                    {{d1[ui].v[0], d1[ui].v[1]}},
                    {{d2[ui].v[0], d2[ui].v[1]}},
                    ssp[ui].start,
                    ssp[ui].start_derivative,
                    ssp[ui].start_second,
                    wsp[ui].start,
                    wsp[ui].start_derivative,
                    wsp[ui].start_second
                );
                eval_br_seam_node_jet(
                    fold,
                    {q[ui + 1][0], q[ui + 1][1]},
                    {{d1[ui + 1].v[0], d1[ui + 1].v[1]}},
                    {{d2[ui + 1].v[0], d2[ui + 1].v[1]}},
                    ssp[ui].end,
                    ssp[ui].end_derivative,
                    ssp[ui].end_second,
                    wsp[ui].end,
                    wsp[ui].end_derivative,
                    wsp[ui].end_second
                );
            }
            world = nurbs_hermite::quintic(wsp);
            flat_w = nurbs_hermite::quintic(ssp);
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                const double xim = h * (i + 0.5);
                double xm[3] = {
                    0.5 * (q[ui][0] + q[ui + 1][0]),
                    0.5 * (q[ui][1] + q[ui + 1][1]),
                    0.5 * (q[ui][2] + q[ui + 1][2]),
                };
                (void)solve_cap_cut_xi(
                    fold,
                    xp0,
                    u_hat,
                    xim,
                    xm,
                    nullptr
                );
                const Point pm = world.point_at(xim);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                worst = std::max(worst, norm(p3 - fold.offset(xm[0], xm[1])));
            }
            if (worst <= 0.05 * tolerance || h <= 1.5e-3)
                break;
        }
        require(world.is_valid() && flat_w.is_valid(), "CapCut spline invalid");
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.straight_a = false;
        e.pc_b = Curve2d(flat_w);
        e.has_pcb = true;
    }

    /// Evaluate 3D world and 2D side Hermite endpoint data for a swallowtail crease node.
    static void eval_sw_crease_node_jet(
        const Fold& fold_a,
        double rho,
        double sign,
        double u_sh,
        const std::array<double, 3>& cxi,
        const std::array<double, 3>& di,
        const Vec3Val& sec_i,
        Point& uv,
        Vector& uv1,
        Vector& uv2,
        Point& w,
        Vector& w1,
        Vector& w2
    ) {
        const double ev[2] = {std::cos(cxi[2]), std::sin(cxi[2])};
        const double tv[2] = {-ev[1], ev[0]};
        const double s1 = di[2];
        const double s2 = sec_i.v[2];
        double p[2] = {};
        double p1[2] = {};
        double p2[2] = {};
        for (int z = 0; z < 2; ++z) {
            const size_t uz = static_cast<size_t>(z);
            p[z] = cxi[uz] + sign * rho * ev[z];
            p1[z] = di[uz] + sign * (ev[z] + rho * tv[z] * s1);
            p2[z] =
                sec_i.v[uz] + sign * (2.0 * tv[z] * s1 + rho * (tv[z] * s2 - ev[z] * s1 * s1));
        }
        std::array<std::array<double, 3>, 5> dd{};
        w = pt(fold_a.offset(p[0], p[1], &dd));
        w1 = vec(dd[0] * p1[0] + dd[1] * p1[1]);
        w2 = vec(
            dd[2] * (p1[0] * p1[0]) + dd[3] * (2.0 * p1[0] * p1[1]) +
            dd[4] * (p1[1] * p1[1]) + dd[0] * p2[0] + dd[1] * p2[1]
        );
        uv = Point(p[0] + u_sh, p[1], 0.0);
        uv1 = Vector(p1[0], p1[1], 0.0);
        uv2 = Vector(p2[0], p2[1], 0.0);
    }

    /// Fit 3D quintic Hermite curve and twin 2D side pcurves for a swallowtail SideSide edge.
    void fit_swallowtail_side_edge(BRep& b, const Fold& fold_a, CrossedEdge& e) {
        const std::array<double, 4>& y_end = e.y_path.back();
        const double du_end = std::remainder(y_end[2] - y_end[0], 2.0 * PI);
        const double dt_end = y_end[3] - y_end[1];
        const double rho_end = 0.5 * std::hypot(du_end, dt_end);
        const double psi_end = std::atan2(dt_end, du_end);
        const double u_ref_a = e.ha.uv.front()[0];
        const double u_ref_b = e.hb.uv.front()[0];

        NurbsCurve world;
        NurbsCurve fa;
        NurbsCurve fb;
        for (int n = 16; n <= 256; n *= 2) {
            const double h = rho_end / n;
            std::vector<std::array<double, 3>> cx(static_cast<size_t>(n + 1));
            std::vector<std::array<double, 3>> d(static_cast<size_t>(n + 1));
            cx[static_cast<size_t>(n)] = {
                y_end[0] + 0.5 * du_end,
                0.5 * (y_end[1] + y_end[3]),
                psi_end,
            };
            bool ok = true;
            for (int i = n; i >= 1 && ok; --i) {
                const size_t ui = static_cast<size_t>(i);
                if (i < n) {
                    for (int z = 0; z < 3; ++z) {
                        const size_t uz = static_cast<size_t>(z);
                        cx[ui][uz] = cx[ui + 1][uz] - h * d[ui + 1][uz];
                    }
                }
                ok = crease_exact(
                    fold_a,
                    h * i,
                    cx[ui].data(),
                    d[ui].data()
                );
            }
            require(ok, "SW crease fit failed");
            for (int i = n - 1; i >= 1; --i) {
                const size_t ui = static_cast<size_t>(i);
                cx[ui][2] = cx[ui + 1][2] + std::remainder(cx[ui][2] - cx[ui + 1][2], 2.0 * PI);
            }
            for (int z = 0; z < 3; ++z) {
                const size_t uz = static_cast<size_t>(z);
                cx[0][uz] = (4.0 * cx[1][uz] - cx[2][uz]) / 3.0;
            }
            require(swallowtail_exact(fold_a, cx[0].data()), "SW endpoint fit failed");
            cx[0][2] = cx[1][2] + std::remainder(cx[0][2] - cx[1][2], 2.0 * PI);
            d[0] = {0.0, 0.0, 0.0};
            cx[0][0] = u_ref_a + std::remainder(cx[0][0] - u_ref_a, 2.0 * PI);
            for (int i = 1; i <= n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                cx[ui][0] = cx[ui - 1][0] + std::remainder(cx[ui][0] - cx[ui - 1][0], 2.0 * PI);
            }
            const double shift_b = std::round((u_ref_b - cx[0][0]) / (2.0 * PI)) * (2.0 * PI);

            std::vector<Vec3Val> firsts(static_cast<size_t>(n + 1));
            for (int i = 0; i <= n; ++i)
                firsts[static_cast<size_t>(i)] = {d[static_cast<size_t>(i)]};
            const Vec3Val mirrored[2] = {firsts[1] * -1.0, firsts[2] * -1.0};
            const std::vector<Vec3Val> seconds = second(firsts, h, mirrored);

            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> asp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> bsp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                Point un_p;
                Vector un_1;
                Vector un_2;
                double last_r = h * (i + 1);
                if (i + 1 == n)
                    last_r = rho_end;
                wsp[ui].first = h * i;
                asp[ui].first = h * i;
                bsp[ui].first = h * i;
                wsp[ui].last = last_r;
                asp[ui].last = last_r;
                bsp[ui].last = last_r;
                eval_sw_crease_node_jet(
                    fold_a,
                    h * i,
                    -1.0,
                    0.0,
                    cx[ui],
                    d[ui],
                    seconds[ui],
                    asp[ui].start,
                    asp[ui].start_derivative,
                    asp[ui].start_second,
                    wsp[ui].start,
                    wsp[ui].start_derivative,
                    wsp[ui].start_second
                );
                eval_sw_crease_node_jet(
                    fold_a,
                    h * (i + 1),
                    -1.0,
                    0.0,
                    cx[ui + 1],
                    d[ui + 1],
                    seconds[ui + 1],
                    asp[ui].end,
                    asp[ui].end_derivative,
                    asp[ui].end_second,
                    wsp[ui].end,
                    wsp[ui].end_derivative,
                    wsp[ui].end_second
                );
                eval_sw_crease_node_jet(
                    fold_a,
                    h * i,
                    +1.0,
                    shift_b,
                    cx[ui],
                    d[ui],
                    seconds[ui],
                    bsp[ui].start,
                    bsp[ui].start_derivative,
                    bsp[ui].start_second,
                    un_p,
                    un_1,
                    un_2
                );
                eval_sw_crease_node_jet(
                    fold_a,
                    h * (i + 1),
                    +1.0,
                    shift_b,
                    cx[ui + 1],
                    d[ui + 1],
                    seconds[ui + 1],
                    bsp[ui].end,
                    bsp[ui].end_derivative,
                    bsp[ui].end_second,
                    un_p,
                    un_1,
                    un_2
                );
            }
            world = nurbs_hermite::quintic(wsp);
            fa = nurbs_hermite::quintic(asp);
            fb = nurbs_hermite::quintic(bsp);
            double worst = 0.0;
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                const double rm = h * (i + 0.5);
                double cm[3] = {
                    0.5 * (cx[ui][0] + cx[ui + 1][0]),
                    0.5 * (cx[ui][1] + cx[ui + 1][1]),
                    0.5 * (cx[ui][2] + cx[ui + 1][2]),
                };
                (void)crease_exact(fold_a, rm, cm);
                const Point pm = world.point_at(rm);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                const std::array<double, 3> p_ex =
                    fold_a.offset(cm[0] - rm * std::cos(cm[2]), cm[1] - rm * std::sin(cm[2]));
                worst = std::max(worst, norm(p3 - p_ex));
            }
            if (worst <= 5.0 * fit)
                break;
        }
        require(world.is_valid() && fa.is_valid() && fb.is_valid(), "SW spline invalid");
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.pc_a = Curve2d(fa);
        e.has_pca = true;
        e.pc_b = Curve2d(fb);
        e.has_pcb = true;
    }

    /// Return true when 4D endpoint slope d1[idx] disagrees excessively with secant to nxt.
    static bool bad_end_vec4(
        const std::vector<std::array<double, 4>>& q,
        const std::vector<Vec4Val>& d1,
        const std::vector<char>& has_d,
        double h,
        int idx,
        int nxt,
        double sgn
    ) {
        const size_t uidx = static_cast<size_t>(idx);
        const size_t unxt = static_cast<size_t>(nxt);
        if (!has_d[uidx])
            return true;
        double nd2 = 0.0;
        double ns2 = 0.0;
        double dt = 0.0;
        for (int d = 0; d < 4; ++d) {
            const size_t ud = static_cast<size_t>(d);
            const double sv = sgn * (q[unxt][ud] - q[uidx][ud]) / h;
            nd2 += d1[uidx].v[ud] * d1[uidx].v[ud];
            ns2 += sv * sv;
            dt += d1[uidx].v[ud] * sv;
        }
        const double nd = std::sqrt(nd2);
        const double ns = std::sqrt(ns2);
        return !(nd > 1e-12 && nd <= 2.2 * ns && dt >= 0.75 * nd * ns);
    }

    /// Project 4D sample yp[m] onto unit chord direction u_hat[4] from yp0.
    static double proj_side_y_chord(
        const std::array<double, 4>& ypm,
        const std::array<double, 4>& yp0,
        const double u_hat[4]
    ) {
        return (ypm[0] - yp0[0]) * u_hat[0] +
               (ypm[1] - yp0[1]) * u_hat[1] +
               (ypm[2] - yp0[2]) * u_hat[2] +
               (ypm[3] - yp0[3]) * u_hat[3];
    }

    /// Evaluate 3D world and both 2D side Hermite endpoint data for a regular SideSide node.
    static void eval_reg_side_node_jet(
        const Fold& fold_a,
        const std::array<double, 4>& qi,
        const Vec4Val& d1,
        const Vec4Val& d2,
        Point& ap,
        Vector& a1,
        Vector& a2,
        Point& bp,
        Vector& b1,
        Vector& b2,
        Point& wp,
        Vector& w1,
        Vector& w2
    ) {
        std::array<std::array<double, 3>, 5> dd{};
        wp = pt(fold_a.offset(qi[0], qi[1], &dd));
        const double a = d1.v[0];
        const double bq = d1.v[1];
        const double a2v = d2.v[0];
        const double b2v = d2.v[1];
        w1 = vec(dd[0] * a + dd[1] * bq);
        w2 = vec(
            dd[2] * (a * a) + dd[3] * (2.0 * a * bq) + dd[4] * (bq * bq) +
            dd[0] * a2v + dd[1] * b2v
        );
        ap = Point(qi[0], qi[1], 0.0);
        a1 = Vector(a, bq, 0.0);
        a2 = Vector(a2v, b2v, 0.0);
        bp = Point(qi[2], qi[3], 0.0);
        b1 = Vector(d1.v[2], d1.v[3], 0.0);
        b2 = Vector(d2.v[2], d2.v[3], 0.0);
    }

    /// Fit 3D quintic Hermite curve and both 2D side pcurves for a regular SideSide edge.
    void fit_regular_side_edge(BRep& b, const Fold& fold_a, CrossedEdge& e) {
        const int s_a = e.side_a;
        const int s_b = e.side_b;
        const std::vector<std::array<double, 4>>& yp = e.y_path;
        const std::array<double, 4>& yp0 = yp.front();
        const double dy[4] = {
            yp.back()[0] - yp0[0],
            yp.back()[1] - yp0[1],
            yp.back()[2] - yp0[2],
            yp.back()[3] - yp0[3],
        };
        const double span =
            std::sqrt(dy[0] * dy[0] + dy[1] * dy[1] + dy[2] * dy[2] + dy[3] * dy[3]);
        const double u_hat[4] = {dy[0] / span, dy[1] / span, dy[2] / span, dy[3] / span};

        NurbsCurve world;
        NurbsCurve fa;
        NurbsCurve fb;
        for (int n = 16; n <= 512; n *= 2) {
            const double h = span / n;
            std::vector<std::array<double, 4>> q(static_cast<size_t>(n + 1));
            std::vector<Vec4Val> d1(static_cast<size_t>(n + 1));
            std::vector<char> has_d(static_cast<size_t>(n + 1), 1);
            size_t kz = 0;
            for (int i = 0; i <= n; ++i) {
                double xi = h * i;
                if (i == n)
                    xi = span;
                while (kz + 2 < yp.size() && proj_side_y_chord(yp[kz + 1], yp0, u_hat) < xi)
                    ++kz;
                const double xi0 = proj_side_y_chord(yp[kz], yp0, u_hat);
                const double xi1 = proj_side_y_chord(yp[kz + 1], yp0, u_hat);
                const double af = std::clamp((xi - xi0) / std::max(1e-12, xi1 - xi0), 0.0, 1.0);
                double y[4] = {};
                for (int d = 0; d < 4; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    if (i == 0)
                        y[d] = yp.front()[ud];
                    else if (i == n)
                        y[d] = yp.back()[ud];
                    else
                        y[d] = yp[kz][ud] + af * (yp[kz + 1][ud] - yp[kz][ud]);
                }
                double sl[4] = {};
                const double cur_xi =
                    (y[0] - yp0[0]) * u_hat[0] + (y[1] - yp0[1]) * u_hat[1] +
                    (y[2] - yp0[2]) * u_hat[2] + (y[3] - yp0[3]) * u_hat[3];
                const bool ok = side_correct(
                    s_a,
                    s_b,
                    y,
                    u_hat,
                    xi - cur_xi,
                    sl
                );
                const size_t ui = static_cast<size_t>(i);
                if (i == 0 || i == n) {
                    std::array<double, 4> end_pt = yp.back();
                    if (i == 0)
                        end_pt = yp.front();
                    const bool drifted =
                        !ok ||
                        norm(fold_a.offset(y[0], y[1]) - fold_a.offset(end_pt[0], end_pt[1])) >
                            1e-9;
                    if (drifted) {
                        q[ui] = end_pt;
                        has_d[ui] = 0;
                    } else {
                        q[ui] = {y[0], y[1], y[2], y[3]};
                        d1[ui] = {{sl[0], sl[1], sl[2], sl[3]}};
                    }
                } else {
                    require(ok, "SideSide node solve");
                    q[ui] = {y[0], y[1], y[2], y[3]};
                    d1[ui] = {{sl[0], sl[1], sl[2], sl[3]}};
                }
            }

            if (bad_end_vec4(
                    q,
                    d1,
                    has_d,
                    h,
                    0,
                    1,
                    1.0
                )) {
                for (int d = 0; d < 4; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    d1[0].v[ud] = (q[1][ud] - q[0][ud]) / h;
                }
            }
            if (bad_end_vec4(
                    q,
                    d1,
                    has_d,
                    h,
                    n,
                    n - 1,
                    -1.0
                )) {
                const size_t un = static_cast<size_t>(n);
                for (int d = 0; d < 4; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    d1[un].v[ud] = (q[un][ud] - q[un - 1][ud]) / h;
                }
            }

            const std::vector<Vec4Val> d2 = second(d1, h);
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> asp(static_cast<size_t>(n));
            std::vector<nurbs_hermite::QuinticSpan> bsp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                double last_s = h * (i + 1);
                if (i + 1 == n)
                    last_s = span;
                wsp[ui].first = h * i;
                asp[ui].first = h * i;
                bsp[ui].first = h * i;
                wsp[ui].last = last_s;
                asp[ui].last = last_s;
                bsp[ui].last = last_s;
                eval_reg_side_node_jet(
                    fold_a,
                    q[ui],
                    d1[ui],
                    d2[ui],
                    asp[ui].start,
                    asp[ui].start_derivative,
                    asp[ui].start_second,
                    bsp[ui].start,
                    bsp[ui].start_derivative,
                    bsp[ui].start_second,
                    wsp[ui].start,
                    wsp[ui].start_derivative,
                    wsp[ui].start_second
                );
                eval_reg_side_node_jet(
                    fold_a,
                    q[ui + 1],
                    d1[ui + 1],
                    d2[ui + 1],
                    asp[ui].end,
                    asp[ui].end_derivative,
                    asp[ui].end_second,
                    bsp[ui].end,
                    bsp[ui].end_derivative,
                    bsp[ui].end_second,
                    wsp[ui].end,
                    wsp[ui].end_derivative,
                    wsp[ui].end_second
                );
            }
            world = nurbs_hermite::quintic(wsp);
            fa = nurbs_hermite::quintic(asp);
            fb = nurbs_hermite::quintic(bsp);
            double worst = 0.0;
            double worst_2d = 0.0;
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                const double xim = h * (i + 0.5);
                double ym[4] = {};
                for (int d = 0; d < 4; ++d) {
                    const size_t ud = static_cast<size_t>(d);
                    ym[d] = 0.5 * (q[ui][ud] + q[ui + 1][ud]);
                }
                const double cur_xi =
                    (ym[0] - yp0[0]) * u_hat[0] + (ym[1] - yp0[1]) * u_hat[1] +
                    (ym[2] - yp0[2]) * u_hat[2] + (ym[3] - yp0[3]) * u_hat[3];
                (void)side_correct(
                    s_a,
                    s_b,
                    ym,
                    u_hat,
                    xim - cur_xi,
                    nullptr
                );
                const Point pm = world.point_at(xim);
                const Point pa = fa.point_at(xim);
                const Point pb = fb.point_at(xim);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                worst = std::max(worst, norm(p3 - fold_a.offset(ym[0], ym[1])));
                worst_2d = std::max({
                    worst_2d,
                    std::hypot(pa[0] - ym[0], pa[1] - ym[1]),
                    std::hypot(pb[0] - ym[2], pb[1] - ym[3]),
                });
            }
            if (worst <= 0.05 * tolerance && worst_2d <= 2e-6)
                break;
        }
        require(world.is_valid() && fa.is_valid() && fb.is_valid(), "SideSide spline invalid");
        e.brep_edge = b.add_edge(
            b.add_curve_3d(Curve(world)),
            e.v0,
            e.v1,
            tolerance
        );
        e.pc_a = Curve2d(fa);
        e.has_pca = true;
        e.pc_b = Curve2d(fb);
        e.has_pcb = true;
    }

    /// Fit 3D NurbsCurve and 2D Curve2d pcurves for a split Stage-1 edge e.
    void fit_stage1_edge(BRep& b, CrossedEdge& e) {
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

        if (e.kind == CrossedEdgeKind::Rim) {
            fit_rim_stage1_edge(b, e);
            return;
        }
        if (e.kind == CrossedEdgeKind::BrSeam) {
            fit_br_seam_stage1_edge(b, e);
            return;
        }
        if (e.kind == CrossedEdgeKind::BrSide) {
            fit_br_side_stage1_edge(b, e);
            return;
        }
        if (e.kind == CrossedEdgeKind::CapCut) {
            fit_cap_cut_stage1_edge(b, e);
            return;
        }

        double sigma = -r;
        if (e.side_a == 0)
            sigma = r;
        const Fold fold_a{c, sigma, to, -1.0};
        if (e.sw_v0) {
            fit_swallowtail_side_edge(b, fold_a, e);
            return;
        }
        fit_regular_side_edge(b, fold_a, e);
    }

    /// Fit 3D quintic Hermite curve along straight UV chord (u0, t0) -> (u1, t1) on offset side.
    int make_side_iso_edge(
        BRep& b,
        int side,
        double u0,
        double t0,
        double u1,
        double t1,
        int v0,
        int v1
    ) const {
        double sigma = -r;
        if (side == 0)
            sigma = r;
        const Fold fold{c, sigma, to, -1.0};
        const double du = u1 - u0;
        const double dt = t1 - t0;
        const double span = std::hypot(du, dt);
        const double eu = du / span;
        const double et = dt / span;
        std::vector<double> sn = {0.0, span};
        NurbsCurve world;
        for (int round = 0; round < 18; ++round) {
            const int n = static_cast<int>(sn.size()) - 1;
            std::vector<nurbs_hermite::QuinticSpan> wsp(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                wsp[ui].first = sn[ui];
                wsp[ui].last = sn[ui + 1];
                std::array<std::array<double, 3>, 5> dd0{};
                wsp[ui].start = pt(fold.offset(u0 + eu * sn[ui], t0 + et * sn[ui], &dd0));
                wsp[ui].start_derivative = vec(dd0[0] * eu + dd0[1] * et);
                wsp[ui].start_second =
                    vec(dd0[2] * (eu * eu) + dd0[3] * (2.0 * eu * et) + dd0[4] * (et * et));
                std::array<std::array<double, 3>, 5> dd1{};
                wsp[ui].end = pt(fold.offset(u0 + eu * sn[ui + 1], t0 + et * sn[ui + 1], &dd1));
                wsp[ui].end_derivative = vec(dd1[0] * eu + dd1[1] * et);
                wsp[ui].end_second =
                    vec(dd1[2] * (eu * eu) + dd1[3] * (2.0 * eu * et) + dd1[4] * (et * et));
            }
            world = nurbs_hermite::quintic(wsp);
            std::vector<double> nxt;
            bool split = false;
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                nxt.push_back(sn[ui]);
                const double sm = 0.5 * (sn[ui] + sn[ui + 1]);
                const Point pm = world.point_at(sm);
                const std::array<double, 3> p3 = {pm[0], pm[1], pm[2]};
                if (norm(p3 - fold.offset(u0 + eu * sm, t0 + et * sm)) > 0.08 * tolerance) {
                    nxt.push_back(sm);
                    split = true;
                }
            }
            nxt.push_back(sn.back());
            if (!split)
                break;
            sn = std::move(nxt);
        }
        require(world.is_valid(), "iso edge invalid");
        return b.add_edge(
            b.add_curve_3d(Curve(world)),
            v0,
            v1,
            tolerance
        );
    }

    /// Return true when (u, v) lies inside 0.95 * s0 of any bridge oval and needs no refinement.
    bool side_patch_skip_pt(double u, double v) const {
        for (const CrossedBridgeSpec& br : bridges) {
            if (std::hypot(std::remainder(u - br.ths, 2.0 * PI), v - br.ts) < 0.35) {
                const std::pair<double, double> ab = eval_ab(u, v);
                if (std::hypot(ab.first, ab.second) < 0.95 * br.s0)
                    return true;
            }
        }
        return false;
    }

    /// Extract unscaled Taylor jet coefficient (i, j) of S + sr * n at frame index (a, bq).
    static std::array<double, 3> raw_frame_offset_jet(
        const std::vector<Carried::Frame>& frames,
        int nv,
        int a,
        int bq,
        double sr,
        int i,
        int j
    ) {
        const Carried::Frame& f =
            frames[static_cast<size_t>(a) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq)];
        return {
            f.s[0].c[i][j] + sr * f.n[0].c[i][j],
            f.s[1].c[i][j] + sr * f.n[1].c[i][j],
            f.s[2].c[i][j] + sr * f.n[2].c[i][j],
        };
    }

    /// Fit rectangular bi-quintic Hermite NurbsSurface on side over [u_lo, u_hi] x [t_lo, t_hi].
    NurbsSurface fit_side_patch(
        int side,
        double u_lo,
        double u_hi,
        double t_lo,
        double t_hi
    ) const {
        double sr = -r;
        if (side == 0)
            sr = r;
        std::vector<double> un;
        std::vector<double> tn;
        const int nu0 = std::max(1, static_cast<int>(std::ceil((u_hi - u_lo) / (PI / 5.0))));
        const int nt0 = std::max(1, static_cast<int>(std::ceil((t_hi - t_lo) / (PI / 5.0))));
        for (int i = 0; i <= nu0; ++i) {
            if (i == nu0)
                un.push_back(u_hi);
            else
                un.push_back(u_lo + (u_hi - u_lo) * i / nu0);
        }
        for (int j = 0; j <= nt0; ++j) {
            if (j == nt0)
                tn.push_back(t_hi);
            else
                tn.push_back(t_lo + (t_hi - t_lo) * j / nt0);
        }

        std::map<std::array<double, 2>, Carried::Frame> frame_cache;
        std::vector<Carried::Frame> frames;
        for (int round = 0;; ++round) {
            require(
                round < 20 && un.size() <= 512 && tn.size() <= 512,
                "side patch refine overflow"
            );
            const int na = static_cast<int>(un.size()) - 1;
            const int nv = static_cast<int>(tn.size()) - 1;
            frames.resize(static_cast<size_t>(na + 1) * static_cast<size_t>(nv + 1));
            for (int bq = 0; bq <= nv; ++bq) {
                const double tb = tn[static_cast<size_t>(bq)];
                for (int a = 0; a <= na; ++a) {
                    const size_t idx =
                        static_cast<size_t>(a) * static_cast<size_t>(nv + 1) +
                        static_cast<size_t>(bq);
                    frames[idx] = cached_order2_frame(
                        c,
                        un[static_cast<size_t>(a)],
                        tb,
                        frame_cache
                    );
                    require(frames[idx].area > 1e-8, "side patch hit umbilic pole");
                }
            }

            std::vector<char> su(static_cast<size_t>(na), 0);
            std::vector<char> st(static_cast<size_t>(nv), 0);
            for (int a = 0; a < na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                for (int bq = 0; bq <= nv && !su[ua]; ++bq) {
                    const double tb = tn[static_cast<size_t>(bq)];
                    const double h = un[ua + 1] - un[ua];
                    const double um = 0.5 * (un[ua] + un[ua + 1]);
                    if (side_patch_skip_pt(un[ua], tb) &&
                        side_patch_skip_pt(um, tb) &&
                        side_patch_skip_pt(un[ua + 1], tb))
                        continue;
                    const std::array<double, 3> mid =
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            0,
                            0
                        ) +
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a + 1,
                             bq,
                             sr,
                             0,
                             0
                         )) *
                            0.5 +
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            1,
                            0
                        ) -
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a + 1,
                             bq,
                             sr,
                             1,
                             0
                         )) *
                            (5.0 * h / 32.0) +
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            2,
                            0
                        ) +
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a + 1,
                             bq,
                             sr,
                             2,
                             0
                         )) *
                            (h * h / 32.0);
                    su[ua] = norm(mid - exact_carried_offset(
                        c,
                        um,
                        tb,
                        sr
                    )) > 0.25 * tolerance;
                }
            }
            for (int bq = 0; bq < nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                for (int a = 0; a <= na && !st[ub]; ++a) {
                    const double ua_val = un[static_cast<size_t>(a)];
                    const double h = tn[ub + 1] - tn[ub];
                    const double vm = 0.5 * (tn[ub] + tn[ub + 1]);
                    if (side_patch_skip_pt(ua_val, tn[ub]) &&
                        side_patch_skip_pt(ua_val, vm) &&
                        side_patch_skip_pt(ua_val, tn[ub + 1]))
                        continue;
                    const std::array<double, 3> mid =
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            0,
                            0
                        ) +
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a,
                             bq + 1,
                             sr,
                             0,
                             0
                         )) *
                            0.5 +
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            0,
                            1
                        ) -
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a,
                             bq + 1,
                             sr,
                             0,
                             1
                         )) *
                            (5.0 * h / 32.0) +
                        (raw_frame_offset_jet(
                            frames,
                            nv,
                            a,
                            bq,
                            sr,
                            0,
                            2
                        ) +
                         raw_frame_offset_jet(
                             frames,
                             nv,
                             a,
                             bq + 1,
                             sr,
                             0,
                             2
                         )) *
                            (h * h / 32.0);
                    st[ub] =
                        norm(mid - exact_carried_offset(
                            c,
                            ua_val,
                            vm,
                            sr
                        )) > 0.25 * tolerance;
                }
            }
            if (std::find(su.begin(), su.end(), 1) == su.end() &&
                std::find(st.begin(), st.end(), 1) == st.end())
                break;

            std::vector<double> nu;
            std::vector<double> nt;
            for (int a = 0; a <= na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                nu.push_back(un[ua]);
                if (a < na && su[ua])
                    nu.push_back(0.5 * (un[ua] + un[ua + 1]));
            }
            for (int bq = 0; bq <= nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                nt.push_back(tn[ub]);
                if (bq < nv && st[ub])
                    nt.push_back(0.5 * (tn[ub] + tn[ub + 1]));
            }
            un = std::move(nu);
            tn = std::move(nt);
        }

        const int na = static_cast<int>(un.size()) - 1;
        const int nv = static_cast<int>(tn.size()) - 1;
        std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>> grid(
            static_cast<size_t>(na + 1) * static_cast<size_t>(nv + 1)
        );
        for (int a = 0; a <= na; ++a) {
            for (int bq = 0; bq <= nv; ++bq) {
                const size_t idx =
                    static_cast<size_t>(a) * static_cast<size_t>(nv + 1) + static_cast<size_t>(bq);
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        grid[idx][static_cast<size_t>(i)][static_cast<size_t>(j)] =
                            scaled_frame_offset_data(
                                frames,
                                nv,
                                a,
                                bq,
                                sr,
                                i,
                                j
                            );
                    }
                }
            }
        }
        NurbsSurface surf;
        require(try_build_jet9_quintic_surface(
            un,
            tn,
            grid,
            surf
        ), "side patch spline invalid");
        return surf;
    }

    /// Evaluate 3x3 Hermite jet tensor on polar bridge chart at (u, v) via central differences.
    void eval_bridge_jet9(
        int chart,
        double u,
        double v,
        std::array<std::array<std::array<double, 3>, 3>, 3>& out
    ) const {
        const double eu = 1e-5;
        const double ev = 1e-5;
        std::array<double, 3> p{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            chart,
            u,
            v,
            p,
            pu,
            pv,
            n,
            tp
        );
        out[0][0] = p;
        out[1][0] = pu;
        out[0][1] = pv;

        std::array<double, 3> pp{};
        std::array<double, 3> pup{};
        std::array<double, 3> pvp{};
        std::array<double, 3> pm{};
        std::array<double, 3> pum{};
        std::array<double, 3> pvm{};
        eval_chart(
            chart,
            u + eu,
            v,
            pp,
            pup,
            pvp,
            n,
            tp
        );
        eval_chart(
            chart,
            u - eu,
            v,
            pm,
            pum,
            pvm,
            n,
            tp
        );
        out[2][0] = (pup - pum) * (0.5 / eu);
        eval_chart(
            chart,
            u,
            v + ev,
            pp,
            pup,
            pvp,
            n,
            tp
        );
        eval_chart(
            chart,
            u,
            v - ev,
            pm,
            pum,
            pvm,
            n,
            tp
        );
        out[0][2] = (pvp - pvm) * (0.5 / ev);
        out[1][1] = (pup - pum) * (0.5 / ev);

        std::array<double, 3> pupp{};
        std::array<double, 3> pupm{};
        std::array<double, 3> pump{};
        std::array<double, 3> pumm{};
        std::array<double, 3> pvpp{};
        std::array<double, 3> pvpm{};
        std::array<double, 3> pvmp{};
        std::array<double, 3> pvmm{};
        eval_chart(
            chart,
            u + eu,
            v + ev,
            pp,
            pupp,
            pvpp,
            n,
            tp
        );
        eval_chart(
            chart,
            u + eu,
            v - ev,
            pp,
            pupm,
            pvpm,
            n,
            tp
        );
        eval_chart(
            chart,
            u - eu,
            v + ev,
            pp,
            pump,
            pvmp,
            n,
            tp
        );
        eval_chart(
            chart,
            u - eu,
            v - ev,
            pp,
            pumm,
            pvmm,
            n,
            tp
        );
        out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
        out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
        const std::array<double, 3> u2_vp = (pupp - pump) * (0.5 / eu);
        const std::array<double, 3> u2_vm = (pupm - pumm) * (0.5 / eu);
        out[2][2] = (u2_vp + u2_vm - out[2][0] * 2.0) * (1.0 / (ev * ev));
    }

    /// Fit bi-quintic Hermite NurbsSurface on polar bridge bk over [phi_lo, phi_hi] x [-s0, +s0].
    NurbsSurface fit_bridge_patch(int bk, double phi_lo, double phi_hi) const {
        const double s_lo = -bridges[static_cast<size_t>(bk)].s0;
        const double s_hi = +bridges[static_cast<size_t>(bk)].s0;
        const int chart = 4 + bk;
        std::vector<double> un;
        std::vector<double> vn;
        for (int i = 0; i <= 8; ++i) {
            if (i == 8)
                un.push_back(phi_hi);
            else
                un.push_back(phi_lo + (phi_hi - phi_lo) * i / 8);
        }
        for (int j = 0; j <= 4; ++j) {
            if (j == 4)
                vn.push_back(s_hi);
            else
                vn.push_back(s_lo + (s_hi - s_lo) * j / 4);
        }

        std::map<std::array<double, 2>, std::array<std::array<std::array<double, 3>, 3>, 3>> cache;
        std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>> grid;
        for (int round = 0;; ++round) {
            require(
                round < 16 && un.size() <= 256 && vn.size() <= 128,
                "bridge refine overflow"
            );
            const int na = static_cast<int>(un.size()) - 1;
            const int nv = static_cast<int>(vn.size()) - 1;
            grid.resize(static_cast<size_t>(na + 1) * static_cast<size_t>(nv + 1));
            for (int a = 0; a <= na; ++a) {
                for (int bq = 0; bq <= nv; ++bq) {
                    const size_t idx =
                        static_cast<size_t>(a) * static_cast<size_t>(nv + 1) +
                        static_cast<size_t>(bq);
                    const std::array<double, 2> key{
                        un[static_cast<size_t>(a)],
                        vn[static_cast<size_t>(bq)],
                    };
                    std::map<
                        std::array<double, 2>,
                        std::array<std::array<std::array<double, 3>, 3>, 3>
                    >::iterator it = cache.find(key);
                    if (it == cache.end()) {
                        std::array<std::array<std::array<double, 3>, 3>, 3> j9{};
                        eval_bridge_jet9(
                            chart,
                            key[0],
                            key[1],
                            j9
                        );
                        it = cache.emplace(key, j9).first;
                    }
                    grid[idx] = it->second;
                }
            }

            std::vector<char> su(static_cast<size_t>(na), 0);
            std::vector<char> sv_sp(static_cast<size_t>(nv), 0);
            for (int a = 0; a < na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                for (int bq = 0; bq <= nv && !su[ua]; ++bq) {
                    const size_t ub = static_cast<size_t>(bq);
                    const double h = un[ua + 1] - un[ua];
                    const double um = 0.5 * (un[ua] + un[ua + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[(ua + 1) * static_cast<size_t>(nv + 1) + ub];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[1][0] - g1[1][0]) * (5.0 * h / 32.0) +
                        (g0[2][0] + g1[2][0]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    std::array<double, 3> n{};
                    double tp = 0.0;
                    eval_chart(
                        chart,
                        um,
                        vn[ub],
                        pe,
                        pu,
                        pv,
                        n,
                        tp
                    );
                    su[ua] = norm(mid - pe) > 10.0 * fit;
                }
            }
            for (int bq = 0; bq < nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                for (int a = 0; a <= na && !sv_sp[ub]; ++a) {
                    const size_t ua = static_cast<size_t>(a);
                    const double h = vn[ub + 1] - vn[ub];
                    const double vm = 0.5 * (vn[ub] + vn[ub + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub + 1];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[0][1] - g1[0][1]) * (5.0 * h / 32.0) +
                        (g0[0][2] + g1[0][2]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    std::array<double, 3> n{};
                    double tp = 0.0;
                    eval_chart(
                        chart,
                        un[ua],
                        vm,
                        pe,
                        pu,
                        pv,
                        n,
                        tp
                    );
                    sv_sp[ub] = norm(mid - pe) > 10.0 * fit;
                }
            }
            if (std::find(su.begin(), su.end(), 1) == su.end() &&
                std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                break;

            std::vector<double> nu;
            std::vector<double> nvv;
            for (int a = 0; a <= na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                nu.push_back(un[ua]);
                if (a < na && su[ua])
                    nu.push_back(0.5 * (un[ua] + un[ua + 1]));
            }
            for (int bq = 0; bq <= nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                nvv.push_back(vn[ub]);
                if (bq < nv && sv_sp[ub])
                    nvv.push_back(0.5 * (vn[ub] + vn[ub + 1]));
            }
            un = std::move(nu);
            vn = std::move(nvv);
        }

        NurbsSurface surf;
        require(try_build_jet9_quintic_surface(
            un,
            vn,
            grid,
            surf
        ), "bridge spline invalid");
        return surf;
    }

    /// Evaluate 3x3 Hermite jet tensor on a polar umbilic chart centered at (uz, tz).
    void eval_polar_umbilic_jet9(
        double uz,
        double tz,
        double u,
        double v,
        std::array<std::array<std::array<double, 3>, 3>, 3>& out
    ) const {
        const double eu = 1e-5;
        const double ev = 1e-5;
        std::array<double, 3> p{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        require(eval_umbilic_pt(
            uz,
            tz,
            u,
            v,
            p,
            pu,
            pv
        ), "polar jet center");
        out[0][0] = p;
        out[1][0] = pu;
        out[0][1] = pv;

        std::array<double, 3> pp{};
        std::array<double, 3> pup{};
        std::array<double, 3> pvp{};
        std::array<double, 3> pm{};
        std::array<double, 3> pum{};
        std::array<double, 3> pvm{};
        require(eval_umbilic_pt(
            uz,
            tz,
            u + eu,
            v,
            pp,
            pup,
            pvp
        ), "polar jet +u");
        require(eval_umbilic_pt(
            uz,
            tz,
            u - eu,
            v,
            pm,
            pum,
            pvm
        ), "polar jet -u");
        out[2][0] = (pup - pum) * (0.5 / eu);
        require(eval_umbilic_pt(
            uz,
            tz,
            u,
            v + ev,
            pp,
            pup,
            pvp
        ), "polar jet +v");
        require(eval_umbilic_pt(
            uz,
            tz,
            u,
            v - ev,
            pm,
            pum,
            pvm
        ), "polar jet -v");
        out[0][2] = (pvp - pvm) * (0.5 / ev);
        out[1][1] = (pup - pum) * (0.5 / ev);

        std::array<double, 3> pupp{};
        std::array<double, 3> pupm{};
        std::array<double, 3> pump{};
        std::array<double, 3> pumm{};
        std::array<double, 3> pvpp{};
        std::array<double, 3> pvpm{};
        std::array<double, 3> pvmp{};
        std::array<double, 3> pvmm{};
        require(eval_umbilic_pt(
            uz,
            tz,
            u + eu,
            v + ev,
            pp,
            pupp,
            pvpp
        ), "polar jet ++");
        require(eval_umbilic_pt(
            uz,
            tz,
            u + eu,
            v - ev,
            pp,
            pupm,
            pvpm
        ), "polar jet +-");
        require(eval_umbilic_pt(
            uz,
            tz,
            u - eu,
            v + ev,
            pp,
            pump,
            pvmp
        ), "polar jet -+");
        require(eval_umbilic_pt(
            uz,
            tz,
            u - eu,
            v - ev,
            pp,
            pumm,
            pvmm
        ), "polar jet --");
        out[2][1] = ((pupp - pump) - (pupm - pumm)) * (0.25 / (eu * ev));
        out[1][2] = ((pvpp - pvpm) - (pvmp - pvmm)) * (0.25 / (eu * ev));
        const std::array<double, 3> u2_vp = (pupp - pump) * (0.5 / eu);
        const std::array<double, 3> u2_vm = (pupm - pumm) * (0.5 / eu);
        out[2][2] = (u2_vp + u2_vm - out[2][0] * 2.0) * (1.0 / (ev * ev));
    }

    /// Fit bi-quintic Hermite NurbsSurface in polar umbilic coordinates around (uz, tz).
    NurbsSurface fit_polar_umbilic_patch(
        double uz,
        double tz,
        double phi_lo,
        double phi_hi,
        double s_lo,
        double s_hi
    ) const {
        std::vector<double> un;
        std::vector<double> vn;
        const int nu0 = std::max(2, static_cast<int>(std::ceil((phi_hi - phi_lo) / 0.35)));
        const int nv0 = std::max(2, static_cast<int>(std::ceil((s_hi - s_lo) / 0.08)));
        for (int i = 0; i <= nu0; ++i) {
            if (i == nu0)
                un.push_back(phi_hi);
            else
                un.push_back(phi_lo + (phi_hi - phi_lo) * i / nu0);
        }
        for (int j = 0; j <= nv0; ++j) {
            if (j == nv0)
                vn.push_back(s_hi);
            else
                vn.push_back(s_lo + (s_hi - s_lo) * j / nv0);
        }

        std::map<std::array<double, 2>, std::array<std::array<std::array<double, 3>, 3>, 3>> cache;
        std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>> grid;
        for (int round = 0;; ++round) {
            require(
                round < 14 && un.size() <= 256 && vn.size() <= 128,
                "polar side refine overflow"
            );
            const int na = static_cast<int>(un.size()) - 1;
            const int nv = static_cast<int>(vn.size()) - 1;
            grid.resize(static_cast<size_t>(na + 1) * static_cast<size_t>(nv + 1));
            for (int a = 0; a <= na; ++a) {
                for (int bq = 0; bq <= nv; ++bq) {
                    const size_t idx =
                        static_cast<size_t>(a) * static_cast<size_t>(nv + 1) +
                        static_cast<size_t>(bq);
                    const std::array<double, 2> key{
                        un[static_cast<size_t>(a)],
                        vn[static_cast<size_t>(bq)],
                    };
                    std::map<
                        std::array<double, 2>,
                        std::array<std::array<std::array<double, 3>, 3>, 3>
                    >::iterator it = cache.find(key);
                    if (it == cache.end()) {
                        std::array<std::array<std::array<double, 3>, 3>, 3> j9{};
                        eval_polar_umbilic_jet9(
                            uz,
                            tz,
                            key[0],
                            key[1],
                            j9
                        );
                        it = cache.emplace(key, j9).first;
                    }
                    grid[idx] = it->second;
                }
            }

            std::vector<char> su(static_cast<size_t>(na), 0);
            std::vector<char> sv_sp(static_cast<size_t>(nv), 0);
            for (int a = 0; a < na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                for (int bq = 0; bq <= nv && !su[ua]; ++bq) {
                    const size_t ub = static_cast<size_t>(bq);
                    const double h = un[ua + 1] - un[ua];
                    const double um = 0.5 * (un[ua] + un[ua + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[(ua + 1) * static_cast<size_t>(nv + 1) + ub];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[1][0] - g1[1][0]) * (5.0 * h / 32.0) +
                        (g0[2][0] + g1[2][0]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    require(eval_umbilic_pt(
                        uz,
                        tz,
                        um,
                        vn[ub],
                        pe,
                        pu,
                        pv
                    ), "polar mid u");
                    su[ua] = norm(mid - pe) > 0.2 * tolerance;
                }
            }
            for (int bq = 0; bq < nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                for (int a = 0; a <= na && !sv_sp[ub]; ++a) {
                    const size_t ua = static_cast<size_t>(a);
                    const double h = vn[ub + 1] - vn[ub];
                    const double vm = 0.5 * (vn[ub] + vn[ub + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[ua * static_cast<size_t>(nv + 1) + ub + 1];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[0][1] - g1[0][1]) * (5.0 * h / 32.0) +
                        (g0[0][2] + g1[0][2]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    require(eval_umbilic_pt(
                        uz,
                        tz,
                        un[ua],
                        vm,
                        pe,
                        pu,
                        pv
                    ), "polar mid v");
                    sv_sp[ub] = norm(mid - pe) > 0.2 * tolerance;
                }
            }
            if (std::find(su.begin(), su.end(), 1) == su.end() &&
                std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                break;

            std::vector<double> nu;
            std::vector<double> nvv;
            for (int a = 0; a <= na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                nu.push_back(un[ua]);
                if (a < na && su[ua])
                    nu.push_back(0.5 * (un[ua] + un[ua + 1]));
            }
            for (int bq = 0; bq <= nv; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                nvv.push_back(vn[ub]);
                if (bq < nv && sv_sp[ub])
                    nvv.push_back(0.5 * (vn[ub] + vn[ub + 1]));
            }
            un = std::move(nu);
            vn = std::move(nvv);
        }

        NurbsSurface surf;
        require(try_build_jet9_quintic_surface(
            un,
            vn,
            grid,
            surf
        ), "polar spline invalid");
        return surf;
    }

    /// Compute half-separation radius rho in (u, t) between twin branches of a 4D sample yk.
    static double side_y_rho(const std::array<double, 4>& yk) {
        return 0.5 * std::hypot(std::remainder(yk[2] - yk[0], 2.0 * PI), yk[3] - yk[1]);
    }

    /// Subdivide swallowtail SideSide edges so each SW piece stays within rho <= 0.18.
    void subdivide_sw_side_edges() {
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (edges[ei].kind != CrossedEdgeKind::SideSide)
                continue;
            if (!edges[ei].sw_v0 && !edges[ei].sw_v1)
                continue;
            if (edges[ei].sw_v0 && edges[ei].sw_v1 && edges[ei].y_path.size() > 4) {
                const size_t mid_idx = edges[ei].y_path.size() / 2;
                CrossedEdge tail = split_edge_at(edges[ei], mid_idx, 0.0);
                edges.push_back(std::move(tail));
            }
            const std::vector<std::array<double, 4>>& yp = edges[ei].y_path;
            if (edges[ei].sw_v0 && side_y_rho(yp.back()) > 0.18) {
                for (size_t k = 1; k + 1 < yp.size(); ++k) {
                    if (side_y_rho(yp[k]) >= 0.14) {
                        CrossedEdge tail = split_edge_at(edges[ei], k, 0.0);
                        edges.push_back(std::move(tail));
                        break;
                    }
                }
            } else if (edges[ei].sw_v1 && side_y_rho(yp.front()) > 0.18) {
                for (size_t k = yp.size() - 2; k >= 1; --k) {
                    if (side_y_rho(yp[k]) >= 0.14) {
                        CrossedEdge tail = split_edge_at(edges[ei], k, 0.0);
                        edges.push_back(std::move(tail));
                        break;
                    }
                }
            }
        }
    }

    /// Sort scalar vector vec in ascending order and merge entries closer than tol_merge.
    static void clean_sort_grid(std::vector<double>& vec_io, double tol_merge) {
        std::sort(vec_io.begin(), vec_io.end());
        std::vector<double> out;
        for (double x : vec_io) {
            if (out.empty() || x - out.back() > tol_merge)
                out.push_back(x);
        }
        vec_io = std::move(out);
    }

    /// Nudge candidate grid coordinate cand away from any entry in avoid within 3e-3.
    static double nudge_grid_away(double cand, const std::vector<double>& avoid) {
        for (int nudge = 0; nudge < 20; ++nudge) {
            bool clash = false;
            for (double av : avoid) {
                if (std::abs(cand - av) < 3e-3) {
                    clash = true;
                    break;
                }
            }
            if (!clash)
                break;
            int dir_sgn = -1;
            if (nudge % 2 == 0)
                dir_sgn = 1;
            cand += dir_sgn * (nudge / 2 + 1) * 4e-3;
        }
        return cand;
    }

    /// Append val to req when separated by at least min_sep from all existing entries.
    static void add_grid_aux(std::vector<double>& req, double val, double min_sep) {
        for (double x : req) {
            if (std::abs(x - val) < min_sep)
                return;
        }
        req.push_back(val);
    }

    /// Subdivide intervals in grid wider than max_step while nudging away from avoid.
    static void fill_grid_gaps(
        std::vector<double>& grid,
        double max_step,
        const std::vector<double>& avoid
    ) {
        std::vector<double> full;
        for (size_t i = 0; i + 1 < grid.size(); ++i) {
            full.push_back(grid[i]);
            const double span = grid[i + 1] - grid[i];
            const int m = std::max(1, static_cast<int>(std::ceil(span / max_step)));
            for (int k = 1; k < m; ++k) {
                const double cand = nudge_grid_away(grid[i] + span * k / m, avoid);
                if (cand > grid[i] + 2e-3 && cand < grid[i + 1] - 2e-3)
                    full.push_back(cand);
            }
        }
        full.push_back(grid.back());
        grid = std::move(full);
    }

    /// Choose periodic seam angle u_base in [0, 2 * PI) centered in the widest feature-free gap.
    double choose_side_u_base(int side) const {
        std::vector<double> special_u;
        for (const CrossedVertex& v : verts) {
            if (v.is_sw && v.sw_side == side)
                special_u.push_back(wrap_to(v.sw_uv[0], 0.0));
        }
        for (const CrossedBridgeSpec& br : bridges)
            special_u.push_back(wrap_to(br.ths, 0.0));
        for (const CrossedEdge& ed : edges) {
            for (const CrossedHalfEdge* he : {&ed.ha, &ed.hb}) {
                if (he->chart == side) {
                    special_u.push_back(wrap_to(he->uv.front()[0], 0.0));
                    special_u.push_back(wrap_to(he->uv.back()[0], 0.0));
                }
            }
        }
        std::sort(special_u.begin(), special_u.end());
        if (special_u.empty())
            return 0.0;

        double u_base = 0.0;
        double best_gap = -1.0;
        for (size_t i = 0; i < special_u.size(); ++i) {
            double nxt = special_u[0] + 2.0 * PI;
            if (i + 1 < special_u.size())
                nxt = special_u[i + 1];
            if (nxt - special_u[i] > best_gap) {
                best_gap = nxt - special_u[i];
                u_base = wrap_to(0.5 * (special_u[i] + nxt), 0.0);
            }
        }
        return u_base;
    }

    /// Add swallowtail, bridge, and non-bridge umbilic grid cut requests on offset side.
    void add_umbilic_and_bridge_grid_requests(
        int side,
        double u_base,
        const std::vector<double>& avoid_u,
        const std::vector<double>& avoid_t,
        std::vector<double>& u_req,
        std::vector<double>& t_req
    ) const {
        for (const CrossedVertex& v : verts) {
            if (v.is_sw && v.sw_side == side) {
                u_req.push_back(wrap_to(v.sw_uv[0], u_base));
                t_req.push_back(v.sw_uv[1]);
            }
        }
        for (const CrossedBridgeSpec& br : bridges) {
            u_req.push_back(wrap_to(br.ths, u_base));
            if (br.ts > from + 1e-3 && br.ts < to - 1e-3)
                t_req.push_back(br.ts);
        }
        for (const std::array<double, 2>& uz : all_umbilics) {
            bool is_br = false;
            for (const CrossedBridgeSpec& br : bridges) {
                if (std::hypot(std::remainder(uz[0] - br.ths, 2.0 * PI), uz[1] - br.ts) < 1e-3)
                    is_br = true;
            }
            if (is_br)
                continue;
            const double uc = nudge_grid_away(wrap_to(uz[0], u_base), avoid_u);
            if (uc > u_base + 5e-3 && uc < u_base + 2.0 * PI - 5e-3)
                add_grid_aux(u_req, uc, 0.03);
            const double tc = nudge_grid_away(uz[1], avoid_t);
            if (tc > from + 5e-3 && tc < to - 5e-3)
                add_grid_aux(t_req, tc, 0.03);
        }
        clean_sort_grid(u_req, 1e-4);
        clean_sort_grid(t_req, 1e-4);

        for (const CrossedBridgeSpec& br : bridges) {
            double du_out = 0.03;
            double dt_out = 0.03;
            for (const CrossedEdge& ed : edges) {
                const bool is_br_edge =
                    ed.kind == CrossedEdgeKind::BrSeam || ed.kind == CrossedEdgeKind::BrSide;
                if (is_br_edge && ed.hb.chart == side) {
                    for (const std::array<double, 2>& p : ed.hb.uv) {
                        const double d_rem = std::abs(std::remainder(p[0] - br.ths, 2.0 * PI));
                        du_out = std::max(du_out, 1.35 * d_rem);
                        dt_out = std::max(dt_out, 1.35 * std::abs(p[1] - br.ts));
                    }
                }
            }
            for (double sgn : {-1.0, 1.0}) {
                const double uc = nudge_grid_away(wrap_to(br.ths + sgn * du_out, u_base), avoid_u);
                if (uc > u_base + 5e-3 && uc < u_base + 2.0 * PI - 5e-3)
                    add_grid_aux(u_req, uc, 0.04);
                const double tc = nudge_grid_away(br.ts + sgn * dt_out, avoid_t);
                if (tc > from + 5e-3 && tc < to - 5e-3)
                    add_grid_aux(t_req, tc, 0.04);
            }
        }
    }

    /// Add self-crease turning-point cuts and t = 0 symmetry cut to (u_req, t_req).
    void add_turning_and_zero_grid_requests(
        int side,
        double u_base,
        const std::vector<double>& avoid_u,
        const std::vector<double>& avoid_t,
        std::vector<double>& u_req,
        std::vector<double>& t_req
    ) const {
        for (const CrossedEdge& ed : edges) {
            if (!(ed.ha.chart == side && ed.hb.chart == side))
                continue;
            for (const CrossedHalfEdge* he : {&ed.ha, &ed.hb}) {
                for (size_t k = 1; k + 1 < he->uv.size(); ++k) {
                    const double du0 = std::remainder(he->uv[k][0] - he->uv[k - 1][0], 2.0 * PI);
                    const double du1 = std::remainder(he->uv[k + 1][0] - he->uv[k][0], 2.0 * PI);
                    if ((du0 > 1e-6 && du1 < -1e-6) || (du0 < -1e-6 && du1 > 1e-6)) {
                        double sgn = -1.0;
                        if (du0 > 0.0)
                            sgn = 1.0;
                        const double uc =
                            nudge_grid_away(wrap_to(he->uv[k][0] + sgn * 0.025, u_base), avoid_u);
                        if (uc > u_base + 5e-3 && uc < u_base + 2.0 * PI - 5e-3)
                            add_grid_aux(u_req, uc, 0.04);
                    }
                    const double dt0 = he->uv[k][1] - he->uv[k - 1][1];
                    const double dt1 = he->uv[k + 1][1] - he->uv[k][1];
                    if ((dt0 > 1e-6 && dt1 < -1e-6) || (dt0 < -1e-6 && dt1 > 1e-6)) {
                        double sgn = -1.0;
                        if (dt0 > 0.0)
                            sgn = 1.0;
                        const double tc = nudge_grid_away(he->uv[k][1] + sgn * 0.025, avoid_t);
                        if (tc > from + 5e-3 && tc < to - 5e-3)
                            add_grid_aux(t_req, tc, 0.04);
                    }
                }
            }
        }

        if (from < -1e-2 && to > 1e-2) {
            bool clash0 = false;
            for (double av : avoid_t) {
                if (std::abs(av) < 2e-3)
                    clash0 = true;
            }
            if (!clash0) {
                std::vector<double> filtered_t;
                for (double v : t_req) {
                    if (!(std::abs(v) < 2e-3))
                        filtered_t.push_back(v);
                }
                filtered_t.push_back(0.0);
                t_req = std::move(filtered_t);
            }
        }
    }

    /// Refine (u_req, t_req) so no single cell contains strict-interior points of both ha and hb.
    void separate_interior_self_creases(
        int side,
        double u_base,
        std::vector<double>& u_req,
        std::vector<double>& t_req
    ) const {
        for (int iter = 0; iter < 3; ++iter) {
            std::vector<double> add_u;
            std::vector<double> add_t;
            for (const CrossedEdge& ed : edges) {
                if (!(ed.ha.chart == side && ed.hb.chart == side))
                    continue;
                for (size_t i = 0; i + 1 < u_req.size(); ++i) {
                    for (size_t j = 0; j + 1 < t_req.size(); ++j) {
                        bool has_a = false;
                        bool has_b = false;
                        for (size_t k = 0; k < ed.ha.uv.size(); ++k) {
                            const double rho = 0.5 * std::hypot(
                                std::remainder(ed.hb.uv[k][0] - ed.ha.uv[k][0], 2.0 * PI),
                                ed.hb.uv[k][1] - ed.ha.uv[k][1]
                            );
                            if (rho < 2e-3)
                                continue;
                            const double ua = wrap_to(ed.ha.uv[k][0], u_base);
                            const double ta = ed.ha.uv[k][1];
                            const double ub = wrap_to(ed.hb.uv[k][0], u_base);
                            const double tb = ed.hb.uv[k][1];
                            if (ua > u_req[i] + 1e-3 && ua < u_req[i + 1] - 1e-3 &&
                                ta > t_req[j] + 1e-3 && ta < t_req[j + 1] - 1e-3)
                                has_a = true;
                            if (ub > u_req[i] + 1e-3 && ub < u_req[i + 1] - 1e-3 &&
                                tb > t_req[j] + 1e-3 && tb < t_req[j + 1] - 1e-3)
                                has_b = true;
                        }
                        if (has_a && has_b) {
                            if (u_req[i + 1] - u_req[i] > 0.12)
                                add_u.push_back(0.5 * (u_req[i] + u_req[i + 1]));
                            if (t_req[j + 1] - t_req[j] > 0.12)
                                add_t.push_back(0.5 * (t_req[j] + t_req[j + 1]));
                        }
                    }
                }
            }
            if (add_u.empty() && add_t.empty())
                break;
            u_req.insert(u_req.end(), add_u.begin(), add_u.end());
            t_req.insert(t_req.end(), add_t.begin(), add_t.end());
            clean_sort_grid(u_req, 1e-4);
            clean_sort_grid(t_req, 1e-4);
        }
    }

    /// Build complete (U[side], T[side]) decomposition grid lines for offset side (0 or 1).
    void build_side_grid(
        int side,
        std::vector<double>& u_out,
        std::vector<double>& t_out
    ) const {
        const double u_base = choose_side_u_base(side);
        std::vector<double> u_req = {u_base, u_base + 2.0 * PI};
        std::vector<double> t_req = {from, to};
        std::vector<double> avoid_u;
        std::vector<double> avoid_t;
        for (const CrossedEdge& ed : edges) {
            for (const CrossedHalfEdge* he : {&ed.ha, &ed.hb}) {
                if (he->chart == side) {
                    avoid_u.push_back(wrap_to(he->uv.front()[0], u_base));
                    avoid_u.push_back(wrap_to(he->uv.back()[0], u_base));
                    avoid_t.push_back(he->uv.front()[1]);
                    avoid_t.push_back(he->uv.back()[1]);
                }
            }
        }

        add_umbilic_and_bridge_grid_requests(
            side,
            u_base,
            avoid_u,
            avoid_t,
            u_req,
            t_req
        );
        add_turning_and_zero_grid_requests(
            side,
            u_base,
            avoid_u,
            avoid_t,
            u_req,
            t_req
        );
        clean_sort_grid(u_req, 1e-4);
        clean_sort_grid(t_req, 1e-4);
        if (u_req.size() < 4)
            fill_grid_gaps(u_req, PI / 1.9, avoid_u);
        else
            fill_grid_gaps(u_req, 1.85, avoid_u);
        fill_grid_gaps(t_req, 1.45, avoid_t);
        separate_interior_self_creases(
            side,
            u_base,
            u_req,
            t_req
        );
        u_out = std::move(u_req);
        t_out = std::move(t_req);
    }

    /// Choose four 90-degree-spaced meridian cut angles A[e_idx] avoiding Stage-1 cap vertices.
    std::vector<double> build_cap_meridian_angles(int e_idx) const {
        const int c_chart = 2 + e_idx;
        std::vector<double> avoid_a;
        for (const CrossedEdge& ed : edges) {
            for (const CrossedHalfEdge* he : {&ed.ha, &ed.hb}) {
                if (he->chart == c_chart) {
                    avoid_a.push_back(wrap_to(he->uv.front()[0], 0.0));
                    avoid_a.push_back(wrap_to(he->uv.back()[0], 0.0));
                }
            }
        }
        double a0 = 0.13;
        for (int try_k = 0; try_k < 90; ++try_k) {
            const double cand = 2.0 * PI * try_k / 360.0;
            bool ok = true;
            for (int q = 0; q < 4 && ok; ++q) {
                const double cq = wrap_to(cand + q * (PI / 2.0), 0.0);
                for (double av : avoid_a) {
                    if (std::abs(std::remainder(cq - av, 2.0 * PI)) < 0.03) {
                        ok = false;
                        break;
                    }
                }
            }
            if (ok) {
                a0 = cand;
                break;
            }
        }
        return {a0, a0 + PI / 2.0, a0 + PI, a0 + 3.0 * PI / 2.0, a0 + 2.0 * PI};
    }

    /// Split any non-SW CapCut or SideSide edge whose parameter chord turns more than ~66 degrees.
    void split_sharp_turning_edges() {
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            if (edges[ei].kind == CrossedEdgeKind::CapCut && edges[ei].x_path.size() > 6) {
                const std::vector<std::array<double, 3>>& xp = edges[ei].x_path;
                const double dx[3] = {
                    xp.back()[0] - xp.front()[0],
                    xp.back()[1] - xp.front()[1],
                    xp.back()[2] - xp.front()[2],
                };
                const double n_dx = std::hypot(std::hypot(dx[0], dx[1]), dx[2]);
                bool turns = n_dx < 1e-4;
                for (size_t k = 0; k + 1 < xp.size() && !turns; ++k) {
                    const double s[3] = {
                        xp[k + 1][0] - xp[k][0],
                        xp[k + 1][1] - xp[k][1],
                        xp[k + 1][2] - xp[k][2],
                    };
                    const double ns = std::hypot(std::hypot(s[0], s[1]), s[2]);
                    if (ns > 1e-9 &&
                        (s[0] * dx[0] + s[1] * dx[1] + s[2] * dx[2]) / (ns * n_dx) < 0.4)
                        turns = true;
                }
                if (turns)
                    edges.push_back(split_edge_at(edges[ei], xp.size() / 2, 0.0));
            } else if (edges[ei].kind == CrossedEdgeKind::SideSide &&
                       !edges[ei].sw_v0 &&
                       !edges[ei].sw_v1 &&
                       edges[ei].y_path.size() > 6) {
                const std::vector<std::array<double, 4>>& yp = edges[ei].y_path;
                const double dy[4] = {
                    yp.back()[0] - yp.front()[0],
                    yp.back()[1] - yp.front()[1],
                    yp.back()[2] - yp.front()[2],
                    yp.back()[3] - yp.front()[3],
                };
                const double n_dy =
                    std::sqrt(dy[0] * dy[0] + dy[1] * dy[1] + dy[2] * dy[2] + dy[3] * dy[3]);
                bool turns = n_dy < 1e-4;
                for (size_t k = 0; k + 1 < yp.size() && !turns; ++k) {
                    const double s[4] = {
                        yp[k + 1][0] - yp[k][0],
                        yp[k + 1][1] - yp[k][1],
                        yp[k + 1][2] - yp[k][2],
                        yp[k + 1][3] - yp[k][3],
                    };
                    const double ns =
                        std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2] + s[3] * s[3]);
                    const double dot4 =
                        s[0] * dy[0] + s[1] * dy[1] + s[2] * dy[2] + s[3] * dy[3];
                    if (ns > 1e-9 && dot4 / (ns * n_dy) < 0.4)
                        turns = true;
                }
                if (turns)
                    edges.push_back(split_edge_at(edges[ei], yp.size() / 2, 0.0));
            }
        }
    }

    /// Normalize swallowtail SideSide edges so any single SW endpoint sits at v0.
    void normalize_sw_edge_orientations() {
        for (CrossedEdge& e : edges) {
            if (e.kind == CrossedEdgeKind::SideSide && e.sw_v1 && !e.sw_v0) {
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
    }

    /// Emit all polar bridge faces (charts 4 + bk) into BRep b and append face refs to all_faces.
    void emit_bridge_faces(BRep& b, std::vector<BRepRef>& all_faces) const {
        require(!bridges.empty(), FOLDED);
        for (int bk = 0; bk < static_cast<int>(bridges.size()); ++bk) {
            const int b_chart = 4 + bk;
            std::vector<CrossedBridgeSeg> segs;
            double phi_lo = 1e300;
            double phi_hi = -1e300;
            for (const CrossedEdge& e : edges) {
                for (int w = 0; w < 2; ++w) {
                    const CrossedHalfEdge* he_ptr = &e.hb;
                    if (w == 0)
                        he_ptr = &e.ha;
                    const CrossedHalfEdge& he = *he_ptr;
                    if (he.chart != b_chart)
                        continue;
                    for (const std::array<double, 2>& uv : he.uv) {
                        phi_lo = std::min(phi_lo, uv[0]);
                        phi_hi = std::max(phi_hi, uv[0]);
                    }
                    const bool fw = he.forward;
                    bool has_pc = e.has_pcb;
                    if (w == 0)
                        has_pc = e.has_pca;
                    const Curve2d* pc = nullptr;
                    if (has_pc) {
                        if (w == 0)
                            pc = &e.pc_a;
                        else
                            pc = &e.pc_b;
                    }
                    bool st = e.straight_b;
                    if (w == 0)
                        st = e.straight_a;
                    int seg_v0 = e.v1;
                    int seg_v1 = e.v0;
                    std::array<double, 2> seg_uv0 = he.uv.back();
                    std::array<double, 2> seg_uv1 = he.uv.front();
                    if (fw) {
                        seg_v0 = e.v0;
                        seg_v1 = e.v1;
                        seg_uv0 = he.uv.front();
                        seg_uv1 = he.uv.back();
                    }
                    segs.push_back({
                        e.brep_edge,
                        fw,
                        seg_v0,
                        seg_v1,
                        seg_uv0,
                        seg_uv1,
                        st,
                        pc,
                        false,
                    });
                }
            }

            const NurbsSurface bsurf = fit_bridge_patch(bk, phi_lo - 0.02, phi_hi + 0.02);
            const int surf_id = b.add_surface(Surface(bsurf));
            std::vector<brep_make::Use> loop;
            size_t cur = 0;
            for (size_t step = 0; step < segs.size(); ++step) {
                segs[cur].used = true;
                BRepOrientation ori = R;
                if (segs[cur].fwd)
                    ori = F;
                loop.push_back({
                    segs[cur].brep_edge,
                    ori,
                    Point(segs[cur].uv0[0], segs[cur].uv0[1], 0.0),
                    Point(segs[cur].uv1[0], segs[cur].uv1[1], 0.0),
                    segs[cur].straight,
                    segs[cur].pc,
                });
                if (step + 1 == segs.size())
                    break;
                int nxt = -1;
                double bd = 1e9;
                for (size_t j = 0; j < segs.size(); ++j) {
                    if (!segs[j].used && segs[j].v0 == segs[cur].v1) {
                        const double d = std::hypot(
                            segs[j].uv0[0] - segs[cur].uv1[0],
                            segs[j].uv0[1] - segs[cur].uv1[1]
                        );
                        if (d < bd) {
                            bd = d;
                            nxt = static_cast<int>(j);
                        }
                    }
                }
                require(nxt >= 0 && bd < 1e-4, "Bridge loop broken");
                cur = static_cast<size_t>(nxt);
            }
            all_faces.push_back(brep_make::face(
                b,
                surf_id,
                {loop},
                tolerance
            ));
        }
    }

    /// Assign Stage-1 half-edges on offset side into their grid cells (ci, cj) and shift pcurves.
    std::vector<CrossedSideSeg> collect_side_boundary_segs(
        int side,
        const std::vector<double>& ug,
        const std::vector<double>& tg
    ) const {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const double u_base = ug.front();
        std::vector<CrossedSideSeg> boundary_segs;
        for (const CrossedEdge& e : edges) {
            for (int w = 0; w < 2; ++w) {
                const CrossedHalfEdge* he_ptr = &e.hb;
                if (w == 0)
                    he_ptr = &e.ha;
                const CrossedHalfEdge& he = *he_ptr;
                if (he.chart != side)
                    continue;

                const std::vector<std::array<double, 2>>& raw = he.uv;
                const std::array<double, 2> mid_raw = raw[raw.size() / 2];
                double um_init = mid_raw[0];
                double tm_init = mid_raw[1];
                if (raw.size() == 2) {
                    um_init = 0.5 * (raw[0][0] + raw[1][0]);
                    tm_init = 0.5 * (raw[0][1] + raw[1][1]);
                }
                const double um = wrap_to(um_init, u_base);
                const double shift = um - um_init;

                int ci =
                    static_cast<int>(std::upper_bound(ug.begin(), ug.end(), um) - ug.begin()) - 1;
                ci = std::clamp(ci, 0, nu - 1);
                int cj =
                    static_cast<int>(std::upper_bound(tg.begin(), tg.end(), tm_init) - tg.begin()) -
                    1;
                if (e.kind == CrossedEdgeKind::Rim) {
                    if (std::abs(e.fixed_param - from) < 1e-9)
                        cj = 0;
                    else
                        cj = nt - 1;
                }
                cj = std::clamp(cj, 0, nt - 1);

                CrossedSideSeg sg;
                sg.cell_i = ci;
                sg.cell_j = cj;
                sg.brep_edge = e.brep_edge;
                sg.fwd = he.forward;
                if (sg.fwd) {
                    sg.v0 = e.v0;
                    sg.v1 = e.v1;
                } else {
                    sg.v0 = e.v1;
                    sg.v1 = e.v0;
                }
                for (const std::array<double, 2>& p : raw)
                    sg.poly.push_back({p[0] + shift, p[1]});
                if (!sg.fwd)
                    std::reverse(sg.poly.begin(), sg.poly.end());

                const size_t uci = static_cast<size_t>(ci);
                const size_t ucj = static_cast<size_t>(cj);
                for (std::array<double, 2>* ep : {&sg.poly.front(), &sg.poly.back()}) {
                    if (std::abs((*ep)[0] - ug[uci]) < 1e-6)
                        (*ep)[0] = ug[uci];
                    if (std::abs((*ep)[0] - ug[uci + 1]) < 1e-6)
                        (*ep)[0] = ug[uci + 1];
                    if (std::abs((*ep)[1] - tg[ucj]) < 1e-6)
                        (*ep)[1] = tg[ucj];
                    if (std::abs((*ep)[1] - tg[ucj + 1]) < 1e-6)
                        (*ep)[1] = tg[ucj + 1];
                }
                sg.uv0 = sg.poly.front();
                sg.uv1 = sg.poly.back();
                if (w == 0)
                    sg.straight = e.straight_a;
                else
                    sg.straight = e.straight_b;

                bool hpc = e.has_pcb;
                if (w == 0)
                    hpc = e.has_pca;
                if (hpc) {
                    const Curve2d* orig_pc = &e.pc_b;
                    if (w == 0)
                        orig_pc = &e.pc_a;
                    const std::pair<double, double> dom = orig_pc->domain();
                    double eval_t = dom.second;
                    if (sg.fwd)
                        eval_t = dom.first;
                    const Point p_st = orig_pc->point_at(eval_t);
                    const double pc_shift =
                        std::round((sg.uv0[0] - p_st[0]) / (2.0 * PI)) * (2.0 * PI);
                    sg.pc_shifted = orig_pc->shifted(pc_shift, 0.0);
                    sg.has_pc = true;
                }
                boundary_segs.push_back(std::move(sg));
            }
        }
        return boundary_segs;
    }

    /// Find existing boundary/grid BRep vertex at (u_val, t_val) on side or create a new one.
    int find_or_add_side_grid_vertex(
        BRep& b,
        int side,
        double u_base,
        const std::vector<CrossedSideSeg>& boundary_segs,
        std::vector<CrossedGridVert>& side_grid_verts,
        double u_val,
        double t_val
    ) const {
        const double u_mod = wrap_to(u_val, u_base);
        for (const CrossedSideSeg& sg : boundary_segs) {
            if (std::hypot(std::remainder(sg.uv0[0] - u_mod, 2.0 * PI), sg.uv0[1] - t_val) < 2e-6)
                return sg.v0;
            if (std::hypot(std::remainder(sg.uv1[0] - u_mod, 2.0 * PI), sg.uv1[1] - t_val) < 2e-6)
                return sg.v1;
        }
        for (const CrossedGridVert& gv : side_grid_verts) {
            if (std::hypot(std::remainder(gv.u - u_mod, 2.0 * PI), gv.v - t_val) < 2e-6)
                return gv.vid;
        }
        std::array<double, 3> pk{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            side,
            u_mod,
            t_val,
            pk,
            pu,
            pv,
            n,
            tp
        );
        const int gvid = b.add_vertex(pt(pk), tolerance);
        side_grid_verts.push_back({u_mod, t_val, gvid});
        return gvid;
    }

    /// Populate incoming and outgoing 2D endpoint tangents (dir_in, dir_out) on side segment sg.
    static void set_side_seg_dirs(CrossedSideSeg& sg) {
        const size_t m = sg.poly.size();
        size_t k1 = 1;
        while (k1 + 1 < m &&
               std::hypot(sg.poly[k1][0] - sg.uv0[0], sg.poly[k1][1] - sg.uv0[1]) < 1e-8) {
            ++k1;
        }
        size_t k2 = m - 2;
        while (k2 > 0 &&
               std::hypot(sg.uv1[0] - sg.poly[k2][0], sg.uv1[1] - sg.poly[k2][1]) < 1e-8) {
            --k2;
        }
        sg.dir_out = {sg.poly[k1][0] - sg.uv0[0], sg.poly[k1][1] - sg.uv0[1]};
        sg.dir_in = {sg.uv1[0] - sg.poly[k2][0], sg.uv1[1] - sg.poly[k2][1]};
    }

    /// Identify regular interior side grid cells eligible for rectangular block coalescing.
    std::vector<char> compute_mergeable_side_cells(
        int side,
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const std::vector<std::vector<CrossedSideSeg>>& cell_segs
    ) const {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        double sr_side = -r;
        if (side == 0)
            sr_side = r;
        std::vector<std::array<double, 2>> all_self_pts;
        for (const CrossedEdge& ed : edges) {
            if (!(ed.ha.chart == side && ed.hb.chart == side))
                continue;
            for (size_t z = 0; z < ed.ha.uv.size(); ++z) {
                const double rho = 0.5 * std::hypot(
                    std::remainder(ed.hb.uv[z][0] - ed.ha.uv[z][0], 2.0 * PI),
                    ed.hb.uv[z][1] - ed.ha.uv[z][1]
                );
                if (rho < 1e-4)
                    continue;
                all_self_pts.push_back({ed.ha.uv[z][0], ed.ha.uv[z][1]});
                all_self_pts.push_back({ed.hb.uv[z][0], ed.hb.uv[z][1]});
            }
        }

        std::vector<char> mergeable(static_cast<size_t>(nu) * static_cast<size_t>(nt), 0);
        for (int ci = 0; ci < nu; ++ci) {
            const size_t uci = static_cast<size_t>(ci);
            for (int cj = 0; cj < nt; ++cj) {
                const size_t ucj = static_cast<size_t>(cj);
                const size_t cell_idx = uci * static_cast<size_t>(nt) + ucj;
                bool only_full_rim = true;
                for (const CrossedSideSeg& sg : cell_segs[cell_idx]) {
                    const bool at_from =
                        std::abs(sg.uv0[1] - from) < 1e-6 && std::abs(sg.uv1[1] - from) < 1e-6;
                    const bool at_to =
                        std::abs(sg.uv0[1] - to) < 1e-6 && std::abs(sg.uv1[1] - to) < 1e-6;
                    const bool on_rim = sg.straight && (at_from || at_to);
                    const bool full_w =
                        std::abs(std::abs(sg.uv1[0] - sg.uv0[0]) - (ug[uci + 1] - ug[uci])) < 1e-5;
                    if (!(on_rim && full_w)) {
                        only_full_rim = false;
                        break;
                    }
                }
                if (!only_full_rim)
                    continue;

                const double um = 0.5 * (ug[uci] + ug[uci + 1]);
                const double tm = 0.5 * (tg[ucj] + tg[ucj + 1]);
                if (!side_point_inside_2d(
                        side,
                        ug,
                        boundary_segs,
                        um,
                        tm
                    ))
                    continue;

                bool ok = true;
                for (int a = 0; a <= 4 && ok; ++a) {
                    for (int bq = 0; bq <= 4 && ok; ++bq) {
                        const double uq =
                            (ug[uci] - 1e-3) + (ug[uci + 1] - ug[uci] + 2e-3) * a / 4.0;
                        const double tq = std::clamp(
                            (tg[ucj] - 1e-3) + (tg[ucj + 1] - tg[ucj] + 2e-3) * bq / 4.0,
                            from,
                            to
                        );
                        const Carried::Frame f = c.frame(uq, tq, 0);
                        if (!(f.area > 1e-2 && regular(f, sr_side) > 2e-2))
                            ok = false;
                    }
                }
                const double hu = 0.5 * (ug[uci + 1] - ug[uci]) + 0.025;
                for (const std::array<double, 2>& sp : all_self_pts) {
                    if (std::abs(std::remainder(sp[0] - um, 2.0 * PI)) <= hu &&
                        sp[1] >= tg[ucj] - 0.025 &&
                        sp[1] <= tg[ucj + 1] + 0.025) {
                        ok = false;
                        break;
                    }
                }
                if (ok)
                    mergeable[cell_idx] = 1;
            }
        }
        return mergeable;
    }

    /// Detect t = 0 cell pairs straddling u = 0 or u = PI and reserve Y-split chords.
    static std::vector<CrossedYSplit> collect_side_y_splits(
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        const std::vector<std::vector<CrossedSideSeg>>& cell_segs,
        std::vector<char>& mergeable
    ) {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const double u_base = ug.front();
        std::vector<CrossedYSplit> y_splits;
        for (int j = 1; j < nt; ++j) {
            const size_t uj = static_cast<size_t>(j);
            if (std::abs(tg[uj]) >= 1e-7)
                continue;
            for (double uc0 : {0.0, PI}) {
                const double uc = wrap_to(uc0, u_base);
                int ci =
                    static_cast<int>(std::upper_bound(ug.begin(), ug.end(), uc) - ug.begin()) - 1;
                ci = std::clamp(ci, 0, nu - 1);
                const size_t uci = static_cast<size_t>(ci);
                if (uc <= ug[uci] + 2e-3 || uc >= ug[uci + 1] - 2e-3)
                    continue;
                const size_t idx_lo = uci * static_cast<size_t>(nt) + (uj - 1);
                const size_t idx_hi = uci * static_cast<size_t>(nt) + uj;
                if (!mergeable[idx_lo] || !mergeable[idx_hi])
                    continue;
                if (!cell_segs[idx_lo].empty() || !cell_segs[idx_hi].empty())
                    continue;
                mergeable[idx_lo] = 0;
                mergeable[idx_hi] = 0;
                y_splits.push_back({ci, j, uc});
            }
        }
        return y_splits;
    }

    /// Coalesce maximal rectangular blocks of mergeable interior cells and transfer rim segments.
    static void coalesce_side_cell_blocks(
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        const std::vector<char>& mergeable,
        std::vector<std::vector<CrossedSideSeg>>& cell_segs,
        std::vector<int>& block_id,
        std::vector<size_t>& rep_cell
    ) {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const size_t unt = static_cast<size_t>(nt);
        block_id.assign(static_cast<size_t>(nu) * unt, -1);
        rep_cell.clear();
        for (int ci = 0; ci < nu; ++ci) {
            const size_t uci = static_cast<size_t>(ci);
            for (int cj = 0; cj < nt; ++cj) {
                const size_t ucj = static_cast<size_t>(cj);
                const size_t rep_idx = uci * unt + ucj;
                if (!mergeable[rep_idx] || block_id[rep_idx] >= 0)
                    continue;
                int i1 = ci + 1;
                while (i1 < nu &&
                       std::abs(std::remainder(ug[static_cast<size_t>(i1)], PI)) > 1e-7 &&
                       mergeable[static_cast<size_t>(i1) * unt + ucj] &&
                       block_id[static_cast<size_t>(i1) * unt + ucj] < 0 &&
                       ug[static_cast<size_t>(i1 + 1)] - ug[uci] <= 2.15) {
                    ++i1;
                }
                int j1 = cj + 1;
                while (j1 < nt &&
                       std::abs(tg[static_cast<size_t>(j1)]) > 1e-7 &&
                       tg[static_cast<size_t>(j1 + 1)] - tg[ucj] <= 1.85) {
                    bool row_ok = true;
                    for (int ii = ci; ii < i1 && row_ok; ++ii) {
                        const size_t idx_chk =
                            static_cast<size_t>(ii) * unt + static_cast<size_t>(j1);
                        row_ok = mergeable[idx_chk] && block_id[idx_chk] < 0;
                    }
                    if (!row_ok)
                        break;
                    ++j1;
                }

                const int bid = static_cast<int>(rep_cell.size());
                rep_cell.push_back(rep_idx);
                for (int ii = ci; ii < i1; ++ii) {
                    for (int jj = cj; jj < j1; ++jj) {
                        const size_t cur_idx =
                            static_cast<size_t>(ii) * unt + static_cast<size_t>(jj);
                        block_id[cur_idx] = bid;
                        if (cur_idx != rep_idx && !cell_segs[cur_idx].empty()) {
                            for (CrossedSideSeg& rseg : cell_segs[cur_idx])
                                cell_segs[rep_idx].push_back(std::move(rseg));
                            cell_segs[cur_idx].clear();
                        }
                    }
                }
            }
        }
    }

    /// Map cell (ii, jj) to its coalesced block representative index in cell_segs.
    static size_t target_side_cell_index(
        int ii,
        int jj,
        int nt,
        const std::vector<int>& block_id,
        const std::vector<size_t>& rep_cell
    ) {
        const size_t raw_idx = static_cast<size_t>(ii) * static_cast<size_t>(nt) +
                               static_cast<size_t>(jj);
        const int bid = block_id[raw_idx];
        if (bid >= 0)
            return rep_cell[static_cast<size_t>(bid)];
        return raw_idx;
    }

    /// Emit vertical isoparametric grid edges along ug[i] separating surviving side cells.
    void emit_vertical_side_grid_edges(
        BRep& b,
        int side,
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const std::vector<int>& block_id,
        const std::vector<size_t>& rep_cell,
        std::vector<CrossedGridVert>& side_grid_verts,
        std::vector<std::vector<CrossedSideSeg>>& cell_segs
    ) const {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const size_t unu = static_cast<size_t>(nu);
        const size_t unt = static_cast<size_t>(nt);
        const double u_base = ug.front();
        for (int i = 0; i < nu; ++i) {
            const size_t ui = static_cast<size_t>(i);
            std::vector<double> ts(tg.begin(), tg.end());
            for (const CrossedSideSeg& sg : boundary_segs) {
                for (const std::array<double, 2>& ep : {sg.uv0, sg.uv1}) {
                    if (std::abs(ep[0] - ug[ui]) < 2e-6 ||
                        (i == 0 && std::abs(ep[0] - ug[unu]) < 2e-6))
                        ts.push_back(ep[1]);
                }
            }
            std::sort(ts.begin(), ts.end());
            std::vector<double> tu;
            for (double tv : ts) {
                if (tu.empty() || tv - tu.back() > 2e-6)
                    tu.push_back(tv);
            }

            for (size_t k = 0; k + 1 < tu.size(); ++k) {
                const double ta = tu[k];
                const double tb = tu[k + 1];
                const double tm = 0.5 * (ta + tb);
                int cj =
                    static_cast<int>(std::upper_bound(tg.begin(), tg.end(), tm) - tg.begin()) - 1;
                cj = std::clamp(cj, 0, nt - 1);
                const size_t ucj = static_cast<size_t>(cj);
                if (i > 0 &&
                    block_id[ui * unt + ucj] >= 0 &&
                    block_id[ui * unt + ucj] == block_id[(ui - 1) * unt + ucj])
                    continue;

                double u_left = ug[ui];
                if (i == 0)
                    u_left = ug[unu];
                const bool in_right =
                    side_point_inside_2d(
                        side,
                        ug,
                        boundary_segs,
                        ug[ui] + 1e-6,
                        tm
                    );
                const bool in_left =
                    side_point_inside_2d(
                        side,
                        ug,
                        boundary_segs,
                        u_left - 1e-6,
                        tm
                    );
                if (!(in_right && in_left))
                    continue;

                const int v_lo = find_or_add_side_grid_vertex(
                    b,
                    side,
                    u_base,
                    boundary_segs,
                    side_grid_verts,
                    ug[ui],
                    ta
                );
                const int v_hi = find_or_add_side_grid_vertex(
                    b,
                    side,
                    u_base,
                    boundary_segs,
                    side_grid_verts,
                    ug[ui],
                    tb
                );
                const int eid =
                    make_side_iso_edge(
                        b,
                        side,
                        ug[ui],
                        ta,
                        ug[ui],
                        tb,
                        v_lo,
                        v_hi
                    );
                const bool right_up = (side == 1);

                CrossedSideSeg sr;
                sr.cell_i = i;
                sr.cell_j = cj;
                sr.brep_edge = eid;
                sr.fwd = right_up;
                if (right_up) {
                    sr.v0 = v_lo;
                    sr.v1 = v_hi;
                    sr.uv0 = {ug[ui], ta};
                    sr.uv1 = {ug[ui], tb};
                } else {
                    sr.v0 = v_hi;
                    sr.v1 = v_lo;
                    sr.uv0 = {ug[ui], tb};
                    sr.uv1 = {ug[ui], ta};
                }
                sr.poly = {sr.uv0, sr.uv1};
                sr.straight = true;
                set_side_seg_dirs(sr);
                cell_segs[target_side_cell_index(
                    i,
                    cj,
                    nt,
                    block_id,
                    rep_cell
                )].push_back(
                    std::move(sr)
                );

                int li = i - 1;
                if (i == 0)
                    li = nu - 1;
                const bool left_up = !right_up;
                CrossedSideSeg sl;
                sl.cell_i = li;
                sl.cell_j = cj;
                sl.brep_edge = eid;
                sl.fwd = left_up;
                if (left_up) {
                    sl.v0 = v_lo;
                    sl.v1 = v_hi;
                    sl.uv0 = {u_left, ta};
                    sl.uv1 = {u_left, tb};
                } else {
                    sl.v0 = v_hi;
                    sl.v1 = v_lo;
                    sl.uv0 = {u_left, tb};
                    sl.uv1 = {u_left, ta};
                }
                sl.poly = {sl.uv0, sl.uv1};
                sl.straight = true;
                set_side_seg_dirs(sl);
                cell_segs[target_side_cell_index(
                    li,
                    cj,
                    nt,
                    block_id,
                    rep_cell
                )].push_back(
                    std::move(sl)
                );
            }
        }
    }

    /// Emit horizontal isoparametric grid edges along tg[j] and Y-split chords across t = 0.
    void emit_horizontal_and_ysplit_side_edges(
        BRep& b,
        int side,
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const std::vector<CrossedYSplit>& y_splits,
        const std::vector<int>& block_id,
        const std::vector<size_t>& rep_cell,
        std::vector<CrossedGridVert>& side_grid_verts,
        std::vector<std::vector<CrossedSideSeg>>& cell_segs
    ) const {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const size_t unt = static_cast<size_t>(nt);
        const double u_base = ug.front();
        for (int j = 1; j < nt; ++j) {
            const size_t uj = static_cast<size_t>(j);
            std::vector<double> us(ug.begin(), ug.end());
            for (const CrossedYSplit& ys : y_splits) {
                if (ys.j0 == j)
                    us.push_back(ys.uc);
            }
            for (const CrossedSideSeg& sg : boundary_segs) {
                for (const std::array<double, 2>& ep : {sg.uv0, sg.uv1}) {
                    if (std::abs(ep[1] - tg[uj]) < 2e-6)
                        us.push_back(ep[0]);
                }
            }
            std::sort(us.begin(), us.end());
            std::vector<double> uu;
            for (double uv : us) {
                if (uu.empty() || uv - uu.back() > 2e-6)
                    uu.push_back(uv);
            }

            for (size_t k = 0; k + 1 < uu.size(); ++k) {
                const double ua = uu[k];
                const double ub = uu[k + 1];
                const double um = 0.5 * (ua + ub);
                int ci =
                    static_cast<int>(std::upper_bound(ug.begin(), ug.end(), um) - ug.begin()) - 1;
                ci = std::clamp(ci, 0, nu - 1);
                const size_t uci = static_cast<size_t>(ci);
                if (block_id[uci * unt + uj] >= 0 &&
                    block_id[uci * unt + uj] == block_id[uci * unt + (uj - 1)])
                    continue;

                const bool in_above =
                    side_point_inside_2d(
                        side,
                        ug,
                        boundary_segs,
                        um,
                        tg[uj] + 1e-6
                    );
                const bool in_below =
                    side_point_inside_2d(
                        side,
                        ug,
                        boundary_segs,
                        um,
                        tg[uj] - 1e-6
                    );
                if (!(in_above && in_below))
                    continue;

                const int v_lo = find_or_add_side_grid_vertex(
                    b,
                    side,
                    u_base,
                    boundary_segs,
                    side_grid_verts,
                    ua,
                    tg[uj]
                );
                const int v_hi = find_or_add_side_grid_vertex(
                    b,
                    side,
                    u_base,
                    boundary_segs,
                    side_grid_verts,
                    ub,
                    tg[uj]
                );
                const int eid =
                    make_side_iso_edge(
                        b,
                        side,
                        ua,
                        tg[uj],
                        ub,
                        tg[uj],
                        v_lo,
                        v_hi
                    );
                const bool above_right = (side == 0);

                CrossedSideSeg sa;
                sa.cell_i = ci;
                sa.cell_j = j;
                sa.brep_edge = eid;
                sa.fwd = above_right;
                if (above_right) {
                    sa.v0 = v_lo;
                    sa.v1 = v_hi;
                    sa.uv0 = {ua, tg[uj]};
                    sa.uv1 = {ub, tg[uj]};
                } else {
                    sa.v0 = v_hi;
                    sa.v1 = v_lo;
                    sa.uv0 = {ub, tg[uj]};
                    sa.uv1 = {ua, tg[uj]};
                }
                sa.poly = {sa.uv0, sa.uv1};
                sa.straight = true;
                set_side_seg_dirs(sa);
                cell_segs[target_side_cell_index(
                    ci,
                    j,
                    nt,
                    block_id,
                    rep_cell
                )].push_back(
                    std::move(sa)
                );

                const bool below_right = !above_right;
                CrossedSideSeg sb;
                sb.cell_i = ci;
                sb.cell_j = j - 1;
                sb.brep_edge = eid;
                sb.fwd = below_right;
                if (below_right) {
                    sb.v0 = v_lo;
                    sb.v1 = v_hi;
                    sb.uv0 = {ua, tg[uj]};
                    sb.uv1 = {ub, tg[uj]};
                } else {
                    sb.v0 = v_hi;
                    sb.v1 = v_lo;
                    sb.uv0 = {ub, tg[uj]};
                    sb.uv1 = {ua, tg[uj]};
                }
                sb.poly = {sb.uv0, sb.uv1};
                sb.straight = true;
                set_side_seg_dirs(sb);
                cell_segs[target_side_cell_index(
                    ci,
                    j - 1,
                    nt,
                    block_id,
                    rep_cell
                )].push_back(
                    std::move(sb)
                );
            }
        }

        for (const CrossedYSplit& ys : y_splits) {
            const size_t uci = static_cast<size_t>(ys.ci);
            for (int cj : {ys.j0 - 1, ys.j0}) {
                double t_far = tg[static_cast<size_t>(ys.j0 - 1)];
                if (cj == ys.j0)
                    t_far = tg[static_cast<size_t>(ys.j0 + 1)];
                const double t_mid = 0.5 * t_far;
                const std::array<std::array<double, 4>, 3> chords = {{
                    {ys.uc, 0.0, ys.uc, t_mid},
                    {ys.uc, t_mid, ug[uci], t_far},
                    {ys.uc, t_mid, ug[uci + 1], t_far},
                }};
                for (const std::array<double, 4>& ch : chords) {
                    const int va = find_or_add_side_grid_vertex(
                        b,
                        side,
                        u_base,
                        boundary_segs,
                        side_grid_verts,
                        ch[0],
                        ch[1]
                    );
                    const int vb = find_or_add_side_grid_vertex(
                        b,
                        side,
                        u_base,
                        boundary_segs,
                        side_grid_verts,
                        ch[2],
                        ch[3]
                    );
                    const int eid =
                        make_side_iso_edge(
                            b,
                            side,
                            ch[0],
                            ch[1],
                            ch[2],
                            ch[3],
                            va,
                            vb
                        );
                    for (bool fw : {true, false}) {
                        CrossedSideSeg s;
                        s.cell_i = ys.ci;
                        s.cell_j = cj;
                        s.brep_edge = eid;
                        s.fwd = fw;
                        if (fw) {
                            s.v0 = va;
                            s.v1 = vb;
                            s.uv0 = {ch[0], ch[1]};
                            s.uv1 = {ch[2], ch[3]};
                        } else {
                            s.v0 = vb;
                            s.v1 = va;
                            s.uv0 = {ch[2], ch[3]};
                            s.uv1 = {ch[0], ch[1]};
                        }
                        s.poly = {s.uv0, s.uv1};
                        s.straight = true;
                        set_side_seg_dirs(s);
                        cell_segs[uci * unt + static_cast<size_t>(cj)].push_back(std::move(s));
                    }
                }
            }
        }
    }

    /// Trace one minimal interior-facing planar cycle starting at segs[s0] in a side grid cell.
    static std::vector<size_t> trace_side_cell_cycle(
        int side,
        std::vector<CrossedSideSeg>& segs,
        size_t s0
    ) {
        std::vector<size_t> cyc;
        size_t cur = s0;
        for (size_t step = 0; step <= segs.size(); ++step) {
            segs[cur].used = true;
            cyc.push_back(cur);
            const double ang_back = std::atan2(-segs[cur].dir_in[1], -segs[cur].dir_in[0]);
            int best = -1;
            double best_turn = 1e9;
            for (size_t j = 0; j < segs.size(); ++j) {
                if ((segs[j].used && j != s0) ||
                    segs[j].v0 != segs[cur].v1 ||
                    segs[j].brep_edge == segs[cur].brep_edge)
                    continue;
                if (std::hypot(
                        segs[j].uv0[0] - segs[cur].uv1[0],
                        segs[j].uv0[1] - segs[cur].uv1[1]
                    ) > 5e-5)
                    continue;
                const double ang_out = std::atan2(segs[j].dir_out[1], segs[j].dir_out[0]);
                double turn = ang_out - ang_back;
                if (side == 0)
                    turn = ang_back - ang_out;
                turn -= std::floor(turn / (2.0 * PI)) * (2.0 * PI);
                if (turn < 1e-9)
                    turn += 2.0 * PI;
                if (turn < best_turn) {
                    best_turn = turn;
                    best = static_cast<int>(j);
                }
            }
            require(best >= 0, "Side cell loop open");
            if (static_cast<size_t>(best) == s0)
                break;
            cur = static_cast<size_t>(best);
        }
        return cyc;
    }

    /// Build dense UV sample loop, padded UV box, twin preimages, and SW list for a cell cycle.
    CrossedSideCycleCtx build_side_cycle_ctx(
        int side,
        double u_base,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc
    ) const {
        CrossedSideCycleCtx ctx;
        ctx.side = side;
        if (side == 0)
            ctx.sr = r;
        else
            ctx.sr = -r;
        ctx.u_base = u_base;
        ctx.ulo = 1e300;
        ctx.uhi = -1e300;
        ctx.tlo = 1e300;
        ctx.thi = -1e300;

        const size_t kc = cyc.size();
        ctx.corners.resize(kc);
        for (size_t k = 0; k < kc; ++k) {
            const std::array<double, 2>& prev_uv = segs[cyc[(k + kc - 1) % kc]].uv1;
            const std::array<double, 2>& curr_uv = segs[cyc[k]].uv0;
            ctx.corners[k] = {
                0.5 * (prev_uv[0] + curr_uv[0]),
                0.5 * (prev_uv[1] + curr_uv[1]),
            };
        }
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            const std::array<double, 2> c0 = ctx.corners[k];
            const std::array<double, 2> c1 = ctx.corners[(k + 1) % kc];
            constexpr int ns = 64;
            if (sg.has_pc) {
                const std::pair<double, double> dom = sg.pc_shifted.domain();
                for (int s = 0; s <= ns; ++s) {
                    const double f = static_cast<double>(s) / ns;
                    double eval_t = dom.second - (dom.second - dom.first) * f;
                    if (sg.fwd)
                        eval_t = dom.first + (dom.second - dom.first) * f;
                    const Point p = sg.pc_shifted.point_at(eval_t);
                    std::array<double, 2> uv = {p[0], p[1]};
                    if (s == 0)
                        uv = c0;
                    else if (s == ns)
                        uv = c1;
                    if (s < ns)
                        ctx.dense.push_back(uv);
                    ctx.ulo = std::min(ctx.ulo, uv[0]);
                    ctx.uhi = std::max(ctx.uhi, uv[0]);
                    ctx.tlo = std::min(ctx.tlo, uv[1]);
                    ctx.thi = std::max(ctx.thi, uv[1]);
                }
            } else {
                for (int s = 0; s <= ns; ++s) {
                    const double f = static_cast<double>(s) / ns;
                    const std::array<double, 2> uv = {
                        c0[0] + (c1[0] - c0[0]) * f,
                        c0[1] + (c1[1] - c0[1]) * f,
                    };
                    if (s < ns)
                        ctx.dense.push_back(uv);
                    ctx.ulo = std::min(ctx.ulo, uv[0]);
                    ctx.uhi = std::max(ctx.uhi, uv[0]);
                    ctx.tlo = std::min(ctx.tlo, uv[1]);
                    ctx.thi = std::max(ctx.thi, uv[1]);
                }
            }
        }

        ctx.pad_u = std::min(5e-4, 0.05 * std::max(1e-3, ctx.uhi - ctx.ulo));
        ctx.pad_t = std::min(5e-4, 0.05 * std::max(1e-3, ctx.thi - ctx.tlo));
        const bool spans_zero = from < -1e-2 && to > 1e-2;
        const bool at_t0 =
            spans_zero && (std::abs(ctx.tlo) < 1e-7 || std::abs(ctx.thi) < 1e-7);
        ctx.t_clamp_lo = from;
        if (spans_zero && ctx.tlo >= -1e-9)
            ctx.t_clamp_lo = 0.0;
        ctx.t_clamp_hi = to;
        if (spans_zero && ctx.thi <= 1e-9)
            ctx.t_clamp_hi = 0.0;
        if (at_t0 && std::abs(std::remainder(ctx.ulo, PI)) < 1e-7)
            ctx.s_ulo = ctx.ulo;
        else
            ctx.s_ulo = ctx.ulo - ctx.pad_u;
        if (at_t0 && std::abs(std::remainder(ctx.uhi, PI)) < 1e-7)
            ctx.s_uhi = ctx.uhi;
        else
            ctx.s_uhi = ctx.uhi + ctx.pad_u;
        ctx.s_tlo = std::max(ctx.t_clamp_lo, ctx.tlo - ctx.pad_t);
        ctx.s_thi = std::min(ctx.t_clamp_hi, ctx.thi + ctx.pad_t);
        ctx.u_mid_cell = 0.5 * (ctx.s_ulo + ctx.s_uhi);

        for (const CrossedEdge& ed : edges) {
            if (!(ed.ha.chart == side && ed.hb.chart == side))
                continue;
            for (size_t z = 0; z < ed.ha.uv.size(); ++z) {
                const double rho = 0.5 * std::hypot(
                    std::remainder(ed.hb.uv[z][0] - ed.ha.uv[z][0], 2.0 * PI),
                    ed.hb.uv[z][1] - ed.ha.uv[z][1]
                );
                if (rho < 1e-4)
                    continue;
                ctx.self_pairs.push_back({
                    {
                        ctx.u_mid_cell +
                            std::remainder(ed.ha.uv[z][0] - ctx.u_mid_cell, 2.0 * PI),
                        ed.ha.uv[z][1],
                    },
                    {
                        ctx.u_mid_cell +
                            std::remainder(ed.hb.uv[z][0] - ctx.u_mid_cell, 2.0 * PI),
                        ed.hb.uv[z][1],
                    },
                });
            }
        }
        for (const CrossedTwinPair& sp : ctx.self_pairs) {
            double da2 = 1e300;
            double db2 = 1e300;
            for (const std::array<double, 2>& dp : ctx.dense) {
                const double dua = dp[0] - sp.a[0];
                const double dta = dp[1] - sp.a[1];
                const double dub = dp[0] - sp.b[0];
                const double dtb = dp[1] - sp.b[1];
                da2 = std::min(da2, dua * dua + dta * dta);
                db2 = std::min(db2, dub * dub + dtb * dtb);
            }
            if (da2 < 2.5e-3 * 2.5e-3 && da2 < db2)
                ctx.twin_pts.push_back(sp.b);
            if (db2 < 2.5e-3 * 2.5e-3 && db2 < da2)
                ctx.twin_pts.push_back(sp.a);
        }

        for (const CrossedVertex& v : verts) {
            if (v.is_sw && v.sw_side == side) {
                ctx.sw_pts.push_back({
                    ctx.u_mid_cell + std::remainder(v.sw_uv[0] - ctx.u_mid_cell, 2.0 * PI),
                    v.sw_uv[1],
                });
            }
        }
        for (const std::array<double, 2>& c_uv : ctx.corners) {
            for (const std::array<double, 2>& sp : ctx.sw_pts) {
                if (std::hypot(c_uv[0] - sp[0], c_uv[1] - sp[1]) < 1e-4)
                    ctx.has_sw = true;
            }
        }
        return ctx;
    }

    /// Try emitting a plain rectangular bi-quintic side face when the padded box is regular.
    bool try_emit_rect_side_face(
        BRep& b,
        const CrossedSideCycleCtx& ctx,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc,
        double& min_rect_area_out,
        std::vector<BRepRef>& all_faces
    ) const {
        bool rect_ok = true;
        min_rect_area_out = 1e300;
        for (int a = 0; a <= 16; ++a) {
            for (int bq = 0; bq <= 16; ++bq) {
                const double uq = ctx.s_ulo + (ctx.s_uhi - ctx.s_ulo) * a / 16.0;
                const double tq = ctx.s_tlo + (ctx.s_thi - ctx.s_tlo) * bq / 16.0;
                const Carried::Frame f = c.frame(uq, tq, 0);
                min_rect_area_out = std::min(min_rect_area_out, f.area);
                if (!(f.area > 5e-3 && regular(f, ctx.sr) > 1e-2))
                    rect_ok = false;
            }
        }
        for (const std::array<double, 2>& tp : ctx.twin_pts) {
            if (tp[0] >= ctx.s_ulo - 2e-4 && tp[0] <= ctx.s_uhi + 2e-4 &&
                tp[1] >= ctx.s_tlo - 2e-4 && tp[1] <= ctx.s_thi + 2e-4)
                rect_ok = false;
        }
        for (const CrossedTwinPair& sp : ctx.self_pairs) {
            const bool a_in =
                sp.a[0] >= ctx.s_ulo - 2e-4 && sp.a[0] <= ctx.s_uhi + 2e-4 &&
                sp.a[1] >= ctx.s_tlo - 2e-4 && sp.a[1] <= ctx.s_thi + 2e-4;
            const bool b_in =
                sp.b[0] >= ctx.s_ulo - 2e-4 && sp.b[0] <= ctx.s_uhi + 2e-4 &&
                sp.b[1] >= ctx.s_tlo - 2e-4 && sp.b[1] <= ctx.s_thi + 2e-4;
            if (a_in && b_in)
                rect_ok = false;
        }
        if (!rect_ok)
            return false;

        const NurbsSurface patch =
            fit_side_patch(
                ctx.side,
                ctx.s_ulo,
                ctx.s_uhi,
                ctx.s_tlo,
                ctx.s_thi
            );
        const int sid = b.add_surface(Surface(patch));
        const size_t kc = cyc.size();
        std::vector<brep_make::Use> loop;
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            BRepOrientation ori = R;
            if (sg.fwd)
                ori = F;
            const Curve2d* pc_ptr = nullptr;
            if (sg.has_pc)
                pc_ptr = &sg.pc_shifted;
            loop.push_back({
                sg.brep_edge,
                ori,
                Point(ctx.corners[k][0], ctx.corners[k][1], 0.0),
                Point(ctx.corners[(k + 1) % kc][0], ctx.corners[(k + 1) % kc][1], 0.0),
                sg.straight,
                pc_ptr,
            });
        }
        all_faces.push_back(brep_make::face(
            b,
            sid,
            {loop},
            tolerance
        ));
        return true;
    }

    /// Adaptive bi-quintic Hermite surface fit over [dom_u0, dom_u1] x [dom_v0, dom_v1] in warp UV.
    bool fit_meridian_warp_surface(
        const CrossedWarpParams& wp,
        const Fold& fold_w,
        double dom_u0,
        double dom_u1,
        double dom_v0,
        double dom_v1,
        NurbsSurface& patch_out
    ) const {
        std::vector<double> un_w;
        std::vector<double> vn_w;
        const int nu_w0 = std::max(2, static_cast<int>(std::ceil((dom_u1 - dom_u0) / 0.25)));
        const int nv_w0 = std::max(2, static_cast<int>(std::ceil((dom_v1 - dom_v0) / 0.25)));
        for (int i = 0; i <= nu_w0; ++i) {
            if (i == nu_w0)
                un_w.push_back(dom_u1);
            else
                un_w.push_back(dom_u0 + (dom_u1 - dom_u0) * i / nu_w0);
        }
        for (int j = 0; j <= nv_w0; ++j) {
            if (j == nv_w0)
                vn_w.push_back(dom_v1);
            else
                vn_w.push_back(dom_v0 + (dom_v1 - dom_v0) * j / nv_w0);
        }

        std::map<std::array<double, 2>, std::array<std::array<std::array<double, 3>, 3>, 3>> cache;
        std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>> wgrid;
        for (int round = 0;; ++round) {
            if (round >= 12 || un_w.size() > 128 || vn_w.size() > 128)
                return false;
            const int na = static_cast<int>(un_w.size()) - 1;
            const int nb = static_cast<int>(vn_w.size()) - 1;
            wgrid.resize(static_cast<size_t>(na + 1) * static_cast<size_t>(nb + 1));
            for (int a = 0; a <= na; ++a) {
                for (int bq = 0; bq <= nb; ++bq) {
                    const size_t idx =
                        static_cast<size_t>(a) * static_cast<size_t>(nb + 1) +
                        static_cast<size_t>(bq);
                    const std::array<double, 2> key{
                        un_w[static_cast<size_t>(a)],
                        vn_w[static_cast<size_t>(bq)],
                    };
                    std::map<
                        std::array<double, 2>,
                        std::array<std::array<std::array<double, 3>, 3>, 3>
                    >::iterator it = cache.find(key);
                    if (it == cache.end()) {
                        std::array<std::array<std::array<double, 3>, 3>, 3> j9{};
                        if (!wp.eval_warp_jet9(
                                fold_w,
                                key[0],
                                key[1],
                                j9
                            ))
                            return false;
                        it = cache.emplace(key, j9).first;
                    }
                    wgrid[idx] = it->second;
                }
            }

            std::vector<char> su(static_cast<size_t>(na), 0);
            std::vector<char> sv_sp(static_cast<size_t>(nb), 0);
            for (int a = 0; a < na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                for (int bq = 0; bq <= nb && !su[ua]; ++bq) {
                    const size_t ub = static_cast<size_t>(bq);
                    const double h = un_w[ua + 1] - un_w[ua];
                    const double um = 0.5 * (un_w[ua] + un_w[ua + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        wgrid[ua * static_cast<size_t>(nb + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        wgrid[(ua + 1) * static_cast<size_t>(nb + 1) + ub];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[1][0] - g1[1][0]) * (5.0 * h / 32.0) +
                        (g0[2][0] + g1[2][0]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    if (!wp.eval_warp_jet1(
                            fold_w,
                            um,
                            vn_w[ub],
                            pe,
                            pu,
                            pv
                        ))
                        return false;
                    su[ua] = norm(mid - pe) > 0.2 * tolerance;
                }
            }
            for (int bq = 0; bq < nb; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                for (int a = 0; a <= na && !sv_sp[ub]; ++a) {
                    const size_t ua = static_cast<size_t>(a);
                    const double h = vn_w[ub + 1] - vn_w[ub];
                    const double vm = 0.5 * (vn_w[ub] + vn_w[ub + 1]);
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        wgrid[ua * static_cast<size_t>(nb + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        wgrid[ua * static_cast<size_t>(nb + 1) + ub + 1];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[0][1] - g1[0][1]) * (5.0 * h / 32.0) +
                        (g0[0][2] + g1[0][2]) * (h * h / 64.0);
                    std::array<double, 3> pe{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    if (!wp.eval_warp_jet1(
                            fold_w,
                            un_w[ua],
                            vm,
                            pe,
                            pu,
                            pv
                        ))
                        return false;
                    sv_sp[ub] = norm(mid - pe) > 0.2 * tolerance;
                }
            }
            if (std::find(su.begin(), su.end(), 1) == su.end() &&
                std::find(sv_sp.begin(), sv_sp.end(), 1) == sv_sp.end())
                break;

            std::vector<double> nu;
            std::vector<double> nvv;
            for (int a = 0; a <= na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                nu.push_back(un_w[ua]);
                if (a < na && su[ua])
                    nu.push_back(0.5 * (un_w[ua] + un_w[ua + 1]));
            }
            for (int bq = 0; bq <= nb; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                nvv.push_back(vn_w[ub]);
                if (bq < nb && sv_sp[ub])
                    nvv.push_back(0.5 * (vn_w[ub] + vn_w[ub + 1]));
            }
            un_w = std::move(nu);
            vn_w = std::move(nvv);
        }

        return try_build_jet9_quintic_surface(
            un_w,
            vn_w,
            wgrid,
            patch_out
        );
    }

    /// Try emitting one meridian-roll arc-length warped face for direction dir and extension ext.
    bool try_single_meridian_warp(
        BRep& b,
        const CrossedSideCycleCtx& ctx,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc,
        int dir,
        double ext,
        std::vector<BRepRef>& all_faces
    ) const {
        const double w_ulo = ctx.ulo - ctx.pad_u;
        const double w_uhi = ctx.uhi + ctx.pad_u;
        const double w_tlo = ctx.tlo - ctx.pad_t;
        const double w_thi = ctx.thi + ctx.pad_t;

        CrossedWarpParams wp;
        wp.c = &c;
        wp.z0 = z0;
        wp.major = major;
        wp.r = r;
        wp.side = ctx.side;
        wp.dir = dir;
        if (dir == 0) {
            wp.x0 = w_ulo;
            wp.x1 = w_uhi;
            wp.y0 = w_tlo - ext;
            wp.y1 = w_thi + ext;
        } else {
            wp.x0 = w_tlo;
            wp.x1 = w_thi;
            wp.y0 = w_ulo - ext;
            wp.y1 = w_uhi + ext;
        }

        for (const CrossedBridgeSpec& br : bridges) {
            const double bu = ctx.u_mid_cell + std::remainder(br.ths - ctx.u_mid_cell, 2.0 * PI);
            double bx = br.ts;
            double by = bu;
            if (dir == 0) {
                bx = bu;
                by = br.ts;
            }
            if (bx >= wp.x0 - 2e-3 && bx <= wp.x1 + 2e-3 &&
                by >= wp.y0 - 2e-3 && by <= wp.y1 + 2e-3)
                return false;
        }

        for (int m = 0; m <= 64; ++m) {
            const double xm = wp.x0 + (wp.x1 - wp.x0) * m / 64;
            double u_ev = wp.y0;
            double t_ev = xm;
            if (dir == 0) {
                u_ev = xm;
                t_ev = wp.y0;
            }
            const std::pair<double, double> ab = eval_ab(u_ev, t_ev);
            if (std::hypot(ab.first, ab.second) <= 2e-5)
                return false;
            double rp = 0.0;
            if (ctx.side == 0)
                rp = std::atan2(-ab.first, ab.second);
            else
                rp = std::atan2(ab.first, -ab.second);
            const size_t um = static_cast<size_t>(m);
            if (m == 0)
                wp.phi_base[um] = rp;
            else
                wp.phi_base[um] =
                    wp.phi_base[um - 1] + std::remainder(rp - wp.phi_base[um - 1], 2.0 * PI);
        }

        const double x_mid = 0.5 * (wp.x0 + wp.x1);
        double p_cur = wp.base_phi_at(x_mid);
        for (int k = 1; k <= 256; ++k) {
            const double yk = wp.y0 + (wp.y1 - wp.y0) * k / 256;
            double rp = 0.0;
            if (dir == 0)
                rp = wp.raw_phi(x_mid, yk);
            else
                rp = wp.raw_phi(yk, x_mid);
            p_cur += std::remainder(rp - p_cur, 2.0 * PI);
        }
        if (p_cur >= wp.base_phi_at(x_mid))
            wp.sgn_p = 1.0;
        else
            wp.sgn_p = -1.0;

        double psi_min = 1e300;
        double psi_max = -1e300;
        for (const std::array<double, 2>& dp : ctx.dense) {
            double pv = 0.0;
            if (!wp.psi_of_ut(dp[0], dp[1], pv))
                return false;
            psi_min = std::min(psi_min, pv);
            psi_max = std::max(psi_max, pv);
        }
        const double psi_lo = psi_min - 2e-3;
        const double psi_hi = psi_max + 2e-3;
        for (int a = 0; a <= 16; ++a) {
            const double xq = wp.x0 - 2e-4 + (wp.x1 - wp.x0 + 4e-4) * a / 16.0;
            const CrossedWarpColumn& col = wp.column(xq);
            if (!col.monotone)
                return false;
            if (!(col.psis[0] <= psi_lo - 5e-4 && col.psis[256] >= psi_hi + 5e-4))
                return false;
        }

        const Fold fold_w{c, ctx.sr, to, -1.0};
        double dom_u0 = psi_lo;
        double dom_u1 = psi_hi;
        double dom_v0 = w_tlo;
        double dom_v1 = w_thi;
        if (dir == 0) {
            dom_u0 = w_ulo;
            dom_u1 = w_uhi;
            dom_v0 = psi_lo;
            dom_v1 = psi_hi;
        }
        for (int a = 0; a <= 16; ++a) {
            for (int bq = 0; bq <= 16; ++bq) {
                const double u_a = dom_u0 + (dom_u1 - dom_u0) * a / 16.0;
                const double v_b = dom_v0 + (dom_v1 - dom_v0) * bq / 16.0;
                std::array<double, 3> p_t{};
                std::array<double, 3> pu_t{};
                std::array<double, 3> pv_t{};
                double u_ev = 0.0;
                double t_ev = 0.0;
                if (!wp.eval_warp_jet1(
                        fold_w,
                        u_a,
                        v_b,
                        p_t,
                        pu_t,
                        pv_t,
                        &u_ev,
                        &t_ev
                    ))
                    return false;
                if (!(norm(cross(pu_t, pv_t)) > 1e-3))
                    return false;
                if (!(regular(c.frame(u_ev, t_ev, 0), ctx.sr) > 1e-2))
                    return false;
            }
        }

        for (const std::array<double, 2>& tp : ctx.twin_pts) {
            double xq = tp[1];
            if (dir == 0)
                xq = tp[0];
            if (xq >= wp.x0 - 1e-3 && xq <= wp.x1 + 1e-3) {
                double pv = 0.0;
                if (wp.psi_of_ut(tp[0], tp[1], pv) &&
                    pv >= psi_lo - 1e-3 &&
                    pv <= psi_hi + 1e-3)
                    return false;
            }
        }
        for (const CrossedTwinPair& sp : ctx.self_pairs) {
            double xqa = sp.a[1];
            double xqb = sp.b[1];
            if (dir == 0) {
                xqa = sp.a[0];
                xqb = sp.b[0];
            }
            if (xqa >= wp.x0 - 1e-3 && xqa <= wp.x1 + 1e-3 &&
                xqb >= wp.x0 - 1e-3 && xqb <= wp.x1 + 1e-3) {
                double pva = 0.0;
                double pvb = 0.0;
                if (wp.psi_of_ut(sp.a[0], sp.a[1], pva) &&
                    wp.psi_of_ut(sp.b[0], sp.b[1], pvb) &&
                    pva >= psi_lo - 1e-3 && pva <= psi_hi + 1e-3 &&
                    pvb >= psi_lo - 1e-3 && pvb <= psi_hi + 1e-3)
                    return false;
            }
        }

        NurbsSurface patch;
        if (!fit_meridian_warp_surface(
                wp,
                fold_w,
                dom_u0,
                dom_u1,
                dom_v0,
                dom_v1,
                patch
            ))
            return false;

        const size_t kc = cyc.size();
        std::vector<Point> corner_w(kc);
        for (size_t k = 0; k < kc; ++k)
            corner_w[k] = wp.to_warp_uv(ctx.corners[k][0], ctx.corners[k][1]);
        const Surface surf_w(patch);
        std::vector<Curve2d> custom_pcs(kc);
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            const Curve world = b.edge_curve(sg.brep_edge);
            const std::pair<double, double> dom = world.domain();
            std::array<double, 2> uv_st = ctx.corners[(k + 1) % kc];
            std::array<double, 2> uv_en = ctx.corners[k];
            if (sg.fwd) {
                uv_st = ctx.corners[k];
                uv_en = ctx.corners[(k + 1) % kc];
            }
            double dev = 0.0;
            const CrossedWarpPcurveGuess guess_fn{
                &wp,
                &sg,
                dom.first,
                dom.second,
                uv_st,
                uv_en,
            };
            custom_pcs[k] = true_pcurve(
                surf_w,
                world,
                guess_fn,
                dev
            );
            if (dev > 0.5 * tolerance)
                return false;
        }

        const int sid = b.add_surface(surf_w);
        std::vector<brep_make::Use> loop;
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            BRepOrientation ori = R;
            if (sg.fwd)
                ori = F;
            loop.push_back({
                sg.brep_edge,
                ori,
                corner_w[k],
                corner_w[(k + 1) % kc],
                false,
                &custom_pcs[k],
            });
        }
        all_faces.push_back(brep_make::face(
            b,
            sid,
            {loop},
            tolerance
        ));
        return true;
    }

    /// Try meridian-roll arc-length warp faces across preferred directions and extensions.
    bool try_emit_meridian_warp_face(
        BRep& b,
        const CrossedSideCycleCtx& ctx,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc,
        std::vector<BRepRef>& all_faces
    ) const {
        const double w_ulo = ctx.ulo - ctx.pad_u;
        const double w_uhi = ctx.uhi + ctx.pad_u;
        const double w_tlo = ctx.tlo - ctx.pad_t;
        const double w_thi = ctx.thi + ctx.pad_t;
        CrossedWarpParams probe;
        probe.c = &c;
        probe.z0 = z0;
        probe.major = major;
        probe.r = r;
        probe.side = ctx.side;
        const double dphi_t = std::abs(std::remainder(
            probe.raw_phi(ctx.u_mid_cell, w_thi) - probe.raw_phi(ctx.u_mid_cell, w_tlo),
            2.0 * PI
        ));
        const double t_mid = 0.5 * (w_tlo + w_thi);
        const double dphi_u = std::abs(std::remainder(
            probe.raw_phi(w_uhi, t_mid) - probe.raw_phi(w_ulo, t_mid),
            2.0 * PI
        ));
        int first_dir = 1;
        if (dphi_t >= dphi_u)
            first_dir = 0;
        for (int d_try : {first_dir, 1 - first_dir}) {
            for (double ext : {0.06, 0.14, 0.25}) {
                if (try_single_meridian_warp(
                        b,
                        ctx,
                        segs,
                        cyc,
                        d_try,
                        ext,
                        all_faces
                    ))
                    return true;
            }
        }
        return false;
    }

    /// Map side coordinates (u, t) into polar umbilic coordinates (phi, sv) unwrapped near p_mid.
    std::array<double, 2> side_ut_to_polar_ps(
        int side,
        double p_mid,
        const std::array<double, 2>& ut
    ) const {
        const std::pair<double, double> ab = eval_ab(ut[0], ut[1]);
        const double rho_ab = std::hypot(ab.first, ab.second);
        double raw_p = 0.0;
        double sv_val = -rho_ab;
        if (side == 0) {
            raw_p = std::atan2(-ab.first, ab.second);
            sv_val = rho_ab;
        } else {
            raw_p = std::atan2(ab.first, -ab.second);
        }
        return {p_mid + std::remainder(raw_p - p_mid, 2.0 * PI), sv_val};
    }

    /// Fit quintic Hermite 2D pcurve in polar umbilic coordinates (phi, sv) for side segment sg.
    Curve2d fit_polar_umbilic_pcurve(
        int side,
        double p_mid,
        const NurbsSurface& patch,
        const Curve& world,
        const CrossedSideSeg& sg,
        const std::array<double, 2>& uv_st,
        const std::array<double, 2>& uv_en,
        const Point& ps_st,
        const Point& ps_en
    ) const {
        const std::pair<double, double> dom = world.domain();
        const double dom0 = dom.first;
        const double dom1 = dom.second;
        NurbsCurve pc_nurbs;
        for (int n = 4; n <= 128; n *= 2) {
            const double hs = (dom1 - dom0) / n;
            std::vector<std::array<double, 2>> qps(static_cast<size_t>(n + 1));
            std::vector<std::array<double, 3>> d1_ps(static_cast<size_t>(n + 1));
            for (int i = 0; i <= n; ++i) {
                double xv = dom0 + hs * i;
                if (i == n)
                    xv = dom1;
                double u = 0.0;
                double t = 0.0;
                double u1 = 0.0;
                double t1 = 0.0;
                if (sg.has_pc) {
                    const std::vector<Vector> dv = sg.pc_shifted.evaluate(xv, 1);
                    u = dv[0][0];
                    t = dv[0][1];
                    u1 = dv[1][0];
                    t1 = dv[1][1];
                } else {
                    const double inv = 1.0 / (dom1 - dom0);
                    const double f = (xv - dom0) * inv;
                    u = uv_st[0] + (uv_en[0] - uv_st[0]) * f;
                    t = uv_st[1] + (uv_en[1] - uv_st[1]) * f;
                    u1 = (uv_en[0] - uv_st[0]) * inv;
                    t1 = (uv_en[1] - uv_st[1]) * inv;
                }
                double jab[2][2] = {};
                const std::pair<double, double> ab = eval_ab(u, t, jab);
                const double rho2 = ab.first * ab.first + ab.second * ab.second;
                const double rho_ab = std::sqrt(rho2);
                const double a1 = jab[0][0] * u1 + jab[0][1] * t1;
                const double b1 = jab[1][0] * u1 + jab[1][1] * t1;
                double raw_p = 0.0;
                double sv_val = -rho_ab;
                double drho = -(ab.first * a1 + ab.second * b1) / rho_ab;
                if (side == 0) {
                    raw_p = std::atan2(-ab.first, ab.second);
                    sv_val = rho_ab;
                    drho = -drho;
                } else {
                    raw_p = std::atan2(ab.first, -ab.second);
                }
                const size_t ui = static_cast<size_t>(i);
                qps[ui] = {p_mid + std::remainder(raw_p - p_mid, 2.0 * PI), sv_val};
                d1_ps[ui] = {(ab.first * b1 - ab.second * a1) / rho2, drho, 0.0};
            }
            const size_t un = static_cast<size_t>(n);
            qps[0] = {ps_st[0], ps_st[1]};
            qps[un] = {ps_en[0], ps_en[1]};
            const std::vector<std::array<double, 3>> d2_ps = second(d1_ps, hs);
            std::vector<nurbs_hermite::QuinticSpan> sp(un);
            for (int i = 0; i < n; ++i) {
                const size_t ui = static_cast<size_t>(i);
                sp[ui].first = dom0 + hs * i;
                if (i + 1 == n)
                    sp[ui].last = dom1;
                else
                    sp[ui].last = dom0 + hs * (i + 1);
                sp[ui].start = Point(qps[ui][0], qps[ui][1], 0.0);
                sp[ui].end = Point(qps[ui + 1][0], qps[ui + 1][1], 0.0);
                sp[ui].start_derivative = vec(d1_ps[ui]);
                sp[ui].end_derivative = vec(d1_ps[ui + 1]);
                sp[ui].start_second = vec(d2_ps[ui]);
                sp[ui].end_second = vec(d2_ps[ui + 1]);
            }
            pc_nurbs = nurbs_hermite::quintic(sp);
            double worst = 0.0;
            double worst_2d = 0.0;
            for (int i = 0; i < n; ++i) {
                const double xm = dom0 + hs * (i + 0.5);
                double um = 0.0;
                double tm = 0.0;
                if (sg.has_pc) {
                    const std::vector<Vector> dv = sg.pc_shifted.evaluate(xm, 1);
                    um = dv[0][0];
                    tm = dv[0][1];
                } else {
                    const double f = (xm - dom0) / (dom1 - dom0);
                    um = uv_st[0] + (uv_en[0] - uv_st[0]) * f;
                    tm = uv_st[1] + (uv_en[1] - uv_st[1]) * f;
                }
                const Point psm = pc_nurbs.point_at(xm);
                const std::array<double, 2> ps2 = side_ut_to_polar_ps(side, p_mid, {um, tm});
                const Point ps_ex(ps2[0], ps2[1], 0.0);
                worst = std::max(
                    worst,
                    patch.point_at(psm[0], psm[1]).distance(world.point_at(xm), 0.0)
                );
                worst_2d = std::max(worst_2d, psm.distance(ps_ex, 0.0));
            }
            if (worst <= 0.5 * tolerance && worst_2d <= 1e-6)
                break;
        }
        require(pc_nurbs.is_valid(), "polar pcurve invalid");
        return Curve2d(pc_nurbs);
    }

    /// Try emitting a polar-umbilic (phi, sv) chart face when the cell lies near an umbilic.
    bool try_emit_polar_umbilic_face(
        BRep& b,
        const CrossedSideCycleCtx& ctx,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc,
        std::vector<BRepRef>& all_faces
    ) const {
        for (const std::array<double, 2>& uz_raw : all_umbilics) {
            const double uz_c =
                ctx.u_mid_cell + std::remainder(uz_raw[0] - ctx.u_mid_cell, 2.0 * PI);
            const double tz_c = uz_raw[1];
            if (std::hypot(ctx.u_mid_cell - uz_c, 0.5 * (ctx.tlo + ctx.thi) - tz_c) > 0.38)
                continue;
            bool ok_u = !ctx.dense.empty();
            double p_min = 1e300;
            double p_max = -1e300;
            double sv_min = 1e300;
            double sv_max = -1e300;
            double phi_first = 0.0;
            double prev_phi = 0.0;
            for (size_t m = 0; m < ctx.dense.size() && ok_u; ++m) {
                if (std::hypot(ctx.dense[m][0] - uz_c, ctx.dense[m][1] - tz_c) > 0.45) {
                    ok_u = false;
                    break;
                }
                const std::pair<double, double> ab = eval_ab(ctx.dense[m][0], ctx.dense[m][1]);
                const double rho_ab = std::hypot(ab.first, ab.second);
                if (!(rho_ab >= 2e-4 && rho_ab <= 0.45)) {
                    ok_u = false;
                    break;
                }
                double raw_p = 0.0;
                double svm = -rho_ab;
                if (ctx.side == 0) {
                    raw_p = std::atan2(-ab.first, ab.second);
                    svm = rho_ab;
                } else {
                    raw_p = std::atan2(ab.first, -ab.second);
                }
                double pm = raw_p;
                if (m > 0)
                    pm = prev_phi + std::remainder(raw_p - prev_phi, 2.0 * PI);
                else
                    phi_first = pm;
                prev_phi = pm;
                p_min = std::min(p_min, pm);
                p_max = std::max(p_max, pm);
                sv_min = std::min(sv_min, svm);
                sv_max = std::max(sv_max, svm);
            }
            if (!ok_u || p_max - p_min > 3.6)
                continue;

            const std::pair<double, double> ab0 = eval_ab(ctx.dense[0][0], ctx.dense[0][1]);
            double raw0 = 0.0;
            if (ctx.side == 0)
                raw0 = std::atan2(-ab0.first, ab0.second);
            else
                raw0 = std::atan2(ab0.first, -ab0.second);
            if (std::abs((prev_phi + std::remainder(raw0 - prev_phi, 2.0 * PI)) - phi_first) > 1e-4)
                continue;

            const double p_lo = p_min - 0.015;
            const double p_hi = p_max + 0.015;
            const double p_mid = 0.5 * (p_lo + p_hi);
            const double sv_lo = sv_min - 8e-4;
            const double sv_hi = sv_max + 8e-4;
            for (int a = 0; a <= 8 && ok_u; ++a) {
                for (int bq = 0; bq <= 8 && ok_u; ++bq) {
                    const double pq = p_lo + (p_hi - p_lo) * a / 8.0;
                    const double sq = sv_lo + (sv_hi - sv_lo) * bq / 8.0;
                    std::array<double, 3> pp{};
                    std::array<double, 3> pu{};
                    std::array<double, 3> pv{};
                    double th_q = 0.0;
                    double t_q = 0.0;
                    if (!eval_umbilic_pt(
                            uz_c,
                            tz_c,
                            pq,
                            sq,
                            pp,
                            pu,
                            pv,
                            &th_q,
                            &t_q
                        )) {
                        ok_u = false;
                        break;
                    }
                    if (!(norm(cross(pu, pv)) > 2e-3)) {
                        ok_u = false;
                        break;
                    }
                    const bool same_half =
                        (ctx.side == 0 && sq > 0.0) || (ctx.side == 1 && sq < 0.0);
                    if (std::abs(sq) > 2e-3 && same_half) {
                        if (!(regular(c.frame(th_q, t_q, 0), ctx.sr) > 3e-3)) {
                            ok_u = false;
                            break;
                        }
                    }
                }
            }
            if (!ok_u)
                continue;

            for (const std::array<double, 2>& tp : ctx.twin_pts) {
                if (std::hypot(tp[0] - uz_c, tp[1] - tz_c) <= 0.55) {
                    const std::array<double, 2> ps = side_ut_to_polar_ps(ctx.side, p_mid, tp);
                    if (ps[0] >= p_lo - 1e-3 && ps[0] <= p_hi + 1e-3 &&
                        ps[1] >= sv_lo - 1e-4 && ps[1] <= sv_hi + 1e-4) {
                        ok_u = false;
                        break;
                    }
                }
            }
            for (const CrossedTwinPair& sp : ctx.self_pairs) {
                if (!ok_u)
                    break;
                if (std::hypot(sp.a[0] - uz_c, sp.a[1] - tz_c) <= 0.55 &&
                    std::hypot(sp.b[0] - uz_c, sp.b[1] - tz_c) <= 0.55) {
                    const std::array<double, 2> psa = side_ut_to_polar_ps(ctx.side, p_mid, sp.a);
                    const std::array<double, 2> psb = side_ut_to_polar_ps(ctx.side, p_mid, sp.b);
                    const bool a_in =
                        psa[0] >= p_lo - 1e-3 && psa[0] <= p_hi + 1e-3 &&
                        psa[1] >= sv_lo - 1e-4 && psa[1] <= sv_hi + 1e-4;
                    const bool b_in =
                        psb[0] >= p_lo - 1e-3 && psb[0] <= p_hi + 1e-3 &&
                        psb[1] >= sv_lo - 1e-4 && psb[1] <= sv_hi + 1e-4;
                    if (a_in && b_in)
                        ok_u = false;
                }
            }
            if (!ok_u)
                continue;

            const NurbsSurface patch =
                fit_polar_umbilic_patch(
                    uz_c,
                    tz_c,
                    p_lo,
                    p_hi,
                    sv_lo,
                    sv_hi
                );
            const size_t kc = cyc.size();
            std::vector<Point> corner_ps(kc);
            for (size_t k = 0; k < kc; ++k) {
                const std::array<double, 2> ps =
                    side_ut_to_polar_ps(ctx.side, p_mid, ctx.corners[k]);
                corner_ps[k] = Point(ps[0], ps[1], 0.0);
            }
            std::vector<Curve2d> custom_pcs(kc);
            for (size_t k = 0; k < kc; ++k) {
                const CrossedSideSeg& sg = segs[cyc[k]];
                const Curve world = b.edge_curve(sg.brep_edge);
                std::array<double, 2> uv_st = ctx.corners[(k + 1) % kc];
                std::array<double, 2> uv_en = ctx.corners[k];
                Point ps_st = corner_ps[(k + 1) % kc];
                Point ps_en = corner_ps[k];
                if (sg.fwd) {
                    uv_st = ctx.corners[k];
                    uv_en = ctx.corners[(k + 1) % kc];
                    ps_st = corner_ps[k];
                    ps_en = corner_ps[(k + 1) % kc];
                }
                custom_pcs[k] = fit_polar_umbilic_pcurve(
                    ctx.side,
                    p_mid,
                    patch,
                    world,
                    sg,
                    uv_st,
                    uv_en,
                    ps_st,
                    ps_en
                );
            }

            const int sid = b.add_surface(Surface(patch));
            std::vector<brep_make::Use> loop;
            for (size_t k = 0; k < kc; ++k) {
                const CrossedSideSeg& sg = segs[cyc[k]];
                BRepOrientation ori = R;
                if (sg.fwd)
                    ori = F;
                loop.push_back({
                    sg.brep_edge,
                    ori,
                    corner_ps[k],
                    corner_ps[(k + 1) % kc],
                    false,
                    &custom_pcs[k],
                });
            }
            all_faces.push_back(brep_make::face(
                b,
                sid,
                {loop},
                tolerance
            ));
            return true;
        }
        return false;
    }

    /// Compute raw cross-section bounds [y_min, y_max] of ctx.dense at sweep coordinate xi.
    static std::pair<double, double> raw_dense_section_at(
        const CrossedSideCycleCtx& ctx,
        int ax,
        int ay,
        double d0,
        double span_x,
        double raw_lo,
        double raw_hi,
        double xi
    ) {
        const size_t uax = static_cast<size_t>(ax);
        const size_t uay = static_cast<size_t>(ay);
        const double xq = std::clamp(d0 + xi * span_x, raw_lo, raw_hi);
        double y_min = 1e300;
        double y_max = -1e300;
        for (size_t p = 0; p < ctx.dense.size(); ++p) {
            const std::array<double, 2>& p0 = ctx.dense[p];
            const std::array<double, 2>& p1 = ctx.dense[(p + 1) % ctx.dense.size()];
            if (std::abs(p0[uax] - xq) <= 0.01 * span_x) {
                y_min = std::min(y_min, p0[uay]);
                y_max = std::max(y_max, p0[uay]);
            }
            if ((p0[uax] <= xq && xq <= p1[uax]) || (p1[uax] <= xq && xq <= p0[uax])) {
                const double dx = p1[uax] - p0[uax];
                double yhit = 0.5 * (p0[uay] + p1[uay]);
                if (std::abs(dx) >= 1e-14)
                    yhit = p0[uay] + (p1[uay] - p0[uay]) * (xq - p0[uax]) / dx;
                y_min = std::min(y_min, yhit);
                y_max = std::max(y_max, yhit);
            }
        }
        return {y_min, y_max};
    }

    /// Build and score one polynomial sheared-envelope candidate (mode, deg, one_const, expand_lo).
    CrossedEnvPair build_sheared_env_candidate(
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs,
        int mode,
        int deg,
        bool one_const,
        bool expand_lo
    ) const {
        CrossedEnvPair res;
        res.mode = mode;
        int ax = 0;
        double raw_lo = ctx.ulo;
        double raw_hi = ctx.uhi;
        double pad0 = ctx.pad_u;
        double raw_lo_y = ctx.tlo;
        double raw_hi_y = ctx.thi;
        if (mode == 0) {
            ax = 1;
            raw_lo = ctx.tlo;
            raw_hi = ctx.thi;
            pad0 = ctx.pad_t;
            raw_lo_y = ctx.ulo;
            raw_hi_y = ctx.uhi;
        }
        const int ay = 1 - ax;
        const size_t uax = static_cast<size_t>(ax);
        const size_t uay = static_cast<size_t>(ay);
        double pad1 = pad0;
        if (ctx.has_sw) {
            for (const std::array<double, 2>& sp : ctx.sw_pts) {
                if (std::abs(sp[uax] - raw_lo) < 1e-4)
                    pad0 = std::min(pad0, 3e-6);
                if (std::abs(sp[uax] - raw_hi) < 1e-4)
                    pad1 = std::min(pad1, 3e-6);
            }
        }
        if (mode == 0) {
            res.d0 = std::max(ctx.t_clamp_lo, raw_lo - pad0);
            res.d1 = std::min(ctx.t_clamp_hi, raw_hi + pad1);
        } else {
            res.d0 = raw_lo - pad0;
            res.d1 = raw_hi + pad1;
        }
        const double span_x = std::max(1e-6, res.d1 - res.d0);
        const double inv_d = 1.0 / span_x;
        res.lo.d0 = res.d0;
        res.hi.d0 = res.d0;
        res.lo.inv_d = inv_d;
        res.hi.inv_d = inv_d;

        constexpr double w_min = 0.04;
        double min_hi_raw = 1e300;
        double max_lo_raw = -1e300;
        for (int q = 0; q <= 16; ++q) {
            const std::pair<double, double> sec = raw_dense_section_at(
                ctx,
                ax,
                ay,
                res.d0,
                span_x,
                raw_lo,
                raw_hi,
                q / 16.0
            );
            if (sec.first > 1e200)
                return res;
            min_hi_raw = std::min(min_hi_raw, sec.second);
            max_lo_raw = std::max(max_lo_raw, sec.first);
        }
        double const_lo = std::min(raw_lo_y - 4e-4, min_hi_raw - w_min);
        double const_hi = std::max(raw_hi_y + 4e-4, max_lo_raw + w_min);
        if (mode == 1) {
            const_lo = std::max(ctx.t_clamp_lo, const_lo);
            const_hi = std::min(ctx.t_clamp_hi, const_hi);
        }

        int sample_count = 5;
        if (deg == 1)
            sample_count = 2;
        else if (deg == 2)
            sample_count = 3;
        double xis[5] = {};
        double ls[5] = {};
        double hs[5] = {};
        for (int q = 0; q < sample_count; ++q) {
            if (deg == 1)
                xis[q] = static_cast<double>(q);
            else if (deg == 2)
                xis[q] = 0.5 * q;
            else
                xis[q] = 0.5 * (1.0 - std::cos(PI * q / 4.0));

            const double xq = std::clamp(res.d0 + xis[q] * span_x, raw_lo, raw_hi);
            const std::pair<double, double> sec = raw_dense_section_at(
                ctx,
                ax,
                ay,
                res.d0,
                span_x,
                raw_lo,
                raw_hi,
                xis[q]
            );
            if (sec.first > 1e200)
                return res;
            double u_lo_q = xq;
            double t_lo_q = sec.first;
            double u_hi_q = xq;
            double t_hi_q = sec.second;
            if (mode == 0) {
                u_lo_q = sec.first;
                t_lo_q = xq;
                u_hi_q = sec.second;
                t_hi_q = xq;
            }
            double lo_v = sec.first - ctx.margin_at(u_lo_q, t_lo_q, 2.0e-4);
            if (one_const && expand_lo)
                lo_v = const_lo;
            double hi_v = sec.second + ctx.margin_at(u_hi_q, t_hi_q, 2.0e-4);
            if (one_const && !expand_lo)
                hi_v = const_hi;
            if (!one_const && hi_v - lo_v < w_min) {
                if (expand_lo)
                    lo_v = hi_v - w_min;
                else
                    hi_v = lo_v + w_min;
            }
            if (mode == 1) {
                if (lo_v < ctx.t_clamp_lo) {
                    lo_v = ctx.t_clamp_lo;
                    hi_v = std::max(hi_v, lo_v + w_min);
                }
                if (hi_v > ctx.t_clamp_hi) {
                    hi_v = ctx.t_clamp_hi;
                    lo_v = std::min(lo_v, hi_v - w_min);
                }
            }
            ls[q] = lo_v;
            hs[q] = hi_v;
        }

        if (deg == 1) {
            res.lo.c[0] = ls[0];
            res.lo.c[1] = ls[1] - ls[0];
            res.hi.c[0] = hs[0];
            res.hi.c[1] = hs[1] - hs[0];
        } else if (deg == 2) {
            res.lo.c[0] = ls[0];
            res.lo.c[1] = -3.0 * ls[0] + 4.0 * ls[1] - ls[2];
            res.lo.c[2] = 2.0 * ls[0] - 4.0 * ls[1] + 2.0 * ls[2];
            res.hi.c[0] = hs[0];
            res.hi.c[1] = -3.0 * hs[0] + 4.0 * hs[1] - hs[2];
            res.hi.c[2] = 2.0 * hs[0] - 4.0 * hs[1] + 2.0 * hs[2];
        } else {
            double ml[5][6] = {};
            double mh[5][6] = {};
            for (int r_i = 0; r_i < 5; ++r_i) {
                double pw = 1.0;
                for (int col = 0; col < 5; ++col) {
                    ml[r_i][col] = pw;
                    mh[r_i][col] = pw;
                    pw *= xis[r_i];
                }
                ml[r_i][5] = ls[r_i];
                mh[r_i][5] = hs[r_i];
            }
            if (!solve_n<5>(ml, res.lo.c) || !solve_n<5>(mh, res.hi.c))
                return res;
        }

        if (one_const && expand_lo) {
            res.lo.c[0] = const_lo;
            for (int k = 1; k < 7; ++k)
                res.lo.c[k] = 0.0;
        }
        if (one_const && !expand_lo) {
            res.hi.c[0] = const_hi;
            for (int k = 1; k < 7; ++k)
                res.hi.c[k] = 0.0;
        }

        double shift_lo = 0.0;
        double shift_hi = 0.0;
        for (const std::array<double, 2>& p : ctx.dense) {
            const double req = ctx.margin_at(p[0], p[1], 1.2e-4);
            if (!(mode == 1 && std::abs(p[uay] - ctx.t_clamp_lo) < 1e-7))
                shift_lo = std::max(shift_lo, (res.lo.at(p[uax]) + req) - p[uay]);
            if (!(mode == 1 && std::abs(p[uay] - ctx.t_clamp_hi) < 1e-7))
                shift_hi = std::max(shift_hi, p[uay] - (res.hi.at(p[uax]) - req));
        }
        res.lo.c[0] -= shift_lo;
        res.hi.c[0] += shift_hi;

        double min_reg = 1e300;
        double min_area = 1e300;
        int out_fold = 0;
        for (int pass = 0; pass < 2; ++pass) {
            int start_a = 1;
            int lim_a = 15;
            if (pass == 0) {
                start_a = 0;
                lim_a = 16;
            }
            for (int a = start_a; a <= lim_a; ++a) {
                if (pass == 0) {
                    for (int bq = 0; bq <= 16; ++bq) {
                        const double x = res.d0 + span_x * (a / 16.0);
                        const double lv = res.lo.at(x);
                        const double hv = res.hi.at(x);
                        if (!(hv - lv > 0.015))
                            return res;
                        const double y = lv + (bq / 16.0) * (hv - lv);
                        double uq = x;
                        double tq = y;
                        if (mode == 0) {
                            uq = y;
                            tq = x;
                        }
                        const Carried::Frame f = c.frame(uq, tq, 0);
                        if (!(f.area > 8e-5))
                            return res;
                        min_area = std::min(min_area, f.area);
                        const double rg = regular(f, ctx.sr);
                        min_reg = std::min(min_reg, rg);
                        if (rg < 5e-3 &&
                            !side_point_inside_2d(
                                ctx.side,
                                ug,
                                boundary_segs,
                                wrap_to(uq, ctx.u_base),
                                std::clamp(tq, from + 1e-6, to - 1e-6)
                            ))
                            ++out_fold;
                    }
                } else {
                    const double dxi = (a / 16.0) * (a / 16.0) * 0.25;
                    for (double xi : {dxi, 1.0 - dxi}) {
                        for (double s : {0.0, 0.02, 0.98, 1.0}) {
                            const double x = res.d0 + span_x * xi;
                            const double lv = res.lo.at(x);
                            const double hv = res.hi.at(x);
                            if (!(hv - lv > 0.015))
                                return res;
                            const double y = lv + s * (hv - lv);
                            double uq = x;
                            double tq = y;
                            if (mode == 0) {
                                uq = y;
                                tq = x;
                            }
                            const Carried::Frame f = c.frame(uq, tq, 0);
                            if (!(f.area > 8e-5))
                                return res;
                            min_area = std::min(min_area, f.area);
                            const double rg = regular(f, ctx.sr);
                            min_reg = std::min(min_reg, rg);
                            if (rg < 5e-3 &&
                                !side_point_inside_2d(
                                    ctx.side,
                                    ug,
                                    boundary_segs,
                                    wrap_to(uq, ctx.u_base),
                                    std::clamp(tq, from + 1e-6, to - 1e-6)
                                ))
                                ++out_fold;
                        }
                    }
                }
            }
        }

        int hits = 0;
        for (const std::array<double, 2>& tp : ctx.twin_pts) {
            if (tp[uax] >= res.d0 - 5e-5 && tp[uax] <= res.d1 + 5e-5) {
                const double xc = std::clamp(tp[uax], res.d0, res.d1);
                if (tp[uay] >= res.lo.at(xc) - 5e-5 && tp[uay] <= res.hi.at(xc) + 5e-5)
                    ++hits;
            }
        }
        for (const CrossedTwinPair& sp : ctx.self_pairs) {
            bool a_in = false;
            bool b_in = false;
            if (sp.a[uax] >= res.d0 - 5e-5 && sp.a[uax] <= res.d1 + 5e-5) {
                const double xca = std::clamp(sp.a[uax], res.d0, res.d1);
                a_in = sp.a[uay] >= res.lo.at(xca) - 5e-5 && sp.a[uay] <= res.hi.at(xca) + 5e-5;
            }
            if (sp.b[uax] >= res.d0 - 5e-5 && sp.b[uax] <= res.d1 + 5e-5) {
                const double xcb = std::clamp(sp.b[uax], res.d0, res.d1);
                b_in = sp.b[uay] >= res.lo.at(xcb) - 5e-5 && sp.b[uay] <= res.hi.at(xcb) + 5e-5;
            }
            if (a_in && b_in)
                ++hits;
        }
        res.valid = true;
        res.twin_hits = hits + 10 * out_fold;
        double const_bonus = 0.0;
        if (one_const)
            const_bonus = 0.01;
        res.score =
            min_reg + 25.0 * std::min(5e-3, min_area) -
            0.2 * (shift_lo + shift_hi) - 0.008 * deg + const_bonus;
        return res;
    }

    /// Select highest-scoring twin-free polynomial sheared envelope across degrees {1, 2, 4}.
    CrossedEnvPair select_best_sheared_env(
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs
    ) const {
        CrossedEnvPair env;
        for (int dg : {1, 2, 4}) {
            for (int m : {0, 1}) {
                double mode_span = ctx.uhi - ctx.ulo;
                if (m == 0)
                    mode_span = ctx.thi - ctx.tlo;
                if (dg == 4 && mode_span < 0.14)
                    continue;
                CrossedEnvPair best_ep;
                for (bool oc : {true, false}) {
                    for (bool ex_lo : {true, false}) {
                        const CrossedEnvPair cand = build_sheared_env_candidate(
                            ctx,
                            ug,
                            boundary_segs,
                            m,
                            dg,
                            oc,
                            ex_lo
                        );
                        if (!cand.valid)
                            continue;
                        const bool better =
                            !best_ep.valid ||
                            cand.twin_hits < best_ep.twin_hits ||
                            (cand.twin_hits == best_ep.twin_hits &&
                             cand.score > best_ep.score + 1e-5);
                        if (better)
                            best_ep = cand;
                    }
                }
                if (!best_ep.valid)
                    continue;
                const bool better_env =
                    !env.valid ||
                    best_ep.twin_hits < env.twin_hits ||
                    (best_ep.twin_hits == env.twin_hits && best_ep.score > env.score + 1e-5);
                if (better_env)
                    env = best_ep;
            }
            if (env.valid && env.twin_hits == 0)
                break;
        }
        require(env.valid, "sheared side envelope invalid");
        return env;
    }

    /// Evaluate value and up-to-second partials of sheared side map (al, be) -> S(u, t) + sr * n.
    static void eval_sheared_jet2(
        const Fold& fold,
        const CrossedEnvPair& env,
        double al,
        double be,
        std::array<double, 3>& p,
        std::array<double, 3>& pa,
        std::array<double, 3>& pb,
        std::array<double, 3>& paa,
        std::array<double, 3>& pab,
        std::array<double, 3>& pbb
    ) {
        if (env.mode == 0) {
            double l = 0.0;
            double l1 = 0.0;
            double l2 = 0.0;
            double h = 0.0;
            double h1 = 0.0;
            double h2 = 0.0;
            env.lo.jet(
                be,
                l,
                l1,
                l2
            );
            env.hi.jet(
                be,
                h,
                h1,
                h2
            );
            const double w = h - l;
            const double w1 = h1 - l1;
            const double w2 = h2 - l2;
            const double u = l + al * w;
            const double ut = l1 + al * w1;
            const double utt = l2 + al * w2;
            std::array<std::array<double, 3>, 5> dd{};
            p = fold.offset(u, be, &dd);
            pa = dd[0] * w;
            pb = dd[0] * ut + dd[1];
            paa = dd[2] * (w * w);
            pab = dd[2] * (w * ut) + dd[3] * w + dd[0] * w1;
            pbb = dd[2] * (ut * ut) + dd[3] * (2.0 * ut) + dd[4] + dd[0] * utt;
        } else {
            double l = 0.0;
            double l1 = 0.0;
            double l2 = 0.0;
            double h = 0.0;
            double h1 = 0.0;
            double h2 = 0.0;
            env.lo.jet(
                al,
                l,
                l1,
                l2
            );
            env.hi.jet(
                al,
                h,
                h1,
                h2
            );
            const double w = h - l;
            const double w1 = h1 - l1;
            const double w2 = h2 - l2;
            const double t = l + be * w;
            const double tu = l1 + be * w1;
            const double tuu = l2 + be * w2;
            std::array<std::array<double, 3>, 5> dd{};
            p = fold.offset(al, t, &dd);
            pa = dd[0] + dd[1] * tu;
            pb = dd[1] * w;
            paa = dd[2] + dd[3] * (2.0 * tu) + dd[4] * (tu * tu) + dd[1] * tuu;
            pab = dd[3] * w + dd[4] * (tu * w) + dd[1] * w1;
            pbb = dd[4] * (w * w);
        }
    }

    /// Fill higher mixed partials ([2][1], [1][2], [2][2]) of sheared 3x3 Hermite jet tensor out.
    static void eval_sheared_jet9(
        const Fold& fold,
        const CrossedEnvPair& env,
        double a0,
        double a1,
        double b0,
        double b1,
        double al,
        double be,
        std::array<std::array<std::array<double, 3>, 3>, 3>& out,
        bool base_ready = false
    ) {
        if (!base_ready) {
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                out[0][0],
                out[1][0],
                out[0][1],
                out[2][0],
                out[1][1],
                out[0][2]
            );
        }
        const double ea = std::min(1e-5, 0.1 * (a1 - a0));
        const double eb = std::min(1e-5, 0.1 * (b1 - b0));
        const double eb2 = std::min(2e-4, 0.1 * (b1 - b0));

        std::array<double, 3> p{};
        std::array<double, 3> pa{};
        std::array<double, 3> pb{};
        std::array<double, 3> pab{};
        std::array<double, 3> pbb{};
        if (be - eb >= b0 && be + eb <= b1) {
            std::array<double, 3> paa_p{};
            std::array<double, 3> paa_m{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + eb,
                p,
                pa,
                pb,
                paa_p,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - eb,
                p,
                pa,
                pb,
                paa_m,
                pab,
                pbb
            );
            out[2][1] = (paa_p - paa_m) * (0.5 / eb);
        } else if (be - eb < b0) {
            std::array<double, 3> paa_0{};
            std::array<double, 3> paa_1{};
            std::array<double, 3> paa_2{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                p,
                pa,
                pb,
                paa_0,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + eb,
                p,
                pa,
                pb,
                paa_1,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + 2.0 * eb,
                p,
                pa,
                pb,
                paa_2,
                pab,
                pbb
            );
            out[2][1] = (paa_0 * -3.0 + paa_1 * 4.0 - paa_2) * (0.5 / eb);
        } else {
            std::array<double, 3> paa_0{};
            std::array<double, 3> paa_1{};
            std::array<double, 3> paa_2{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                p,
                pa,
                pb,
                paa_0,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - eb,
                p,
                pa,
                pb,
                paa_1,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - 2.0 * eb,
                p,
                pa,
                pb,
                paa_2,
                pab,
                pbb
            );
            out[2][1] = (paa_0 * 3.0 - paa_1 * 4.0 + paa_2) * (0.5 / eb);
        }

        std::array<double, 3> paa{};
        if (al - ea >= a0 && al + ea <= a1) {
            std::array<double, 3> pbb_p{};
            std::array<double, 3> pbb_m{};
            eval_sheared_jet2(
                fold,
                env,
                al + ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_p
            );
            eval_sheared_jet2(
                fold,
                env,
                al - ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_m
            );
            out[1][2] = (pbb_p - pbb_m) * (0.5 / ea);
        } else if (al - ea < a0) {
            std::array<double, 3> pbb_0{};
            std::array<double, 3> pbb_1{};
            std::array<double, 3> pbb_2{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_0
            );
            eval_sheared_jet2(
                fold,
                env,
                al + ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_1
            );
            eval_sheared_jet2(
                fold,
                env,
                al + 2.0 * ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_2
            );
            out[1][2] = (pbb_0 * -3.0 + pbb_1 * 4.0 - pbb_2) * (0.5 / ea);
        } else {
            std::array<double, 3> pbb_0{};
            std::array<double, 3> pbb_1{};
            std::array<double, 3> pbb_2{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_0
            );
            eval_sheared_jet2(
                fold,
                env,
                al - ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_1
            );
            eval_sheared_jet2(
                fold,
                env,
                al - 2.0 * ea,
                be,
                p,
                pa,
                pb,
                paa,
                pab,
                pbb_2
            );
            out[1][2] = (pbb_0 * 3.0 - pbb_1 * 4.0 + pbb_2) * (0.5 / ea);
        }

        if (be - eb2 >= b0 && be + eb2 <= b1) {
            std::array<double, 3> paa_p{};
            std::array<double, 3> paa_m{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + eb2,
                p,
                pa,
                pb,
                paa_p,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - eb2,
                p,
                pa,
                pb,
                paa_m,
                pab,
                pbb
            );
            out[2][2] = (paa_p + paa_m - out[2][0] * 2.0) * (1.0 / (eb2 * eb2));
        } else if (be - eb2 < b0) {
            std::array<double, 3> paa_1{};
            std::array<double, 3> paa_2{};
            std::array<double, 3> paa_3{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + eb2,
                p,
                pa,
                pb,
                paa_1,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + 2.0 * eb2,
                p,
                pa,
                pb,
                paa_2,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be + 3.0 * eb2,
                p,
                pa,
                pb,
                paa_3,
                pab,
                pbb
            );
            out[2][2] =
                (out[2][0] * 2.0 - paa_1 * 5.0 + paa_2 * 4.0 - paa_3) * (1.0 / (eb2 * eb2));
        } else {
            std::array<double, 3> paa_1{};
            std::array<double, 3> paa_2{};
            std::array<double, 3> paa_3{};
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - eb2,
                p,
                pa,
                pb,
                paa_1,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - 2.0 * eb2,
                p,
                pa,
                pb,
                paa_2,
                pab,
                pbb
            );
            eval_sheared_jet2(
                fold,
                env,
                al,
                be - 3.0 * eb2,
                p,
                pa,
                pb,
                paa_3,
                pab,
                pbb
            );
            out[2][2] =
                (out[2][0] * 2.0 - paa_1 * 5.0 + paa_2 * 4.0 - paa_3) * (1.0 / (eb2 * eb2));
        }
    }

    /// Map side coordinates (u, t) to sheared parameter coordinates (alpha, beta) on env.
    static Point sheared_psi_inv(const CrossedEnvPair& env, double u, double t) {
        if (env.mode == 0) {
            const double l = env.lo.at(t);
            const double h = env.hi.at(t);
            return Point((u - l) / (h - l), t, 0.0);
        }
        const double l = env.lo.at(u);
        const double h = env.hi.at(u);
        return Point(u, (t - l) / (h - l), 0.0);
    }

    /// Evaluate exact second-order quotient-rule jet of sheared_psi_inv along a 2D curve (u, t).
    static void sheared_psi_inv_jet(
        const CrossedEnvPair& env,
        double u,
        double t,
        double u1,
        double t1,
        double u2,
        double t2,
        Point& p_out,
        Vector& p1_out,
        Vector& p2_out
    ) {
        double x = u;
        double y = t;
        double x1 = u1;
        double y1 = t1;
        double x2 = u2;
        double y2 = t2;
        if (env.mode == 0) {
            x = t;
            y = u;
            x1 = t1;
            y1 = u1;
            x2 = t2;
            y2 = u2;
        }
        double l = 0.0;
        double l1 = 0.0;
        double l2 = 0.0;
        double h = 0.0;
        double h1 = 0.0;
        double h2 = 0.0;
        env.lo.jet(
            x,
            l,
            l1,
            l2
        );
        env.hi.jet(
            x,
            h,
            h1,
            h2
        );
        const double w = h - l;
        const double w1 = h1 - l1;
        const double w2 = h2 - l2;
        const double d_val = y - l;
        const double d1_val = y1 - l1 * x1;
        const double d2_val = y2 - l2 * (x1 * x1) - l1 * x2;
        const double w1_val = w1 * x1;
        const double w2_val = w2 * (x1 * x1) + w1 * x2;
        const double s = d_val / w;
        const double s1 = (d1_val - s * w1_val) / w;
        const double s2 = (d2_val - 2.0 * s1 * w1_val - s * w2_val) / w;
        if (env.mode == 0) {
            p_out = Point(s, x, 0.0);
            p1_out = Vector(s1, x1, 0.0);
            p2_out = Vector(s2, x2, 0.0);
        } else {
            p_out = Point(x, s, 0.0);
            p1_out = Vector(x1, s1, 0.0);
            p2_out = Vector(x2, s2, 0.0);
        }
    }

    /// Return true when sheared point (al, be) lies outside the active cell near an umbilic.
    bool skip_sheared_refine_pt(
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const CrossedEnvPair& env,
        double al,
        double be
    ) const {
        double uq = al;
        double tq = env.lo.at(al) + be * (env.hi.at(al) - env.lo.at(al));
        if (env.mode == 0) {
            uq = env.lo.at(be) + al * (env.hi.at(be) - env.lo.at(be));
            tq = be;
        }
        if (c.frame(uq, tq, 0).area >= 4e-2)
            return false;
        if (side_point_inside_2d(
                ctx.side,
                ug,
                boundary_segs,
                wrap_to(uq, ctx.u_base),
                std::clamp(tq, from + 1e-6, to - 1e-6)
            ))
            return false;
        for (const std::array<double, 2>& dp : ctx.dense) {
            const double du = dp[0] - uq;
            const double dt = dp[1] - tq;
            if (du * du + dt * dt < 8e-3 * 8e-3)
                return false;
        }
        return true;
    }

    /// Return the sheared chart's jet at (al, be), evaluated on the first call for that pair.
    static const std::array<std::array<std::array<double, 3>, 3>, 3>& sheared_node_jet(
        const Fold& fold,
        const CrossedEnvPair& env,
        double al,
        double be,
        std::map<std::array<double, 2>, CrossedShearedNode>& nodes
    ) {
        CrossedShearedNode& node = nodes[{al, be}];
        if (!node.evaluated) {
            eval_sheared_jet2(
                fold,
                env,
                al,
                be,
                node.jet[0][0],
                node.jet[1][0],
                node.jet[0][1],
                node.jet[2][0],
                node.jet[1][1],
                node.jet[0][2]
            );
            node.evaluated = true;
        }
        return node.jet;
    }

    /// Return skip_sheared_refine_pt at (al, be), decided on the first call for that pair.
    bool sheared_node_skip(
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const CrossedEnvPair& env,
        double al,
        double be,
        std::map<std::array<double, 2>, CrossedShearedNode>& nodes
    ) const {
        CrossedShearedNode& node = nodes[{al, be}];
        if (!node.decided) {
            node.skip = skip_sheared_refine_pt(
                ctx,
                ug,
                boundary_segs,
                env,
                al,
                be
            );
            node.decided = true;
        }
        return node.skip;
    }

    /// Fit adaptive bi-quintic Hermite NurbsSurface over a polynomial sheared side envelope.
    NurbsSurface fit_sheared_side_patch(
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const CrossedEnvPair& env
    ) const {
        const Fold fold{c, ctx.sr, to, -1.0};
        double a0 = env.d0;
        double a1 = env.d1;
        double b0 = 0.0;
        double b1 = 1.0;
        double span_a = a1 - a0;
        double span_b = ctx.thi - ctx.tlo;
        if (env.mode == 0) {
            a0 = 0.0;
            a1 = 1.0;
            b0 = env.d0;
            b1 = env.d1;
            span_a = ctx.uhi - ctx.ulo;
            span_b = b1 - b0;
        }

        std::vector<double> an;
        std::vector<double> bn;
        const int na0 = std::max(2, static_cast<int>(std::ceil(span_a / 0.45)));
        const int nb0 = std::max(2, static_cast<int>(std::ceil(span_b / 0.45)));
        for (int i = 0; i <= na0; ++i) {
            if (i == na0)
                an.push_back(a1);
            else
                an.push_back(a0 + (a1 - a0) * i / na0);
        }
        for (int j = 0; j <= nb0; ++j) {
            if (j == nb0)
                bn.push_back(b1);
            else
                bn.push_back(b0 + (b1 - b0) * j / nb0);
        }

        std::vector<std::array<std::array<std::array<double, 3>, 3>, 3>> grid;
        const double s_tol = 0.2 * tolerance;
        std::map<std::array<double, 2>, CrossedShearedNode> nodes;
        for (int round = 0;; ++round) {
            require(
                round < 18 && an.size() <= 512 && bn.size() <= 512,
                "sheared patch refine overflow"
            );
            const int na = static_cast<int>(an.size()) - 1;
            const int nb = static_cast<int>(bn.size()) - 1;
            grid.assign(static_cast<size_t>(na + 1) * static_cast<size_t>(nb + 1), {});
            for (int a = 0; a <= na; ++a) {
                for (int bq = 0; bq <= nb; ++bq) {
                    const size_t idx =
                        static_cast<size_t>(a) * static_cast<size_t>(nb + 1) +
                        static_cast<size_t>(bq);
                    grid[idx] = sheared_node_jet(
                        fold,
                        env,
                        an[static_cast<size_t>(a)],
                        bn[static_cast<size_t>(bq)],
                        nodes
                    );
                }
            }

            std::vector<char> sa(static_cast<size_t>(na), 0);
            std::vector<char> sb_sp(static_cast<size_t>(nb), 0);
            for (int a = 0; a < na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                for (int bq = 0; bq <= nb && !sa[ua]; ++bq) {
                    const size_t ub = static_cast<size_t>(bq);
                    const double h = an[ua + 1] - an[ua];
                    const double am = 0.5 * (an[ua] + an[ua + 1]);
                    if (sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            an[ua],
                            bn[ub],
                            nodes
                        ) &&
                        sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            am,
                            bn[ub],
                            nodes
                        ) &&
                        sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            an[ua + 1],
                            bn[ub],
                            nodes
                        ))
                        continue;
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nb + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[(ua + 1) * static_cast<size_t>(nb + 1) + ub];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[1][0] - g1[1][0]) * (5.0 * h / 32.0) +
                        (g0[2][0] + g1[2][0]) * (h * h / 64.0);
                    const std::array<double, 3> pe = sheared_node_jet(
                        fold,
                        env,
                        am,
                        bn[ub],
                        nodes
                    )[0][0];
                    sa[ua] = norm(mid - pe) > s_tol;
                }
            }
            for (int bq = 0; bq < nb; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                for (int a = 0; a <= na && !sb_sp[ub]; ++a) {
                    const size_t ua = static_cast<size_t>(a);
                    const double h = bn[ub + 1] - bn[ub];
                    const double bm = 0.5 * (bn[ub] + bn[ub + 1]);
                    if (sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            an[ua],
                            bn[ub],
                            nodes
                        ) &&
                        sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            an[ua],
                            bm,
                            nodes
                        ) &&
                        sheared_node_skip(
                            ctx,
                            ug,
                            boundary_segs,
                            env,
                            an[ua],
                            bn[ub + 1],
                            nodes
                        ))
                        continue;
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g0 =
                        grid[ua * static_cast<size_t>(nb + 1) + ub];
                    const std::array<std::array<std::array<double, 3>, 3>, 3>& g1 =
                        grid[ua * static_cast<size_t>(nb + 1) + ub + 1];
                    const std::array<double, 3> mid =
                        (g0[0][0] + g1[0][0]) * 0.5 +
                        (g0[0][1] - g1[0][1]) * (5.0 * h / 32.0) +
                        (g0[0][2] + g1[0][2]) * (h * h / 64.0);
                    const std::array<double, 3> pe = sheared_node_jet(
                        fold,
                        env,
                        an[ua],
                        bm,
                        nodes
                    )[0][0];
                    sb_sp[ub] = norm(mid - pe) > s_tol;
                }
            }
            if (std::find(sa.begin(), sa.end(), 1) == sa.end() &&
                std::find(sb_sp.begin(), sb_sp.end(), 1) == sb_sp.end())
                break;

            std::vector<double> na_v;
            std::vector<double> nb_v;
            for (int a = 0; a <= na; ++a) {
                const size_t ua = static_cast<size_t>(a);
                na_v.push_back(an[ua]);
                if (a < na && sa[ua])
                    na_v.push_back(0.5 * (an[ua] + an[ua + 1]));
            }
            for (int bq = 0; bq <= nb; ++bq) {
                const size_t ub = static_cast<size_t>(bq);
                nb_v.push_back(bn[ub]);
                if (bq < nb && sb_sp[ub])
                    nb_v.push_back(0.5 * (bn[ub] + bn[ub + 1]));
            }
            an = std::move(na_v);
            bn = std::move(nb_v);
        }

        const int na = static_cast<int>(an.size()) - 1;
        const int nb = static_cast<int>(bn.size()) - 1;
        for (int a = 0; a <= na; ++a) {
            for (int bq = 0; bq <= nb; ++bq) {
                const size_t idx =
                    static_cast<size_t>(a) * static_cast<size_t>(nb + 1) +
                    static_cast<size_t>(bq);
                eval_sheared_jet9(
                    fold,
                    env,
                    a0,
                    a1,
                    b0,
                    b1,
                    an[static_cast<size_t>(a)],
                    bn[static_cast<size_t>(bq)],
                    grid[idx],
                    true
                );
            }
        }

        NurbsSurface patch;
        require(
            try_build_jet9_quintic_surface(
                an,
                bn,
                grid,
                patch
            ),
            "sheared patch spline invalid"
        );
        return patch;
    }

    /// Evaluate (u, t) and up-to-second derivatives along side segment sg at curve parameter x.
    static void eval_side_seg_ut2(
        const CrossedSideSeg& sg,
        double dom0,
        double dom1,
        const std::array<double, 2>& uv_st,
        const std::array<double, 2>& uv_en,
        double x,
        double& u,
        double& t,
        double& u1,
        double& t1,
        double& u2,
        double& t2
    ) {
        if (sg.has_pc) {
            const std::vector<Vector> dv = sg.pc_shifted.evaluate(x, 2);
            u = dv[0][0];
            t = dv[0][1];
            u1 = dv[1][0];
            t1 = dv[1][1];
            u2 = dv[2][0];
            t2 = dv[2][1];
        } else {
            const double inv = 1.0 / (dom1 - dom0);
            const double f = (x - dom0) * inv;
            u = uv_st[0] + (uv_en[0] - uv_st[0]) * f;
            t = uv_st[1] + (uv_en[1] - uv_st[1]) * f;
            u1 = (uv_en[0] - uv_st[0]) * inv;
            t1 = (uv_en[1] - uv_st[1]) * inv;
            u2 = 0.0;
            t2 = 0.0;
        }
    }

    /// Fit polynomial-sheared side face and exact quotient-rule 2D pcurves for cell cycle cyc.
    void emit_sheared_side_face(
        BRep& b,
        const CrossedSideCycleCtx& ctx,
        const std::vector<double>& ug,
        const std::vector<CrossedSideSeg>& boundary_segs,
        const std::vector<CrossedSideSeg>& segs,
        const std::vector<size_t>& cyc,
        std::vector<BRepRef>& all_faces
    ) const {
        const CrossedEnvPair env = select_best_sheared_env(ctx, ug, boundary_segs);
        const NurbsSurface patch = fit_sheared_side_patch(
            ctx,
            ug,
            boundary_segs,
            env
        );
        const double s_tol = 0.2 * tolerance;
        const size_t kc = cyc.size();
        std::vector<Point> corner_ab(kc);
        for (size_t k = 0; k < kc; ++k)
            corner_ab[k] = sheared_psi_inv(env, ctx.corners[k][0], ctx.corners[k][1]);

        std::vector<Curve2d> custom_pcs(kc);
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            const Curve world = b.edge_curve(sg.brep_edge);
            const std::pair<double, double> dom = world.domain();
            const double dom0 = dom.first;
            const double dom1 = dom.second;
            std::array<double, 2> uv_st = ctx.corners[(k + 1) % kc];
            std::array<double, 2> uv_en = ctx.corners[k];
            Point ab_st = corner_ab[(k + 1) % kc];
            Point ab_en = corner_ab[k];
            if (sg.fwd) {
                uv_st = ctx.corners[k];
                uv_en = ctx.corners[(k + 1) % kc];
                ab_st = corner_ab[k];
                ab_en = corner_ab[(k + 1) % kc];
            }

            NurbsCurve pc_nurbs;
            for (int n = 4; n <= 128; n *= 2) {
                const double hs = (dom1 - dom0) / n;
                std::vector<nurbs_hermite::QuinticSpan> sp(static_cast<size_t>(n));
                for (int i = 0; i < n; ++i) {
                    const size_t ui = static_cast<size_t>(i);
                    sp[ui].first = dom0 + hs * i;
                    if (i + 1 == n)
                        sp[ui].last = dom1;
                    else
                        sp[ui].last = dom0 + hs * (i + 1);
                    double u = 0.0;
                    double t = 0.0;
                    double u1 = 0.0;
                    double t1 = 0.0;
                    double u2 = 0.0;
                    double t2 = 0.0;
                    eval_side_seg_ut2(
                        sg,
                        dom0,
                        dom1,
                        uv_st,
                        uv_en,
                        sp[ui].first,
                        u,
                        t,
                        u1,
                        t1,
                        u2,
                        t2
                    );
                    sheared_psi_inv_jet(
                        env,
                        u,
                        t,
                        u1,
                        t1,
                        u2,
                        t2,
                        sp[ui].start,
                        sp[ui].start_derivative,
                        sp[ui].start_second
                    );
                    eval_side_seg_ut2(
                        sg,
                        dom0,
                        dom1,
                        uv_st,
                        uv_en,
                        sp[ui].last,
                        u,
                        t,
                        u1,
                        t1,
                        u2,
                        t2
                    );
                    sheared_psi_inv_jet(
                        env,
                        u,
                        t,
                        u1,
                        t1,
                        u2,
                        t2,
                        sp[ui].end,
                        sp[ui].end_derivative,
                        sp[ui].end_second
                    );
                    if (i == 0)
                        sp[ui].start = ab_st;
                    if (i + 1 == n)
                        sp[ui].end = ab_en;
                }
                pc_nurbs = nurbs_hermite::quintic(sp);
                double worst = 0.0;
                double worst_2d = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double xm = dom0 + hs * (i + 0.5);
                    double um = 0.0;
                    double tm = 0.0;
                    double u1 = 0.0;
                    double t1 = 0.0;
                    double u2 = 0.0;
                    double t2 = 0.0;
                    eval_side_seg_ut2(
                        sg,
                        dom0,
                        dom1,
                        uv_st,
                        uv_en,
                        xm,
                        um,
                        tm,
                        u1,
                        t1,
                        u2,
                        t2
                    );
                    const Point abm = pc_nurbs.point_at(xm);
                    const Point ps = patch.point_at(abm[0], abm[1]);
                    const Point pw = world.point_at(xm);
                    worst = std::max(worst, ps.distance(pw, 0.0));
                    worst_2d = std::max(worst_2d, abm.distance(sheared_psi_inv(env, um, tm), 0.0));
                }
                if (worst <= std::min(0.5 * tolerance, 2.0 * s_tol + 0.08 * tolerance) &&
                    worst_2d <= 1e-6)
                    break;
            }
            require(pc_nurbs.is_valid(), "sheared pcurve invalid");
            custom_pcs[k] = Curve2d(pc_nurbs);
        }

        const int sid = b.add_surface(Surface(patch));
        std::vector<brep_make::Use> loop;
        for (size_t k = 0; k < kc; ++k) {
            const CrossedSideSeg& sg = segs[cyc[k]];
            BRepOrientation ori = R;
            if (sg.fwd)
                ori = F;
            loop.push_back({
                sg.brep_edge,
                ori,
                corner_ab[k],
                corner_ab[(k + 1) % kc],
                false,
                &custom_pcs[k],
            });
        }
        all_faces.push_back(brep_make::face(
            b,
            sid,
            {loop},
            tolerance
        ));
    }

    /// Decompose offset side (0 or 1) across grid (ug, tg) and emit all surviving side faces.
    void emit_side_faces(
        BRep& b,
        int side,
        const std::vector<double>& ug,
        const std::vector<double>& tg,
        std::vector<BRepRef>& all_faces
    ) const {
        const int nu = static_cast<int>(ug.size()) - 1;
        const int nt = static_cast<int>(tg.size()) - 1;
        const double u_base = ug.front();
        const std::vector<CrossedSideSeg> boundary_segs =
            collect_side_boundary_segs(side, ug, tg);

        std::vector<CrossedGridVert> side_grid_verts;
        std::vector<std::vector<CrossedSideSeg>> cell_segs(
            static_cast<size_t>(nu) * static_cast<size_t>(nt)
        );
        for (CrossedSideSeg sg : boundary_segs) {
            set_side_seg_dirs(sg);
            const size_t idx =
                static_cast<size_t>(sg.cell_i) * static_cast<size_t>(nt) +
                static_cast<size_t>(sg.cell_j);
            cell_segs[idx].push_back(std::move(sg));
        }

        std::vector<char> mergeable =
            compute_mergeable_side_cells(
                side,
                ug,
                tg,
                boundary_segs,
                cell_segs
            );
        const std::vector<CrossedYSplit> y_splits =
            collect_side_y_splits(
                ug,
                tg,
                cell_segs,
                mergeable
            );
        std::vector<int> block_id;
        std::vector<size_t> rep_cell;
        coalesce_side_cell_blocks(
            ug,
            tg,
            mergeable,
            cell_segs,
            block_id,
            rep_cell
        );

        emit_vertical_side_grid_edges(
            b,
            side,
            ug,
            tg,
            boundary_segs,
            block_id,
            rep_cell,
            side_grid_verts,
            cell_segs
        );
        emit_horizontal_and_ysplit_side_edges(
            b,
            side,
            ug,
            tg,
            boundary_segs,
            y_splits,
            block_id,
            rep_cell,
            side_grid_verts,
            cell_segs
        );

        for (int ci = 0; ci < nu; ++ci) {
            for (int cj = 0; cj < nt; ++cj) {
                std::vector<CrossedSideSeg>& segs =
                    cell_segs[static_cast<size_t>(ci) * static_cast<size_t>(nt) +
                              static_cast<size_t>(cj)];
                if (segs.empty())
                    continue;
                for (size_t s0 = 0; s0 < segs.size(); ++s0) {
                    if (segs[s0].used)
                        continue;
                    const std::vector<size_t> cyc = trace_side_cell_cycle(side, segs, s0);
                    const CrossedSideCycleCtx ctx =
                        build_side_cycle_ctx(
                            side,
                            u_base,
                            segs,
                            cyc
                        );
                    double min_rect_area = 1e300;
                    if (try_emit_rect_side_face(
                            b,
                            ctx,
                            segs,
                            cyc,
                            min_rect_area,
                            all_faces
                        ))
                        continue;
                    if (min_rect_area < 2e-2 &&
                        try_emit_meridian_warp_face(
                            b,
                            ctx,
                            segs,
                            cyc,
                            all_faces
                        ))
                        continue;
                    if (try_emit_polar_umbilic_face(
                            b,
                            ctx,
                            segs,
                            cyc,
                            all_faces
                        ))
                        continue;
                    emit_sheared_side_face(
                        b,
                        ctx,
                        ug,
                        boundary_segs,
                        segs,
                        cyc,
                        all_faces
                    );
                }
            }
        }
    }

    /// Convert end-cap torus coordinates (u_th, v_val) to ribbon tube angle w in (-PI, 2 * PI].
    double cap_w_from_uv(int e_idx, double u_th, double v_val) const {
        const double vr = cap_uv_from_lift(e_idx, u_th, 0.0)[1];
        double raw_w = v_val - vr;
        if (e_idx == 0)
            raw_w = vr - v_val;
        return 0.5 * PI + std::remainder(raw_w - 0.5 * PI, 2.0 * PI);
    }

    /// Assign Stage-1 cap half-edges on end cap e_idx into meridian sectors ag[0..na].
    std::vector<CrossedCapSeg> collect_cap_boundary_segs(
        int e_idx,
        const std::vector<double>& ag
    ) const {
        const int c_chart = 2 + e_idx;
        const int na = static_cast<int>(ag.size()) - 1;
        const double a_base = ag.front();
        std::vector<CrossedCapSeg> cap_bdy;
        for (const CrossedEdge& e : edges) {
            for (int w = 0; w < 2; ++w) {
                const CrossedHalfEdge* he_ptr = &e.hb;
                if (w == 0)
                    he_ptr = &e.ha;
                const CrossedHalfEdge& he = *he_ptr;
                if (he.chart != c_chart)
                    continue;

                const std::vector<std::array<double, 2>>& raw = he.uv;
                double um_raw = raw[raw.size() / 2][0];
                if (raw.size() == 2)
                    um_raw = 0.5 * (raw[0][0] + raw[1][0]);
                const double um = wrap_to(um_raw, a_base);
                const double u_shift = um - um_raw;
                int sec =
                    static_cast<int>(std::upper_bound(ag.begin(), ag.end(), um) - ag.begin()) - 1;
                sec = std::clamp(sec, 0, na - 1);

                CrossedCapSeg cg;
                cg.sector = sec;
                cg.brep_edge = e.brep_edge;
                cg.fwd = he.forward;
                if (cg.fwd) {
                    cg.v0 = e.v0;
                    cg.v1 = e.v1;
                } else {
                    cg.v0 = e.v1;
                    cg.v1 = e.v0;
                }
                for (const std::array<double, 2>& p : raw) {
                    const double uu = p[0] + u_shift;
                    double ww = cap_w_from_uv(e_idx, uu, p[1]);
                    if (e.kind == CrossedEdgeKind::Rim) {
                        if (e.side_a == 0)
                            ww = 0.0;
                        else
                            ww = PI;
                    }
                    cg.poly_uw.push_back({uu, std::clamp(ww, 0.0, PI)});
                }
                if (!cg.fwd)
                    std::reverse(cg.poly_uw.begin(), cg.poly_uw.end());

                const size_t usec = static_cast<size_t>(sec);
                for (std::array<double, 2>* ep : {&cg.poly_uw.front(), &cg.poly_uw.back()}) {
                    if (std::abs((*ep)[0] - ag[usec]) < 1e-6)
                        (*ep)[0] = ag[usec];
                    if (std::abs((*ep)[0] - ag[usec + 1]) < 1e-6)
                        (*ep)[0] = ag[usec + 1];
                    if (std::abs((*ep)[1]) < 1e-6)
                        (*ep)[1] = 0.0;
                    if (std::abs((*ep)[1] - PI) < 1e-6)
                        (*ep)[1] = PI;
                }
                cg.uw0 = cg.poly_uw.front();
                cg.uw1 = cg.poly_uw.back();
                cg.straight = false;
                cap_bdy.push_back(std::move(cg));
            }
        }
        return cap_bdy;
    }

    /// Return true when ribbon point (uq, wq) lies inside surviving cap region by ray cast.
    static bool cap_point_inside_uw(
        bool ccw_uw,
        const std::vector<double>& ag,
        const std::vector<CrossedCapSeg>& cap_bdy,
        double uq,
        double wq
    ) {
        if (wq <= 0.0 || wq >= PI)
            return false;
        double u_test = uq + 1.19e-9;
        if (u_test <= ag.front())
            u_test = ag.front() + 1.19e-8;
        if (u_test >= ag.back())
            u_test = ag.back() - 1.19e-8;
        int winding = 0;
        for (const CrossedCapSeg& cg : cap_bdy) {
            for (size_t k = 0; k + 1 < cg.poly_uw.size(); ++k) {
                const double u0 = cg.poly_uw[k][0];
                const double w0 = cg.poly_uw[k][1];
                const double u1 = cg.poly_uw[k + 1][0];
                const double w1 = cg.poly_uw[k + 1][1];
                if ((u0 <= u_test && u_test < u1) || (u1 <= u_test && u_test < u0)) {
                    const double whit = w0 + (w1 - w0) * (u_test - u0) / (u1 - u0);
                    if (whit < wq) {
                        if (ccw_uw) {
                            if (u0 < u1)
                                winding += 1;
                            else
                                winding -= 1;
                        } else {
                            if (u1 < u0)
                                winding += 1;
                            else
                                winding -= 1;
                        }
                    }
                }
            }
        }
        return winding > 0;
    }

    /// Find existing cap boundary/grid BRep vertex at ribbon point (u_val, w_val) or create one.
    int find_or_add_cap_grid_vertex(
        BRep& b,
        int e_idx,
        double a_base,
        const std::vector<CrossedCapSeg>& cap_bdy,
        std::vector<CrossedGridVert>& cap_grid_verts,
        double u_val,
        double w_val
    ) const {
        const double u_mod = wrap_to(u_val, a_base);
        for (const CrossedCapSeg& cg : cap_bdy) {
            if (std::hypot(std::remainder(cg.uw0[0] - u_mod, 2.0 * PI), cg.uw0[1] - w_val) < 2e-6)
                return cg.v0;
            if (std::hypot(std::remainder(cg.uw1[0] - u_mod, 2.0 * PI), cg.uw1[1] - w_val) < 2e-6)
                return cg.v1;
        }
        for (const CrossedGridVert& gv : cap_grid_verts) {
            if (std::hypot(std::remainder(gv.u - u_mod, 2.0 * PI), gv.v - w_val) < 2e-6)
                return gv.vid;
        }
        const std::array<double, 2> cv = cap_uv_from_lift(e_idx, u_mod, w_val);
        std::array<double, 3> pk{};
        std::array<double, 3> pu{};
        std::array<double, 3> pv{};
        std::array<double, 3> n{};
        double tp = 0.0;
        eval_chart(
            2 + e_idx,
            cv[0],
            cv[1],
            pk,
            pu,
            pv,
            n,
            tp
        );
        const int gvid = b.add_vertex(pt(pk), tolerance);
        cap_grid_verts.push_back({u_mod, w_val, gvid});
        return gvid;
    }

    /// Populate incoming and outgoing 2D ribbon tangents (dir_in, dir_out) on cap segment cg.
    static void set_cap_seg_dirs(CrossedCapSeg& cg) {
        const size_t m = cg.poly_uw.size();
        size_t k1 = 1;
        while (k1 + 1 < m &&
               std::hypot(cg.poly_uw[k1][0] - cg.uw0[0], cg.poly_uw[k1][1] - cg.uw0[1]) < 1e-8) {
            ++k1;
        }
        size_t k2 = m - 2;
        while (k2 > 0 &&
               std::hypot(cg.uw1[0] - cg.poly_uw[k2][0], cg.uw1[1] - cg.poly_uw[k2][1]) < 1e-8) {
            --k2;
        }
        cg.dir_out = {cg.poly_uw[k1][0] - cg.uw0[0], cg.poly_uw[k1][1] - cg.uw0[1]};
        cg.dir_in = {cg.uw1[0] - cg.poly_uw[k2][0], cg.uw1[1] - cg.poly_uw[k2][1]};
    }

    /// Emit exact circle-arc meridian cuts along ag[q] across surviving sectors of end cap e_idx.
    void emit_cap_meridian_grid_edges(
        BRep& b,
        int e_idx,
        bool ccw_uw,
        const std::vector<double>& ag,
        const std::vector<CrossedCapSeg>& cap_bdy,
        std::vector<CrossedGridVert>& cap_grid_verts,
        std::vector<std::vector<CrossedCapSeg>>& sec_segs
    ) const {
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const int na = static_cast<int>(ag.size()) - 1;
        const size_t una = static_cast<size_t>(na);
        const double a_base = ag.front();
        for (int q = 0; q < na; ++q) {
            const size_t uq = static_cast<size_t>(q);
            std::vector<double> ws = {0.0, PI};
            for (const CrossedCapSeg& cg : cap_bdy) {
                for (const std::array<double, 2>& ep : {cg.uw0, cg.uw1}) {
                    if (std::abs(ep[0] - ag[uq]) < 2e-6 ||
                        (q == 0 && std::abs(ep[0] - ag[una]) < 2e-6))
                        ws.push_back(ep[1]);
                }
            }
            std::sort(ws.begin(), ws.end());
            std::vector<double> wu;
            for (double wv : ws) {
                if (wu.empty() || wv - wu.back() > 2e-6)
                    wu.push_back(wv);
            }

            for (size_t k = 0; k + 1 < wu.size(); ++k) {
                const double wa = wu[k];
                const double wb = wu[k + 1];
                const double wm = 0.5 * (wa + wb);
                double u_left = ag[uq];
                if (q == 0)
                    u_left = ag[una];
                const bool in_r = cap_point_inside_uw(
                    ccw_uw,
                    ag,
                    cap_bdy,
                    ag[uq] + 1e-6,
                    wm
                );
                const bool in_l = cap_point_inside_uw(
                    ccw_uw,
                    ag,
                    cap_bdy,
                    u_left - 1e-6,
                    wm
                );
                if (!(in_r && in_l))
                    continue;

                const int v_lo = find_or_add_cap_grid_vertex(
                    b,
                    e_idx,
                    a_base,
                    cap_bdy,
                    cap_grid_verts,
                    ag[uq],
                    wa
                );
                const int v_hi = find_or_add_cap_grid_vertex(
                    b,
                    e_idx,
                    a_base,
                    cap_bdy,
                    cap_grid_verts,
                    ag[uq],
                    wb
                );
                const std::array<std::array<double, 3>, 4> d = c.derivatives(ag[uq], cf.te);
                const std::array<double, 3> nn = cross(d[1], d[2]);
                const std::array<double, 3> n = nn * (1.0 / norm(nn));
                double away_sgn = 1.0;
                if (e_idx == 0)
                    away_sgn = -1.0;
                const std::array<double, 3> away = cross(n, d[1]) * (away_sgn / norm(d[1]));
                const Curve circ = Curve::circle(
                    pt(d[0]),
                    vec(n),
                    vec(away),
                    r,
                    wa,
                    wb
                );
                const int eid = b.add_edge(
                    b.add_curve_3d(circ),
                    v_lo,
                    v_hi,
                    tolerance
                );
                const bool right_up = !ccw_uw;

                CrossedCapSeg cr;
                cr.sector = q;
                cr.brep_edge = eid;
                cr.fwd = right_up;
                if (right_up) {
                    cr.v0 = v_lo;
                    cr.v1 = v_hi;
                    cr.uw0 = {ag[uq], wa};
                    cr.uw1 = {ag[uq], wb};
                } else {
                    cr.v0 = v_hi;
                    cr.v1 = v_lo;
                    cr.uw0 = {ag[uq], wb};
                    cr.uw1 = {ag[uq], wa};
                }
                cr.poly_uw = {cr.uw0, cr.uw1};
                cr.straight = true;
                set_cap_seg_dirs(cr);
                sec_segs[uq].push_back(std::move(cr));

                int lq = q - 1;
                if (q == 0)
                    lq = na - 1;
                const bool left_up = !right_up;
                CrossedCapSeg cl;
                cl.sector = lq;
                cl.brep_edge = eid;
                cl.fwd = left_up;
                if (left_up) {
                    cl.v0 = v_lo;
                    cl.v1 = v_hi;
                    cl.uw0 = {u_left, wa};
                    cl.uw1 = {u_left, wb};
                } else {
                    cl.v0 = v_hi;
                    cl.v1 = v_lo;
                    cl.uw0 = {u_left, wb};
                    cl.uw1 = {u_left, wa};
                }
                cl.poly_uw = {cl.uw0, cl.uw1};
                cl.straight = true;
                set_cap_seg_dirs(cl);
                sec_segs[static_cast<size_t>(lq)].push_back(std::move(cl));
            }
        }
    }

    /// Decompose end-torus cap e_idx across meridian sectors ag and emit Surface::torus faces.
    void emit_cap_faces(
        BRep& b,
        int e_idx,
        const std::vector<double>& ag,
        std::vector<BRepRef>& all_faces
    ) const {
        const CrossedCapFrame& cf = caps[static_cast<size_t>(e_idx)];
        const Surface cap_surf = Surface::torus(
            pt(cf.center),
            vec(cf.axis),
            vec(cf.x_dir),
            major,
            r
        );
        const int na = static_cast<int>(ag.size()) - 1;
        const std::vector<CrossedCapSeg> cap_bdy = collect_cap_boundary_segs(e_idx, ag);
        const bool ccw_uw = (e_idx == 1);
        std::vector<CrossedGridVert> cap_grid_verts;
        std::vector<std::vector<CrossedCapSeg>> sec_segs(static_cast<size_t>(na));
        for (CrossedCapSeg cg : cap_bdy) {
            set_cap_seg_dirs(cg);
            sec_segs[static_cast<size_t>(cg.sector)].push_back(std::move(cg));
        }

        emit_cap_meridian_grid_edges(
            b,
            e_idx,
            ccw_uw,
            ag,
            cap_bdy,
            cap_grid_verts,
            sec_segs
        );

        for (int q = 0; q < na; ++q) {
            const size_t uq = static_cast<size_t>(q);
            std::vector<CrossedCapSeg>& segs = sec_segs[uq];
            for (size_t s0 = 0; s0 < segs.size(); ++s0) {
                if (segs[s0].used)
                    continue;
                std::vector<size_t> cyc;
                size_t cur = s0;
                for (size_t step = 0; step <= segs.size(); ++step) {
                    segs[cur].used = true;
                    cyc.push_back(cur);
                    const double ang_back = std::atan2(-segs[cur].dir_in[1], -segs[cur].dir_in[0]);
                    int best = -1;
                    double best_turn = 1e9;
                    for (size_t j = 0; j < segs.size(); ++j) {
                        if ((segs[j].used && j != s0) || segs[j].v0 != segs[cur].v1)
                            continue;
                        if (std::hypot(
                                segs[j].uw0[0] - segs[cur].uw1[0],
                                segs[j].uw0[1] - segs[cur].uw1[1]
                            ) > 5e-5)
                            continue;
                        const double ang_out =
                            std::atan2(segs[j].dir_out[1], segs[j].dir_out[0]);
                        double turn = ang_out - ang_back;
                        if (ccw_uw)
                            turn = ang_back - ang_out;
                        turn -= std::floor(turn / (2.0 * PI)) * (2.0 * PI);
                        if (turn < 1e-9)
                            turn += 2.0 * PI;
                        if (turn < best_turn) {
                            best_turn = turn;
                            best = static_cast<int>(j);
                        }
                    }
                    require(best >= 0, "Cap sector loop open");
                    if (static_cast<size_t>(best) == s0)
                        break;
                    cur = static_cast<size_t>(best);
                }

                std::array<double, 17> v_ref{};
                for (int m = 0; m <= 16; ++m) {
                    const double um = ag[uq] + (ag[uq + 1] - ag[uq]) * m / 16.0;
                    const double vr = cap_uv_from_lift(e_idx, um, 0.0)[1];
                    const size_t idx_m = static_cast<size_t>(m);
                    if (m == 0)
                        v_ref[idx_m] = vr;
                    else
                        v_ref[idx_m] =
                            v_ref[idx_m - 1] + std::remainder(vr - v_ref[idx_m - 1], 2.0 * PI);
                }

                std::vector<brep_make::Use> loop;
                for (size_t li = 0; li < cyc.size(); ++li) {
                    const CrossedCapSeg& cg = segs[cyc[li]];
                    double v_ends[2] = {};
                    const std::array<double, 2> uws[2] = {cg.uw0, cg.uw1};
                    for (int ep_i = 0; ep_i < 2; ++ep_i) {
                        const double u_th = uws[ep_i][0];
                        const double w_val = uws[ep_i][1];
                        const int m = std::clamp(
                            static_cast<int>(
                                std::lround((u_th - ag[uq]) / (ag[uq + 1] - ag[uq]) * 16.0)
                            ),
                            0,
                            16
                        );
                        const double base_vr = v_ref[static_cast<size_t>(m)];
                        const double raw_vr = cap_uv_from_lift(e_idx, u_th, 0.0)[1];
                        const double vr = base_vr + std::remainder(raw_vr - base_vr, 2.0 * PI);
                        if (e_idx == 0)
                            v_ends[ep_i] = vr - w_val;
                        else
                            v_ends[ep_i] = vr + w_val;
                    }
                    BRepOrientation ori = R;
                    if (cg.fwd)
                        ori = F;
                    loop.push_back({
                        cg.brep_edge,
                        ori,
                        Point(cg.uw0[0], v_ends[0], 0.0),
                        Point(cg.uw1[0], v_ends[1], 0.0),
                        cg.straight,
                        nullptr,
                    });
                }
                all_faces.push_back(
                    brep_make::face(
                        b,
                        b.add_surface(cap_surf),
                        {loop},
                        tolerance
                    )
                );
            }
        }
    }

    /// Execute Stage 1 and Stage 2 grid decomposition and assemble the closed tumbled BRep solid.
    BRep build_brep() {
        build_stage1();
        subdivide_sw_side_edges();

        std::array<std::vector<double>, 2> u_grids;
        std::array<std::vector<double>, 2> t_grids;
        std::array<std::vector<double>, 2> a_grids;
        for (int side = 0; side < 2; ++side) {
            build_side_grid(
                side,
                u_grids[static_cast<size_t>(side)],
                t_grids[static_cast<size_t>(side)]
            );
        }
        for (int e_idx = 0; e_idx < 2; ++e_idx)
            a_grids[static_cast<size_t>(e_idx)] = build_cap_meridian_angles(e_idx);

        for (int side = 0; side < 2; ++side) {
            const size_t us = static_cast<size_t>(side);
            for (size_t i = 0; i + 1 < u_grids[us].size(); ++i)
                split_all_at_line(
                    side,
                    0,
                    u_grids[us][i],
                    true
                );
            for (size_t j = 1; j + 1 < t_grids[us].size(); ++j)
                split_all_at_line(
                    side,
                    1,
                    t_grids[us][j],
                    false
                );
        }
        for (int e_idx = 0; e_idx < 2; ++e_idx) {
            const size_t ue = static_cast<size_t>(e_idx);
            for (size_t q = 0; q + 1 < a_grids[ue].size(); ++q)
                split_all_at_line(
                    2 + e_idx,
                    0,
                    a_grids[ue][q],
                    true
                );
        }

        split_sharp_turning_edges();
        normalize_sw_edge_orientations();

        BRep b;
        b.name = "tumble";
        std::vector<int> brep_vid(verts.size(), -1);
        for (size_t i = 0; i < verts.size(); ++i)
            brep_vid[i] = b.add_vertex(pt(verts[i].pos), tolerance);
        for (CrossedEdge& e : edges) {
            e.v0 = brep_vid[static_cast<size_t>(e.v0)];
            e.v1 = brep_vid[static_cast<size_t>(e.v1)];
            fit_stage1_edge(b, e);
        }

        std::vector<BRepRef> all_faces;
        emit_bridge_faces(b, all_faces);
        for (int side = 0; side < 2; ++side) {
            const size_t us = static_cast<size_t>(side);
            emit_side_faces(
                b,
                side,
                u_grids[us],
                t_grids[us],
                all_faces
            );
        }
        for (int e_idx = 0; e_idx < 2; ++e_idx)
            emit_cap_faces(
                b,
                e_idx,
                a_grids[static_cast<size_t>(e_idx)],
                all_faces
            );

        brep_make::solid(b, all_faces, "The tumbled torus");
        return b;
    }
};

/// Build a tumbled torus solid across crossed interior umbilic folds via CrossedBuilder.
BRep tumble_crossed(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    CrossedBuilder cb{c, major, r, from, to, tolerance, 0.02 * tolerance};
    return cb.build_brep();
}

/// Return true when either roll end has a wide >= 0.95 rad non-regular fold arc.
bool has_wide_end_fold(
    const Carried& c,
    double r,
    double from,
    double to
) {
    const std::array<double, 3> wa = c.a.axis * c.a.rate;
    const std::array<double, 3> wb = c.b.axis * c.b.rate;
    for (double te : {from, to}) {
        const std::array<std::array<double, 3>, 3> ma = rotation(c.a.axis, c.a.rate * te);
        const std::array<std::array<double, 3>, 3> mb = rotation(c.b.axis, c.b.rate * te);
        for (int side = 0; side < 2; ++side) {
            double sigma = -r;
            if (side == 0)
                sigma = r;
            int neg = 0;
            for (int i = 0; i < 180; ++i) {
                const Carried::Curv cv =
                    c.curvatures(
                        2.0 * PI * i / 180,
                        ma,
                        mb,
                        wa,
                        wb
                    );
                if (regular(cv, sigma) <= 0.0)
                    ++neg;
            }
            if (neg * (2.0 * PI / 180) >= 0.95)
                return true;
        }
    }
    return false;
}

/// Detect coarse non-local self-overlap along the major-circle sweep trajectory S(u, t).
void detect_nonlocal_roll_overlap(
    const Carried& c,
    double r,
    double from,
    double to,
    bool& overlap,
    bool& strict_overlap
) {
    overlap = false;
    strict_overlap = false;
    if (has_wide_end_fold(
            c,
            r,
            from,
            to
        ))
        return;

    const int nu = 48;
    const int nt_c = 64;
    std::vector<std::array<double, 3>> g(static_cast<size_t>(nt_c + 1) * static_cast<size_t>(nu));
    for (int j = 0; j <= nt_c; ++j) {
        const double tj = from + (to - from) * j / nt_c;
        for (int i = 0; i < nu; ++i) {
            const size_t idx = static_cast<size_t>(j) * static_cast<size_t>(nu) +
                               static_cast<size_t>(i);
            g[idx] = c.at(2.0 * PI * i / nu, tj);
        }
    }

    const double near_d2 = (2.05 * r) * (2.05 * r);
    const double strict_d2 = (1.98 * r) * (1.98 * r);
    for (int j1 = 0; j1 <= nt_c && !strict_overlap; ++j1) {
        for (int j2 = j1 + 2; j2 <= nt_c && !strict_overlap; ++j2) {
            for (int i1 = 0; i1 < nu && !strict_overlap; ++i1) {
                const size_t idx1 =
                    static_cast<size_t>(j1) * static_cast<size_t>(nu) + static_cast<size_t>(i1);
                for (int i2 = 0; i2 < nu; ++i2) {
                    const size_t idx2 =
                        static_cast<size_t>(j2) * static_cast<size_t>(nu) +
                        static_cast<size_t>(i2);
                    const std::array<double, 3> d = g[idx1] - g[idx2];
                    const double d2 = dot(d, d);
                    if (d2 < near_d2) {
                        const double ua = 2.0 * PI * i1 / nu;
                        const double ub = ua + std::remainder(2.0 * PI * i2 / nu - ua, 2.0 * PI);
                        const double ta = from + (to - from) * j1 / nt_c;
                        const double tb = from + (to - from) * j2 / nt_c;
                        double len = 0.0;
                        std::array<double, 3> last = g[idx1];
                        for (int s = 1; s <= 8; ++s) {
                            const std::array<double, 3> nxt =
                                c.at(ua + (ub - ua) * s / 8, ta + (tb - ta) * s / 8);
                            len += norm(nxt - last);
                            last = nxt;
                        }
                        if (len >= 3.5 * r) {
                            overlap = true;
                            if (d2 < strict_d2) {
                                strict_overlap = true;
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Return true when c has an interior spine umbilic (er . S_t == 0, zt . S_t == 0) in (from, to).
bool has_interior_umbilic(
    const Carried& c,
    double major,
    double from,
    double to
) {
    const std::array<double, 3> z0 = cross(c.x, c.y);
    const double v_scale =
        std::max(1e-6, major * (std::abs(c.a.rate) + std::abs(c.b.rate)) / 1.7);
    const double margin = std::min(0.05, 0.05 * (to - from));
    for (int jt = 1; jt < 32; ++jt) {
        const double t0 = from + (to - from) * jt / 32;
        const Carried::Motion& m0 = c.motion_at(t0, 1);
        for (int it = 0; it < 48; ++it) {
            const double th0 = 2.0 * PI * it / 48;
            const std::pair<double, double> ab0 = c.normal_velocity(th0, m0, z0);
            if (std::hypot(ab0.first, ab0.second) > 0.16 * v_scale)
                continue;

            double th = th0;
            double t = t0;
            double jab[2][2] = {};
            for (int k = 0; k < 18; ++k) {
                const std::pair<double, double> f =
                    c.normal_velocity(
                        th,
                        c.motion_at(t, 2),
                        z0,
                        jab
                    );
                if (std::hypot(f.first, f.second) < 1e-12) {
                    if (t > from + margin && t < to - margin)
                        return true;
                    break;
                }
                const double det = jab[0][0] * jab[1][1] - jab[0][1] * jab[1][0];
                if (!(std::abs(det) > 1e-10))
                    break;
                const double dth = -(f.first * jab[1][1] - jab[0][1] * f.second) / det;
                const double dt = -(jab[0][0] * f.second - jab[1][0] * f.first) / det;
                if (std::hypot(dth, dt) > 0.25)
                    break;
                th += dth;
                t += dt;
            }
        }
    }
    return false;
}

}

/// Try single-span Carried torus builder and fall back to spliced builder on THROUGH failure.
BRep tumble_span_or_spliced(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    try {
        return tumble_span(
            c,
            major,
            r,
            from,
            to,
            tolerance
        );
    } catch (const std::runtime_error& err) {
        if (std::string(err.what()).rfind(THROUGH, 0) == 0)
            return tumble_spliced(
                c,
                major,
                r,
                from,
                to,
                tolerance
            );
        throw;
    }
}

/// Try spliced or single-span Carried torus builders when no interior umbilic handled motion.
BRep tumble_non_umbilic(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    bool overlap = false;
    bool strict_overlap = false;
    detect_nonlocal_roll_overlap(
        c,
        r,
        from,
        to,
        overlap,
        strict_overlap
    );
    if (strict_overlap)
        return tumble_spliced(
            c,
            major,
            r,
            from,
            to,
            tolerance
        );
    if (overlap) {
        try {
            return tumble_spliced(
                c,
                major,
                r,
                from,
                to,
                tolerance
            );
        } catch (const std::runtime_error&) {
        }
    }
    return tumble_span_or_spliced(
        c,
        major,
        r,
        from,
        to,
        tolerance
    );
}

/// Dispatch Carried torus motion across umbilic-crossed, spliced, and single-span builders.
BRep tumble_dispatch(
    const Carried& c,
    double major,
    double r,
    double from,
    double to,
    double tolerance
) {
    if (has_interior_umbilic(
            c,
            major,
            from,
            to
        )) {
        try {
            return tumble_crossed(
                c,
                major,
                r,
                from,
                to,
                tolerance
            );
        } catch (const std::runtime_error&) {
        }
    }
    try {
        return tumble_non_umbilic(
            c,
            major,
            r,
            from,
            to,
            tolerance
        );
    } catch (const std::runtime_error& first_err) {
        try {
            return tumble_crossed(
                c,
                major,
                r,
                from,
                to,
                tolerance
            );
        } catch (const std::runtime_error&) {
            throw first_err;
        }
    }
}

/// Sweep a whole ring torus under two simultaneous rotations across roll interval [from, to].
BRep tumble(
    const BRep& solid,
    const Point& origin_a,
    const Vector& axis_a,
    double rate_a,
    const Point& origin_b,
    const Vector& axis_b,
    double rate_b,
    double from,
    double to,
    double tolerance
) {
    require(
        solid.face_count() == 1 && solid.is_solid() &&
            solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Torus,
        "not built: brep_sweep::tumble sweeps a whole ring torus only"
    );
    const Surface& ts = solid.m_surfaces[solid.m_faces[0].surface_index];
    const double major = ts.radius();
    const double r = ts.minor();
    require(
        axis_a.magnitude() > 1e-12 && axis_b.magnitude() > 1e-12 && to > from,
        "A tumble takes two axes and a growing roll"
    );
    require(
        major > 1.1 * r,
        "not built: brep_sweep::tumble takes a torus whose hole is wider than a tenth of its tube"
    );
    const Carried c{
        v3(ts.origin()),
        v3(ts.x()),
        v3(ts.y()),
        major,
        {v3(origin_a), v3(axis_a.normalized()), rate_a},
        {v3(origin_b), v3(axis_b.normalized()), rate_b},
    };
    return tumble_dispatch(
        c,
        major,
        r,
        from,
        to,
        tolerance
    );
}

}

namespace laika_cpp::brep_sweep {

// ═══════════════════════════════════════════════════════════════════════════
// Public two-axis ring-torus sweep entry point
// ═══════════════════════════════════════════════════════════════════════════

/// Sweep a whole ring torus under two simultaneous rotations across roll interval [from, to].
BRep tumble(
    const BRep& solid,
    const Point& origin_a,
    const Vector& axis_a,
    double rate_a,
    const Point& origin_b,
    const Vector& axis_b,
    double rate_b,
    double from,
    double to,
    double tolerance
) {
    return tumble_impl::tumble(
        solid,
        origin_a,
        axis_a,
        rate_a,
        origin_b,
        axis_b,
        rate_b,
        from,
        to,
        tolerance
    );
}

}
