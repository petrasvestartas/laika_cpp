#include "curve_intersection.h"
#include "closest.h"
#include "nurbs_interval.h"
#include "nurbs_memo.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace laika_cpp::curve_intersection {
namespace {

constexpr double epsilon = std::numeric_limits<double>::epsilon();
constexpr size_t work_limit = 200000;
constexpr size_t circle_pieces = 2048;
constexpr double angle_slack = 1e-13;

bool finite(const Vector& value) {
    return std::isfinite(value[0]) && std::isfinite(value[1]) && std::isfinite(value[2]);
}

bool finite_derivatives(const std::vector<Vector>& values) {

    for (const Vector& value : values)
        if (!finite(value))
            return false;

    return true;
}

std::pair<double, double> unresolved_parameters() {

    const double value = std::numeric_limits<double>::quiet_NaN();

    return {value, value};
}

/// Axis-aligned box of points.
struct Bounds {
    xyz lo; // Smallest coordinates.
    xyz hi; // Largest coordinates.

    Bounds(const xyz& first, const xyz& last) : lo(first), hi(last) {}

    explicit Bounds(const NurbsCurve& curve) : Bounds(curve, 0, curve.cv_count()) {}

    Bounds(const NurbsCurve& curve, int first, int count) : lo(curve.control(first)), hi(lo) {
        for (int i = first + 1; i < first + count; ++i) {
            const xyz p = curve.control(i);

            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
    }

    double size() const {
        return lo.distance(hi);
    }

    double magnitude() const {

        double result = 0.0;

        for (int d = 0; d < 3; ++d)
            result = std::max({result, std::abs(lo[d]), std::abs(hi[d])});

        return result;
    }

    bool overlaps(const Bounds& box, double tolerance) const {

        for (int d = 0; d < 3; ++d)
            if (hi[d] + tolerance < box.lo[d] || box.hi[d] + tolerance < lo[d])
                return false;

        return true;
    }
};

/// Outward box of the control points, false for a weight or coordinate out of range.
bool control_box(const NurbsCurve& curve, std::array<nurbs_interval::Interval, 3>& box) {

    for (int i = 0; i < curve.cv_count(); ++i) {
        const double* cv = curve.cv(i);
        const double weight = curve.is_rational() ? cv[curve.dimension()] : 1.0;

        if (!(weight > 0) || !std::isfinite(weight))
            return false;

        for (int d = 0; d < 3; ++d) {
            const nurbs_interval::Interval homogeneous(d < curve.dimension() ? cv[d] : 0.0);
            const nurbs_interval::Interval coordinate = homogeneous /
                nurbs_interval::Interval(weight);

            if (!nurbs_interval::finite(coordinate))
                return false;

            box[d] = i == 0 ? coordinate : nurbs_interval::interval_hull(box[d], coordinate);
        }
    }

    return true;
}

/// Certify from the control boxes alone that two curves are farther apart than the tolerance.
bool certified_disjoint(const NurbsCurve& a, const NurbsCurve& b, double tolerance) {

    std::array<nurbs_interval::Interval, 3> first;
    std::array<nurbs_interval::Interval, 3> second;

    if (!control_box(a, first) || !control_box(b, second))
        return false;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval gap = first[d] - second[d];

        if (nurbs_interval::finite(gap) && (gap.lo > tolerance || gap.hi < -tolerance))
            return true;
    }

    return false;
}

/// Two curve pieces to intersect.
struct Pair {
    NurbsCurve a; // Piece of the first curve.
    NurbsCurve b; // Piece of the second curve.
    int depth = 0; // Subdivisions so far.
};

bool finite_positive(const NurbsCurve& curve) {

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point p = curve.get_cv(i);
        const double w = curve.weight(i);

        if (!std::isfinite(w) || w <= 0.0)
            return false;

        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(p[d]))
                return false;
    }

    return true;
}

NurbsCurve interval(const NurbsCurve& curve, double a, double b) {

    NurbsCurve result;

    if (trim_piece(
        curve,
        a,
        b,
        result
    ))
        return result;

    result = curve;

    if ((a > curve.domain_start() || b < curve.domain_end()) && !result.trim(a, b))
        throw std::runtime_error("Curve intersection could not trim a parameter interval");

    return result;
}

double flatness(const NurbsCurve& curve) {

    const xyz a = curve.point(curve.domain_start());
    const xyz chord = curve.point(curve.domain_end()) - a;
    const double length2 = chord.dot(chord);
    double distance = 0.0;
    double previous = 0.0;

    for (int i = 0; i < curve.cv_count(); ++i) {
        const xyz p = curve.control(i);
        const double t = length2 > 0.0 ? std::clamp((p - a).dot(chord) / length2, 0.0, 1.0) : 0.0;

        if (t + epsilon * 64.0 < previous)
            return Bounds(curve).size();

        previous = t;
        distance = std::max(distance, p.distance(a + chord * t));
    }

    return distance;
}

double closest_parameter(const NurbsCurve& curve, const Point& point) {

    double t = Closest::curve_point(curve, point).first;
    const double lo = curve.domain_start();
    const double hi = curve.domain_end();

    for (int i = 0; i < 32; ++i) {
        std::array<xyz, 3> d{};
        curve.jet(t, 2, d);
        const xyz r = curve.point(t) - point;
        const double den = d[1].dot(d[1]) + r.dot(d[2]);

        if (den <= 0.0)
            break;

        const double next = std::clamp(t - r.dot(d[1]) / den, lo, hi);

        if (next == t)
            break;

        t = next;
    }

    return t;
}

double binomial(int n, int k) {

    double result = 1.0;

    for (int i = 1; i <= std::min(k, n - k); ++i)
        result *= static_cast<double>(n + 1 - i) / i;

    return result;
}

bool same_parameterization(const NurbsCurve& a, const NurbsCurve& b, double tolerance) {

    const int n = a.degree();
    const int m = b.degree();

    if (a.cv_count() != n + 1 || b.cv_count() != m + 1)
        return false;

    double wa = 0.0;
    double wb = 0.0;

    for (int i = 0; i <= n; ++i)
        wa = std::max(wa, a.weight(i));

    for (int j = 0; j <= m; ++j)
        wb = std::max(wb, b.weight(j));

    double minimum = 1.0;

    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= m; ++j)
            minimum = std::min(minimum, (a.weight(i) / wa) * (b.weight(j) / wb));

    for (int k = 0; k <= n + m; ++k) {
        Vector coefficient(0, 0, 0);

        for (int i = std::max(0, k - m); i <= std::min(n, k); ++i) {
            const int j = k - i;
            const double factor = binomial(n, i) * binomial(m, j) / binomial(n + m, k);
            const double weight = (a.weight(i) / wa) * (b.weight(j) / wb);
            coefficient += (a.get_cv(i) - b.get_cv(j)) * (factor * weight);
        }

        const double distance = coefficient.magnitude();

        if (!std::isfinite(distance) || distance > tolerance * minimum)
            return false;
    }

    return true;
}

bool same_geometry(const NurbsCurve& a, const NurbsCurve& b, double tolerance) {

    if (same_parameterization(a, b, tolerance))
        return true;

    NurbsCurve first = a;
    NurbsCurve second = b;
    const int degree = std::max(a.degree(), b.degree());

    if ((a.degree() < degree && !first.increase_degree(degree)) ||
        (b.degree() < degree && !second.increase_degree(degree)))
        return false;

    const double start = std::log(second.weight(0)) - std::log(first.weight(0));
    const double end = std::log(second.weight(degree)) - std::log(first.weight(degree));
    const double ratio = (end - start) / degree;
    double maximum = -std::numeric_limits<double>::infinity();

    for (int i = 0; i <= degree; ++i)
        maximum = std::max(maximum, std::log(first.weight(i)) + i * ratio);

    for (int i = 0; i <= degree; ++i) {
        const Point point = first.get_cv(i);
        const double weight = std::exp(std::log(first.weight(i)) + i * ratio - maximum);

        if (weight <= 0.0 ||
            !first.set_cv_4d(
                i,
                point[0] * weight,
                point[1] * weight,
                point[2] * weight,
                weight
            ))
            return false;
    }

    return same_parameterization(first, second, tolerance);
}

/// Whether a point lies farther than reach outside the box.
bool beyond(const Bounds& box, const Point& p, double reach) {

    for (int d = 0; d < 3; ++d)
        if (p[d] < box.lo[d] - reach || p[d] > box.hi[d] + reach)
            return true;

    return false;
}

std::vector<std::pair<double, double>> endpoint_matches(const Pair& pair, double tolerance) {

    std::vector<std::pair<double, double>> matches;
    const Bounds first(pair.a);
    const Bounds second(pair.b);
    const double reach = tolerance +
        epsilon * 1024.0 * std::max(first.magnitude(), second.magnitude());
    const double b0 = pair.b.domain_start();
    const double b1 = pair.b.domain_end();

    for (const double ta : {pair.a.domain_start(), pair.a.domain_end()}) {
        const Point p = pair.a.point_at(ta);

        if (beyond(second, p, reach))
            continue;

        double tb = closest_parameter(pair.b, p);

        if (xyz(p).distance(pair.b.point(tb)) <= tolerance) {
            const double eb = std::abs(tb - b0) <= std::abs(tb - b1) ? b0 : b1;

            if (xyz(p).distance(pair.b.point(eb)) <= tolerance)
                tb = eb;

            matches.emplace_back(ta, tb);
        }
    }

    const double a0 = pair.a.domain_start();
    const double a1 = pair.a.domain_end();

    for (const double tb : {b0, b1}) {
        const Point p = pair.b.point_at(tb);

        if (beyond(first, p, reach))
            continue;

        double ta = closest_parameter(pair.a, p);

        if (xyz(p).distance(pair.a.point(ta)) <= tolerance) {
            const double ea = std::abs(ta - a0) <= std::abs(ta - a1) ? a0 : a1;

            if (xyz(p).distance(pair.a.point(ea)) <= tolerance)
                ta = ea;

            matches.emplace_back(ta, tb);
        }
    }

    std::sort(matches.begin(), matches.end());
    matches.erase(std::unique(matches.begin(), matches.end()), matches.end());

    return matches;
}

bool overlap(const Pair& pair, double tolerance, Overlap& result) {

    const bool starts_meet = pair.a.point_at_start().distance(pair.b.point_at_start()) <= tolerance;

    if (starts_meet && pair.a.point_at_end().distance(pair.b.point_at_end()) <= tolerance &&
        same_geometry(pair.a, pair.b, tolerance)) {
        result = {
            pair.a.domain_start(),
            pair.a.domain_end(),
            pair.b.domain_start(),
            pair.b.domain_end()
        };

        return true;
    }

    const std::vector<std::pair<double, double>> matches = endpoint_matches(pair, tolerance);

    for (size_t i = 0; i < matches.size(); ++i)
        for (size_t j = matches.size(); j-- > i + 1;) {
            const double a0 = matches[i].first;
            const double a1 = matches[j].first;
            const double b0 = matches[i].second;
            const double b1 = matches[j].second;

            if (a1 - a0 <= epsilon * 32.0 || std::abs(b1 - b0) <= epsilon * 32.0)
                continue;

            const NurbsCurve a = interval(pair.a, a0, a1);
            NurbsCurve b = interval(pair.b, std::min(b0, b1), std::max(b0, b1));

            if (b1 < b0 && !b.reverse())
                continue;

            const double ends = std::max(
                a.point_at_start().distance(b.point_at_start()),
                a.point_at_end().distance(b.point_at_end())
            );
            const bool linear = flatness(a) + flatness(b) + ends <= tolerance;

            if (linear || same_geometry(a, b, tolerance)) {
                result = {a0, a1, b0, b1};

                return true;
            }
        }

    return false;
}

std::vector<double> split_parameters(const NurbsCurve& curve, double a, double b) {

    const double lo = curve.domain_start();
    const double hi = curve.domain_end();
    std::vector<double> result{lo, hi};

    for (const double t : {a, b})
        if (t > lo + epsilon * 32.0 && t < hi - epsilon * 32.0)
            result.push_back(t);

    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    return result;
}

void remaining_pairs(const Pair& pair, const Overlap& shared, std::vector<Pair>& work) {

    const std::vector<double> a = split_parameters(pair.a, shared.a0, shared.a1);
    const std::vector<double> b = split_parameters(pair.b, shared.b0, shared.b1);
    const double near = epsilon * 32.0;
    const double b0 = std::min(shared.b0, shared.b1) - near;
    const double b1 = std::max(shared.b0, shared.b1) + near;

    for (size_t i = 1; i < a.size(); ++i)
        for (size_t j = 1; j < b.size(); ++j) {
            if (a[i - 1] >= shared.a0 - near && a[i] <= shared.a1 + near && b[j - 1] >= b0 &&
                b[j] <= b1)
                continue;

            work.push_back({interval(pair.a, a[i - 1], a[i]), interval(pair.b, b[j - 1], b[j])});
        }
}

std::pair<double, double> refine(const Pair& pair, double ta, double tb) {

    for (int i = 0; i < 80; ++i) {
        const std::vector<Vector> a = pair.a.evaluate(ta, 2);
        const std::vector<Vector> b = pair.b.evaluate(tb, 2);

        if (!finite_derivatives(a) || !finite_derivatives(b))
            return unresolved_parameters();

        const Vector r = a[0] - b[0];
        const double uu = a[1].dot(a[1]);
        const double vv = b[1].dot(b[1]);
        const double ru = r.dot(a[2]);
        const double rv = r.dot(b[2]);
        const double aa = uu + ru;
        const double ab = -a[1].dot(b[1]);
        const double bb = vv - rv;
        const double ar = -a[1].dot(r);
        const double br = b[1].dot(r);
        const double det = a[1].cross(b[1]).magnitude_squared() + ru * vv - rv * uu - ru * rv;

        if (!std::isfinite(det) || !std::isfinite(ar) || !std::isfinite(br))
            return unresolved_parameters();

        if (aa <= 0.0 || bb <= 0.0 || det <= 0.0)
            break;

        const double da = (bb * ar - ab * br) / det;
        const double db = (aa * br - ab * ar) / det;

        if (!std::isfinite(da) || !std::isfinite(db))
            return unresolved_parameters();

        double step = 1.0;
        bool accepted = false;

        for (int k = 0; k < 16; ++k) {
            const double na = std::clamp(
                ta + da * step,
                pair.a.domain_start(),
                pair.a.domain_end()
            );
            const double nb = std::clamp(
                tb + db * step,
                pair.b.domain_start(),
                pair.b.domain_end()
            );

            if (pair.a.point_at(na).distance(pair.b.point_at(nb)) <= r.magnitude()) {
                accepted = na != ta || nb != tb;
                ta = na;
                tb = nb;
                break;
            }

            step *= 0.5;
        }

        if (!accepted)
            break;
    }

    return {ta, tb};
}

std::pair<double, double> refine_tangent(const Pair& pair, double ta, double tb) {

    const double scale = Bounds(pair.a).size() * Bounds(pair.b).size();

    for (int i = 0; i < 16; ++i) {
        const std::vector<Vector> a = pair.a.evaluate(ta, 2);
        const std::vector<Vector> b = pair.b.evaluate(tb, 2);

        if (!finite_derivatives(a) || !finite_derivatives(b))
            return unresolved_parameters();

        const double uu = a[1].dot(a[1]);
        const double vv = b[1].dot(b[1]);
        const double divisor = std::sqrt(uu * vv);

        if (!std::isfinite(divisor))
            return unresolved_parameters();

        if (divisor == 0.0)
            break;

        const Vector cross = a[1].cross(b[1]) / divisor;

        if (cross.magnitude() > 1e-4)
            break;

        const Vector ca = a[2].cross(b[1]) / divisor - cross * (a[1].dot(a[2]) / uu);
        const Vector cb = a[1].cross(b[2]) / divisor - cross * (b[1].dot(b[2]) / vv);
        const Vector r = a[0] - b[0];
        const double aa = uu + scale * ca.dot(ca);
        const double ab = -a[1].dot(b[1]) + scale * ca.dot(cb);
        const double bb = vv + scale * cb.dot(cb);
        const double ar = -a[1].dot(r) - scale * ca.dot(cross);
        const double br = b[1].dot(r) - scale * cb.dot(cross);
        const double det = aa * bb - ab * ab;

        if (!std::isfinite(det) || !std::isfinite(ar) || !std::isfinite(br))
            return unresolved_parameters();

        if (det <= epsilon * aa * bb)
            break;

        const double na = std::clamp(
            ta + (bb * ar - ab * br) / det,
            pair.a.domain_start(),
            pair.a.domain_end()
        );
        const double nb = std::clamp(
            tb + (aa * br - ab * ar) / det,
            pair.b.domain_start(),
            pair.b.domain_end()
        );

        if (na == ta && nb == tb)
            break;

        ta = na;
        tb = nb;
    }

    return {ta, tb};
}

double parameter_tolerance(const NurbsCurve& curve, double t, double tolerance) {

    const std::vector<Vector> d = curve.evaluate(t, 1);
    const double speed = d[1].magnitude();

    return std::max(epsilon * 128.0, tolerance / std::max(speed, tolerance));
}

/// Move both parameters to the curve ends when those meet and the hit lies next to them.
void snap_shared_end(
    const Pair& pair,
    double tolerance,
    double& ta,
    double& tb
) {
    for (const double ea : {pair.a.domain_start(), pair.a.domain_end()})
        for (const double eb : {pair.b.domain_start(), pair.b.domain_end()})
            if (pair.a.point_at(ea).distance(pair.b.point_at(eb)) <= tolerance &&
                pair.a.point_at(ta).distance(pair.a.point_at(ea)) <= tolerance * 4.0 &&
                pair.b.point_at(tb).distance(pair.b.point_at(eb)) <= tolerance * 4.0) {
                ta = ea;
                tb = eb;
            }
}

/// The parameter, or the curve end whose point lies within roundoff of its own.
double snapped_end(const NurbsCurve& curve, double t, double roundoff) {

    for (const double end : {curve.domain_start(), curve.domain_end()})
        if (curve.point_at(t).distance(curve.point_at(end)) <= roundoff)
            t = end;

    return t;
}

/// Parameters where two leaves approach refined on the whole pair, false when one is not finite.
bool hit_parameters(
    const Pair& pair,
    const Pair& leaf,
    double tolerance,
    double& ta,
    double& tb
) {

    double distance = 0.0;
    std::tie(ta, tb, distance) = Closest::curve_curve(leaf.a, leaf.b);

    if (!std::isfinite(ta) || !std::isfinite(tb) || !std::isfinite(distance))
        return false;

    std::tie(ta, tb) = refine(pair, ta, tb);

    if (!std::isfinite(ta) || !std::isfinite(tb))
        return false;

    const std::pair<double, double> tangent = refine_tangent(pair, ta, tb);

    if (!std::isfinite(tangent.first) || !std::isfinite(tangent.second))
        return false;

    const double roundoff = epsilon * 64.0 *
        std::max(Bounds(pair.a).magnitude(), Bounds(pair.b).magnitude());
    const double tangent_gap = pair.a.point_at(tangent.first)
        .distance(pair.b.point_at(tangent.second));

    if (tangent_gap <= std::min(tolerance, roundoff)) {
        ta = tangent.first;
        tb = tangent.second;
    }

    snap_shared_end(
        pair,
        tolerance,
        ta,
        tb
    );
    ta = snapped_end(pair.a, ta, roundoff);
    tb = snapped_end(pair.b, tb, roundoff);

    return true;
}

/// Add the point two leaves share unless it is known, false when a value is not finite.
bool add_hit(
    const Pair& pair,
    const Pair& leaf,
    double tolerance,
    Result& result
) {

    double ta = 0.0;
    double tb = 0.0;

    if (!hit_parameters(
        pair,
        leaf,
        tolerance,
        ta,
        tb
    ))
        return false;

    const Point a = pair.a.point_at(ta);
    const Point b = pair.b.point_at(tb);
    const double gap = a.distance(b);

    if (!std::isfinite(gap))
        return false;

    if (gap > tolerance)
        return true;

    const double ea = parameter_tolerance(pair.a, ta, tolerance * 2.0);
    const double eb = parameter_tolerance(pair.b, tb, tolerance * 2.0);

    for (const Hit& hit : result.points)
        if (std::abs(ta - hit.a) <= ea && std::abs(tb - hit.b) <= eb)
            return true;

    const Vector u = pair.a.evaluate(ta, 1)[1];
    const Vector v = pair.b.evaluate(tb, 1)[1];

    if (!finite(u) || !finite(v))
        return false;

    const bool touching = u.cross(v).magnitude() <= 1e-6 * u.magnitude() * v.magnitude();
    result.points.push_back({a + (b - a) * 0.5, ta, tb, touching});

    return true;
}

/// One polynomial span as Bezier controls, on the stack up to order sixteen.
struct BezierSpan {
    double t0 = 0.0; // Domain start.
    double t1 = 0.0; // Domain end.
    int order = 0; // Number of controls.
    bool rational = false; // Whether the weights matter.
    std::array<std::array<double, 4>, 16> fixed{}; // Homogeneous controls up to order sixteen.
    std::vector<std::array<double, 4>> extra{}; // Homogeneous controls of higher orders.

    BezierSpan() = default;

    explicit BezierSpan(const NurbsCurve& curve)
        : t0(curve.domain_start()),
        t1(curve.domain_end()),
        order(curve.order()),
        rational(curve.is_rational()) {

        if (order > 16)
            extra.resize(order);

        std::array<double, 4>* p = data();
        const int dim = curve.dimension();

        for (int i = 0; i < order; ++i) {
            const double* c = curve.cv(i);
            const double y = dim > 1 ? c[1] : 0.0;
            const double z = dim > 2 ? c[2] : 0.0;
            p[i] = {c[0], y, z, rational ? c[dim] : 1.0};
        }
    }

    std::array<double, 4>* data() {
        return order <= 16 ? fixed.data() : extra.data();
    }

    const std::array<double, 4>* data() const {
        return order <= 16 ? fixed.data() : extra.data();
    }

    xyz control(int i) const {

        const std::array<double, 4>& h = data()[i];

        if (!rational)
            return {h[0], h[1], h[2]};

        return {h[0] / h[3], h[1] / h[3], h[2] / h[3]};
    }

    Bounds bounds() const {

        Bounds box(control(0), control(0));

        for (int i = 1; i < order; ++i) {
            const xyz p = control(i);

            for (int d = 0; d < 3; ++d) {
                box.lo[d] = std::min(box.lo[d], p[d]);
                box.hi[d] = std::max(box.hi[d], p[d]);
            }
        }

        return box;
    }

    double flatness() const {

        const xyz a = control(0);
        const xyz chord = control(order - 1) - a;
        const double length2 = chord.dot(chord);
        double distance = 0.0;
        double previous = 0.0;

        for (int i = 0; i < order; ++i) {
            const xyz p = control(i);
            const double t = length2 > 0.0 ? std::clamp((p - a).dot(chord) / length2, 0.0, 1.0)
                : 0.0;

            if (t + epsilon * 64.0 < previous)
                return bounds().size();

            previous = t;
            distance = std::max(distance, p.distance(a + chord * t));
        }

        return distance;
    }

    bool split(BezierSpan& left, BezierSpan& right) const {

        const double mid = 0.5 * (t0 + t1);

        if (mid <= t0 || mid >= t1)
            return false;

        left = *this;
        right = *this;
        left.t1 = mid;
        right.t0 = mid;
        std::array<double, 4>* l = left.data();
        std::array<double, 4>* r = right.data();

        for (int step = 1; step < order; ++step) {
            for (int i = 0; i < order - step; ++i)
                for (int d = 0; d < 4; ++d)
                    r[i][d] = 0.5 * (r[i][d] + r[i + 1][d]);

            l[step] = r[0];
        }

        return true;
    }

    NurbsCurve to_curve(int dimension) const {

        NurbsCurve out(
            dimension,
            rational,
            order,
            order
        );
        std::fill_n(out.m_nurbsknot.data(), order - 1, t0);
        std::fill_n(out.m_nurbsknot.data() + order - 1, order - 1, t1);
        const std::array<double, 4>* p = data();

        for (int i = 0; i < order; ++i) {
            double* dst = out.cv(i);

            for (int d = 0; d < dimension; ++d)
                dst[d] = p[i][d];

            if (rational)
                dst[dimension] = p[i][3];
        }

        return out;
    }
};

/// Two Bezier pieces to intersect.
struct BezierPair {
    BezierSpan a; // Piece of the first curve.
    BezierSpan b; // Piece of the second curve.
    int depth = 0; // Subdivisions so far.
};

bool separated_along(
    const BezierSpan& a,
    const BezierSpan& b,
    const xyz& raw,
    double margin
) {

    const double len = std::sqrt(raw.dot(raw));

    if (!(len > 0.0) || !std::isfinite(len))
        return false;

    const xyz axis = raw * (1.0 / (len * (1.0 + 8.0 * epsilon)));
    const xyz origin = a.control(0);
    double a_lo = 0.0;
    double a_hi = 0.0;

    for (int i = 1; i < a.order; ++i) {
        const double v = (a.control(i) - origin).dot(axis);
        a_lo = std::min(a_lo, v);
        a_hi = std::max(a_hi, v);
    }

    double b_lo = (b.control(0) - origin).dot(axis);
    double b_hi = b_lo;

    for (int i = 1; i < b.order; ++i) {
        const double v = (b.control(i) - origin).dot(axis);
        b_lo = std::min(b_lo, v);
        b_hi = std::max(b_hi, v);
    }

    return a_hi + margin < b_lo || b_hi + margin < a_lo;
}

/// Whether the chords or the box offset give an axis that separates the control hulls.
bool hulls_apart(
    const BezierPair& leaf,
    const Bounds& a,
    const Bounds& b,
    double tolerance
) {

    const xyz ca = leaf.a.control(leaf.a.order - 1) - leaf.a.control(0);
    const xyz cb = leaf.b.control(leaf.b.order - 1) - leaf.b.control(0);
    const xyz delta = ((b.lo - a.lo) + (b.hi - a.hi)) * 0.5;
    const double margin = tolerance + 64.0 * epsilon * std::max(a.magnitude(), b.magnitude());
    const double ca2 = ca.dot(ca);
    const double cb2 = cb.dot(cb);
    const xyz across = ca2 > 0.0 ? delta - ca * (delta.dot(ca) / ca2) : delta;

    if (separated_along(
        leaf.a,
        leaf.b,
        across,
        margin
    ))
        return true;

    if (cb2 > 0.0 &&
        separated_along(
            leaf.a,
            leaf.b,
            delta - cb * (delta.dot(cb) / cb2),
            margin
        ))
        return true;

    return separated_along(
        leaf.a,
        leaf.b,
        ca.cross(cb),
        margin
    );
}

bool subdivide(const BezierPair& pair, bool first, std::vector<BezierPair>& work) {

    BezierSpan left;
    BezierSpan right;

    if (!(first ? pair.a : pair.b).split(left, right))
        return false;

    if (first) {
        work.push_back({std::move(left), pair.b, pair.depth + 1});
        work.push_back({std::move(right), pair.b, pair.depth + 1});
    } else {
        work.push_back({pair.a, std::move(left), pair.depth + 1});
        work.push_back({pair.a, std::move(right), pair.depth + 1});
    }

    return true;
}

bool isolated(
    const Pair& pair,
    double tolerance,
    size_t& budget,
    Result& result
) {

    std::vector<BezierPair> work{{BezierSpan(pair.a), BezierSpan(pair.b), pair.depth}};

    while (!work.empty()) {
        if (budget++ >= work_limit)
            return false;

        const BezierPair leaf = std::move(work.back());
        work.pop_back();
        const Bounds a = leaf.a.bounds();
        const Bounds b = leaf.b.bounds();

        if (!a.overlaps(b, tolerance))
            continue;

        if (hulls_apart(
            leaf,
            a,
            b,
            tolerance
        ))
            continue;

        const double fa = leaf.a.flatness();
        const double fb = leaf.b.flatness();

        if (fa <= tolerance * 0.05 && fb <= tolerance * 0.05) {
            const NurbsCurve piece_a = leaf.a.to_curve(pair.a.dimension());
            const NurbsCurve piece_b = leaf.b.to_curve(pair.b.dimension());
            const Pair curves{piece_a, piece_b, leaf.depth};

            if (!add_hit(
                pair,
                curves,
                tolerance,
                result
            )) {
                result.failure = "Curve intersection encountered a nonfinite numerical result";

                return false;
            }

            continue;
        }

        if (leaf.depth >= 96 || !subdivide(leaf, a.size() >= b.size(), work))
            return false;
    }

    return true;
}

nurbs_interval::Interval binomial_bound(int n, int k) {

    nurbs_interval::Interval result(1.0);

    for (int i = 1; i <= std::min(k, n - k); ++i)
        result = result * nurbs_interval::Interval(n + 1 - i) / nurbs_interval::Interval(i);

    return result;
}

/// Lower bound of the product of both weight functions, false for a weight not certainly positive.
bool least_weight_product(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    double& denominator
) {

    denominator = std::numeric_limits<double>::infinity();

    for (const nurbs_interval::Homogeneous& first : a)
        for (const nurbs_interval::Homogeneous& second : b) {
            if (!(first[3].lo > 0.0 && second[3].lo > 0.0))
                return false;

            const nurbs_interval::Interval product = first[3] * second[3];

            if (!nurbs_interval::finite(product) || !(product.lo > 0.0))
                return false;

            denominator = std::min(denominator, product.lo);
        }

    return true;
}

/// Box of the Bernstein coefficients of the homogeneous difference of two curves.
bool difference_bounds(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    std::array<nurbs_interval::Interval, 3>& bounds
) {

    const int n = static_cast<int>(a.size()) - 1;
    const int m = static_cast<int>(b.size()) - 1;

    for (int k = 0; k <= n + m; ++k) {
        std::array<nurbs_interval::Interval, 3> coefficient;

        for (int i = std::max(0, k - m); i <= std::min(n, k); ++i) {
            const int j = k - i;
            const nurbs_interval::Interval ways = binomial_bound(n, i) * binomial_bound(m, j);
            const nurbs_interval::Interval factor = ways / binomial_bound(n + m, k);

            for (int d = 0; d < 3; ++d)
                coefficient[d] = coefficient[d] + factor * (a[i][d] * b[j][3] - b[j][d] * a[i][3]);
        }

        for (int d = 0; d < 3; ++d) {
            if (!nurbs_interval::finite(coefficient[d]))
                return false;

            bounds[d] = k == 0 ? coefficient[d]
                : nurbs_interval::interval_hull(bounds[d], coefficient[d]);
        }
    }

    return true;
}

/// Test whether Bernstein difference bounds certify two end-aligned weighted curves within tolerance.
bool coefficients_within(const Pair& pair, double tolerance, bool reverse) {

    const Point point = pair.a.get_cv(0);
    const std::array<double, 3> origin = {point[0], point[1], point[2]};
    const std::array<double, 2> domain_a = {pair.a.domain_start(), pair.a.domain_end()};
    const std::array<double, 2> domain_b = {pair.b.domain_start(), pair.b.domain_end()};
    const std::vector<nurbs_interval::Homogeneous> a = nurbs_interval::curve_controls(
        pair.a,
        domain_a,
        origin
    );
    std::vector<nurbs_interval::Homogeneous> b = nurbs_interval::curve_controls(
        pair.b,
        domain_b,
        origin
    );

    if (a.empty() || b.empty())
        return false;

    if (reverse)
        std::reverse(b.begin(), b.end());

    double denominator = 0.0;
    std::array<nurbs_interval::Interval, 3> bounds;

    if (!least_weight_product(a, b, denominator) || !difference_bounds(a, b, bounds))
        return false;

    nurbs_interval::Interval squared;

    for (const nurbs_interval::Interval& coordinate : bounds) {
        const nurbs_interval::Interval distance(nurbs_interval::magnitude(coordinate));
        squared = squared + distance * distance;
    }

    const nurbs_interval::Interval reach(tolerance);
    const nurbs_interval::Interval weight(denominator);
    const nurbs_interval::Interval limit = reach * reach * weight * weight;

    return nurbs_interval::finite(squared) && nurbs_interval::finite(limit) &&
        squared.hi <= limit.lo;
}

/// Certify full-domain coincidence directly or by halving up to four levels when bounds overshoot.
bool certified_parameter_range(const Pair& pair, double tolerance, bool reverse) {

    std::vector<std::pair<Pair, int>> stack;
    stack.emplace_back(pair, 0);

    for (int step = 0; step < 64 && !stack.empty(); ++step) {
        const Pair current = std::move(stack.back().first);
        const int depth = stack.back().second;
        stack.pop_back();

        if (coefficients_within(current, tolerance, reverse))
            continue;

        if (depth >= 4)
            return false;

        const double a0 = current.a.domain_start();
        const double a1 = current.a.domain_end();
        const double b0 = current.b.domain_start();
        const double b1 = current.b.domain_end();
        const double middle = 0.5 * (a0 + a1);
        const Point at = current.a.point_at(middle);
        const double split = closest_parameter(current.b, at);

        if (!(middle > a0 && middle < a1) || !(split > b0 && split < b1))
            return false;

        if (xyz(at).distance(current.b.point(split)) > tolerance)
            return false;

        double before_lo = b0;
        double before_hi = split;
        double after_lo = split;
        double after_hi = b1;

        if (reverse) {
            before_lo = split;
            before_hi = b1;
            after_lo = b0;
            after_hi = split;
        }

        stack.emplace_back(
            Pair{interval(current.a, middle, a1), interval(current.b, after_lo, after_hi)},
            depth + 1
        );
        stack.emplace_back(
            Pair{interval(current.a, a0, middle), interval(current.b, before_lo, before_hi)},
            depth + 1
        );
    }

    return stack.empty();
}

/// Whether the range is finite, longer than rounding and inside both domains.
bool range_inside(const Pair& pair, const Overlap& range) {

    if (!std::isfinite(range.a0) || !std::isfinite(range.a1))
        return false;

    if (!std::isfinite(range.b0) || !std::isfinite(range.b1))
        return false;

    if (range.a0 < pair.a.domain_start() || range.a1 > pair.a.domain_end())
        return false;

    if (std::min(range.b0, range.b1) < pair.b.domain_start() ||
        std::max(range.b0, range.b1) > pair.b.domain_end())
        return false;

    return !(
        range.a1 - range.a0 <= epsilon * 32.0 || std::abs(range.b1 - range.b0) <= epsilon * 32.0
    );
}

/// The full domains of a pair as one overlap, the second one backwards when reversed.
Overlap full_range(const Pair& pair, bool reverse) {

    if (reverse)
        return {
            pair.a.domain_start(),
            pair.a.domain_end(),
            pair.b.domain_end(),
            pair.b.domain_start()
        };

    return {pair.a.domain_start(), pair.a.domain_end(), pair.b.domain_start(), pair.b.domain_end()};
}

/// Find a range between endpoint matches that is certified to coincide.
bool certified_clipped_range(const Pair& pair, double tolerance, Overlap& shared) {

    const std::vector<std::pair<double, double>> matches = endpoint_matches(pair, tolerance);

    for (size_t i = 0; i < matches.size(); ++i)
        for (size_t j = matches.size(); j-- > i + 1;) {
            const std::pair<double, double>& start = matches[i];
            const std::pair<double, double>& end = matches[j];
            const Overlap range{start.first, end.first, start.second, end.second};

            if (!range_inside(pair, range))
                continue;

            const bool reverse = range.b1 < range.b0;
            const NurbsCurve a = interval(pair.a, range.a0, range.a1);
            const NurbsCurve b = interval(
                pair.b,
                std::min(range.b0, range.b1),
                std::max(range.b0, range.b1)
            );
            const Pair clipped{a, b};

            if (certified_parameter_range(clipped, tolerance, reverse)) {
                shared = full_range(clipped, reverse);

                return true;
            }
        }

    return false;
}

/// Whether the end controls of clamped curves meet within reach; unclamped curves always pass.
bool ends_meet(const Pair& pair, bool reverse, double reach) {

    if (!pair.a.is_clamped() || !pair.b.is_clamped())
        return true;

    const int last_b = pair.b.cv_count() - 1;
    const Point first = pair.b.get_cv(reverse ? last_b : 0);
    const Point last = pair.b.get_cv(reverse ? 0 : last_b);

    return pair.a.get_cv(0).distance(first) <= reach &&
        pair.a.get_cv(pair.a.cv_count() - 1).distance(last) <= reach;
}

/// A circle fitted through three points of a curve, with the length bounds of its axis.
struct Circle {
    xyz center; // Center.
    xyz axis; // Normal of its plane, about unit length.
    nurbs_interval::Interval axis_length; // Bounds of the axis length.
    double radius; // Radius.
};

/// Bernstein coefficients of a piece's squared radial and axial offsets from a circle.
struct CirclePiece {
    std::vector<nurbs_interval::Interval> radial; // |N - c w|^2 - r^2 w^2.
    std::vector<nurbs_interval::Interval> axial; // (N - c w) . axis.
    std::vector<nurbs_interval::Interval> weight; // w.
};

/// Return the bounds of the square root of a nonnegative interval.
nurbs_interval::Interval root(const nurbs_interval::Interval& value) {

    if (!nurbs_interval::finite(value) || value.lo < 0.0)
        return nurbs_interval::unbounded();

    const double lo = nurbs_interval::next_down(std::sqrt(value.lo));
    const double hi = nurbs_interval::next_up(std::sqrt(value.hi));

    return {lo, hi};
}

/// Return the interval halved exactly.
nurbs_interval::Interval half(const nurbs_interval::Interval& value) {
    return {0.5 * value.lo, 0.5 * value.hi};
}

/// Fit the circle through the ends and the middle of a curve range, false when they are in line.
bool fit_circle(const NurbsCurve& curve, const std::array<double, 2>& range, Circle& circle) {

    const xyz p0 = curve.point(range[0]);
    const xyz p1 = curve.point(0.5 * (range[0] + range[1]));
    const xyz p2 = curve.point(range[1]);
    const xyz u = p1 - p0;
    const xyz v = p2 - p0;
    const xyz w = u.cross(v);
    const double ww = w.dot(w);
    const double scale = std::max(u.dot(u), v.dot(v));

    if (!(ww > scale * scale * 1e-20) || !std::isfinite(ww))
        return false;

    const xyz toward = (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) * (0.5 / ww);
    circle.center = p0 + toward;
    circle.axis = w * (1.0 / std::sqrt(ww));
    circle.radius = std::sqrt(toward.dot(toward));
    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval component(circle.axis[d]);
        squared = squared + component * component;
    }

    circle.axis_length = root(squared);

    return std::isfinite(circle.radius) && circle.radius > 0.0 &&
        nurbs_interval::finite(circle.axis_length) && circle.axis_length.lo > 0.0;
}

/// Return the Bernstein coefficients of the product of two Bernstein polynomials.
std::vector<nurbs_interval::Interval> bernstein_product(
    const std::vector<nurbs_interval::Interval>& p,
    const std::vector<nurbs_interval::Interval>& q
) {

    const int n = static_cast<int>(p.size()) - 1;
    const int m = static_cast<int>(q.size()) - 1;
    std::vector<nurbs_interval::Interval> result(static_cast<size_t>(n + m + 1));

    for (int k = 0; k <= n + m; ++k)
        for (int i = std::max(0, k - m); i <= std::min(n, k); ++i) {
            const nurbs_interval::Interval ways = binomial_bound(n, i) * binomial_bound(m, k - i);
            const nurbs_interval::Interval factor = ways / binomial_bound(n + m, k);
            result[k] = result[k] + factor * (p[i] * q[k - i]);
        }

    return result;
}

/// Build the offset coefficients of a span from its homogeneous controls centered on the circle.
bool circle_piece(
    const std::vector<nurbs_interval::Homogeneous>& controls,
    const Circle& circle,
    CirclePiece& piece
) {

    const size_t count = controls.size();
    piece.weight.assign(count, {});
    piece.axial.assign(count, {});
    piece.radial.assign(2 * count - 1, {});
    std::vector<nurbs_interval::Interval> coordinate(count);

    for (size_t i = 0; i < count; ++i) {
        piece.weight[i] = controls[i][3];

        if (!(piece.weight[i].lo > 0.0) || !nurbs_interval::finite(piece.weight[i]))
            return false;

        for (int d = 0; d < 3; ++d)
            piece.axial[i] = piece.axial[i] +
                nurbs_interval::Interval(circle.axis[d]) * controls[i][d];
    }

    for (int d = 0; d < 3; ++d) {
        for (size_t i = 0; i < count; ++i)
            coordinate[i] = controls[i][d];

        const std::vector<nurbs_interval::Interval> squared = bernstein_product(
            coordinate,
            coordinate
        );

        for (size_t k = 0; k < squared.size(); ++k)
            piece.radial[k] = piece.radial[k] + squared[k];
    }

    const nurbs_interval::Interval radius(circle.radius);
    const std::vector<nurbs_interval::Interval> weights = bernstein_product(
        piece.weight,
        piece.weight
    );

    for (size_t k = 0; k < weights.size(); ++k) {
        piece.radial[k] = piece.radial[k] - radius * radius * weights[k];

        if (!nurbs_interval::finite(piece.radial[k]))
            return false;
    }

    return true;
}

/// Split Bernstein coefficients at the middle of their interval.
void halve(
    const std::vector<nurbs_interval::Interval>& coefficients,
    std::vector<nurbs_interval::Interval>& left,
    std::vector<nurbs_interval::Interval>& right
) {

    const size_t n = coefficients.size();
    std::vector<nurbs_interval::Interval> row = coefficients;
    left.resize(n);
    right.resize(n);

    for (size_t level = 0; level < n; ++level) {
        left[level] = row[0];
        right[n - 1 - level] = row[n - 1 - level];

        for (size_t i = 0; i + 1 < n - level; ++i)
            row[i] = half(row[i] + row[i + 1]);
    }
}

/// The extreme coefficient bounds of a piece.
struct PieceBounds {
    double radial_lo; // Least lower bound of the radial coefficients.
    double radial_hi; // Greatest upper bound of the radial coefficients.
    double axial_lo; // Least lower bound of the axial coefficients.
    double axial_hi; // Greatest upper bound of the axial coefficients.
    double weight_lo; // Least weight.
    double weight_hi; // Greatest weight.
};

PieceBounds piece_bounds(const CirclePiece& piece) {

    const double infinity = std::numeric_limits<double>::infinity();
    PieceBounds bounds{infinity, -infinity, infinity, -infinity, infinity, -infinity};

    for (const nurbs_interval::Interval& c : piece.radial) {
        bounds.radial_lo = std::min(bounds.radial_lo, c.lo);
        bounds.radial_hi = std::max(bounds.radial_hi, c.hi);
    }

    for (const nurbs_interval::Interval& c : piece.axial) {
        bounds.axial_lo = std::min(bounds.axial_lo, c.lo);
        bounds.axial_hi = std::max(bounds.axial_hi, c.hi);
    }

    for (const nurbs_interval::Interval& c : piece.weight) {
        bounds.weight_lo = std::min(bounds.weight_lo, c.lo);
        bounds.weight_hi = std::max(bounds.weight_hi, c.hi);
    }

    return bounds;
}

/// Return a certified upper bound of the distance of every point of the piece from the circle.
double offset_bound(const PieceBounds& bounds, const Circle& circle) {

    const double radial = std::max(std::abs(bounds.radial_lo), std::abs(bounds.radial_hi));
    const double axial = std::max(std::abs(bounds.axial_lo), std::abs(bounds.axial_hi));
    const nurbs_interval::Interval weight(bounds.weight_lo);
    const nurbs_interval::Interval height = nurbs_interval::Interval(axial) /
        (weight * nurbs_interval::Interval(circle.axis_length.lo));
    const nurbs_interval::Interval squares = nurbs_interval::Interval(radial) / (weight * weight) +
        height * height;
    const nurbs_interval::Interval radius(circle.radius);
    const nurbs_interval::Interval offset = squares / radius + height;

    if (!nurbs_interval::finite(offset))
        return std::numeric_limits<double>::infinity();

    return offset.hi;
}

/// Return whether the piece certainly keeps farther from the circle than the limit somewhere.
bool piece_off(const PieceBounds& bounds, const Circle& circle, double limit) {

    const double axial = std::max(std::abs(bounds.axial_lo), std::abs(bounds.axial_hi));
    const double height = axial / (bounds.weight_lo * circle.axis_length.lo);
    const double squared_weight = bounds.weight_hi * bounds.weight_hi;
    const double r = circle.radius;

    if (bounds.radial_lo > 0.0) {
        const double q = bounds.radial_lo / squared_weight - height * height;

        if (q > 0.0 && q / (2.0 * std::sqrt(r * r + q)) > limit)
            return true;
    }

    if (bounds.radial_hi < 0.0 && -bounds.radial_hi / squared_weight / (2.0 * r) > limit)
        return true;

    if (bounds.axial_lo > 0.0 || bounds.axial_hi < 0.0) {
        const double least = std::min(std::abs(bounds.axial_lo), std::abs(bounds.axial_hi));

        return least / (bounds.weight_hi * circle.axis_length.hi) > limit;
    }

    return false;
}

/// Certify by halving that the span stays within the limit of the circle, with the bound reached.
bool on_circle(
    const std::vector<nurbs_interval::Homogeneous>& controls,
    const Circle& circle,
    double limit,
    double& offset
) {

    CirclePiece whole;

    if (!circle_piece(controls, circle, whole))
        return false;

    std::vector<CirclePiece> work;
    work.push_back(std::move(whole));
    offset = 0.0;

    for (size_t pieces = 0; !work.empty(); ++pieces) {
        if (pieces >= circle_pieces)
            return false;

        const CirclePiece piece = std::move(work.back());
        work.pop_back();
        const PieceBounds bounds = piece_bounds(piece);
        const double bound = offset_bound(bounds, circle);

        if (bound <= limit) {
            offset = std::max(offset, bound);
            continue;
        }

        if (piece_off(bounds, circle, limit))
            return false;

        CirclePiece left;
        CirclePiece right;
        halve(piece.radial, left.radial, right.radial);
        halve(piece.axial, left.axial, right.axial);
        halve(piece.weight, left.weight, right.weight);
        work.push_back(std::move(left));
        work.push_back(std::move(right));
    }

    return true;
}

/// Return the bounds of the angle of a centered control about the axis, false near it or the seam.
bool control_angle(
    const nurbs_interval::Homogeneous& control,
    const xyz& first,
    const xyz& second,
    nurbs_interval::Interval& angle
) {

    nurbs_interval::Interval u;
    nurbs_interval::Interval v;

    for (int d = 0; d < 3; ++d) {
        u = u + nurbs_interval::Interval(first[d]) * control[d];
        v = v + nurbs_interval::Interval(second[d]) * control[d];
    }

    u = u / control[3];
    v = v / control[3];

    if (!nurbs_interval::finite(u) || !nurbs_interval::finite(v))
        return false;

    if (u.lo <= 0.0 && u.hi >= 0.0 && v.lo <= 0.0 && v.hi >= 0.0)
        return false;

    angle = {std::atan2(v.lo, u.lo), std::atan2(v.lo, u.lo)};

    for (const double y : {v.lo, v.hi})
        for (const double x : {u.lo, u.hi})
            angle = nurbs_interval::interval_hull(angle, std::atan2(y, x));

    angle = {angle.lo - angle_slack, angle.hi + angle_slack};

    return angle.lo > -2.5 && angle.hi < 2.5;
}

/// The angles a span surely sweeps and may at most sweep about the circle's axis.
struct Sweep {
    nurbs_interval::Interval sure; // Angles between the ends, surely swept.
    nurbs_interval::Interval most; // Angles of every control, the most swept.
};

/// Bound the sweep of a span from its centered controls, false when they reach around the axis.
bool sweep(
    const std::vector<nurbs_interval::Homogeneous>& controls,
    const xyz& first,
    const xyz& second,
    Sweep& result
) {

    nurbs_interval::Interval start;
    nurbs_interval::Interval end;

    for (size_t i = 0; i < controls.size(); ++i) {
        nurbs_interval::Interval angle;

        if (!control_angle(
            controls[i],
            first,
            second,
            angle
        ))
            return false;

        if (i == 0) {
            start = angle;
            result.most = angle;
        }

        end = angle;
        result.most = nurbs_interval::interval_hull(result.most, angle);
    }

    result.sure = {std::min(start.hi, end.hi), std::max(start.lo, end.lo)};

    return result.most.hi - result.most.lo < 3.1;
}

/// Return the frame of the circle's plane whose first axis points at a curve point.
bool circle_frame(
    const NurbsCurve& curve,
    const std::array<double, 2>& range,
    const Circle& circle,
    xyz& first,
    xyz& second
) {

    const xyz middle = curve.point(0.5 * (range[0] + range[1])) - circle.center;
    first = middle - circle.axis * (middle.dot(circle.axis) / circle.axis.dot(circle.axis));
    const double length = std::sqrt(first.dot(first));

    if (!(length > 0.5 * circle.radius))
        return false;

    first = first * (1.0 / length);
    second = circle.axis.cross(first) * (1.0 / circle.axis_length.lo);

    return true;
}

/// Return the angle one span may sweep beyond the other's surely swept angles.
double excursion(const Sweep& a, const Sweep& b) {

    const double beyond = std::max(
        std::max(b.sure.lo - a.most.lo, a.most.hi - b.sure.hi),
        std::max(a.sure.lo - b.most.lo, b.most.hi - a.sure.hi)
    );

    return std::max(0.0, beyond) + 2.0 * angle_slack;
}

/// Bound the chord of the angles either span sweeps beyond the other, false near the axis or seam.
bool sweep_chord(
    const std::vector<nurbs_interval::Homogeneous>& ca,
    const std::vector<nurbs_interval::Homogeneous>& cb,
    const NurbsCurve& b,
    const std::array<double, 2>& on_b,
    const Circle& circle,
    nurbs_interval::Interval& chord
) {

    xyz first;
    xyz second;
    Sweep sweep_a;
    Sweep sweep_b;

    if (!circle_frame(
        b,
        on_b,
        circle,
        first,
        second
    ))
        return false;

    if (!sweep(
        ca,
        first,
        second,
        sweep_a
    ) ||
        !sweep(
            cb,
            first,
            second,
            sweep_b
        ))
        return false;

    const nurbs_interval::Interval beyond(excursion(sweep_a, sweep_b));
    chord = nurbs_interval::Interval(circle.radius) * beyond * nurbs_interval::Interval(1.0 + 1e-9);

    return nurbs_interval::finite(chord);
}

/// Certify that both spans keep so close to the circle that with the chord they stay in tolerance.
bool offsets_fit(
    const std::vector<nurbs_interval::Homogeneous>& ca,
    const std::vector<nurbs_interval::Homogeneous>& cb,
    const Circle& circle,
    const nurbs_interval::Interval& chord,
    double tolerance
) {

    const double room = tolerance - chord.hi;
    double offset_b = 0.0;

    if (!on_circle(
        cb,
        circle,
        0.5 * room,
        offset_b
    ))
        return false;

    double offset_a = 0.0;

    if (!on_circle(
        ca,
        circle,
        room - offset_b,
        offset_a
    ))
        return false;

    const nurbs_interval::Interval gap = nurbs_interval::Interval(offset_a) +
        nurbs_interval::Interval(offset_b) + chord;

    return nurbs_interval::finite(gap) && gap.hi <= tolerance;
}

/// Certify that both ranges lie on the circle and sweep the same angles within the tolerance.
bool coincide(
    const NurbsCurve& a,
    const std::array<double, 2>& on_a,
    const NurbsCurve& b,
    const std::array<double, 2>& on_b,
    const Circle& circle,
    double tolerance
) {

    const std::array<double, 3> origin = {circle.center[0], circle.center[1], circle.center[2]};
    const std::vector<nurbs_interval::Homogeneous> ca = nurbs_interval::curve_controls(
        a,
        on_a,
        origin
    );
    const std::vector<nurbs_interval::Homogeneous> cb = nurbs_interval::curve_controls(
        b,
        on_b,
        origin
    );
    nurbs_interval::Interval chord;

    if (ca.empty() || cb.empty())
        return false;

    if (!sweep_chord(
        ca,
        cb,
        b,
        on_b,
        circle,
        chord
    ))
        return false;

    if (chord.hi >= tolerance)
        return false;

    return offsets_fit(
        ca,
        cb,
        circle,
        chord,
        tolerance
    );
}

/// Return whether nine points of the range all lie within the tolerance of the circle.
bool samples_on_circle(
    const NurbsCurve& curve,
    const std::array<double, 2>& range,
    const Circle& circle,
    double tolerance
) {

    const xyz axis = circle.axis * (1.0 / circle.axis_length.lo);

    for (int i = 0; i <= 8; ++i) {
        const xyz p = curve.point(range[0] + (range[1] - range[0]) * i / 8.0) - circle.center;
        const double height = p.dot(axis);
        const double radial = std::sqrt(std::max(0.0, p.dot(p) - height * height));
        const double slack = epsilon * 64.0 * (p.length() + circle.radius);

        if (!(std::hypot(radial - circle.radius, height) <= tolerance + slack))
            return false;
    }

    return true;
}

/// Certify that a candidate range coincides along a circle fitted to either curve.
bool circle_range(const Pair& pair, const Overlap& range, double tolerance) {

    const std::array<double, 2> on_a = {range.a0, range.a1};
    const std::array<double, 2> on_b = {
        std::min(range.b0, range.b1),
        std::max(range.b0, range.b1)
    };
    Circle circle;

    if (fit_circle(pair.b, on_b, circle) &&
        samples_on_circle(
            pair.a,
            on_a,
            circle,
            tolerance
        ) &&
        coincide(
            pair.a,
            on_a,
            pair.b,
            on_b,
            circle,
            tolerance
        ))
        return true;

    return fit_circle(pair.a, on_a, circle) &&
        samples_on_circle(
            pair.b,
            on_b,
            circle,
            tolerance
        ) &&
        coincide(
            pair.a,
            on_a,
            pair.b,
            on_b,
            circle,
            tolerance
        );
}

/// Find a range between endpoint matches that is certified to coincide along a circle.
bool circle_overlap(const Pair& pair, double tolerance, Overlap& shared) {

    const std::vector<std::pair<double, double>> matches = endpoint_matches(pair, tolerance);

    for (size_t i = 0; i < matches.size(); ++i)
        for (size_t j = matches.size(); j-- > i + 1;) {
            const Overlap range{
                matches[i].first,
                matches[j].first,
                matches[i].second,
                matches[j].second
            };

            if (!range_inside(pair, range))
                continue;

            if (circle_range(pair, range, tolerance)) {
                shared = range;

                return true;
            }
        }

    return false;
}

bool process(
    const Pair& pair,
    double tolerance,
    size_t& budget,
    Result& result
) {

    const Bounds a(pair.a);
    const Bounds b(pair.b);

    if (!a.overlaps(b, tolerance))
        return true;

    const double proof = std::max(
        tolerance * 1e-5,
        epsilon * 32.0 * std::max(a.magnitude(), b.magnitude())
    );
    Overlap shared{};

    if (!overlap(pair, proof, shared)) {
        const double reach = tolerance + epsilon * 1024.0 * std::max(a.magnitude(), b.magnitude());

        for (bool reverse : {false, true})
            if (ends_meet(pair, reverse, reach) &&
                certified_parameter_range(pair, tolerance, reverse)) {
                result.overlaps.push_back(full_range(pair, reverse));

                return true;
            }

        if (!certified_clipped_range(pair, tolerance, shared) &&
            !overlap(pair, tolerance, shared) && !circle_overlap(pair, tolerance, shared))
            return isolated(
                pair,
                tolerance,
                budget,
                result
            );
    }

    result.overlaps.push_back(shared);
    std::vector<Pair> work;
    remaining_pairs(pair, shared, work);

    for (const Pair& piece : work)
        if (!isolated(
            piece,
            tolerance,
            budget,
            result
        ))
            return false;

    return true;
}

/// Outward bounds of one span, taken when first asked for.
struct SpanBounds {
    nurbs_interval::CurveBounds box; // The bounds.
    bool valid; // The bounds could be taken.
    bool known; // The bounds were asked for.
};

/// The box of the controls active on each span, which holds the span.
std::vector<Bounds> span_hulls(const NurbsCurve& curve, const std::vector<double>& knots) {

    std::vector<Bounds> result;

    for (size_t i = 1; i < knots.size(); ++i) {
        const double middle = std::midpoint(knots[i - 1], knots[i]);
        const int first = nurbsknot::find_span(
            curve.order(),
            curve.cv_count(),
            curve.m_nurbsknot,
            middle
        );
        result.emplace_back(curve, first, curve.order());
    }

    return result;
}

/// The outward bounds of one span, taken when first asked for.
const SpanBounds& span_bounds(
    std::vector<SpanBounds>& spans,
    const NurbsCurve& curve,
    const std::vector<double>& knots,
    size_t i
) {

    SpanBounds& span = spans[i - 1];

    if (!span.known) {
        span = {{}, false, true};
        span.valid = nurbs_interval::curve_bounds(
            curve,
            {knots[i - 1], knots[i]},
            {0, 0, 0},
            span.box
        );
    }

    return span;
}

bool separated(const SpanBounds& a, const SpanBounds& b, double tolerance) {

    if (!a.valid || !b.valid)
        return false;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval gap = a.box.point[d] - b.box.point[d];

        if (gap.lo > tolerance || gap.hi < -tolerance)
            return true;
    }

    return false;
}

bool hit_less(const Hit& a, const Hit& b) {
    return a.a < b.a || (a.a == b.a && a.b < b.b);
}

bool overlap_less(const Overlap& a, const Overlap& b) {
    return a.a0 < b.a0 || (a.a0 == b.a0 && a.b0 < b.b0);
}

void merge_overlaps(Result& result) {

    std::sort(result.overlaps.begin(), result.overlaps.end(), overlap_less);
    std::vector<Overlap> merged;

    for (const Overlap& overlap : result.overlaps) {
        if (!merged.empty()) {
            Overlap& last = merged.back();
            const bool aligned = (last.b1 - last.b0) * (overlap.b1 - overlap.b0) > 0.0;

            if (aligned && std::abs(last.a1 - overlap.a0) <= epsilon * 256.0 &&
                std::abs(last.b1 - overlap.b0) <= epsilon * 256.0) {
                last.a1 = overlap.a1;
                last.b1 = overlap.b1;
                continue;
            }
        }

        merged.push_back(overlap);
    }

    result.overlaps = std::move(merged);
}

void map_result(const NurbsCurve& a, const NurbsCurve& b, Result& result) {

    const double a0 = a.domain_start();
    const double b0 = b.domain_start();
    const double a1 = a.domain_end();
    const double b1 = b.domain_end();
    const double da = a1 - a0;
    const double db = b1 - b0;
    std::sort(result.points.begin(), result.points.end(), hit_less);
    merge_overlaps(result);
    std::vector<Hit> points;

    for (Hit hit : result.points) {
        bool covered = false;

        for (const Overlap& shared : result.overlaps)
            if (hit.a >= shared.a0 - epsilon * 256.0 && hit.a <= shared.a1 + epsilon * 256.0 &&
                hit.b >= std::min(shared.b0, shared.b1) - epsilon * 256.0 &&
                hit.b <= std::max(shared.b0, shared.b1) + epsilon * 256.0)
                covered = true;

        if (covered)
            continue;

        hit.a = std::clamp(a0 + hit.a * da, a0, a1);
        hit.b = std::clamp(b0 + hit.b * db, b0, b1);
        points.push_back(hit);
    }

    result.points = std::move(points);

    for (Overlap& shared : result.overlaps) {
        shared.a0 = std::clamp(a0 + shared.a0 * da, a0, a1);
        shared.a1 = std::clamp(a0 + shared.a1 * da, a0, a1);
        shared.b0 = std::clamp(b0 + shared.b0 * db, b0, b1);
        shared.b1 = std::clamp(b0 + shared.b1 * db, b0, b1);
    }
}

/// Append the inputs of a resolution failure to the file named by LAIKA_CC_GUARD_FAILURE.
void capture_guard_failure(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance,
    const std::string& failure
) {

    const char* path = std::getenv("LAIKA_CC_GUARD_FAILURE");

    if (!path || !*path)
        return;

    const Bounds first(a);
    const Bounds second(b);
    const double magnitude = std::max(first.magnitude(), second.magnitude());

    try {
        std::ofstream output(path, std::ios::app);

        if (!output)
            throw std::runtime_error("cannot open capture file");

        const nlohmann::ordered_json saved = {
            {"stage", "curve_intersection_input_guard"},
            {"failure", failure},
            {"uv_tolerance", tolerance},
            {"section_pcurve", a.jsondump()},
            {"boundary_pcurve", b.jsondump()},
            {"first_size", first.size()},
            {"second_size", second.size()},
            {"first_magnitude", first.magnitude()},
            {"second_magnitude", second.magnitude()},
            {"coordinate_resolution", epsilon * 32.0 * magnitude}
        };
        output << saved.dump() << '\n';

        if (!output)
            throw std::runtime_error("cannot write capture record");

        output.flush();

        if (!output)
            throw std::runtime_error("cannot flush capture file");

        output.close();

        if (output.fail())
            throw std::runtime_error("cannot close capture file");
    } catch (const std::exception& error) {
        std::cerr << "Curve intersection guard capture failed: " << error.what() << '\n';
    } catch (...) {
        std::cerr << "Curve intersection guard capture failed: unknown error\n";
    }
}

/// Intersect every pair of spans whose boxes meet, both curves on the domain [0, 1].
void intersect_spans(
    const NurbsCurve& first,
    const NurbsCurve& second,
    double tolerance,
    double magnitude,
    Result& result
) {

    const std::vector<double> av = first.get_span_vector();
    const std::vector<double> bv = second.get_span_vector();
    const std::vector<Bounds> ha = span_hulls(first, av);
    const std::vector<Bounds> hb = span_hulls(second, bv);
    const double reach = tolerance + epsilon * 1048576.0 * magnitude;
    std::vector<SpanBounds> ab(ha.size(), SpanBounds{});
    std::vector<SpanBounds> bb(hb.size(), SpanBounds{});
    size_t budget = 0;

    for (size_t i = 1; i < av.size() && result.complete; ++i)
        for (size_t j = 1; j < bv.size() && result.complete; ++j) {
            if (!ha[i - 1].overlaps(hb[j - 1], reach))
                continue;

            const SpanBounds& bounds_i = span_bounds(
                ab,
                first,
                av,
                i
            );
            const SpanBounds& bounds_j = span_bounds(
                bb,
                second,
                bv,
                j
            );

            if (separated(bounds_i, bounds_j, tolerance))
                continue;

            const Pair pair{interval(first, av[i - 1], av[i]), interval(second, bv[j - 1], bv[j])};
            result.complete = budget++ < work_limit &&
                process(
                    pair,
                    tolerance,
                    budget,
                    result
                );
        }
}

Result intersect_once(const NurbsCurve& a, const NurbsCurve& b, double tolerance) {

    if (!std::isfinite(tolerance) || tolerance <= 0.0 || !a.is_valid() || !b.is_valid())
        throw std::invalid_argument(
            "Curve intersection requires valid curves and a positive finite tolerance"
        );

    Result result;

    if (!finite_positive(a) || !finite_positive(b)) {
        result.complete = false;
        result
            .failure = "Curve intersection requires finite controls and positive rational weights";

        return result;
    }

    const Bounds bounds_a(a);
    const Bounds bounds_b(b);
    const double magnitude = std::max(bounds_a.magnitude(), bounds_b.magnitude());

    if (bounds_a.size() == 0.0 || bounds_b.size() == 0.0 ||
        epsilon * 32.0 * magnitude > tolerance) {
        if (bounds_a.size() > 0.0 && bounds_b.size() > 0.0 && certified_disjoint(a, b, tolerance))
            return result;

        result.complete = false;
        result.failure =
            "Curve intersection has a constant input or tolerance below coordinate resolution";
        capture_guard_failure(
            a,
            b,
            tolerance,
            result.failure
        );

        return result;
    }

    NurbsCurve first = a;
    NurbsCurve second = b;

    if (!first.set_domain(0.0, 1.0) || !second.set_domain(0.0, 1.0))
        throw std::runtime_error("Curve intersection could not normalize parameter domains");

    intersect_spans(
        first,
        second,
        tolerance,
        magnitude,
        result
    );

    if (!result.complete && result.failure.empty())
        result.failure =
            "Curve intersection exceeded its subdivision or floating-point resolution limit";

    map_result(a, b, result);

    return result;
}

/// A straight curve of two points.
struct Segment {
    std::array<double, 3> p0; // Start point.
    std::array<double, 3> p1; // End point.
    double t0; // Domain start.
    double t1; // Domain end.
};

/// Two straight curves with the distances of each end to the other one.
struct SegmentPair {
    Segment a; // First curve.
    Segment b; // Second curve.
    std::array<double, 3> u; // Direction of the first curve.
    std::array<double, 3> v; // Direction of the second curve.
    std::array<double, 3> c; // Normal to both directions.
    double cc; // Squared length of the normal.
    double la; // Length of the first curve.
    double lb; // Length of the second curve.
    double sine; // Sine of the angle between the directions.
    double band; // Rounding of a coordinate.
    std::array<std::pair<double, double>, 4> ends; // Fractions on both curves at each end.
    std::array<double, 4> off; // Distance of each of these ends from the other curve.
};

std::array<double, 3> difference(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double product(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

std::array<double, 3> normal(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

std::array<double, 3> along(const Segment& s, double t) {
    return {
        std::lerp(s.p0[0], s.p1[0], t),
        std::lerp(s.p0[1], s.p1[1], t),
        std::lerp(s.p0[2], s.p1[2], t)
    };
}

double apart(const std::array<double, 3>& a, const std::array<double, 3>& b) {

    const std::array<double, 3> d = difference(a, b);

    return std::sqrt(product(d, d));
}

/// Read a valid curve of two control points on one span, without weights or with equal ones.
bool straight(const NurbsCurve& curve, Segment& s) {

    if (curve.m_order != 2 || curve.m_cv_count != 2 || curve.m_dim < 2 || curve.m_dim > 3 ||
        curve.m_nurbsknot.size() != 2 || curve.m_cv_stride < curve.cv_size() ||
        static_cast<int>(curve.m_cv.size()) < curve.m_cv_stride + curve.cv_size())
        return false;

    s.t0 = curve.m_nurbsknot[0];
    s.t1 = curve.m_nurbsknot[1];

    if (!std::isfinite(s.t0) || !std::isfinite(s.t1) || !(s.t0 < s.t1))
        return false;

    for (const double value : curve.m_cv)
        if (!std::isfinite(value))
            return false;

    const double* a = &curve.m_cv[0];
    const double* b = &curve.m_cv[curve.m_cv_stride];
    const double weight = curve.m_is_rat ? a[curve.m_dim] : 1.0;

    if (curve.m_is_rat && (!(weight > 0.0) || b[curve.m_dim] != weight))
        return false;

    for (int d = 0; d < 3; ++d) {
        s.p0[d] = d < curve.m_dim ? a[d] / weight : 0.0;
        s.p1[d] = d < curve.m_dim ? b[d] / weight : 0.0;
    }

    return true;
}

/// Curve parameter at a fraction of the segment.
double segment_parameter(const Segment& s, double t) {
    return std::clamp(s.t0 + t * (s.t1 - s.t0), s.t0, s.t1);
}

/// Distance of a point from a segment, with the fraction of its foot.
double segment_foot(
    const Segment& s,
    const std::array<double, 3>& d,
    double dd,
    const std::array<double, 3>& p,
    double& t
) {

    t = std::clamp(product(difference(p, s.p0), d) / dd, 0.0, 1.0);

    return apart(p, along(s, t));
}

/// Measure two straight curves, false when either is not straight or too short for the tolerance.
bool segment_pair(
    const NurbsCurve& first,
    const NurbsCurve& second,
    double tolerance,
    SegmentPair& pair
) {

    Segment& a = pair.a;
    Segment& b = pair.b;

    if (!std::isfinite(tolerance) || tolerance <= 0.0 || !straight(first, a) ||
        !straight(second, b))
        return false;

    double magnitude = 0.0;

    for (const std::array<double, 3>* point : {&a.p0, &a.p1, &b.p0, &b.p1})
        for (const double value : *point)
            magnitude = std::max(magnitude, std::abs(value));

    pair.band = epsilon * 16.0 * magnitude;
    pair.u = difference(a.p1, a.p0);
    pair.v = difference(b.p1, b.p0);
    const double uu = product(pair.u, pair.u);
    const double vv = product(pair.v, pair.v);
    pair.la = std::sqrt(uu);
    pair.lb = std::sqrt(vv);

    if (tolerance < pair.band * 16.0 || !(std::min(pair.la, pair.lb) >= tolerance * 64.0))
        return false;

    pair.ends[0].first = 0.0;
    pair.ends[1].first = 1.0;
    pair.ends[2].second = 0.0;
    pair.ends[3].second = 1.0;
    pair.off[0] = segment_foot(
        b,
        pair.v,
        vv,
        a.p0,
        pair.ends[0].second
    );
    pair.off[1] = segment_foot(
        b,
        pair.v,
        vv,
        a.p1,
        pair.ends[1].second
    );
    pair.off[2] = segment_foot(
        a,
        pair.u,
        uu,
        b.p0,
        pair.ends[2].first
    );
    pair.off[3] = segment_foot(
        a,
        pair.u,
        uu,
        b.p1,
        pair.ends[3].first
    );
    pair.c = normal(pair.u, pair.v);
    pair.cc = product(pair.c, pair.c);
    pair.sine = std::sqrt(pair.cc / (uu * vv));

    return true;
}

/// Add the point halfway between the two segments at these fractions.
void add_segment_hit(
    const SegmentPair& pair,
    double ta,
    double tb,
    bool tangent,
    Result& result
) {

    const std::array<double, 3> pa = along(pair.a, ta);
    const std::array<double, 3> pb = along(pair.b, tb);
    const double x = pa[0] + (pb[0] - pa[0]) * 0.5;
    const double y = pa[1] + (pb[1] - pa[1]) * 0.5;
    const double z = pa[2] + (pb[2] - pa[2]) * 0.5;
    const double a = segment_parameter(pair.a, ta);
    const double b = segment_parameter(pair.b, tb);
    result.points.push_back({Point(x, y, z), a, b, tangent});
}

/// Comparisons that remember whether rounding could have changed one of them.
struct Decisions {
    bool clear = true; // No value so far lay within its slack of the threshold.

    bool within(double value, double threshold, double slack) {

        clear = clear && std::abs(value - threshold) > slack;

        return value <= threshold;
    }
};

/// Move the fractions of a crossing to the shared or own ends next to it, as add_hit does.
void snap_segment_ends(
    const SegmentPair& pair,
    double tolerance,
    double& ta,
    double& tb,
    Decisions& decisions
) {

    const Segment& a = pair.a;
    const Segment& b = pair.b;
    const double band = pair.band;

    for (const double ea : {0.0, 1.0})
        for (const double eb : {0.0, 1.0})
            if (decisions.within(apart(along(a, ea), along(b, eb)), tolerance, band) &&
                decisions.within(apart(along(a, ta), along(a, ea)), tolerance * 4.0, band) &&
                decisions.within(apart(along(b, tb), along(b, eb)), tolerance * 4.0, band)) {
                ta = ea;
                tb = eb;
            }

    for (const double end : {0.0, 1.0})
        if (decisions.within(apart(along(a, ta), along(a, end)), band * 4.0, band * 0.25))
            ta = end;

    for (const double end : {0.0, 1.0})
        if (decisions.within(apart(along(b, tb), along(b, end)), band * 4.0, band * 0.25))
            tb = end;
}

/// Whether two ends more than a rounding apart lie on the other segment and may start an overlap.
bool two_ends_near(const SegmentPair& pair, double limit) {

    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            if (pair.off[i] <= limit && pair.off[j] <= limit &&
                std::abs(pair.ends[i].first - pair.ends[j].first) > epsilon * 16.0 &&
                std::abs(pair.ends[i].second - pair.ends[j].second) > epsilon * 16.0)
                return true;

    return false;
}

/// Intersect segments at an angle, false when rounding could change a decision.
bool crossing_segments(
    const SegmentPair& pair,
    double tolerance,
    double nearest,
    Result& result
) {

    const double limit = tolerance + pair.band;
    const std::array<double, 3> w = difference(pair.b.p0, pair.a.p0);
    const double s = product(normal(w, pair.v), pair.c) / pair.cc;
    const double t = product(normal(w, pair.u), pair.c) / pair.cc;
    const bool inside = s >= 0.0 && s <= 1.0 && t >= 0.0 && t <= 1.0;
    double distance = nearest;

    if (inside)
        distance = std::min(nearest, std::abs(product(w, pair.c)) / std::sqrt(pair.cc));

    if (distance > limit)
        return true;

    if (two_ends_near(pair, limit) || (!inside && pair.cc < 1e-13))
        return false;

    double ta = std::clamp(s, 0.0, 1.0);
    double tb = std::clamp(t, 0.0, 1.0);
    Decisions decisions;
    snap_segment_ends(
        pair,
        tolerance,
        ta,
        tb,
        decisions
    );
    const double gap = apart(along(pair.a, ta), along(pair.b, tb));
    const bool met = decisions.within(gap, tolerance, pair.band);

    if (!decisions.clear)
        return false;

    if (met)
        add_segment_hit(
            pair,
            ta,
            tb,
            false,
            result
        );

    return true;
}

/// Sort the ends on the other segment to the front, false when one is neither on nor clear.
bool ends_on_segments(
    const SegmentPair& pair,
    double limit,
    std::array<std::pair<double, double>, 4>& ends,
    int& count
) {

    for (int i = 0; i < 4; ++i) {
        if (pair.off[i] > pair.band && pair.off[i] <= limit)
            return false;

        if (pair.off[i] <= pair.band)
            ends[count++] = pair.ends[i];
    }

    if (count == 0)
        return false;

    std::fill(ends.begin() + count, ends.end(), std::pair<double, double>{2.0, 2.0});
    std::sort(ends.begin(), ends.end());

    return true;
}

/// Whether a range is long enough and no fraction lies next to an end without being it.
bool range_clear(const Overlap& range, double length, double tolerance) {

    for (const double t : {range.a0, range.a1, range.b0, range.b1})
        if (t != 0.0 && t != 1.0 && (t < 1e-9 || t > 1.0 - 1e-9))
            return false;

    if (range.a1 - range.a0 < 1e-9 || std::abs(range.b1 - range.b0) < 1e-9)
        return false;

    return !((range.a1 - range.a0) * length < tolerance * 64.0);
}

/// Intersect parallel segments in an overlap or a shared end, false when neither is clear.
bool parallel_segments(const SegmentPair& pair, double tolerance, Result& result) {

    std::array<std::pair<double, double>, 4> ends{};
    int count = 0;

    if (!ends_on_segments(
        pair,
        tolerance + pair.band,
        ends,
        count
    ))
        return false;

    for (int i = 0; i < count; ++i)
        for (int j = count; j-- > i + 1;) {
            const Overlap range{ends[i].first, ends[j].first, ends[i].second, ends[j].second};

            if (range.a1 - range.a0 <= epsilon * 16.0 ||
                std::abs(range.b1 - range.b0) <= epsilon * 16.0)
                continue;

            if (!range_clear(range, pair.la, tolerance))
                return false;

            const double a0 = segment_parameter(pair.a, range.a0);
            const double a1 = segment_parameter(pair.a, range.a1);
            const double b0 = segment_parameter(pair.b, range.b0);
            const double b1 = segment_parameter(pair.b, range.b1);
            result.overlaps.push_back({a0, a1, b0, b1});

            return true;
        }

    const double ea = std::round(ends[0].first);
    const double eb = std::round(ends[0].second);

    for (int i = 0; i < count; ++i)
        if (std::abs(ends[i].first - ea) > epsilon * 16.0 ||
            std::abs(ends[i].second - eb) > epsilon * 16.0)
            return false;

    add_segment_hit(
        pair,
        ea,
        eb,
        true,
        result
    );

    return true;
}

/// Intersect two straight curves in closed form, false for a pair near a threshold.
bool straight_pair(
    const NurbsCurve& first,
    const NurbsCurve& second,
    double tolerance,
    Result& result
) {

    SegmentPair pair{};

    if (!segment_pair(
        first,
        second,
        tolerance,
        pair
    ))
        return false;

    const double nearest = *std::min_element(pair.off.begin(), pair.off.end());

    if (pair.sine >= 1e-3)
        return crossing_segments(
            pair,
            tolerance,
            nearest,
            result
        );

    if (nearest - std::min(pair.la, pair.lb) * pair.sine > tolerance + pair.band)
        return true;

    if (pair.sine * std::max(pair.la, pair.lb) > pair.band)
        return false;

    return parallel_segments(pair, tolerance, result);
}

/// Whether each end is a knot or farther than near from the knots around it.
bool ends_clear(
    const std::vector<double>& knots,
    double first,
    double last,
    double near
) {

    for (const double t : {first, last}) {
        const std::vector<double>::const_iterator above = std::lower_bound(
            knots.begin(),
            knots.end(),
            t
        );

        if (*above != t && (*above - t <= near || t - *(above - 1) <= near))
            return false;
    }

    return true;
}

/// Knot range of the spans holding both ends, one span wider on each side that has one.
bool knot_range(
    const NurbsCurve& curve,
    double first,
    double last,
    int& lo,
    int& hi
) {

    const int p = curve.degree();
    const int n = curve.cv_count();
    const std::vector<double>& knots = curve.m_nurbsknot;
    lo = static_cast<int>(std::upper_bound(knots.begin(), knots.end(), first) - knots.begin());
    hi = static_cast<int>(std::lower_bound(knots.begin(), knots.end(), last) - knots.begin());

    if (lo < p || hi > n - 1 || lo > hi)
        return false;

    if (lo > p)
        --lo;

    while (lo > p && !(knots[lo - 1] < knots[lo]))
        --lo;

    if (hi < n - 1)
        ++hi;

    while (hi < n - 1 && !(knots[hi - 1] < knots[hi]))
        ++hi;

    return true;
}

/// Whether two controls differ by more than trim allows in a closed loop of knots.
bool controls_differ(const NurbsCurve& curve, int a, int b) {

    for (int d = 0; d < curve.cv_size(); ++d)
        if (std::abs(curve.cv(a)[d] - curve.cv(b)[d]) > 1e-9)
            return true;

    return false;
}

}

bool trim_piece(
    const NurbsCurve& curve,
    double first,
    double last,
    NurbsCurve& piece
) {

    const int p = curve.degree();
    const int n = curve.cv_count();
    const std::vector<double>& knots = curve.m_nurbsknot;

    if (n <= curve.order() || !curve.is_valid() || !(first < last))
        return false;

    if (knots.front() != knots[p - 1] || knots[n - 1] != knots.back() || first < knots.front() ||
        last > knots.back())
        return false;

    const double length = knots.back() - knots.front();
    const double near = 4.0 * epsilon *
        std::max({std::abs(knots.front()), std::abs(knots.back()), length});

    if (!(last - first > near) ||
        !ends_clear(
            knots,
            first,
            last,
            near
        ))
        return false;

    int lo = 0;
    int hi = 0;

    if (!knot_range(
        curve,
        first,
        last,
        lo,
        hi
    ))
        return false;

    const int count = hi - lo + p + 1;

    if (count == n)
        return false;

    for (int i = lo - p + 1; i < hi + p; ++i)
        if (knots[i] > knots[i - 1] && knots[i] - knots[i - 1] <= near)
            return false;

    if (p > 1 && !controls_differ(curve, 0, n - p))
        return false;

    if (p > 1 && count >= 2 * p && !controls_differ(curve, lo - p, hi - p + 1))
        return false;

    const size_t controls_end = std::min<size_t>((hi + 1) * curve.m_cv_stride, curve.m_cv.size());
    piece = curve;
    piece.m_cv_count = count;
    piece.m_nurbsknot.assign(knots.begin() + lo - p, knots.begin() + hi + p);
    piece.m_cv.assign(
        curve.m_cv.begin() + (lo - p) * curve.m_cv_stride,
        curve.m_cv.begin() + controls_end
    );

    return piece.trim(first, last);
}

Result intersect(const NurbsCurve& a, const NurbsCurve& b, double tolerance) {

    Result straight_result;

    if (straight_pair(
        a,
        b,
        tolerance,
        straight_result
    ))
        return straight_result;

    nurbs_memo::Scope* memo = nurbs_memo::Scope::active;

    if (!memo)
        return intersect_once(a, b, tolerance);

    std::string key;
    nurbs_memo::add(key, a);
    nurbs_memo::add(key, b);
    nurbs_memo::add(key, &tolerance, 1);
    const auto found = memo->curve_pairs.find(key);

    if (found != memo->curve_pairs.end())
        return found->second;

    Result result = intersect_once(a, b, tolerance);

    if (result.complete)
        memo->curve_pairs.emplace(std::move(key), result);

    return result;
}

}
