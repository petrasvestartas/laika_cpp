#include "nurbscurve.h"
#include "nurbs_offset.h"
#include "closest.h"
#include "nurbscurve.pb.h"
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace laika_cpp {

constexpr double SQRT_EPSILON = 1.490116119385e-8;

constexpr double GL_X[10] = {
    -0.9739065285171717,
    -0.8650633666889845,
    -0.6794095682990244,
    -0.4333953941292472,
    -0.1488743389816312,
    0.1488743389816312,
    0.4333953941292472,
    0.6794095682990244,
    0.8650633666889845,
    0.9739065285171717
};

constexpr double GL_W[10] = {
    0.0666713443086881,
    0.1494513491505806,
    0.2190863625159820,
    0.2692667193099963,
    0.2955242247147529,
    0.2955242247147529,
    0.2692667193099963,
    0.2190863625159820,
    0.1494513491505806,
    0.0666713443086881
};

/// Return the parameter slack a domain leaves to rounding.
static double curve_parameter_tolerance(double a, double b) {

    const double reach = std::max({std::abs(a), std::abs(b), std::abs(b - a)});

    return reach * 4.0 * std::numeric_limits<double>::epsilon();
}

/// Return a coordinate of a control, zero past its dimension.
static double coordinate_of(const double* cv, int dimension, int index) {

    if (index < dimension)
        return cv[index];

    return 0.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsCurve::NurbsCurve() {
    initialize();
}

NurbsCurve::NurbsCurve(
    int dimension,
    bool is_rational,
    int order,
    int cv_count
) {

    initialize();
    create(
        dimension,
        is_rational,
        order,
        cv_count
    );
}

NurbsCurve::NurbsCurve(const NurbsCurve& other)
    : name(other.name),
    is_visible(other.is_visible),
    is_locked(other.is_locked),
    width(other.width),
    pointcolors(other.pointcolors),
    linecolors(other.linecolors),
    arrowhead(other.arrowhead),
    m_dim(other.m_dim),
    m_is_rat(other.m_is_rat),
    m_order(other.m_order),
    m_cv_count(other.m_cv_count),
    m_cv_stride(other.m_cv_stride),
    m_nurbsknot(other.m_nurbsknot),
    m_cv(other.m_cv) {
}

NurbsCurve& NurbsCurve::operator=(const NurbsCurve& other) {

    if (this != &other)
        deep_copy_from(other);

    return *this;
}

NurbsCurve::~NurbsCurve() = default;

// ═══════════════════════════════════════════════════════════════════════════
// Static constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsCurve NurbsCurve::create(
    bool periodic,
    int degree,
    const std::vector<Point>& points,
    int dimension,
    double nurbsknot_delta
) {

    NurbsCurve curve;
    const int order = degree + 1;

    if (periodic)
        curve.create_periodic_uniform(
            dimension,
            order,
            points,
            nurbsknot_delta
        );
    else
        curve.create_clamped_uniform(
            dimension,
            order,
            points,
            nurbsknot_delta
        );

    if (!curve.is_valid())
        return curve;

    double length = 0.0;

    if (degree == 1) {
        const int np = static_cast<int>(points.size());

        for (int i = 1; i < np; ++i)
            length += points[i - 1].distance(points[i]);

        if (periodic && np > 1)
            length += points[np - 1].distance(points[0]);
    } else {
        length = curve.length();
    }

    if (length > 0.0)
        curve.set_domain(0.0, length);

    return curve;
}

NurbsCurve NurbsCurve::create_interpolated(
    const std::vector<Point>& points,
    CurveNurbsKnotStyle parameterization,
    CurveInterpStyle end_condition
) {

    const int n = static_cast<int>(points.size());

    if (n < 2)
        return NurbsCurve();

    const bool periodic =
        (parameterization == CurveNurbsKnotStyle::UniformPeriodic ||
        parameterization == CurveNurbsKnotStyle::ChordPeriodic ||
        parameterization == CurveNurbsKnotStyle::ChordSquareRootPeriodic);

    if (periodic && n < 3)
        return NurbsCurve();

    if (n == 2 && !periodic)
        return NurbsCurve::create(false, 1, points);

    if (periodic)
        return create_interpolated_periodic(points, parameterization);

    return create_interpolated_clamped(points, parameterization, end_condition);
}

/// Repeat each distinct knot by its multiplicity.
static std::vector<double> repeated(
    const std::vector<double>& knots,
    const std::vector<int>& mults
) {

    std::vector<double> full;

    for (size_t i = 0; i < knots.size(); i++)
        for (int m = 0; m < mults[i]; m++)
            full.push_back(knots[i]);

    return full;
}

NurbsCurve NurbsCurve::create_from_parameters(
    const std::vector<Point>& points,
    const std::vector<double>& weights,
    const std::vector<double>& knots,
    const std::vector<int>& mults,
    int degree,
    bool periodic
) {

    const int n = static_cast<int>(points.size());
    const int order = degree + 1;

    if (periodic || n < order || static_cast<int>(weights.size()) != n)
        return NurbsCurve();

    if (knots.size() != mults.size() || knots.empty())
        return NurbsCurve();

    bool rational = false;

    for (double w : weights)
        if (std::abs(w - 1.0) > 1e-12)
            rational = true;

    const std::vector<double> full = repeated(knots, mults);
    const int kc = order + n - 2;

    if (static_cast<int>(full.size()) != kc + 2)
        return NurbsCurve();

    NurbsCurve curve;

    if (!curve.create(
        3,
        rational,
        order,
        n
    ))
        return NurbsCurve();

    for (int i = 0; i < kc; i++)
        curve.set_nurbsknot(i, full[i + 1]);

    for (int i = 0; i < n; i++) {
        if (rational) {
            const double w = weights[i];
            curve.set_cv_4d(
                i,
                points[i][0] * w,
                points[i][1] * w,
                points[i][2] * w,
                w
            );
        } else {
            curve.set_cv(i, points[i]);
        }
    }

    return curve;
}

NurbsCurve NurbsCurve::create_fitted(
    const std::vector<Point>& points,
    int num_cvs,
    int degree,
    bool is_periodic
) {

    if (is_periodic)
        return create_fitted_periodic(points, num_cvs, degree);

    return create_fitted_clamped(points, num_cvs, degree);
}

std::vector<NurbsCurve> NurbsCurve::join(const std::vector<NurbsCurve>& curves, double tolerance) {

    std::vector<NurbsCurve> segs;

    for (const NurbsCurve& c : curves)
        if (c.is_valid())
            segs.push_back(c);

    promote_to_3d(segs);

    std::vector<std::vector<NurbsCurve>> chains = chain_segments(segs, tolerance);
    std::vector<NurbsCurve> result;

    for (std::vector<NurbsCurve>& chain : chains)
        join_chain(chain, result);

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Operators
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsCurve::operator==(const NurbsCurve& other) const {

    if (m_dim != other.m_dim || m_is_rat != other.m_is_rat)
        return false;

    if (m_order != other.m_order || m_cv_count != other.m_cv_count)
        return false;

    if (m_cv_stride != other.m_cv_stride)
        return false;

    if (name != other.name)
        return false;

    if (std::abs(width - other.width) > 1e-12)
        return false;

    if (pointcolors != other.pointcolors)
        return false;

    if (linecolors != other.linecolors)
        return false;

    if (arrowhead != other.arrowhead)
        return false;

    if (m_nurbsknot.size() != other.m_nurbsknot.size())
        return false;

    for (size_t i = 0; i < m_nurbsknot.size(); i++)
        if (std::abs(m_nurbsknot[i] - other.m_nurbsknot[i]) > 1e-12)
            return false;

    if (m_cv.size() != other.m_cv.size())
        return false;

    for (size_t i = 0; i < m_cv.size(); i++)
        if (std::abs(m_cv[i] - other.m_cv[i]) > 1e-12)
            return false;

    return true;
}

bool NurbsCurve::operator!=(const NurbsCurve& other) const {
    return !(*this == other);
}

// ═══════════════════════════════════════════════════════════════════════════
// Transformation
// ═══════════════════════════════════════════════════════════════════════════
NurbsCurve NurbsCurve::offset(double distance, const Vector& normal, double tolerance) const {
    return nurbs_offset::curve(
        *this,
        distance,
        normal,
        tolerance
    );
}

bool NurbsCurve::transform(const Xform& xform) {

    for (int i = 0; i < m_cv_count; i++) {
        const Point p = get_cv(i);
        const double x = xform.m[0] * p[0] + xform.m[4] * p[1] + xform.m[8] * p[2] + xform.m[12];
        const double y = xform.m[1] * p[0] + xform.m[5] * p[1] + xform.m[9] * p[2] + xform.m[13];
        const double z = xform.m[2] * p[0] + xform.m[6] * p[1] + xform.m[10] * p[2] + xform.m[14];

        if (m_is_rat) {
            const double w = weight(i);
            set_cv_4d(
                i,
                x * w,
                y * w,
                z * w,
                w
            );
        } else {
            set_cv(i, Point(x, y, z));
        }
    }

    return true;
}

NurbsCurve NurbsCurve::transformed(const Xform& xform) const {

    NurbsCurve result = *this;
    result.transform(xform);

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Initialization
// ═══════════════════════════════════════════════════════════════════════════
void NurbsCurve::initialize() {

    m_dim = 0;
    m_is_rat = 0;
    m_order = 0;
    m_cv_count = 0;
    m_cv_stride = 0;
    m_nurbsknot.clear();
    m_cv.clear();
}

bool NurbsCurve::create(
    int dimension,
    bool is_rational,
    int order,
    int cv_count
) {

    if (dimension < 1 || order < 2 || cv_count < order)
        return false;

    destroy();
    m_dim = dimension;
    m_is_rat = static_cast<int>(is_rational);
    m_order = order;
    m_cv_count = cv_count;
    m_cv_stride = cv_size();
    m_nurbsknot.resize(m_order + m_cv_count - 2, 0.0);
    m_cv.resize(m_cv_count * m_cv_stride, 0.0);

    return true;
}

bool NurbsCurve::create_clamped_uniform(
    int dimension,
    int order,
    const std::vector<Point>& points,
    double nurbsknot_delta
) {

    const int point_count = static_cast<int>(points.size());

    if (!create(
        dimension,
        false,
        order,
        point_count
    ))
        return false;

    for (int i = 0; i < point_count; i++)
        set_cv(i, points[i]);

    const int kc = m_order + m_cv_count - 2;
    double k = 0.0;

    for (int i = m_order - 2; i < m_cv_count; i++, k += nurbsknot_delta)
        m_nurbsknot[i] = k;

    int i0 = m_order - 2;

    for (int i = 0; i < i0; i++)
        m_nurbsknot[i] = m_nurbsknot[i0];

    i0 = m_cv_count - 1;

    for (int i = i0 + 1; i < kc; i++)
        m_nurbsknot[i] = m_nurbsknot[i0];

    return true;
}

bool NurbsCurve::create_periodic_uniform(
    int dimension,
    int order,
    const std::vector<Point>& points,
    double nurbsknot_delta
) {

    const int point_count = static_cast<int>(points.size());

    if (point_count < order)
        return false;

    if (!create(
        dimension,
        false,
        order,
        point_count + order - 1
    ))
        return false;

    for (int i = 0; i < point_count; i++)
        set_cv(i, points[i]);

    for (int i = 0; i < order - 1; i++)
        set_cv(point_count + i, points[i]);

    const int kc = m_order + m_cv_count - 2;

    for (int i = 0; i < kc; i++)
        m_nurbsknot[i] = (i - m_order + 1) * nurbsknot_delta;

    return true;
}

void NurbsCurve::destroy() {

    m_nurbsknot.clear();
    m_cv.clear();
    initialize();
}

// ═══════════════════════════════════════════════════════════════════════════
// Boolean queries
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsCurve::is_valid() const {

    if (m_dim <= 0)
        return false;

    if (m_order < 2)
        return false;

    if (m_cv_count < m_order)
        return false;

    if (m_cv_stride < cv_size())
        return false;

    if (m_cv.empty() || m_nurbsknot.empty())
        return false;

    if (static_cast<int>(m_cv.size()) < (m_cv_count - 1) * m_cv_stride + cv_size())
        return false;

    if (!is_valid_nurbsknot_vector())
        return false;

    return nurbsknot::all_finite(m_cv.data(), m_cv.size());
}

bool NurbsCurve::has_evaluation_tables() const {

    return m_dim > 0 && m_order >= 2 && m_cv_count >= m_order && m_cv_stride >= cv_size() &&
        static_cast<int>(m_cv.size()) >= (m_cv_count - 1) * m_cv_stride + cv_size() &&
        static_cast<int>(m_nurbsknot.size()) == nurbsknot_count();
}

bool NurbsCurve::is_closed() const {

    if (!is_valid())
        return false;

    return point_at_start().distance(point_at_end()) < 1e-12;
}

bool NurbsCurve::is_periodic() const {

    if (m_order < 2)
        return false;

    const int deg = degree();

    for (int i = 0; i < deg; i++)
        if (get_cv(i).distance(get_cv(m_cv_count - deg + i)) > 1e-12)
            return false;

    const int kc = nurbsknot_count();

    if (kc < 2)
        return false;

    const double delta = m_nurbsknot[m_order - 1] - m_nurbsknot[m_order - 2];

    if (delta < 1e-12)
        return false;

    for (int i = 1; i < kc; i++)
        if (std::abs((m_nurbsknot[i] - m_nurbsknot[i - 1]) - delta) > 1e-12)
            return false;

    return true;
}

bool NurbsCurve::is_linear(double tolerance) const {

    if (!is_valid() || m_cv_count < 2)
        return false;

    const Point p0 = get_cv(0);
    const Point p1 = get_cv(m_cv_count - 1);
    const Vector line_vec = p1 - p0;
    const double line_length = line_vec.magnitude();

    if (line_length < tolerance)
        return true;

    for (int i = 1; i < m_cv_count - 1; i++) {
        const Point p = get_cv(i);
        const Vector v = p - p0;

        if (line_vec.cross(v).magnitude() / line_length > tolerance)
            return false;
    }

    return true;
}

bool NurbsCurve::is_planar(Plane* plane, double tolerance) const {

    if (!is_valid() || m_cv_count < 3)
        return true;

    std::vector<Point> points;

    for (int i = 0; i < m_cv_count; i++)
        points.push_back(get_cv(i));

    return Plane::is_planar(points, tolerance, plane);
}

bool NurbsCurve::is_arc(Plane* plane, double tolerance) const {

    if (!is_valid())
        return false;

    if (m_dim != 2 && m_dim != 3)
        return false;

    if (m_order < 3)
        return false;

    if (is_linear(tolerance))
        return false;

    Plane test_plane;

    if (!is_planar(&test_plane, tolerance))
        return false;

    const double t0 = domain_start();
    const double t1 = domain_end();
    const Point p0 = point_at(t0);
    Point center;

    if (!circle_center(
        p0,
        point_at((t0 + t1) * 0.5),
        point_at(t1),
        center
    ))
        return false;

    const double radius = center.distance(p0);

    if (radius < 1e-12)
        return false;

    const int samples_per_span = std::max(4, 2 * degree() + 1);
    const int num_samples = span_count() * samples_per_span;

    for (int i = 0; i <= num_samples; i++) {
        const double t = t0 + (t1 - t0) * i / num_samples;

        if (std::abs(point_at(t).distance(center) - radius) > tolerance)
            return false;
    }

    if (plane)
        *plane = test_plane;

    return true;
}

bool NurbsCurve::is_in_plane(const Plane& test_plane, double tolerance) const {

    if (!is_valid())
        return false;

    for (int i = 0; i < m_cv_count; i++) {
        const Point pt = get_cv(i);
        const Vector v = pt - test_plane.origin();

        if (std::abs(v.dot(test_plane.z_axis())) > tolerance)
            return false;
    }

    return true;
}

/// Return whether the second derivative vanishes at a parameter, beside the chord of two controls.
static bool is_straight_at(
    const NurbsCurve& curve,
    double t,
    int first,
    int second
) {

    const std::vector<Vector> derivs = curve.evaluate(t, 2);

    if (derivs.size() < 3)
        return false;

    const Point a = curve.get_cv(first);
    const Point b = curve.get_cv(second);

    return !(derivs[2].magnitude() > a.distance(b) * 1e-8);
}

bool NurbsCurve::is_natural(int end) const {

    if (!is_valid())
        return false;

    const int last = m_cv_count - 1;
    const bool at_start = end == 0 || end == 2;
    const bool at_end = end == 1 || end == 2;

    if (at_start &&
        !is_straight_at(
            *this,
            domain_start(),
            0,
            std::min(2, last)
        ))
        return false;

    if (at_end &&
        !is_straight_at(
            *this,
            domain_end(),
            last,
            std::max(0, last - 2)
        ))
        return false;

    return true;
}

int NurbsCurve::is_polyline(std::vector<Point>* points, std::vector<double>* params) const {

    if (!is_valid())
        return 0;

    if (m_order == 2) {
        if (points) {
            points->clear();
            points->reserve(m_cv_count);

            for (int i = 0; i < m_cv_count; i++)
                points->push_back(get_cv(i));
        }

        if (params) {
            params->clear();
            params->reserve(m_cv_count);

            for (int i = 0; i < m_cv_count; i++)
                params->push_back(m_nurbsknot[i]);
        }

        return m_cv_count;
    }

    if (m_order > 2 && m_dim >= 2 && m_dim <= 3) {
        const int span_cnt = span_count();
        bool all_linear = true;

        for (int i = 0; i < span_cnt; i++) {
            if (!span_is_linear(i, 1e-12, 1e-12)) {
                all_linear = false;
                break;
            }
        }

        if (all_linear && span_cnt > 0) {
            if (points) {
                points->clear();
                points->push_back(get_cv(0));

                for (int i = 0; i < span_cnt; i++)
                    points->push_back(get_cv(i * (m_order - 1) + (m_order - 1)));
            }

            if (params)
                *params = get_span_vector();

            return span_cnt + 1;
        }
    }

    return 0;
}

bool NurbsCurve::is_singular() const {

    if (!is_valid())
        return false;

    const int span_cnt = span_count();

    for (int i = 0; i < span_cnt; i++)
        if (!span_is_singular(i))
            return false;

    return true;
}

bool NurbsCurve::is_duplicate(
    const NurbsCurve& other,
    bool ignore_parameterization,
    double tolerance
) const {

    if (!is_valid() || !other.is_valid())
        return false;

    if (m_dim != other.m_dim)
        return false;

    if (m_is_rat != other.m_is_rat)
        return false;

    if (m_order != other.m_order)
        return false;

    if (m_cv_count != other.m_cv_count)
        return false;

    for (int i = 0; i < m_cv_count; i++) {
        if (get_cv(i).distance(other.get_cv(i)) > tolerance)
            return false;

        if (m_is_rat && std::abs(weight(i) - other.weight(i)) > tolerance)
            return false;
    }

    if (!ignore_parameterization)
        for (int i = 0; i < nurbsknot_count(); i++)
            if (std::abs(m_nurbsknot[i] - other.m_nurbsknot[i]) > tolerance)
                return false;

    return true;
}

bool NurbsCurve::is_continuous(
    int continuity_type,
    double t,
    int* hint,
    double point_tolerance,
    double d1_tolerance,
    double d2_tolerance,
    double cos_angle_tolerance,
    double curvature_tolerance
) const {

    (void)point_tolerance;
    (void)d1_tolerance;
    (void)d2_tolerance;
    (void)cos_angle_tolerance;
    (void)curvature_tolerance;

    if (!is_valid())
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();

    if (t < d0 || t > d1)
        return false;

    const int span = find_span(t);

    if (hint)
        *hint = span;

    int nurbsknot_idx = -1;

    for (int i = 0; i < nurbsknot_count(); i++) {
        if (std::abs(m_nurbsknot[i] - t) < 1e-12) {
            nurbsknot_idx = i;
            break;
        }
    }

    if (nurbsknot_idx < 0)
        return true;

    const int mult = nurbsknot_multiplicity(nurbsknot_idx);

    if (continuity_type == 0)
        return mult < m_order;

    if (continuity_type == 1)
        return mult < m_order - 1;

    if (continuity_type == 2)
        return mult < m_order - 2;

    return mult < m_order - 1;
}

bool NurbsCurve::is_valid_nurbsknot_vector() const {

    const int kc = nurbsknot_count();

    if (static_cast<int>(m_nurbsknot.size()) != kc)
        return false;

    if (kc > 0 && !nurbsknot::all_finite(m_nurbsknot.data(), kc))
        return false;

    bool sorted = true;

    for (int i = 1; i < kc; i++)
        sorted &= !(m_nurbsknot[i] < m_nurbsknot[i - 1]);

    return sorted && m_nurbsknot[m_order - 2] < m_nurbsknot[m_cv_count - 1];
}

bool NurbsCurve::is_clamped(int end) const {

    if (!is_valid())
        return false;

    return nurbsknot::is_clamped(
        m_order,
        m_cv_count,
        m_nurbsknot,
        end
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════
int NurbsCurve::cv_size() const {

    if (m_dim <= 0)
        return 0;

    if (m_is_rat)
        return m_dim + 1;

    return m_dim;
}

int NurbsCurve::nurbsknot_count() const {
    return m_order + m_cv_count - 2;
}

int NurbsCurve::span_count() const {

    int count = 0;
    const int kc = nurbsknot_count();

    for (int i = m_order - 2; i < m_cv_count - 1; i++)
        if (i >= 0 && i + 1 < kc && m_nurbsknot[i] < m_nurbsknot[i + 1])
            count++;

    return count;
}

// ═══════════════════════════════════════════════════════════════════════════
// Control vertex access
// ═══════════════════════════════════════════════════════════════════════════
double* NurbsCurve::cv(int cv_index) {

    if (cv_index < 0 || cv_index >= m_cv_count)
        return nullptr;

    return &m_cv[cv_index * m_cv_stride];
}

const double* NurbsCurve::cv(int cv_index) const {

    if (cv_index < 0 || cv_index >= m_cv_count)
        return nullptr;

    return &m_cv[cv_index * m_cv_stride];
}

Point NurbsCurve::get_cv(int cv_index) const {
    return Point(control(cv_index));
}

xyz NurbsCurve::control(int cv_index) const {

    const double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return {0.0, 0.0, 0.0};

    if (m_is_rat) {
        const double w = cv_ptr[m_dim];

        if (w == 0.0)
            return {0.0, 0.0, 0.0};

        xyz value{cv_ptr[0] / w, 0.0, 0.0};

        if (m_dim > 1)
            value.y = cv_ptr[1] / w;

        if (m_dim > 2)
            value.z = cv_ptr[2] / w;

        return value;
    }

    return {cv_ptr[0], coordinate_of(cv_ptr, m_dim, 1), coordinate_of(cv_ptr, m_dim, 2)};
}

bool NurbsCurve::get_cv_4d(
    int cv_index,
    double& x,
    double& y,
    double& z,
    double& w
) const {

    const double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return false;

    x = cv_ptr[0];
    y = coordinate_of(cv_ptr, m_dim, 1);
    z = coordinate_of(cv_ptr, m_dim, 2);
    w = 1.0;

    if (m_is_rat)
        w = cv_ptr[m_dim];

    return true;
}

std::tuple<double, double, double, double> NurbsCurve::get_cv_4d(int cv_index) const {

    double x = 0;
    double y = 0;
    double z = 0;
    double w = 1;
    get_cv_4d(
        cv_index,
        x,
        y,
        z,
        w
    );

    return {x, y, z, w};
}

bool NurbsCurve::set_cv(int cv_index, const Point& point) {

    double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return false;

    cv_ptr[0] = point[0];

    if (m_dim > 1)
        cv_ptr[1] = point[1];

    if (m_dim > 2)
        cv_ptr[2] = point[2];

    if (m_is_rat)
        cv_ptr[m_dim] = 1.0;

    return true;
}

bool NurbsCurve::set_cv_4d(
    int cv_index,
    double x,
    double y,
    double z,
    double w
) {

    if (cv_index < 0 || cv_index >= m_cv_count)
        return false;

    if (!m_is_rat && w != 1.0 && !to_rational())
        return false;

    double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return false;

    cv_ptr[0] = x;

    if (m_dim > 1)
        cv_ptr[1] = y;

    if (m_dim > 2)
        cv_ptr[2] = z;

    if (m_is_rat)
        cv_ptr[m_dim] = w;

    return true;
}

double NurbsCurve::weight(int cv_index) const {

    if (!m_is_rat)
        return 1.0;

    const double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return 1.0;

    return cv_ptr[m_dim];
}

bool NurbsCurve::set_weight(int cv_index, double weight) {

    if (!m_is_rat && !to_rational())
        return false;

    double* cv_ptr = cv(cv_index);

    if (!cv_ptr)
        return false;

    cv_ptr[m_dim] = weight;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// NurbsKnot access
// ═══════════════════════════════════════════════════════════════════════════
double NurbsCurve::nurbsknot(int nurbsknot_index) const {

    if (nurbsknot_index < 0 || nurbsknot_index >= static_cast<int>(m_nurbsknot.size()))
        return 0.0;

    return m_nurbsknot[nurbsknot_index];
}

bool NurbsCurve::set_nurbsknot(int nurbsknot_index, double nurbsknot_value) {

    if (nurbsknot_index < 0 || nurbsknot_index >= static_cast<int>(m_nurbsknot.size()))
        return false;

    m_nurbsknot[nurbsknot_index] = nurbsknot_value;

    return true;
}

int NurbsCurve::nurbsknot_multiplicity(int nurbsknot_index) const {

    if (nurbsknot_index < 0 || nurbsknot_index >= nurbsknot_count())
        return 0;

    const double nurbsknot_value = m_nurbsknot[nurbsknot_index];
    int mult = 1;

    for (int i = nurbsknot_index + 1; i < nurbsknot_count(); i++) {
        if (std::abs(m_nurbsknot[i] - nurbsknot_value) >= 1e-12)
            break;

        mult++;
    }

    for (int i = nurbsknot_index - 1; i >= 0; i--) {
        if (std::abs(m_nurbsknot[i] - nurbsknot_value) >= 1e-12)
            break;

        mult++;
    }

    return mult;
}

double NurbsCurve::superfluous_nurbsknot(int end) const {

    if (!is_valid())
        return 0.0;

    if (end == 0)
        return 2.0 * m_nurbsknot[0] - m_nurbsknot[m_order - 2];

    return 2.0 * m_nurbsknot[nurbsknot_count() - 1] - m_nurbsknot[m_cv_count - m_order];
}

bool NurbsCurve::insert_nurbsknot(double nurbsknot_value, int nurbsknot_multiplicity) {

    if (!is_valid() || !std::isfinite(nurbsknot_value))
        return false;

    return insert_valid_nurbsknot(nurbsknot_value, nurbsknot_multiplicity);
}

/// Return how many knots of one period lie at a parameter, which moves onto the last of them.
static int wrapped_multiplicity(const NurbsCurve& curve, double tolerance, double& t) {

    int mult = 0;

    for (int i = curve.degree() - 1; i < curve.m_cv_count - 1; i++)
        if (std::abs(curve.m_nurbsknot[i] - t) <= tolerance) {
            t = curve.m_nurbsknot[i];
            mult++;
        }

    return mult;
}

/// Return how many knots lie at a value, both ends counted once more as in the full vector.
static int full_multiplicity(
    const std::vector<double>& nurbsknots,
    double value,
    double tolerance
) {

    int mult = 0;

    if (std::abs(nurbsknots.front() - value) <= tolerance)
        ++mult;

    if (std::abs(nurbsknots.back() - value) <= tolerance)
        ++mult;

    for (double knot : nurbsknots)
        if (std::abs(knot - value) <= tolerance)
            ++mult;

    return mult;
}

bool NurbsCurve::insert_valid_nurbsknot(double nurbsknot_value, int nurbsknot_multiplicity) {

    const int p = degree();

    if (nurbsknot_multiplicity < 1 || nurbsknot_multiplicity > p)
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();
    const double tol = curve_parameter_tolerance(d0, d1);

    if (is_wrapped()) {
        double t = nurbsknot_value - std::floor((nurbsknot_value - d0) / (d1 - d0)) * (d1 - d0);

        if (t > d1 - tol)
            t = d0;

        if (std::abs(t - d0) <= tol) {
            if (nurbsknot_multiplicity == p)
                return clamp_end(2);

            return nurbsknot_multiplicity == 1;
        }

        const int mult = wrapped_multiplicity(*this, tol, t);

        for (int i = mult; i < nurbsknot_multiplicity; i++)
            insert_wrapped_nurbsknot_once(t);

        return true;
    }

    if (nurbsknot_value < d0 || nurbsknot_value > d1)
        return false;

    if (nurbsknot_value == d0 || nurbsknot_value == d1) {
        if (nurbsknot_multiplicity != p)
            return nurbsknot_multiplicity == 1;

        if (nurbsknot_value == d0)
            return clamp_end(0);

        return clamp_end(1);
    }

    const int present = full_multiplicity(m_nurbsknot, nurbsknot_value, tol);

    for (int i = 0; i < nurbsknot_multiplicity; ++i) {
        if (present + i >= nurbsknot_multiplicity)
            return true;

        if (present + i >= p)
            return false;

        insert_nurbsknot_once(nurbsknot_value);
    }

    return true;
}

double NurbsCurve::greville_abcissa(int cv_index) const {

    if (cv_index < 0 || cv_index >= m_cv_count)
        return 0.0;

    const double* nurbsknot = m_nurbsknot.data() + cv_index;
    const int order = m_order;

    if (order <= 2 || nurbsknot[0] == nurbsknot[order - 2])
        return nurbsknot[0];

    const int p = order - 1;
    const double k0 = nurbsknot[0];
    const double k = nurbsknot[p / 2];
    const double k1 = nurbsknot[p - 1];
    const double tol = (k1 - k0) * SQRT_EPSILON;
    double g = 0.0;

    for (int i = 0; i < p; i++)
        g += nurbsknot[i];

    g /= static_cast<double>(p);

    if (std::fabs(2.0 * k - (k0 + k1)) <= tol &&
        std::fabs(g - k) <= (std::fabs(g) * SQRT_EPSILON + tol))
        g = k;

    return g;
}

bool NurbsCurve::get_greville_abcissae(std::vector<double>& abcissae) const {

    if (!is_valid())
        return false;

    abcissae.resize(m_cv_count);

    for (int i = 0; i < m_cv_count; i++)
        abcissae[i] = greville_abcissa(i);

    return true;
}

std::vector<double> NurbsCurve::get_greville_abcissae() const {

    std::vector<double> result;
    get_greville_abcissae(result);

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Domain
// ═══════════════════════════════════════════════════════════════════════════
std::pair<double, double> NurbsCurve::domain() const {

    if (m_nurbsknot.empty())
        return {0.0, 0.0};

    return {m_nurbsknot[m_order - 2], m_nurbsknot[m_cv_count - 1]};
}

double NurbsCurve::domain_start() const {

    if (m_nurbsknot.empty())
        return 0.0;

    return m_nurbsknot[m_order - 2];
}

double NurbsCurve::domain_end() const {

    if (m_nurbsknot.empty())
        return 0.0;

    return m_nurbsknot[m_cv_count - 1];
}

double NurbsCurve::domain_middle() const {

    if (m_nurbsknot.empty())
        return 0.0;

    return (m_nurbsknot[m_order - 2] + m_nurbsknot[m_cv_count - 1]) * 0.5;
}

bool NurbsCurve::set_domain(double t0, double t1) {

    if (t0 >= t1 || !is_valid())
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();

    if (d0 >= d1)
        return false;

    const bool clamped_start = (m_order >= 2 && m_nurbsknot[0] == m_nurbsknot[m_order - 2]);
    const bool clamped_end =
        (m_cv_count <= static_cast<int>(m_nurbsknot.size()) &&
        m_nurbsknot.back() == m_nurbsknot[m_cv_count - 1]);
    const double scale = (t1 - t0) / (d1 - d0);

    for (double& k : m_nurbsknot)
        k = t0 + (k - d0) * scale;

    if (clamped_start)
        for (int i = 0; i < m_order - 1; i++)
            m_nurbsknot[i] = t0;

    if (clamped_end)
        for (int i = m_cv_count - 1; i < static_cast<int>(m_nurbsknot.size()); i++)
            m_nurbsknot[i] = t1;

    return true;
}

std::vector<double> NurbsCurve::get_span_vector() const {

    if (!is_valid())
        return {};

    return nurbsknot::span_vector(m_order, m_cv_count, m_nurbsknot);
}

// ═══════════════════════════════════════════════════════════════════════════
// Geometry
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsCurve::get_next_discontinuity(
    int continuity_type,
    double t0,
    double t1,
    double& t_out,
    int* hint,
    double cos_angle_tolerance,
    double curvature_tolerance
) const {

    (void)cos_angle_tolerance;
    (void)curvature_tolerance;

    if (!is_valid())
        return false;

    if (t0 >= t1)
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();

    if (t0 < d0)
        t0 = d0;

    if (t1 > d1)
        t1 = d1;

    if (t0 >= t1)
        return false;

    for (int i = m_order - 1; i < m_cv_count - 1; i++) {
        const double t = m_nurbsknot[i];

        if (t <= t0 || t >= t1)
            continue;

        const int mult = nurbsknot_multiplicity(i);
        bool found = false;

        if (continuity_type == 0)
            found = mult >= m_order;
        else if (continuity_type == 1 || continuity_type == 3 || continuity_type == 4)
            found = mult >= m_order - 1;
        else if (continuity_type == 2)
            found = mult >= m_order - 2;

        if (!found)
            continue;

        t_out = t;

        if (hint)
            *hint = i;

        return true;
    }

    return false;
}

std::pair<bool, double> NurbsCurve::get_next_discontinuity(
    int continuity_type,
    double t0,
    double t1
) const {

    double t_out = 0.0;
    const bool found = get_next_discontinuity(
        continuity_type,
        t0,
        t1,
        t_out
    );

    return {found, t_out};
}

double NurbsCurve::length(double tolerance) const {

    (void)tolerance;

    if (!is_valid())
        return 0.0;

    const int SUBDIVISIONS = 4;
    double total = 0.0;
    const int n_spans = m_cv_count - m_order + 1;

    for (int span = 0; span < n_spans; span++) {
        const double span_a = m_nurbsknot[m_order - 2 + span];
        const double span_b = m_nurbsknot[m_order - 1 + span];

        if (span_b <= span_a)
            continue;

        const double span_width = (span_b - span_a) / SUBDIVISIONS;

        for (int sub = 0; sub < SUBDIVISIONS; sub++) {
            const double a = span_a + sub * span_width;
            const double b = a + span_width;
            const double mid = (a + b) * 0.5;
            const double half = (b - a) * 0.5;
            double s = 0.0;

            for (int i = 0; i < 10; i++) {
                xyz values[2];
                jet_values(mid + half * GL_X[i], 1, values);
                s += GL_W[i] * values[1].length();
            }

            total += half * s;
        }
    }

    return total;
}

/// Order two (t, point) samples by parameter.
static bool sample_before(const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first < b.first;
}

bool NurbsCurve::to_polyline_adaptive(
    std::vector<Point>& points,
    std::vector<double>* params,
    double angle_tolerance,
    double min_edge_length,
    double max_edge_length
) const {

    points.clear();

    if (params)
        params->clear();

    if (!is_valid())
        return false;

    if (angle_tolerance <= 0.0)
        angle_tolerance = 0.1;

    const double curve_len = length();

    if (max_edge_length <= 0.0)
        max_edge_length = curve_len / 10.0;

    if (min_edge_length <= 0.0)
        min_edge_length = curve_len / 1000.0;

    if (min_edge_length > max_edge_length)
        min_edge_length = max_edge_length * 0.1;

    const std::vector<std::pair<double, Point>> samples = adaptive_samples(
        angle_tolerance,
        min_edge_length,
        max_edge_length
    );
    points.reserve(samples.size());

    if (params)
        params->reserve(samples.size());

    for (const std::pair<double, Point>& sample : samples) {
        points.push_back(sample.second);

        if (params)
            params->push_back(sample.first);
    }

    return points.size() >= 2;
}

std::pair<std::vector<Point>, std::vector<double>> NurbsCurve::to_polyline_adaptive(
    double angle_tolerance,
    double min_edge_length,
    double max_edge_length
) const {

    std::vector<Point> pts;
    std::vector<double> params;
    to_polyline_adaptive(
        pts,
        &params,
        angle_tolerance,
        min_edge_length,
        max_edge_length
    );

    return {pts, params};
}

bool NurbsCurve::divide_by_count(
    int count,
    std::vector<Point>& points,
    std::vector<double>* params,
    bool include_endpoints
) const {

    points.clear();

    if (params)
        params->clear();

    if (!is_valid())
        return false;

    if (count < 2)
        return false;

    std::vector<double> t_vals;
    std::vector<double> s_vals;
    arc_length_table(t_vals, s_vals);

    int n_segs = count + 1;
    int offset = 1;

    if (include_endpoints) {
        n_segs = count - 1;
        offset = 0;
    }

    const double seg_len = s_vals.back() / n_segs;
    points.reserve(count);

    if (params)
        params->reserve(count);

    for (int i = 0; i < count; i++) {
        const double s_target = seg_len * (i + offset);
        const double t = find_t_at_s(s_target, t_vals, s_vals);
        points.push_back(point_at(t));

        if (params)
            params->push_back(t);
    }

    return true;
}

std::pair<std::vector<Point>, std::vector<double>> NurbsCurve::divide_by_count(
    int count,
    bool include_endpoints
) const {

    std::vector<Point> pts;
    std::vector<double> params;
    divide_by_count(
        count,
        pts,
        &params,
        include_endpoints
    );

    return {pts, params};
}

bool NurbsCurve::divide_by_length(
    double segment_length,
    std::vector<Point>& points,
    std::vector<double>* params
) const {

    points.clear();

    if (params)
        params->clear();

    if (!is_valid())
        return false;

    if (segment_length <= 0.0)
        return false;

    std::vector<double> t_vals;
    std::vector<double> s_vals;
    arc_length_table(t_vals, s_vals);
    const double total_len = s_vals.back();

    for (double s = 0.0; s <= total_len + 1e-10; s += segment_length) {
        const double t = find_t_at_s(s, t_vals, s_vals);
        points.push_back(point_at(t));

        if (params)
            params->push_back(t);
    }

    return points.size() >= 2;
}

std::pair<std::vector<Point>, std::vector<double>> NurbsCurve::divide_by_length(
    double segment_length
) const {

    std::vector<Point> pts;
    std::vector<double> params;
    divide_by_length(segment_length, pts, &params);

    return {pts, params};
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════
/// Return whether every control of a span shares a finite nonzero coordinate, and that coordinate.
static bool constant_span_coordinate(
    const NurbsCurve& curve,
    int span,
    int coordinate,
    double t,
    double& value
) {

    if (curve.is_rational() || coordinate >= curve.dimension() || !std::isfinite(t) ||
        t < curve.domain_start() || t > curve.domain_end())
        return false;

    const double* first = &curve.m_cv[span * curve.m_cv_stride];

    if (!std::isfinite(first[coordinate]) || first[coordinate] == 0.0)
        return false;

    const double candidate = first[coordinate];

    for (int i = 1; i < curve.order(); ++i)
        if (first[i * curve.m_cv_stride + coordinate] != candidate)
            return false;

    value = candidate;

    return true;
}

/// Return whether a span is a finite straight segment, and its point and derivative.
static bool linear_span_values(
    const NurbsCurve& curve,
    int span,
    double t,
    xyz& point,
    xyz& derivative
) {

    if (curve.is_rational() || curve.degree() != 1 || !std::isfinite(t))
        return false;

    const double first = curve.m_nurbsknot[span];
    const double last = curve.m_nurbsknot[span + 1];
    const double width = last - first;

    if (!(t >= first && t <= last && width > 0.0 && std::isfinite(width)))
        return false;

    const double fraction = (t - first) / width;
    const double* a = &curve.m_cv[span * curve.m_cv_stride];
    const double* b = a + curve.m_cv_stride;

    for (int d = 0; d < 3; ++d) {
        const double first_coordinate = coordinate_of(a, curve.dimension(), d);
        const double last_coordinate = coordinate_of(b, curve.dimension(), d);
        const double difference = last_coordinate - first_coordinate;
        derivative[d] = difference / width;

        if (!std::isfinite(difference) && std::isfinite(first_coordinate) &&
            std::isfinite(last_coordinate))
            derivative[d] = last_coordinate / width - first_coordinate / width;

        if (!std::isfinite(derivative[d]))
            return false;

        point[d] = std::lerp(first_coordinate, last_coordinate, fraction);
    }

    return true;
}

/// Sum the controls of a span against one row of basis values, and return the weight sum.
static double homogeneous_sum(
    const NurbsCurve& curve,
    int span,
    const double* row,
    xyz& sum
) {

    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double w = 0.0;

    for (int j = 0; j < curve.m_order; ++j) {
        const double* cv_ptr = &curve.m_cv[(span + j) * curve.m_cv_stride];
        const double N = row[j];
        x += N * cv_ptr[0];
        y += N * coordinate_of(cv_ptr, curve.m_dim, 1);
        z += N * coordinate_of(cv_ptr, curve.m_dim, 2);

        if (curve.m_is_rat)
            w += N * cv_ptr[curve.m_dim];
    }

    sum = {x, y, z};

    return w;
}

/// Restore every coordinate the controls of a span share, whose derivatives are zero.
static void restore_constant_coordinates(
    const NurbsCurve& curve,
    int span,
    double t,
    int derivative_count,
    xyz* out
) {

    for (int coordinate = 0; coordinate < std::min(curve.m_dim, 3); ++coordinate) {
        double constant;

        if (!constant_span_coordinate(
            curve,
            span,
            coordinate,
            t,
            constant
        ))
            continue;

        out[0][coordinate] = constant;

        for (int k = 1; k <= derivative_count; ++k)
            out[k][coordinate] = 0.0;
    }
}

xyz NurbsCurve::point(double t) const {

    if (!has_evaluation_tables())
        return {0.0, 0.0, 0.0};

    const int span = find_span(t);
    xyz linear;
    xyz derivative;

    if (linear_span_values(
        *this,
        span,
        t,
        linear,
        derivative
    ))
        return linear;

    nurbsknot::Scratch<double, 640> scratch(3 * static_cast<std::size_t>(m_order));
    double* basis = scratch.data;
    nurbsknot::basis_values(
        m_order,
        m_nurbsknot.data() + span,
        t,
        basis,
        basis + m_order
    );

    xyz value;
    const double w = homogeneous_sum(
        *this,
        span,
        basis,
        value
    );

    if (m_is_rat && w != 0.0)
        return {value.x / w, value.y / w, value.z / w};

    restore_constant_coordinates(
        *this,
        span,
        t,
        0,
        &value
    );

    return value;
}

bool NurbsCurve::jet(double t, int derivative_count, std::array<xyz, 3>& out) const {

    if (!has_evaluation_tables()) {
        out = {};

        return false;
    }

    jet_values(t, std::clamp(derivative_count, 0, 2), out.data());

    return true;
}

/// Return whether a span is a straight segment, and its derivatives.
static bool linear_span_jet(
    const NurbsCurve& curve,
    int span,
    double t,
    int derivative_count,
    xyz* out
) {

    xyz linear;
    xyz derivative;

    if (!linear_span_values(
        curve,
        span,
        t,
        linear,
        derivative
    ))
        return false;

    out[0] = linear;

    if (derivative_count > 0)
        out[1] = derivative;

    for (int k = 2; k <= derivative_count; ++k)
        out[k] = {0.0, 0.0, 0.0};

    return true;
}

/// Turn homogeneous derivatives into rational ones in place, each from the ones below it.
static void divide_by_weights(
    const double* weights,
    int degree,
    int derivative_count,
    xyz* out
) {

    double inv_w = 0.0;

    if (weights[0] != 0.0)
        inv_w = 1.0 / weights[0];

    for (int k = 0; k <= derivative_count; ++k) {
        double Ck_x = out[k].x;
        double Ck_y = out[k].y;
        double Ck_z = out[k].z;
        double coeff = 1.0;

        for (int j = 1; j <= std::min(k, degree); ++j) {
            coeff *= static_cast<double>(k - j + 1) / j;
            const double wj = weights[j];
            Ck_x -= coeff * wj * out[k - j].x;
            Ck_y -= coeff * wj * out[k - j].y;
            Ck_z -= coeff * wj * out[k - j].z;
        }

        out[k] = {Ck_x * inv_w, Ck_y * inv_w, Ck_z * inv_w};
    }
}

void NurbsCurve::jet_values(double t, int derivative_count, xyz* out) const {

    const int span = find_span(t);

    if (linear_span_jet(
        *this,
        span,
        t,
        derivative_count,
        out
    ))
        return;

    int max_derivs = derivative_count;

    if (!m_is_rat)
        max_derivs = std::min(derivative_count, degree());

    const int rows = std::min(max_derivs, degree()) + 1;
    const std::size_t order = static_cast<std::size_t>(m_order);
    nurbsknot::Scratch<double, 640> scratch(rows * order + order * (order + 4) + (max_derivs + 1));
    double* ders = scratch.data;
    double* weights = ders + rows * order;
    double* work = weights + max_derivs + 1;
    nurbsknot::basis_derivatives(
        m_order,
        m_nurbsknot.data() + span,
        t,
        rows - 1,
        ders,
        work
    );

    std::fill_n(out, derivative_count + 1, xyz{0.0, 0.0, 0.0});
    std::fill_n(weights, max_derivs + 1, 0.0);

    for (int k = 0; k < rows; ++k)
        weights[k] = homogeneous_sum(
            *this,
            span,
            ders + k * order,
            out[k]
        );

    if (m_is_rat)
        divide_by_weights(
            weights,
            degree(),
            max_derivs,
            out
        );

    restore_constant_coordinates(
        *this,
        span,
        t,
        max_derivs,
        out
    );
}

Point NurbsCurve::point_at(double t) const {
    return Point(point(t));
}

std::vector<Vector> NurbsCurve::evaluate(double t, int derivative_count) const {

    std::vector<Vector> result;

    if (!has_evaluation_tables()) {
        result.push_back(Vector(0, 0, 0));

        return result;
    }

    derivative_count = std::max(derivative_count, 0);
    std::array<xyz, 8> few;
    std::vector<xyz> many;
    xyz* values = few.data();

    if (derivative_count >= 8) {
        many.resize(derivative_count + 1);
        values = many.data();
    }

    jet_values(t, derivative_count, values);
    result.reserve(derivative_count + 1);

    for (int k = 0; k <= derivative_count; ++k)
        result.emplace_back(values[k]);

    return result;
}

Vector NurbsCurve::tangent_at(double t) const {

    if (!is_valid())
        return Vector(0, 0, 0);

    const double t0 = domain_start();
    const double t1 = domain_end();
    const double h = (t1 - t0) * 1e-7;
    xyz p1;
    xyz p2;

    if (t <= t0 + h) {
        p1 = point(t0);
        p2 = point(t0 + h);
    } else if (t >= t1 - h) {
        p1 = point(t1 - h);
        p2 = point(t1);
    } else {
        p1 = point(t - h);
        p2 = point(t + h);
    }

    Vector tan(p2 - p1);

    if (tan.magnitude() > 1e-14)
        tan.normalize_self();

    return tan;
}

double NurbsCurve::curvature_at(double t) const {

    const std::vector<Vector> d = evaluate(t, 2);

    if (d.size() < 3)
        return 0.0;

    const double s = d[1].magnitude();

    if (s < 1e-12)
        return 0.0;

    return d[1].cross(d[2]).magnitude() / (s * s * s);
}

double NurbsCurve::closest_parameter(const Point& test_point) const {
    return Closest::curve_point(*this, test_point).first;
}

Point NurbsCurve::closest_point(const Point& test_point) const {
    return point_at(closest_parameter(test_point));
}

std::pair<double, double> NurbsCurve::closest_parameters_curve(const NurbsCurve& other) const {

    const std::tuple<double, double, double> result = Closest::curve_curve(*this, other);

    return {std::get<0>(result), std::get<1>(result)};
}

std::pair<Point, Point> NurbsCurve::closest_points_curve(const NurbsCurve& other) const {

    const std::pair<double, double> params = closest_parameters_curve(other);

    return {point_at(params.first), other.point_at(params.second)};
}

/// Return whether a parameter lies in the domain, and its value there when it was given in [0, 1].
static bool domain_parameter(
    double t0,
    double t1,
    double t,
    bool normalized,
    double& param
) {

    if (normalized) {
        param = t0 + t * (t1 - t0);

        return !(t < 0.0 || t > 1.0);
    }

    param = t;

    return !(t < t0 || t > t1);
}

/// Return the second central difference of three points.
static Vector second_difference(const Point& after, const Point& at, const Point& before) {

    const double x = after[0] - 2 * at[0] + before[0];
    const double y = after[1] - 2 * at[1] + before[1];
    const double z = after[2] - 2 * at[2] + before[2];

    return Vector(x, y, z);
}

Plane NurbsCurve::plane_at(double t, bool normalized) const {

    if (!is_valid())
        return Plane::invalid();

    const double t0 = domain_start();
    const double t1 = domain_end();
    double param;

    if (!domain_parameter(
        t0,
        t1,
        t,
        normalized,
        param
    ))
        return Plane::invalid();

    const double h = (t1 - t0) * 1e-5;
    const Point origin = point_at(param);

    if (param <= t0 + h) {
        const Point p0 = point_at(t0);
        const Point pp = point_at(t0 + h);
        const Point pp2 = point_at(t0 + 2 * h);

        return frenet_frame(origin, pp - p0, second_difference(pp2, pp, p0) / (h * h));
    }

    if (param >= t1 - h) {
        const Point pm = point_at(t1 - h);
        const Point p0 = point_at(t1);
        const Point pm2 = point_at(t1 - 2 * h);

        return frenet_frame(origin, p0 - pm, second_difference(p0, pm, pm2) / (h * h));
    }

    const Point pm = point_at(param - h);
    const Point p0 = point_at(param);
    const Point pp = point_at(param + h);
    const Vector d1 = (pp - pm) / (2 * h);
    const Vector d2 = second_difference(pp, p0, pm) / (h * h);

    return frenet_frame(origin, d1, d2);
}

Plane NurbsCurve::perpendicular_plane_at(double t, bool normalized) const {

    if (!is_valid())
        return Plane::invalid();

    const double t0 = domain_start();
    double param;

    if (!domain_parameter(
        t0,
        domain_end(),
        t,
        normalized,
        param
    ))
        return Plane::invalid();

    Vector T0;
    Vector r0;

    if (!start_frame(T0, r0))
        return Plane::invalid();

    const Point origin = point_at(param);

    if (std::abs(param - t0) < 1e-14) {
        Vector s0 = T0.cross(r0);
        s0.normalize_self();

        return Plane::from_frame(
            origin,
            r0,
            s0,
            T0
        );
    }

    Vector ri = double_reflection(param, r0, T0);
    Vector T = tangent_at(param);
    T.normalize_self();

    const double ri_dot_T = ri.dot(T);
    ri -= T * ri_dot_T;

    if (ri.magnitude() > 1e-14)
        ri.normalize_self();

    Vector s = T.cross(ri);
    s.normalize_self();

    return Plane::from_frame(
        origin,
        ri,
        s,
        T
    );
}

std::vector<Plane> NurbsCurve::get_perpendicular_planes(int count) const {

    std::vector<Plane> frames;
    std::vector<Point> pts;
    std::vector<double> params;
    divide_by_count(
        count + 1,
        pts,
        &params,
        true
    );

    for (double t : params)
        frames.push_back(perpendicular_plane_at(t, false));

    return frames;
}

Point NurbsCurve::point_at_start() const {
    return point_at(domain_start());
}

Point NurbsCurve::point_at_middle() const {
    return point_at(domain_middle());
}

Point NurbsCurve::point_at_end() const {
    return point_at(domain_end());
}

bool NurbsCurve::set_start_point(const Point& start_point) {

    if (!is_valid() || !clamp_end(2))
        return false;

    const double w = weight(0);

    if (m_is_rat && w != 1.0) {
        set_cv_4d(
            0,
            start_point[0] * w,
            start_point[1] * w,
            start_point[2] * w,
            w
        );
    } else {
        set_cv(0, start_point);

        if (m_is_rat)
            set_weight(0, w);
    }

    return true;
}

bool NurbsCurve::set_end_point(const Point& end_point) {

    if (!is_valid() || !clamp_end(2))
        return false;

    const int last = m_cv_count - 1;
    const double w = weight(last);

    if (m_is_rat && w != 1.0) {
        set_cv_4d(
            last,
            end_point[0] * w,
            end_point[1] * w,
            end_point[2] * w,
            w
        );
    } else {
        set_cv(last, end_point);

        if (m_is_rat)
            set_weight(last, w);
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Modifications
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsCurve::reverse() {

    if (!is_valid())
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();

    for (double& k : m_nurbsknot)
        k = d0 + d1 - k;

    std::reverse(m_nurbsknot.begin(), m_nurbsknot.end());

    for (int i = 0; i < m_cv_count / 2; i++) {
        const int j = m_cv_count - 1 - i;
        double xi;
        double yi;
        double zi;
        double wi;
        double xj;
        double yj;
        double zj;
        double wj;

        if (!get_cv_4d(
            i,
            xi,
            yi,
            zi,
            wi
        ) ||
            !get_cv_4d(
                j,
                xj,
                yj,
                zj,
                wj
            ))
            continue;

        set_cv_4d(
            i,
            xj,
            yj,
            zj,
            wj
        );
        set_cv_4d(
            j,
            xi,
            yi,
            zi,
            wi
        );
    }

    arrowhead = arrowhead_flipped(arrowhead);

    return true;
}

bool NurbsCurve::swap_coordinates(int axis_i, int axis_j) {

    if (!is_valid())
        return false;

    if (axis_i < 0 || axis_i >= m_dim)
        return false;

    if (axis_j < 0 || axis_j >= m_dim)
        return false;

    if (axis_i == axis_j)
        return true;

    for (int cv_idx = 0; cv_idx < m_cv_count; cv_idx++) {
        double* cv_ptr = cv(cv_idx);
        std::swap(cv_ptr[axis_i], cv_ptr[axis_j]);
    }

    return true;
}

bool NurbsCurve::trim(double t0, double t1) {
    return is_valid() && trim_valid(t0, t1);
}

/// Return the knot a parameter lies within tolerance of; a parameter that is a knot stays.
static double snapped_to_knot(const std::vector<double>& nurbsknots, double t, double tolerance) {

    if (std::find(nurbsknots.begin(), nurbsknots.end(), t) != nurbsknots.end())
        return t;

    for (double k : nurbsknots)
        if (std::abs(k - t) <= tolerance && std::abs(k - t) > 0.0)
            t = k;

    return t;
}

/// Return whether the controls of the span starting at a control are finite.
static bool has_finite_span(const NurbsCurve& curve, int first) {

    const std::size_t stride = static_cast<std::size_t>(curve.m_cv_stride);
    const std::size_t count = static_cast<std::size_t>(curve.m_order - 1) * stride +
        curve.cv_size();

    return nurbsknot::all_finite(&curve.m_cv[static_cast<std::size_t>(first) * stride], count);
}

bool NurbsCurve::trim_valid(double t0, double t1) {

    if (!std::isfinite(t0) || !std::isfinite(t1) || t0 >= t1)
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();
    const double parameter_tolerance = curve_parameter_tolerance(d0, d1);

    if (t0 < d0 - parameter_tolerance || t1 > d1 + parameter_tolerance)
        return false;

    t0 = std::max(t0, d0);
    t1 = std::min(t1, d1);

    if (t0 == d0 && t1 == d1)
        return true;

    const int p = degree();
    const bool trim_start = t0 > d0;
    const bool trim_end = t1 < d1;

    if (trim_start)
        t0 = snapped_to_knot(m_nurbsknot, t0, parameter_tolerance);

    if (trim_end)
        t1 = snapped_to_knot(m_nurbsknot, t1, parameter_tolerance);

    if (t0 >= t1)
        return false;

    if (t0 == d0 && !(clamp_valid_end(0) && has_finite_span(*this, 0)))
        return false;

    if (t1 == d1 && !(clamp_valid_end(1) && has_finite_span(*this, m_cv_count - m_order)))
        return false;

    if (trim_start && !insert_valid_nurbsknot(t0, p))
        return false;

    if (trim_end && !insert_valid_nurbsknot(t1, p))
        return false;

    return keep_span_range(t0, t1);
}

bool NurbsCurve::split(double t, NurbsCurve& left_curve, NurbsCurve& right_curve) const {

    if (!is_valid())
        return false;

    const double t0 = domain_start();
    const double t1 = domain_end();

    if (t <= t0 || t >= t1)
        return false;

    left_curve = *this;
    right_curve = *this;
    left_curve.arrowhead = arrowhead_piece(arrowhead, true, false);
    right_curve.arrowhead = arrowhead_piece(arrowhead, false, true);

    if (!left_curve.trim_valid(t0, t))
        return false;

    if (!right_curve.trim_valid(t, t1))
        return false;

    return true;
}

std::pair<NurbsCurve, NurbsCurve> NurbsCurve::split(double t) const {

    NurbsCurve left;
    NurbsCurve right;
    split(t, left, right);

    return {left, right};
}

bool NurbsCurve::extend(double t0, double t1) {

    if (!is_valid() || is_closed())
        return false;

    const double d0 = domain_start();
    const double d1 = domain_end();
    const int cvdim = cv_size();
    bool changed = false;

    if (t0 < d0) {
        if (!clamp_end(0) ||
            !evaluate_nurbs_de_boor(
                cvdim,
                m_order,
                m_cv_stride,
                &m_cv[0],
                &m_nurbsknot[0],
                1,
                t0
            ))
            return false;

        for (int i = 0; i < m_order - 1; i++)
            m_nurbsknot[i] = t0;

        changed = true;
    }

    if (t1 > d1) {
        if (!clamp_end(1))
            return false;

        const int i0 = m_cv_count - m_order;

        if (!evaluate_nurbs_de_boor(
            cvdim,
            m_order,
            m_cv_stride,
            &m_cv[i0 * m_cv_stride],
            &m_nurbsknot[i0],
            -1,
            t1
        ))
            return false;

        const int kc = nurbsknot_count();

        for (int i = m_cv_count - 1; i < kc; i++)
            m_nurbsknot[i] = t1;

        changed = true;
    }

    return changed;
}

bool NurbsCurve::to_rational() {

    if (m_is_rat)
        return true;

    const int new_stride = m_dim + 1;
    std::vector<double> new_cv(m_cv_count * new_stride);

    for (int i = 0; i < m_cv_count; i++) {
        const double* old_cv = cv(i);
        double* new_cv_ptr = &new_cv[i * new_stride];

        for (int j = 0; j < m_dim; j++)
            new_cv_ptr[j] = old_cv[j];

        new_cv_ptr[m_dim] = 1.0;
    }

    m_cv = new_cv;
    m_is_rat = 1;
    m_cv_stride = new_stride;

    return true;
}

bool NurbsCurve::to_non_rational(bool force) {

    if (!m_is_rat)
        return true;

    if (force) {
        for (int i = 0; i < m_cv_count; i++) {
            double* cv_ptr = cv(i);

            if (cv_ptr)
                cv_ptr[m_dim] = 1.0;
        }
    } else {
        const double w0 = weight(0);

        for (int i = 1; i < m_cv_count; i++)
            if (std::abs(weight(i) - w0) > 1e-12)
                return false;
    }

    const int new_stride = m_dim;
    std::vector<double> new_cv(m_cv_count * new_stride);

    for (int i = 0; i < m_cv_count; i++) {
        const Point p = get_cv(i);
        double* new_cv_ptr = &new_cv[i * new_stride];
        new_cv_ptr[0] = p[0];

        if (m_dim > 1)
            new_cv_ptr[1] = p[1];

        if (m_dim > 2)
            new_cv_ptr[2] = p[2];
    }

    m_cv = new_cv;
    m_is_rat = 0;
    m_cv_stride = new_stride;

    return true;
}

bool NurbsCurve::clamp_end(int end) {
    return is_valid() && clamp_valid_end(end);
}

bool NurbsCurve::clamp_valid_end(int end) {

    if (end < 0 || end > 2)
        return false;

    const int cvdim = cv_size();
    bool rc = true;

    if (end == 0 || end == 2) {
        const double t = m_nurbsknot[m_order - 2];

        if (evaluate_nurbs_de_boor(
            cvdim,
            m_order,
            m_cv_stride,
            &m_cv[0],
            &m_nurbsknot[0],
            1,
            t
        )) {
            for (int i = 0; i < m_order - 2; i++)
                m_nurbsknot[i] = t;
        } else {
            rc = false;
        }
    }

    if (end == 1 || end == 2) {
        const int i0 = m_cv_count - m_order;
        const double t = m_nurbsknot[m_cv_count - 1];

        if (evaluate_nurbs_de_boor(
            cvdim,
            m_order,
            m_cv_stride,
            &m_cv[i0 * m_cv_stride],
            &m_nurbsknot[i0],
            -1,
            t
        )) {
            const int kc = nurbsknot_count();

            for (int i = m_cv_count; i < kc; i++)
                m_nurbsknot[i] = t;
        } else {
            rc = false;
        }
    }

    return rc;
}

/// Compute the blossom of one span at order - 1 parameters by the de Boor recurrence.
static bool evaluate_nurbs_blossom(
    int cvdim,
    int order,
    int cv_stride,
    const double* CV,
    const double* nurbsknot,
    const double* t,
    double* P
) {

    if (!CV || !t || !nurbsknot)
        return false;

    if (cv_stride < cvdim)
        return false;

    const int degree = order - 1;

    for (int i = 1; i < 2 * degree; i++)
        if (nurbsknot[i] - nurbsknot[i - 1] < 0.0)
            return false;

    if (!(nurbsknot[degree] > nurbsknot[degree - 1]))
        return false;

    std::vector<double> space(order);

    for (int i = 0; i < cvdim; i++) {
        const double* cv = CV + i;

        for (int j = 0; j < order; j++) {
            space[j] = *cv;
            cv += cv_stride;
        }

        for (int j = 1; j < order; j++) {
            for (int k = j; k < order; k++) {
                const double denom = nurbsknot[degree + k - j] - nurbsknot[k - 1];
                space[k - j] = (nurbsknot[degree + k - j] - t[j - 1]) / denom * space[k - j] +
                    (t[j - 1] - nurbsknot[k - 1]) / denom * space[k - j + 1];
            }
        }

        P[i] = space[0];
    }

    return true;
}

/// Compute one CV of the degree-raised span as the average of blossoms.
static bool get_raised_degree_cv(
    int old_order,
    int cvdim,
    int old_cv_stride,
    const double* oldCV,
    const double* oldkn,
    const double* newkn,
    int cv_id,
    double* newCV
) {

    if (!oldCV || !oldkn || !newkn || !newCV || cv_id < 0 || cv_id > old_order)
        return false;

    const int old_degree = old_order - 1;
    const int new_degree = old_degree + 1;
    std::vector<double> t(old_degree);
    std::vector<double> P(cvdim);
    std::fill_n(newCV, cvdim, 0.0);

    const double* kn = newkn + cv_id;

    for (int i = 0; i < new_degree; i++) {
        int k = 0;

        for (int j = 0; j < new_degree; j++) {
            if (j != i) {
                t[k] = kn[j];
                k++;
            }
        }

        if (!evaluate_nurbs_blossom(
            cvdim,
            old_order,
            old_cv_stride,
            oldCV,
            oldkn,
            t.data(),
            P.data()
        ))
            return false;

        for (k = 0; k < cvdim; k++)
            newCV[k] += P[k];
    }

    for (int i = 0; i < cvdim; i++)
        newCV[i] /= static_cast<double>(new_degree);

    return true;
}

/// Return the next span index past degenerate spans.
static int next_span_index(
    int order,
    int cv_count,
    const double* nurbsknot,
    int span_index
) {

    if (span_index < 0 || span_index > cv_count - order || !nurbsknot)
        return -1;

    if (span_index < cv_count - order) {
        span_index++;

        while (span_index < cv_count - order &&
            nurbsknot[span_index + order - 2] == nurbsknot[span_index + order - 1])
            span_index++;
    }

    return span_index;
}

/// Write each run of equal knots with one more repeat.
static void repeat_nurbsknots_once_more(const std::vector<double>& from, std::vector<double>& to) {

    const int count = static_cast<int>(from.size());
    int read = 0;
    int write = 0;

    while (read < count) {
        const double knot = from[read];
        int mult = 1;

        while (read + mult < count && from[read + mult] == knot)
            mult++;

        for (int j = 0; j <= mult; j++)
            to[write++] = knot;

        read += mult;
    }
}

/// Write the degree-raised controls of one span of M into N.
static bool raise_span(
    const NurbsCurve& M,
    int siM,
    int siN,
    NurbsCurve& N
) {

    const std::vector<double>& knots = N.m_nurbsknot;
    const double knot = knots[siN + N.degree() - 1];
    const int span_mult = static_cast<int>(std::count(knots.begin(), knots.end(), knot));

    if (span_mult < 1 || span_mult > N.order())
        return false;

    for (int j = N.order() - span_mult; j < N.order(); j++) {
        const bool raised = get_raised_degree_cv(
            M.order(),
            M.cv_size(),
            M.m_cv_stride,
            &M.m_cv[siM * M.m_cv_stride],
            &M.m_nurbsknot[siM],
            &knots[siN],
            j,
            &N.m_cv[(siN + j) * N.m_cv_stride]
        );

        if (!raised)
            return false;
    }

    return true;
}

/// Raise the degree of N by one.
static bool increment_nurbs_degree(NurbsCurve& N) {

    const NurbsCurve M = N;
    const int sc = M.span_count();
    const int new_kcount = M.nurbsknot_count() + sc + 1;
    const int new_order = M.order() + 1;
    const int new_cv_count = new_kcount - new_order + 2;
    const int cvdim = M.cv_size();
    N.m_order = new_order;
    N.m_cv_count = new_cv_count;
    N.m_nurbsknot.resize(new_order + new_cv_count - 2);
    N.m_cv.assign(new_cv_count * N.m_cv_stride, 0.0);

    repeat_nurbsknots_once_more(M.m_nurbsknot, N.m_nurbsknot);

    int siN = 0;
    int siM = 0;

    for (int i = 0; i < sc; i++) {
        if (!raise_span(
            M,
            siM,
            siN,
            N
        ))
            return false;

        siN = next_span_index(
            N.order(),
            N.cv_count(),
            N.m_nurbsknot.data(),
            siN
        );
        siM = next_span_index(
            M.order(),
            M.cv_count(),
            M.m_nurbsknot.data(),
            siM
        );
    }

    for (int i = 0; i < cvdim; i++) {
        N.m_cv[i] = M.m_cv[i];
        N.m_cv[(N.cv_count() - 1) * N.m_cv_stride + i] =
            M.m_cv[(M.cv_count() - 1) * M.m_cv_stride + i];
    }

    return true;
}

bool NurbsCurve::increase_degree(int desired_degree) {

    if (!is_valid())
        return false;

    if (desired_degree < 1 || desired_degree < degree())
        return false;

    if (desired_degree == degree())
        return true;

    if (!clamp_end(2))
        return false;

    const int del = desired_degree - degree();

    for (int i = 0; i < del; i++)
        if (!increment_nurbs_degree(*this))
            return false;

    return true;
}

bool NurbsCurve::change_closed_curve_seam(double t) {

    if (!is_valid())
        return false;

    if (!is_closed())
        return false;

    const double t0 = domain_start();
    const double t1 = domain_end();
    const double dom_len = t1 - t0;
    double s = (t - t0) / dom_len;

    if (s < 0.0 || s > 1.0) {
        s = fmod(s, 1.0);

        if (s < 0.0)
            s += 1.0;

        t = t0 + s * dom_len;
    }

    if (std::abs(t - t0) < 1e-12 || std::abs(t - t1) < 1e-12)
        return true;

    if (t <= t0 || t >= t1)
        return true;

    const int p = degree();

    if (is_periodic()) {
        const int kc = nurbsknot_count();

        if (span_count() + 2 * p > kc) {
            int nurbsknot_index = first_nurbsknot_above(t);

            if (nurbsknot_index >= p && nurbsknot_index <= kc - p) {
                nurbsknot_index = seam_nurbsknot_index(t, nurbsknot_index);

                if (nurbsknot_index < 0)
                    return false;

                if (nurbsknot_index >= p && nurbsknot_index < nurbsknot_count() - p)
                    return rotate_periodic_seam(nurbsknot_index, t, dom_len);
            }
        }
    }

    return split_seam(t, dom_len);
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════
nlohmann::ordered_json NurbsCurve::jsondump() const {

    nlohmann::ordered_json j;
    nlohmann::json cps = nlohmann::json::array();

    for (int i = 0; i < m_cv_count; i++) {
        if (m_is_rat) {
            const std::tuple<double, double, double, double> xyzw = get_cv_4d(i);
            const double x = std::get<0>(xyzw);
            const double y = std::get<1>(xyzw);
            const double z = std::get<2>(xyzw);
            const double w = std::get<3>(xyzw);
            cps.push_back({x, y, z, w});
        } else {
            const Point p = get_cv(i);
            cps.push_back({p[0], p[1], p[2]});
        }
    }

    nlohmann::ordered_json linecolors_arr = nlohmann::ordered_json::array();

    for (const Color& c : linecolors) {
        linecolors_arr.push_back(c.r);
        linecolors_arr.push_back(c.g);
        linecolors_arr.push_back(c.b);
        linecolors_arr.push_back(c.a);
    }

    nlohmann::ordered_json pointcolors_arr = nlohmann::ordered_json::array();

    for (const Color& c : pointcolors) {
        pointcolors_arr.push_back(c.r);
        pointcolors_arr.push_back(c.g);
        pointcolors_arr.push_back(c.b);
        pointcolors_arr.push_back(c.a);
    }

    if (arrowhead != Arrowhead::NONE)
        j["arrowhead"] = arrowhead_to_string(arrowhead);

    j["control_points"] = cps;
    j["cv_count"] = m_cv_count;
    j["cv_stride"] = m_cv_stride;
    j["dimension"] = m_dim;
    j["guid"] = guid();
    j["is_rational"] = m_is_rat != 0;
    j["linecolors"] = linecolors_arr;
    j["is_locked"] = is_locked;
    j["is_visible"] = is_visible;
    j["name"] = name;
    j["nurbsknots"] = m_nurbsknot;
    j["order"] = m_order;
    j["pointcolors"] = pointcolors_arr;
    j["type"] = "NurbsCurve";
    j["width"] = width;

    return j;
}

/// Return the colors stored as four numbers each under a key.
static std::vector<Color> colors_from_json(const nlohmann::json& data, const std::string& key) {

    std::vector<Color> colors;

    if (!data.contains(key) || !data[key].is_array())
        return colors;

    const nlohmann::json& arr = data[key];

    for (size_t i = 0; i + 3 < arr.size(); i += 4) {
        const float r = arr[i].get<float>();
        const float g = arr[i + 1].get<float>();
        const float b = arr[i + 2].get<float>();
        const float a = arr[i + 3].get<float>();
        colors.push_back(Color(
            r,
            g,
            b,
            a
        ));
    }

    return colors;
}

/// Set the controls from arrays of two to four numbers, the fourth a weight.
static void set_cvs_from_json(
    const nlohmann::json& cps,
    int cv_count,
    bool is_rational,
    NurbsCurve& curve
) {

    const int n = std::min(cv_count, static_cast<int>(cps.size()));

    for (int i = 0; i < n; i++) {
        const double x = cps[i].at(0);
        const double y = cps[i].at(1);
        double z = 0.0;

        if (cps[i].size() > 2)
            z = cps[i][2].get<double>();

        if (is_rational && cps[i].size() > 3)
            curve.set_cv_4d(
                i,
                x,
                y,
                z,
                cps[i][3].get<double>()
            );
        else
            curve.set_cv(i, Point(x, y, z));
    }
}

NurbsCurve NurbsCurve::jsonload(const nlohmann::json& data) {

    NurbsCurve curve;

    if (!data.contains("dimension") || !data.contains("order") || !data.contains("cv_count"))
        return curve;

    const int dim = data["dimension"];
    const bool is_rat = data.value("is_rational", false);
    const int order = data["order"];
    const int cv_count = data["cv_count"];
    curve.create(
        dim,
        is_rat,
        order,
        cv_count
    );

    if (data.contains("nurbsknots"))
        curve.m_nurbsknot = data["nurbsknots"].get<std::vector<double>>();

    if (data.contains("control_points"))
        set_cvs_from_json(
            data["control_points"],
            cv_count,
            is_rat,
            curve
        );

    curve.guid() = data.value("guid", ::guid());
    curve.name = data.value("name", "my_nurbscurve");
    curve.is_visible = data.value("is_visible", true);
    curve.is_locked = data.value("is_locked", false);
    curve.width = data.value("width", 1.0);
    curve.arrowhead = arrowhead_from_string(data.value("arrowhead", "none"));

    curve.pointcolors = colors_from_json(data, "pointcolors");
    curve.linecolors = colors_from_json(data, "linecolors");

    return curve;
}

std::string NurbsCurve::file_json_dumps() const {
    return jsondump().dump();
}

NurbsCurve NurbsCurve::file_json_loads(const std::string& json_string) {
    return jsonload(nlohmann::ordered_json::parse(json_string));
}

void NurbsCurve::file_json_dump(const std::string& filename) const {

    std::ofstream file(filename);
    file << jsondump().dump(4);
}

NurbsCurve NurbsCurve::file_json_load(const std::string& filename) {

    std::ifstream file(filename);
    nlohmann::json data;
    file >> data;

    return jsonload(data);
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════
laika_proto::NurbsCurve NurbsCurve::to_proto() const {

    laika_proto::NurbsCurve proto;

    if (has_guid())
        proto.set_guid(guid());

    proto.set_name(name);

    if (!is_visible)
        proto.set_is_visible(false);

    if (is_locked)
        proto.set_is_locked(true);

    proto.set_dimension(m_dim);
    proto.set_is_rational(m_is_rat != 0);
    proto.set_order(m_order);
    proto.set_cv_count(m_cv_count);
    proto.set_cv_stride(m_cv_stride);

    for (double k : m_nurbsknot)
        proto.add_nurbsknots(k);

    for (double c : m_cv)
        proto.add_cvs(c);

    proto.set_width(width);

    for (const Color& c : pointcolors) {
        laika_proto::Color* cp = proto.add_pointcolors();
        cp->set_r(c.r);
        cp->set_g(c.g);
        cp->set_b(c.b);
        cp->set_a(c.a);
    }

    for (const Color& c : linecolors) {
        laika_proto::Color* cp = proto.add_linecolors();
        cp->set_r(c.r);
        cp->set_g(c.g);
        cp->set_b(c.b);
        cp->set_a(c.a);
    }

    proto.set_arrowhead(static_cast<int>(arrowhead));

    return proto;
}

NurbsCurve NurbsCurve::from_proto(const laika_proto::NurbsCurve& proto) {

    NurbsCurve curve(
        proto.dimension(),
        proto.is_rational(),
        proto.order(),
        proto.cv_count()
    );

    if (!proto.guid().empty())
        curve.guid() = proto.guid();

    curve.name = proto.name();
    curve.is_visible = !proto.has_is_visible() || proto.is_visible();
    curve.is_locked = proto.is_locked();

    if (proto.width() != 0.0)
        curve.width = proto.width();
    else
        curve.width = 1.0;

    curve.m_nurbsknot.clear();

    for (int i = 0; i < proto.nurbsknots_size(); ++i)
        curve.m_nurbsknot.push_back(proto.nurbsknots(i));

    curve.m_cv.clear();

    for (int i = 0; i < proto.cvs_size(); ++i)
        curve.m_cv.push_back(proto.cvs(i));

    for (int i = 0; i < proto.pointcolors_size(); ++i) {
        const laika_proto::Color& c = proto.pointcolors(i);
        curve.pointcolors.push_back(Color(
            c.r(),
            c.g(),
            c.b(),
            c.a()
        ));
    }

    for (int i = 0; i < proto.linecolors_size(); ++i) {
        const laika_proto::Color& c = proto.linecolors(i);
        curve.linecolors.push_back(Color(
            c.r(),
            c.g(),
            c.b(),
            c.a()
        ));
    }

    if (proto.arrowhead() > 0 && proto.arrowhead() < 4)
        curve.arrowhead = static_cast<Arrowhead>(proto.arrowhead());

    return curve;
}

std::string NurbsCurve::pb_dumps() const {
    return to_proto().SerializeAsString();
}

NurbsCurve NurbsCurve::pb_loads(const std::string& data) {

    laika_proto::NurbsCurve proto;

    if (!proto.ParseFromString(data))
        throw std::runtime_error("Failed to parse NurbsCurve protobuf data");

    return from_proto(proto);
}

void NurbsCurve::pb_dump(const std::string& filename) const {

    const std::string data = pb_dumps();
    std::ofstream file(filename, std::ios::binary);
    file.write(data.data(), data.size());
}

NurbsCurve NurbsCurve::pb_load(const std::string& filename) {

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
std::string NurbsCurve::str() const {
    return fmt::format(
        "NurbsCurve(name={}, degree={}, cvs={})",
        name,
        degree(),
        cv_count()
    );
}

std::string NurbsCurve::repr() const {

    std::string result = "NurbsCurve(\n";
    result += fmt::format("  name={},\n", name);
    result += fmt::format("  degree={},\n", degree());
    result += fmt::format("  cvs={},\n", m_cv_count);
    result += fmt::format("  rational={},\n", m_is_rat != 0);
    result += "  control_points=[\n";

    for (int i = 0; i < m_cv_count; ++i) {
        const Point p = get_cv(i);
        result += fmt::format(
            "    {:.6f}, {:.6f}, {:.6f}\n",
            p[0],
            p[1],
            p[2]
        );
    }

    result += "  ]\n)";

    return result;
}

std::ostream& operator<<(std::ostream& os, const NurbsCurve& curve) {

    os << curve.str();

    return os;
}

// ═══════════════════════════════════════════════════════════════════════════
// Private helpers
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsCurve::span_is_linear(int span_index, double min_length, double tolerance) const {

    if (!is_valid())
        return false;

    if (span_index < 0 || span_index >= m_cv_count - m_order)
        return false;

    if (m_dim < 2 || m_dim > 3)
        return false;

    const int ki = span_index + m_order - 2;

    if (m_nurbsknot[ki] >= m_nurbsknot[ki + 1])
        return false;

    int mult_start = 1;

    for (int i = ki - 1; i >= 0 && m_nurbsknot[i] == m_nurbsknot[ki]; i--)
        mult_start++;

    int mult_end = 1;
    const int kc = nurbsknot_count();

    for (int i = ki + 2; i < kc && m_nurbsknot[i] == m_nurbsknot[ki + 1]; i++)
        mult_end++;

    if (mult_start < m_order - 1 || mult_end < m_order - 1)
        return false;

    const Point p0 = get_cv(span_index);
    const Point p1 = get_cv(span_index + m_order - 1);
    const Vector line_vec = p1 - p0;
    const double line_length = line_vec.magnitude();

    if (line_length < min_length)
        return false;

    for (int i = 1; i < m_order - 1; i++) {
        const Point p = get_cv(span_index + i);
        const Vector v = p - p0;

        if (line_vec.cross(v).magnitude() / line_length > tolerance)
            return false;

        const double t = v.dot(line_vec) / (line_length * line_length);

        if (t < -0.01 || t > 1.01)
            return false;
    }

    return true;
}

bool NurbsCurve::span_is_singular(int span_index) const {

    if (!is_valid())
        return false;

    if (span_index < 0 || span_index >= m_cv_count - m_order)
        return false;

    const int ki = span_index + m_order - 2;

    if (m_nurbsknot[ki] >= m_nurbsknot[ki + 1])
        return true;

    const Point p0 = get_cv(span_index);

    for (int i = 1; i < m_order; i++)
        if (p0.distance(get_cv(span_index + i)) > 1e-12)
            return false;

    return true;
}

int NurbsCurve::find_span(double t) const {

    const double* nurbsknot = m_nurbsknot.data() + (m_order - 2);
    const int len = m_cv_count - m_order + 2;

    if (t <= nurbsknot[0])
        return 0;

    if (t >= nurbsknot[len - 1])
        return len - 2;

    int low = 0;
    int high = len - 1;

    while (high > low + 1) {
        const int mid = (low + high) / 2;

        if (t < nurbsknot[mid])
            high = mid;
        else
            low = mid;
    }

    return low;
}

void NurbsCurve::deep_copy_from(const NurbsCurve& src) {

    m_dim = src.m_dim;
    m_is_rat = src.m_is_rat;
    m_order = src.m_order;
    m_cv_count = src.m_cv_count;
    m_cv_stride = src.m_cv_stride;
    m_nurbsknot = src.m_nurbsknot;
    m_cv = src.m_cv;
    _guid.clear();
    name = src.name;
    is_visible = src.is_visible;
    is_locked = src.is_locked;
    width = src.width;
    pointcolors = src.pointcolors;
    linecolors = src.linecolors;
    arrowhead = src.arrowhead;
}

bool NurbsCurve::evaluate_nurbs_de_boor(
    int cv_dim,
    int order,
    int cv_stride,
    double* cv,
    const double* nurbsknots,
    int side,
    double t
) {

    const int degree = order - 1;

    if (nurbsknots[degree - 1] == nurbsknots[degree])
        return false;

    if (side < 0)
        return de_boor_end(
            cv_dim,
            order,
            cv_stride,
            cv,
            nurbsknots,
            t
        );

    return de_boor_start(
        cv_dim,
        order,
        cv_stride,
        cv,
        nurbsknots,
        t
    );
}

bool NurbsCurve::de_boor_end(
    int cv_dim,
    int order,
    int cv_stride,
    double* cv,
    const double* nurbsknots,
    double t
) {

    const int degree = order - 1;
    const double t0 = nurbsknots[degree - 1];
    const double t1 = nurbsknots[degree];

    if (t == t1 && t1 == nurbsknots[2 * degree - 1])
        return true;

    const bool fully_multiple = (t0 == nurbsknots[0]);
    const int kn = degree - 1;
    std::vector<double> delta_t(degree, 0.0);

    if (!fully_multiple)
        for (int idx = 0; idx < degree; idx++)
            delta_t[idx] = t - nurbsknots[kn - idx];

    for (int k = order - 1; k >= 1; k--) {
        for (int i = k - 1; i >= 0; i--) {
            const int di = k - 1 - i;
            double alpha1;

            if (fully_multiple)
                alpha1 = (t - t0) / (nurbsknots[kn + k - di] - t0);
            else
                alpha1 = delta_t[di] / (nurbsknots[kn + k - di] - nurbsknots[kn - di]);

            const double alpha0 = 1.0 - alpha1;
            const int row1 = (order - k + i) * cv_stride;
            const int row0 = row1 - cv_stride;

            for (int j = 0; j < cv_dim; j++)
                cv[row1 + j] = cv[row0 + j] * alpha0 + cv[row1 + j] * alpha1;
        }
    }

    return true;
}

bool NurbsCurve::de_boor_start(
    int cv_dim,
    int order,
    int cv_stride,
    double* cv,
    const double* nurbsknots,
    double t
) {

    const int degree = order - 1;
    const double t0 = nurbsknots[degree - 1];
    const double t1 = nurbsknots[degree];

    if (t == t0 && t0 == nurbsknots[0])
        return true;

    const bool fully_multiple = (t1 == nurbsknots[2 * degree - 1]);
    const int kn = degree;
    std::vector<double> delta_t(degree, 0.0);

    if (!fully_multiple)
        for (int idx = 0; idx < degree; idx++)
            delta_t[idx] = nurbsknots[kn + idx] - t;

    for (int k = order - 1; k >= 1; k--) {
        for (int i = 0; i < k; i++) {
            double alpha0;

            if (fully_multiple)
                alpha0 = (t1 - t) / (t1 - nurbsknots[kn - k + i]);
            else
                alpha0 = delta_t[i] / (nurbsknots[kn + i] - nurbsknots[kn - k + i]);

            const double alpha1 = 1.0 - alpha0;
            const int row0 = i * cv_stride;
            const int row1 = row0 + cv_stride;

            for (int j = 0; j < cv_dim; j++)
                cv[row0 + j] = cv[row0 + j] * alpha0 + cv[row1 + j] * alpha1;
        }
    }

    return true;
}

bool NurbsCurve::solve_dense(
    std::vector<std::vector<double>>& matrix,
    std::vector<double>& rhs,
    int n,
    int dim
) {

    for (int col = 0; col < n; col++) {
        int pivot = col;

        for (int row = col + 1; row < n; row++)
            if (std::fabs(matrix[row][col]) > std::fabs(matrix[pivot][col]))
                pivot = row;

        if (pivot != col) {
            std::swap(matrix[col], matrix[pivot]);

            for (int d = 0; d < dim; d++)
                std::swap(rhs[col * dim + d], rhs[pivot * dim + d]);
        }

        if (std::fabs(matrix[col][col]) < 1e-300)
            return false;

        for (int row = col + 1; row < n; row++) {
            const double factor = matrix[row][col] / matrix[col][col];

            for (int j = col; j < n; j++)
                matrix[row][j] -= factor * matrix[col][j];

            for (int d = 0; d < dim; d++)
                rhs[row * dim + d] -= factor * rhs[col * dim + d];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        for (int d = 0; d < dim; d++) {
            double sum = rhs[i * dim + d];

            for (int j = i + 1; j < n; j++)
                sum -= matrix[i][j] * rhs[j * dim + d];

            rhs[i * dim + d] = sum / matrix[i][i];
        }
    }

    return true;
}

void NurbsCurve::arc_length_table(
    std::vector<double>& parameters,
    std::vector<double>& lengths
) const {

    const std::vector<double> spans = get_span_vector();
    parameters = {spans.front()};
    lengths = {0.0};

    for (size_t i = 1; i < spans.size(); ++i)
        arc_length_interval(
            spans[i - 1],
            spans[i],
            arc_length_gauss(spans[i - 1], spans[i]),
            0,
            parameters,
            lengths
        );
}

void NurbsCurve::arc_length_interval(
    double ta,
    double tb,
    double whole,
    int depth,
    std::vector<double>& parameters,
    std::vector<double>& lengths
) const {

    const double mid = std::midpoint(ta, tb);
    const double left = arc_length_gauss(ta, mid);
    const double right = arc_length_gauss(mid, tb);

    if (depth < 12 && std::abs(left + right - whole) > 1e-12 * (left + right)) {
        arc_length_interval(
            ta,
            mid,
            left,
            depth + 1,
            parameters,
            lengths
        );
        arc_length_interval(
            mid,
            tb,
            right,
            depth + 1,
            parameters,
            lengths
        );

        return;
    }

    parameters.push_back(mid);
    lengths.push_back(lengths.back() + left);
    parameters.push_back(tb);
    lengths.push_back(lengths.back() + right);
}

double NurbsCurve::arc_length_gauss(double ta, double tb) const {

    static const double GL_NODES[5] =
        {-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640};
    static const double GL_WEIGHTS[5] = {
        0.2369268850561891,
        0.4786286704993665,
        0.5688888888888889,
        0.4786286704993665,
        0.2369268850561891
    };

    const double mid = (ta + tb) * 0.5;
    const double half = (tb - ta) * 0.5;
    double sum = 0.0;

    for (int i = 0; i < 5; i++)
        sum += GL_WEIGHTS[i] * evaluate(mid + half * GL_NODES[i], 1)[1].magnitude();

    return half * sum;
}

double NurbsCurve::find_t_at_s(
    double s_target,
    const std::vector<double>& t_vals,
    const std::vector<double>& s_vals
) const {

    const int n_samples = static_cast<int>(t_vals.size()) - 1;

    if (s_target <= 0.0)
        return t_vals[0];

    if (s_target >= s_vals[n_samples])
        return t_vals[n_samples];

    int lo = 0;
    int hi = n_samples;

    while (hi - lo > 1) {
        const int mid = (lo + hi) / 2;

        if (s_vals[mid] < s_target)
            lo = mid;
        else
            hi = mid;
    }

    const double frac = (s_target - s_vals[lo]) / (s_vals[hi] - s_vals[lo]);
    double t = t_vals[lo] + frac * (t_vals[hi] - t_vals[lo]);
    double t_lo = t_vals[lo];
    double t_hi = t_vals[hi];

    for (int iter = 0; iter < 20; iter++) {
        const double error = s_vals[lo] + arc_length_gauss(t_vals[lo], t) - s_target;

        if (std::abs(error) <
            std::max(1e-12, s_target * 4.0 * std::numeric_limits<double>::epsilon()))
            break;

        const double speed = evaluate(t, 1)[1].magnitude();
        const double t_new = t - error / speed;

        if (speed < 1e-14 || t_new <= t_lo || t_new >= t_hi) {
            if (error > 0)
                t_hi = t;
            else
                t_lo = t;

            t = (t_lo + t_hi) * 0.5;
        } else {
            t = t_new;
        }
    }

    return t;
}

Plane NurbsCurve::frenet_frame(const Point& origin, const Vector& d1, const Vector& d2) {

    if (d1.magnitude() < 1e-14)
        return Plane::invalid();

    Vector T = d1;
    T.normalize_self();

    const double d2_dot_T = d2.dot(T);
    Vector N = d2 - T * d2_dot_T;
    double n_mag = N.magnitude();

    if (n_mag < 1e-14) {
        N = T.cross(Vector(0, 0, 1));
        n_mag = N.magnitude();

        if (n_mag < 1e-14) {
            N = T.cross(Vector(0, 1, 0));
            n_mag = N.magnitude();
        }
    }

    if (n_mag > 1e-14)
        N.normalize_self();

    Vector B = T.cross(N);
    B.normalize_self();

    return Plane::from_frame(
        origin,
        T,
        N,
        B
    );
}

Vector NurbsCurve::bessel_tangent(
    const std::vector<Point>& points,
    int i0,
    int i1,
    int i2
) {

    const double d01 = points[i0].distance(points[i1]);
    const double d21 = points[i2].distance(points[i1]);

    if (d01 + d21 < 1e-300)
        return Vector(0, 0, 0);

    const double s = d01 / (d01 + d21);
    const double t = 1.0 - s;
    const double denom = 2.0 * s * t;

    if (denom < 1e-16) {
        Vector chord = points[i1] - points[i0];

        if (!chord.normalize_self())
            return Vector(0, 0, 0);

        return chord;
    }

    const double cvx = (-t * t * points[i0][0] + points[i1][0] - s * s * points[i2][0]) / denom;
    const double cvy = (-t * t * points[i0][1] + points[i1][1] - s * s * points[i2][1]) / denom;
    const double cvz = (-t * t * points[i0][2] + points[i1][2] - s * s * points[i2][2]) / denom;
    Vector tangent = Point(cvx, cvy, cvz) - points[i0];

    if (!tangent.normalize_self())
        return Vector(0, 0, 0);

    return tangent;
}

Vector NurbsCurve::lagrange_tangent(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    int i0,
    int m,
    double t
) {

    Vector result(0, 0, 0);

    for (int j = 0; j < m; j++) {
        const double uj = params[i0 + j];
        double dsum = 0.0;

        for (int i = 0; i < m; i++) {
            if (i == j)
                continue;

            double term = 1.0 / (uj - params[i0 + i]);

            for (int k = 0; k < m; k++) {
                if (k == j || k == i)
                    continue;

                term *= (t - params[i0 + k]) / (uj - params[i0 + k]);
            }

            dsum += term;
        }

        const Point& Pj = points[i0 + j];
        result += Vector(Pj[0], Pj[1], Pj[2]) * dsum;
    }

    return result;
}

/// Return whether the parameters are finite and increase strictly.
static bool is_increasing(const std::vector<double>& params) {

    for (size_t i = 0; i < params.size(); ++i)
        if (!std::isfinite(params[i]) || (i && params[i] <= params[i - 1]))
            return false;

    return true;
}

/// Return whether the smallest parameter step is more than rounding beside the largest.
static bool has_resolvable_steps(const std::vector<double>& params) {

    double dmin = 1e300;
    double dmax = 0.0;

    for (size_t i = 0; i + 1 < params.size(); i++) {
        const double d = params[i + 1] - params[i];

        if (d < dmin)
            dmin = d;

        if (d > dmax)
            dmax = d;
    }

    return dmax > 0.0 && dmax * SQRT_EPSILON < dmin;
}

/// Rows of a cyclic tridiagonal system, whose corners sit in the first lower and last upper value.
struct CyclicSystem {
    std::vector<double> lower; // Coefficients left of the diagonal.
    std::vector<double> diagonal; // Diagonal coefficients.
    std::vector<double> upper; // Coefficients right of the diagonal.
    std::vector<double> rhs; // Four right-hand columns per row, the last free.
};

/// Return the interpolation conditions of a periodic cubic.
static CyclicSystem cyclic_system(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const std::vector<double>& knots
) {

    const int n = static_cast<int>(points.size());
    CyclicSystem system;
    system.lower.resize(n);
    system.diagonal.resize(n);
    system.upper.resize(n);
    system.rhs.assign(n * 4, 0.0);

    for (int i = 0; i < n; ++i) {
        const std::vector<double> basis = nurbsknot::eval_basis(
            4,
            knots,
            i,
            params[i]
        );
        system.lower[i] = basis[0];
        system.diagonal[i] = basis[1];
        system.upper[i] = basis[2];

        for (int d = 0; d < 3; ++d)
            system.rhs[i * 4 + d] = points[i][d];
    }

    return system;
}

/// Return a 3D curve over the knots with its controls set from flat ones, from an index on.
static NurbsCurve curve_from_flat(
    int order,
    int cv_count,
    const std::vector<double>& nurbsknots,
    const std::vector<double>& flat,
    int first
) {

    NurbsCurve curve(
        3,
        false,
        order,
        cv_count
    );
    const int count = static_cast<int>(flat.size()) / 3;

    for (int i = 0; i < order + cv_count - 2; i++)
        curve.set_nurbsknot(i, nurbsknots[i]);

    for (int i = 0; i < count; i++)
        curve.set_cv(first + i, Point(flat[i * 3], flat[i * 3 + 1], flat[i * 3 + 2]));

    return curve;
}

/// Return a closed 3D curve over the knots, whose first controls repeat after its flat ones.
static NurbsCurve wrapped_curve_from_flat(
    int order,
    const std::vector<double>& nurbsknots,
    const std::vector<double>& flat
) {

    const int count = static_cast<int>(flat.size()) / 3;
    NurbsCurve curve = curve_from_flat(
        order,
        count + order - 1,
        nurbsknots,
        flat,
        0
    );

    for (int i = 0; i < order - 1; i++)
        curve.set_cv(count + i, curve.get_cv(i));

    return curve;
}

/// Solve the controls of a periodic cubic through the points by a bordered tridiagonal system.
static bool periodic_interpolation_cvs(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const std::vector<double>& knots,
    std::vector<double>& cv
) {

    const int n = static_cast<int>(points.size());
    CyclicSystem system = cyclic_system(points, params, knots);
    const double alpha = system.lower.front();
    const double beta = system.upper.back();
    const double gamma = -system.diagonal.front();

    if (std::abs(gamma) < 1e-14)
        return false;

    system.diagonal.front() -= gamma;
    system.diagonal.back() -= alpha * beta / gamma;
    system.lower.front() = 0.0;
    system.upper.back() = 0.0;
    system.rhs[3] = gamma;
    system.rhs[(n - 1) * 4 + 3] = beta;
    std::vector<double> solution;

    if (!nurbsknot::solve_tridiagonal(
        4,
        n,
        system.lower,
        system.diagonal,
        system.upper,
        system.rhs,
        solution
    ))
        return false;

    const double divisor = 1.0 + solution[3] + alpha * solution[(n - 1) * 4 + 3] / gamma;

    if (std::abs(divisor) < 1e-14)
        return false;

    cv.resize(n * 3);

    for (int d = 0; d < 3; ++d) {
        const double correction = (solution[d] + alpha * solution[(n - 1) * 4 + d] / gamma) /
            divisor;

        for (int i = 0; i < n; ++i)
            cv[((i + 1) % n) * 3 + d] = solution[i * 4 + d] - correction * solution[i * 4 + 3];
    }

    return true;
}

NurbsCurve NurbsCurve::create_interpolated_periodic(
    const std::vector<Point>& points,
    CurveNurbsKnotStyle parameterization
) {

    return create_interpolated(
        points,
        periodic_interpolation_parameters(points, parameterization),
        true
    );
}

NurbsCurve NurbsCurve::create_interpolated(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    bool periodic,
    CurveInterpStyle end_condition
) {

    const int n = static_cast<int>(points.size());

    if (n < 2 || (periodic && n < 3) || !is_increasing(params))
        return NurbsCurve();

    if (params.size() != points.size() + static_cast<size_t>(periodic))
        return NurbsCurve();

    if (n == 2) {
        NurbsCurve curve = create(false, 1, points);
        curve.set_domain(params.front(), params.back());

        return curve;
    }

    if (!has_resolvable_steps(params))
        return NurbsCurve();

    std::vector<double> cv;

    if (periodic) {
        const std::vector<double> knots = periodic_interpolation_nurbsknots(params, n + 3);

        if (!periodic_interpolation_cvs(
            points,
            params,
            knots,
            cv
        ))
            return NurbsCurve();

        return wrapped_curve_from_flat(4, knots, cv);
    }

    const std::vector<double> knots = nurbsknot::build_interp_nurbsknots(params, 3);
    cv = interpolation_end_cvs(points, params, end_condition);

    if (!solve_interpolation_cvs(
        points,
        params,
        knots,
        cv
    ))
        return NurbsCurve();

    return curve_from_flat(
        4,
        n + 2,
        knots,
        cv,
        0
    );
}

NurbsCurve NurbsCurve::create_interpolated_with_end_derivatives(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const Vector& start_derivative,
    const Vector& end_derivative
) {

    const int n = static_cast<int>(points.size());

    if (n < 3 || params.size() != points.size() || !is_increasing(params))
        return NurbsCurve();

    for (const Point& point : points)
        if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2]))
            return NurbsCurve();

    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0;

    for (int i = 1; i < n; ++i) {
        minimum = std::min(minimum, params[i] - params[i - 1]);
        maximum = std::max(maximum, params[i] - params[i - 1]);
    }

    if (maximum <= 0 || maximum * SQRT_EPSILON >= minimum)
        return NurbsCurve();

    const std::vector<double> knots = nurbsknot::build_interp_nurbsknots(params, 3);
    std::vector<double> cv = interpolation_end_cvs(points, params, CurveInterpStyle::Occt);

    for (int d = 0; d < 3; ++d) {
        cv[3 + d] = points.front()[d] + (params[1] - params[0]) * start_derivative[d] / 3;
        cv[n * 3 + d] = points.back()[d] - (params[n - 1] - params[n - 2]) * end_derivative[d] / 3;

        if (!std::isfinite(cv[3 + d]) || !std::isfinite(cv[n * 3 + d]))
            return NurbsCurve();
    }

    if (!solve_interpolation_cvs(
        points,
        params,
        knots,
        cv
    ))
        return NurbsCurve();

    return curve_from_flat(
        4,
        n + 2,
        knots,
        cv,
        0
    );
}

std::vector<double> NurbsCurve::periodic_interpolation_parameters(
    const std::vector<Point>& points,
    CurveNurbsKnotStyle parameterization
) {

    const int n = static_cast<int>(points.size());
    CurveNurbsKnotStyle base_style = CurveNurbsKnotStyle::Chord;

    if (parameterization == CurveNurbsKnotStyle::UniformPeriodic)
        base_style = CurveNurbsKnotStyle::Uniform;

    if (parameterization == CurveNurbsKnotStyle::ChordSquareRootPeriodic)
        base_style = CurveNurbsKnotStyle::ChordSquareRoot;

    std::vector<double> params(n + 1, 0.0);

    if (base_style == CurveNurbsKnotStyle::Uniform) {
        for (int i = 1; i <= n; i++)
            params[i] = static_cast<double>(i);

        return params;
    }

    for (int i = 1; i < n; i++) {
        double d = points[i - 1].distance(points[i]);

        if (base_style == CurveNurbsKnotStyle::ChordSquareRoot)
            d = std::sqrt(d);

        params[i] = params[i - 1] + d;
    }

    double d_close = points[n - 1].distance(points[0]);

    if (base_style == CurveNurbsKnotStyle::ChordSquareRoot)
        d_close = std::sqrt(d_close);

    params[n] = params[n - 1] + d_close;

    return params;
}

std::vector<double> NurbsCurve::periodic_interpolation_nurbsknots(
    const std::vector<double>& params,
    int cv_count
) {

    const int n = static_cast<int>(params.size()) - 1;
    std::vector<double> nurbsknots(cv_count + 2);

    for (int i = 0; i <= n; i++)
        nurbsknots[i + 2] = params[i];

    nurbsknots[cv_count] = nurbsknots[3] - nurbsknots[2] + nurbsknots[cv_count - 1];
    nurbsknots[1] = nurbsknots[cv_count - 2] - nurbsknots[cv_count - 1] + nurbsknots[2];
    nurbsknots[cv_count + 1] = nurbsknots[4] - nurbsknots[3] + nurbsknots[cv_count];
    nurbsknots[0] = nurbsknots[cv_count - 3] - nurbsknots[cv_count - 2] + nurbsknots[1];

    return nurbsknots;
}

NurbsCurve NurbsCurve::create_interpolated_clamped(
    const std::vector<Point>& points,
    CurveNurbsKnotStyle parameterization,
    CurveInterpStyle end_condition
) {

    const int n = static_cast<int>(points.size());
    const std::vector<double> pts = flatten_points(points, n);

    return create_interpolated(
        points,
        nurbsknot::compute_parameters(
            pts.data(),
            n,
            3,
            parameterization
        ),
        false,
        end_condition
    );
}

/// Return flat controls that pass the points on, with a control along the tangent at either end.
static std::vector<double> end_controls(
    const std::vector<Point>& points,
    double s0,
    const Vector& tan_start,
    double s1,
    const Vector& tan_end
) {

    const int n = static_cast<int>(points.size());
    std::vector<double> cv((n + 2) * 3);

    for (int d = 0; d < 3; d++) {
        cv[d] = points[0][d];
        cv[3 + d] = points[0][d] + s0 * tan_start[d];
        cv[n * 3 + d] = points[n - 1][d] + s1 * tan_end[d];
        cv[(n + 1) * 3 + d] = points[n - 1][d];
    }

    for (int i = 1; i <= n - 2; i++)
        for (int d = 0; d < 3; d++)
            cv[(i + 1) * 3 + d] = points[i][d];

    return cv;
}

std::vector<double> NurbsCurve::interpolation_end_cvs(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    CurveInterpStyle end_condition
) {

    const int n = static_cast<int>(points.size());
    Vector tan_start;
    Vector tan_end;
    double s0;
    double s1;

    if (end_condition == CurveInterpStyle::Occt) {
        int deg_t = 3;

        if (n == 3)
            deg_t = 2;

        tan_start = lagrange_tangent(
            points,
            params,
            0,
            deg_t + 1,
            params[0]
        );
        tan_end = lagrange_tangent(
            points,
            params,
            n - 1 - deg_t,
            deg_t + 1,
            params[n - 1]
        );
        s0 = (params[1] - params[0]) / 3.0;
        s1 = -(params[n - 1] - params[n - 2]) / 3.0;
    } else {
        tan_start = bessel_tangent(
            points,
            0,
            1,
            2
        );

        tan_end = -bessel_tangent(
            points,
            n - 1,
            n - 2,
            n - 3
        );
        s0 = points[0].distance(points[1]) / 3.0;
        s1 = -points[n - 1].distance(points[n - 2]) / 3.0;
    }

    return end_controls(
        points,
        s0,
        tan_start,
        s1,
        tan_end
    );
}

bool NurbsCurve::solve_interpolation_cvs(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const std::vector<double>& nurbsknots,
    std::vector<double>& cv
) {

    const int n = static_cast<int>(points.size());
    const int dim = 3;
    const int order = 4;
    const int sys_n = n;
    std::vector<double> lower(sys_n, 0.0);
    std::vector<double> diag(sys_n, 0.0);
    std::vector<double> upper(sys_n, 0.0);
    std::vector<double> rhs(sys_n * dim);
    diag[0] = 1.0;

    for (int d = 0; d < dim; d++)
        rhs[d] = cv[dim + d];

    for (int i = 1; i <= n - 2; i++) {
        const std::vector<double> basis = nurbsknot::eval_basis(
            order,
            nurbsknots,
            i,
            params[i]
        );
        lower[i] = basis[0];
        diag[i] = basis[1];
        upper[i] = basis[2];

        for (int d = 0; d < dim; d++)
            rhs[i * dim + d] = points[i][d];
    }

    diag[n - 1] = 1.0;

    for (int d = 0; d < dim; d++)
        rhs[(n - 1) * dim + d] = cv[n * dim + d];

    std::vector<double> solution;

    if (!nurbsknot::solve_tridiagonal(
        dim,
        sys_n,
        lower,
        diag,
        upper,
        rhs,
        solution
    ))
        return false;

    for (int i = 0; i < sys_n; i++)
        for (int d = 0; d < dim; d++)
            cv[(i + 1) * dim + d] = solution[i * dim + d];

    return true;
}

std::vector<double> NurbsCurve::flatten_points(const std::vector<Point>& points, int count) {

    std::vector<double> flat(count * 3);

    for (int i = 0; i < count; i++) {
        flat[i * 3] = points[i][0];
        flat[i * 3 + 1] = points[i][1];
        flat[i * 3 + 2] = points[i][2];
    }

    return flat;
}

/// Return the chord length up to each of n points, and around back to the first.
static std::vector<double> closed_chord_parameters(const std::vector<Point>& points, int n) {

    std::vector<double> params(n + 1, 0.0);

    for (int i = 1; i < n; i++)
        params[i] = params[i - 1] + points[i - 1].distance(points[i]);

    params[n] = params[n - 1] + points[n - 1].distance(points[0]);

    return params;
}

/// Add the normal equations of a periodic least-squares fit, one row per distinct control.
static void add_periodic_normal_rows(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const std::vector<double>& nurbsknots,
    int order,
    std::vector<std::vector<double>>& NtN,
    std::vector<double>& cv
) {

    const int n = static_cast<int>(params.size()) - 1;
    const int period = static_cast<int>(NtN.size());

    for (int k = 0; k < n; k++) {
        const int span = nurbsknot::find_span(
            order,
            period + order - 1,
            nurbsknots,
            params[k]
        );
        const std::vector<double> basis = nurbsknot::eval_basis(
            order,
            nurbsknots,
            span,
            params[k]
        );

        for (int a = 0; a < order; a++) {
            const int ci = (span + a) % period;

            for (int d = 0; d < 3; d++)
                cv[ci * 3 + d] += basis[a] * points[k][d];

            for (int b = 0; b < order; b++)
                NtN[ci][(span + b) % period] += basis[a] * basis[b];
        }
    }
}

NurbsCurve NurbsCurve::create_fitted_periodic(
    const std::vector<Point>& points,
    int num_cvs,
    int degree
) {

    const int dim = 3;
    const int order = degree + 1;
    int n = static_cast<int>(points.size());

    if (n >= 2 && points[0].distance(points[n - 1]) < 1e-10)
        n--;

    if (n <= num_cvs || num_cvs < order) {
        if (n < 3)
            return NurbsCurve();

        const std::vector<Point> distinct(points.begin(), points.begin() + n);

        return create_interpolated(distinct, CurveNurbsKnotStyle::ChordPeriodic);
    }

    const std::vector<double> params = closed_chord_parameters(points, n);

    if (params[n] < 1e-14)
        return NurbsCurve();

    const std::vector<double> ppts = flatten_points(points, n);
    const std::vector<double> nurbsknots = nurbsknot::build_fitted_nurbsknots_periodic_adaptive(
        params,
        ppts.data(),
        n,
        dim,
        num_cvs,
        degree
    );
    std::vector<std::vector<double>> NtN(num_cvs, std::vector<double>(num_cvs, 0.0));
    std::vector<double> cv(num_cvs * dim, 0.0);

    add_periodic_normal_rows(
        points,
        params,
        nurbsknots,
        order,
        NtN,
        cv
    );

    if (!solve_dense(
        NtN,
        cv,
        num_cvs,
        dim
    ))
        return NurbsCurve();

    return wrapped_curve_from_flat(order, nurbsknots, cv);
}

NurbsCurve NurbsCurve::create_fitted_clamped(
    const std::vector<Point>& points,
    int num_cvs,
    int degree
) {

    const int m = static_cast<int>(points.size());

    if (m <= num_cvs || num_cvs < degree + 1)
        return create_interpolated(points);

    const std::vector<double> pts = flatten_points(points, m);
    const std::vector<double> params = nurbsknot::compute_parameters(
        pts.data(),
        m,
        3,
        CurveNurbsKnotStyle::Chord
    );
    const std::vector<double> nurbsknots = nurbsknot::build_fitted_nurbsknots_adaptive(
        params,
        pts.data(),
        m,
        3,
        num_cvs,
        degree
    );
    const int sys_n = num_cvs - 2;
    std::vector<double> band(sys_n * (degree + 1), 0.0);
    std::vector<double> rhs(sys_n * 3, 0.0);
    fitted_band_system(
        points,
        params,
        nurbsknots,
        num_cvs,
        degree,
        band,
        rhs
    );

    if (!nurbsknot::solve_banded_spd(
        3,
        sys_n,
        degree,
        band,
        rhs
    ))
        return create_interpolated(points);

    NurbsCurve curve = curve_from_flat(
        degree + 1,
        num_cvs,
        nurbsknots,
        rhs,
        1
    );
    curve.set_cv(0, points[0]);
    curve.set_cv(num_cvs - 1, points[m - 1]);

    return curve;
}

/// Return point k less what the fixed end controls 0 and last give there.
static xyz point_without_ends(
    const std::vector<Point>& points,
    int k,
    const std::vector<double>& basis,
    int span,
    int last
) {

    xyz rest{points[k][0], points[k][1], points[k][2]};

    for (size_t a = 0; a < basis.size(); a++) {
        const int ci = span + static_cast<int>(a);

        if (ci == 0)
            for (int d = 0; d < 3; d++)
                rest[d] -= basis[a] * points.front()[d];

        if (ci == last)
            for (int d = 0; d < 3; d++)
                rest[d] -= basis[a] * points.back()[d];
    }

    return rest;
}

void NurbsCurve::fitted_band_system(
    const std::vector<Point>& points,
    const std::vector<double>& params,
    const std::vector<double>& nurbsknots,
    int num_cvs,
    int degree,
    std::vector<double>& band,
    std::vector<double>& rhs
) {

    const int m = static_cast<int>(points.size());
    const int dim = 3;
    const int order = degree + 1;
    const int n = num_cvs - 1;
    const int bw1 = degree + 1;

    for (int k = 1; k < m - 1; k++) {
        const int span = nurbsknot::find_span(
            order,
            num_cvs,
            nurbsknots,
            params[k]
        );
        const std::vector<double> basis = nurbsknot::eval_basis(
            order,
            nurbsknots,
            span,
            params[k]
        );
        const xyz rk = point_without_ends(
            points,
            k,
            basis,
            span,
            n
        );

        for (int a = 0; a < order; a++) {
            const int ci = span + a;

            if (ci < 1 || ci > n - 1)
                continue;

            const int ri = ci - 1;

            for (int d = 0; d < dim; d++)
                rhs[ri * dim + d] += basis[a] * rk[d];

            for (int b = a; b < order; b++) {
                const int cj = span + b;

                if (cj < 1 || cj > n - 1)
                    continue;

                const int rj = cj - 1;
                band[rj * bw1 + (rj - ri)] += basis[a] * basis[b];
            }
        }
    }
}

void NurbsCurve::promote_to_3d(std::vector<NurbsCurve>& segs) {

    bool any2 = false;
    bool any3 = false;

    for (const NurbsCurve& c : segs) {
        if (c.m_dim == 2)
            any2 = true;
        else if (c.m_dim == 3)
            any3 = true;
    }

    if (!any2 || !any3)
        return;

    for (NurbsCurve& c : segs) {
        if (c.m_dim != 2)
            continue;

        const int os = c.m_cv_stride;
        const int ns = os + 1;
        std::vector<double> cv(static_cast<size_t>(c.m_cv_count) * ns, 0.0);

        for (int i = 0; i < c.m_cv_count; ++i) {
            cv[static_cast<size_t>(i) * ns] = c.m_cv[static_cast<size_t>(i) * os];
            cv[static_cast<size_t>(i) * ns + 1] = c.m_cv[static_cast<size_t>(i) * os + 1];

            if (c.m_is_rat)
                cv[static_cast<size_t>(i) * ns + 3] = c.m_cv[static_cast<size_t>(i) * os + 2];
        }

        c.m_cv = std::move(cv);
        c.m_cv_stride = ns;
        c.m_dim = 3;
    }
}

std::vector<std::vector<NurbsCurve>> NurbsCurve::chain_segments(
    const std::vector<NurbsCurve>& segs,
    double tolerance
) {

    std::vector<std::vector<NurbsCurve>> chains;
    std::vector<bool> used(segs.size(), false);

    for (size_t i = 0; i < segs.size(); i++) {
        if (used[i])
            continue;

        used[i] = true;

        std::vector<NurbsCurve> chain;
        chain.push_back(segs[i]);
        bool grown = !segs[i].is_closed();

        while (grown) {
            grown = false;
            const Point start = chain.front().point_at_start();
            const Point end = chain.back().point_at_end();

            for (size_t j = 0; j < segs.size(); j++) {
                if (used[j] || segs[j].is_closed())
                    continue;

                const Point s = segs[j].point_at_start();
                const Point e = segs[j].point_at_end();

                if (s.distance(end) <= tolerance) {
                    chain.push_back(segs[j]);
                } else if (e.distance(end) <= tolerance) {
                    NurbsCurve r = segs[j];
                    r.reverse();
                    chain.push_back(r);
                } else if (e.distance(start) <= tolerance) {
                    chain.insert(chain.begin(), segs[j]);
                } else if (s.distance(start) <= tolerance) {
                    NurbsCurve r = segs[j];
                    r.reverse();
                    chain.insert(chain.begin(), r);
                } else {
                    continue;
                }

                used[j] = true;
                grown = true;
                break;
            }
        }

        chains.push_back(chain);
    }

    return chains;
}

void NurbsCurve::join_chain(std::vector<NurbsCurve>& chain, std::vector<NurbsCurve>& result) {

    if (chain.size() == 1) {
        result.push_back(chain[0]);

        return;
    }

    bool rational = false;
    int max_degree = 1;

    for (const NurbsCurve& c : chain) {
        if (c.is_rational())
            rational = true;

        if (c.degree() > max_degree)
            max_degree = c.degree();
    }

    bool aligned = true;

    for (NurbsCurve& c : chain) {
        if (rational)
            c.to_rational();

        if (!c.clamp_end(2) || !c.increase_degree(max_degree))
            aligned = false;
    }

    NurbsCurve joined = chain[0];
    joined.arrowhead = arrowhead_joined(chain.front().arrowhead, chain.back().arrowhead);

    if (aligned)
        for (size_t ci = 1; ci < chain.size(); ci++)
            append_segment(joined, chain[ci], rational);

    if (!aligned ||
        static_cast<int>(joined.m_cv.size()) <
        (joined.m_cv_count - 1) * joined.m_cv_stride + joined.cv_size() ||
        static_cast<int>(joined.m_nurbsknot.size()) != joined.m_cv_count + joined.m_order - 2) {
        for (NurbsCurve& c : chain)
            result.push_back(c);

        return;
    }

    result.push_back(joined);
}

/// Return whether two segments share a layout and hold every control and knot they count.
static bool has_joinable_layout(const NurbsCurve& joined, const NurbsCurve& segment) {

    const int stride = joined.m_cv_stride;
    const int cvdim = joined.cv_size();
    const int joined_size = static_cast<int>(joined.m_cv.size());
    const int segment_size = static_cast<int>(segment.m_cv.size());
    const int segment_knots = static_cast<int>(segment.m_nurbsknot.size());

    if (stride <= 0 || cvdim <= 0 || segment.m_order != joined.m_order)
        return false;

    if (segment.m_cv_stride != stride || segment.cv_size() != cvdim)
        return false;

    if (joined_size < (joined.m_cv_count - 1) * stride + cvdim)
        return false;

    if (segment_size < segment.m_cv_count * stride || segment_size <= stride)
        return false;

    return segment_knots == segment.m_cv_count + segment.m_order - 2;
}

void NurbsCurve::append_segment(NurbsCurve& joined, NurbsCurve& segment, bool rational) {

    const int stride = joined.m_cv_stride;
    const int cvdim = joined.cv_size();
    const double a1 = joined.domain_end();
    const double s0 = segment.domain_start();
    const double s1 = segment.domain_end();
    segment.set_domain(a1, a1 + (s1 - s0));

    if (rational) {
        const double w_end = joined.weight(joined.m_cv_count - 1);
        const double w_start = segment.weight(0);

        if (std::fabs(w_start) > 1e-12) {
            const double scale = w_end / w_start;

            for (size_t k = 0; k < segment.m_cv.size(); k++)
                segment.m_cv[k] = segment.m_cv[k] * scale;
        }
    }

    const int last = (joined.m_cv_count - 1) * stride;

    if (!has_joinable_layout(joined, segment))
        return;

    for (int k = 0; k < cvdim; k++)
        joined.m_cv[last + k] = 0.5 * (joined.m_cv[last + k] + segment.m_cv[k]);

    joined.m_nurbsknot.insert(
        joined.m_nurbsknot.end(),
        segment.m_nurbsknot.begin() + (joined.m_order - 1),
        segment.m_nurbsknot.end()
    );
    joined.m_cv.insert(joined.m_cv.end(), segment.m_cv.begin() + stride, segment.m_cv.end());
    joined.m_cv_count = joined.m_cv_count + segment.m_cv_count - 1;
}

bool NurbsCurve::circle_center(
    const Point& p0,
    const Point& p1,
    const Point& p2,
    Point& center
) {

    const Vector d1 = p1 - p0;
    const Vector d2 = p2 - p1;
    Vector normal = d1.cross(d2);

    if (normal.magnitude() < 1e-12)
        return false;

    normal = normal.normalized();

    const Point m1 = Point::sum(p0, p1) * 0.5;
    const Point m2 = Point::sum(p1, p2) * 0.5;
    const Vector perp1 = d1.cross(normal).normalized();
    const Vector perp2 = d2.cross(normal).normalized();
    double denom = perp1[0] * perp2[1] - perp1[1] * perp2[0];

    if (std::abs(denom) < 1e-12)
        denom = perp1[0] * perp2[2] - perp1[2] * perp2[0];

    if (std::abs(denom) < 1e-12)
        return false;

    const double dx = m2[0] - m1[0];
    const double dy = m2[1] - m1[1];
    const double s = (dx * perp2[1] - dy * perp2[0]) / denom;
    center = m1 + perp1 * s;

    return true;
}

std::vector<double> NurbsCurve::full_nurbsknots() const {

    const int full_nurbsknot_count = m_cv_count + m_order;
    std::vector<double> U(full_nurbsknot_count);
    U[0] = m_nurbsknot.front();

    for (int i = 0; i < static_cast<int>(m_nurbsknot.size()); ++i)
        U[i + 1] = m_nurbsknot[i];

    U[full_nurbsknot_count - 1] = m_nurbsknot.back();

    return U;
}

/// Return knot i of the full knot vector, which repeats each end once more.
static double full_nurbsknot(const std::vector<double>& nurbsknots, int i) {
    return nurbsknots[std::clamp(i - 1, 0, static_cast<int>(nurbsknots.size()) - 1)];
}

/// Blend two coordinates, keeping a finite nonzero one they share.
static double blended(double a, double b, double alpha) {

    if (std::isfinite(a) && a != 0.0 && a == b)
        return a;

    return (1.0 - alpha) * a + alpha * b;
}

void NurbsCurve::insert_nurbsknot_once(double nurbsknot_value) {

    const int p = degree();
    const int k = find_span(nurbsknot_value) + m_order - 1;
    nurbsknot::Scratch<double, 64> fresh(static_cast<std::size_t>(p) * m_cv_stride);

    for (int i = k - p + 1; i <= k; ++i) {
        double alpha = 0.0;
        const double start = full_nurbsknot(m_nurbsknot, i);
        const double denom = full_nurbsknot(m_nurbsknot, i + p) - start;

        if (denom != 0.0)
            alpha = (nurbsknot_value - start) / denom;

        const double* Pi_1 = &m_cv[(i - 1) * m_cv_stride];
        const double* Pi = &m_cv[i * m_cv_stride];
        double* Qi = fresh.data + (i - (k - p + 1)) * m_cv_stride;

        for (int d = 0; d < m_cv_stride; ++d)
            Qi[d] = blended(Pi_1[d], Pi[d], alpha);
    }

    m_cv.resize(m_cv_count * m_cv_stride);
    m_cv.insert(m_cv.begin() + k * m_cv_stride, m_cv_stride, 0.0);
    std::copy_n(fresh.data, p * m_cv_stride, m_cv.begin() + (k - p + 1) * m_cv_stride);
    m_cv_count++;
    m_nurbsknot.insert(m_nurbsknot.begin() + k, nurbsknot_value);
}

bool NurbsCurve::is_wrapped() const {

    const int p = degree();
    const int period_cv_count = m_cv_count - p;
    const double period = domain_end() - domain_start();
    const double tol = (std::abs(domain_start()) + std::abs(domain_end()) + period) * SQRT_EPSILON;

    if (p < 2 || period_cv_count < p || period <= 0.0)
        return false;

    for (int i = 0; i < p; i++)
        for (int d = 0; d < cv_size(); d++) {
            const double a = m_cv[i * m_cv_stride + d];
            const double b = m_cv[(i + period_cv_count) * m_cv_stride + d];

            if (std::abs(a - b) > 1e-12)
                return false;
        }

    for (int i = 0; i < nurbsknot_count() - period_cv_count; i++)
        if (std::abs(m_nurbsknot[i + period_cv_count] - m_nurbsknot[i] - period) > tol)
            return false;

    return true;
}

/// Return the quotient of two integers rounded down, for a positive divisor.
static int floor_divided(int a, int b) {

    if (a >= 0)
        return a / b;

    return -((b - 1 - a) / b);
}

/// Return knot i of the full knot vector of a wrapped curve, continued by its period.
static double wrapped_nurbsknot(
    const std::vector<double>& nurbsknots,
    int period_count,
    double period,
    int i
) {

    if (i > 0 && i <= static_cast<int>(nurbsknots.size()))
        return nurbsknots[i - 1];

    return nurbsknots[(i - 1) % period_count] + ((i - 1) / period_count) * period;
}

/// Return the knots of a wrapped curve with one more value in every period.
static std::vector<double> wrapped_nurbsknots_with(
    const std::vector<double>& nurbsknots,
    int degree,
    int period_count,
    double period,
    int k,
    double value
) {

    std::vector<double> result(period_count + 2 * degree);

    for (int i = 0; i < static_cast<int>(result.size()); i++) {
        const int q = floor_divided(i - k, period_count + 1);
        const int r = i - k - q * (period_count + 1);
        const int turn = k + q * period_count;

        if (r != 0) {
            result[i] = wrapped_nurbsknot(
                nurbsknots,
                period_count,
                period,
                turn + r
            );
        } else if (q == 0) {
            result[i] = value;
        } else {
            const double base = wrapped_nurbsknot(
                nurbsknots,
                period_count,
                period,
                k
            );
            const double lo = wrapped_nurbsknot(
                nurbsknots,
                period_count,
                period,
                turn
            );
            const double hi = wrapped_nurbsknot(
                nurbsknots,
                period_count,
                period,
                turn + 1
            );
            result[i] = std::min(std::max(lo + value - base, lo), hi);
        }
    }

    return result;
}

void NurbsCurve::insert_wrapped_nurbsknot_once(double nurbsknot_value) {

    const int p = degree();
    const int period_cv_count = m_cv_count - p;
    const int new_period_cv_count = period_cv_count + 1;
    const double period = domain_end() - domain_start();
    const int stride = m_cv_stride;
    int k = p;

    while (k < m_cv_count - 1 && full_nurbsknot(m_nurbsknot, k + 1) <= nurbsknot_value)
        k++;

    std::vector<double> cv_new((new_period_cv_count + p) * stride);

    for (int i = 0; i < new_period_cv_count + p; i++) {
        const int turns = floor_divided(i - (k - p + 1), new_period_cv_count);
        const int idx = i - turns * new_period_cv_count;
        const double start = wrapped_nurbsknot(
            m_nurbsknot,
            period_cv_count,
            period,
            idx
        );
        const double stop = wrapped_nurbsknot(
            m_nurbsknot,
            period_cv_count,
            period,
            idx + p
        );
        const double denom = stop - start;
        double alpha = 0.0;

        if (idx <= k && denom > 0.0)
            alpha = (nurbsknot_value - start) / denom;

        const double* a = &m_cv[((idx - 1) % period_cv_count) * stride];
        const double* b = &m_cv[(idx % period_cv_count) * stride];

        for (int d = 0; d < stride; d++)
            cv_new[i * stride + d] = blended(a[d], b[d], alpha);
    }

    m_cv_count = new_period_cv_count + p;
    m_cv = std::move(cv_new);
    m_nurbsknot = wrapped_nurbsknots_with(
        m_nurbsknot,
        p,
        period_cv_count,
        period,
        k,
        nurbsknot_value
    );
}

/// Return the distance of a point from the line of a chord, zero for a chord without length.
static double chord_deviation(const Point& pa, const Point& pb, const Point& pm) {

    const Vector chord = pb - pa;
    const Vector to_mid = pm - pa;
    const double chord_len_sq = chord.dot(chord);

    if (!(chord_len_sq > 1e-20))
        return 0.0;

    const double proj = to_mid.dot(chord) / chord_len_sq;

    return pm.distance(pa + chord * proj);
}

std::vector<std::pair<double, Point>> NurbsCurve::adaptive_samples(
    double angle_tolerance,
    double min_edge_length,
    double max_edge_length
) const {

    const double t0 = domain_start();
    const double t1 = domain_end();
    std::vector<std::pair<double, Point>> samples;
    samples.push_back({t0, point_at(t0)});
    samples.push_back({t1, point_at(t1)});

    std::vector<std::pair<double, double>> work_queue = {{t0, t1}};
    const bool closed = samples[0].second.distance(samples[1].second) < 1e-6;

    if (closed && length() > max_edge_length) {
        const double t_third = t0 + (t1 - t0) / 3.0;
        const double t_two_thirds = t0 + 2.0 * (t1 - t0) / 3.0;
        samples.push_back({t_third, point_at(t_third)});
        samples.push_back({t_two_thirds, point_at(t_two_thirds)});
        work_queue = {{t0, t_third}, {t_third, t_two_thirds}, {t_two_thirds, t1}};
    }

    const int max_iterations = 10000;
    int iterations = 0;

    while (!work_queue.empty() && iterations++ < max_iterations) {
        const double ta = work_queue.back().first;
        const double tb = work_queue.back().second;
        work_queue.pop_back();

        const Point pa = point_at(ta);
        const Point pb = point_at(tb);
        const double chord_length = pa.distance(pb);

        if (chord_length < min_edge_length)
            continue;

        const double tm = (ta + tb) * 0.5;
        const Point pm = point_at(tm);
        const double deviation = chord_deviation(pa, pb, pm);
        const double deviation_tolerance = chord_length * angle_tolerance * 0.5;

        if (deviation > deviation_tolerance || chord_length > max_edge_length) {
            samples.push_back({tm, pm});
            work_queue.push_back({ta, tm});
            work_queue.push_back({tm, tb});
        }
    }

    std::sort(samples.begin(), samples.end(), sample_before);

    return samples;
}

bool NurbsCurve::start_frame(Vector& T0, Vector& r0) const {

    const std::vector<Vector> derivs0 = evaluate(domain_start(), 2);
    const Vector D1_0 = derivs0[1];
    const Vector D2_0 = derivs0[2];
    const double D1_0_mag = D1_0.magnitude();

    if (D1_0_mag < 1e-14)
        return false;

    T0 = D1_0 / D1_0_mag;

    const double D2_dot_D1 = D2_0.dot(D1_0);
    const double D1_0_mag_sq = D1_0_mag * D1_0_mag;
    Vector N0_unnorm = D2_0 - D1_0 * (D2_dot_D1 / D1_0_mag_sq);
    double N0_mag = N0_unnorm.magnitude();

    if (N0_mag < 1e-14) {
        N0_unnorm = Vector(0, 0, 1).cross(T0);
        N0_mag = N0_unnorm.magnitude();

        if (N0_mag < 1e-14) {
            N0_unnorm = Vector(0, 1, 0).cross(T0);
            N0_mag = N0_unnorm.magnitude();
        }
    }

    r0 = N0_unnorm / N0_mag;

    return true;
}

Vector NurbsCurve::double_reflection(double param, const Vector& r0, const Vector& T0) const {

    const double t0 = domain_start();
    const double t1 = domain_end();
    const int num_steps = std::max(10, static_cast<int>((param - t0) / (t1 - t0) * 100));
    const double dt = (param - t0) / num_steps;
    Vector ri = r0;
    double ti = t0;
    Point xi = point_at(ti);
    Vector Ti = T0;

    for (int i = 0; i < num_steps && ti < param - 1e-14; i++) {
        const double ti_next = std::min(ti + dt, param);
        const Point xi_next = point_at(ti_next);
        Vector Ti_next = tangent_at(ti_next);
        Ti_next.normalize_self();

        const Vector v1 = xi_next - xi;
        const double c1 = v1.dot(v1);

        if (c1 < 1e-28) {
            ti = ti_next;
            xi = xi_next;
            Ti = Ti_next;
            continue;
        }

        const double ri_dot_v1 = ri.dot(v1);
        const Vector rL = ri - v1 * (2.0 * ri_dot_v1 / c1);
        const double Ti_dot_v1 = Ti.dot(v1);
        const Vector TL = Ti - v1 * (2.0 * Ti_dot_v1 / c1);
        const Vector v2 = Ti_next - TL;
        const double c2 = v2.dot(v2);

        if (c2 < 1e-28) {
            ri = rL;
        } else {
            const double rL_dot_v2 = rL.dot(v2);
            ri = rL - v2 * (2.0 * rL_dot_v2 / c2);
        }

        if (ri.magnitude() > 1e-14)
            ri.normalize_self();

        ti = ti_next;
        xi = xi_next;
        Ti = Ti_next;
    }

    return ri;
}

bool NurbsCurve::keep_span_range(double t0, double t1) {

    const int p = degree();
    const std::vector<double> U = full_nurbsknots();
    const int full_nurbsknot_count = static_cast<int>(U.size());
    int start_span = -1;

    for (int i = full_nurbsknot_count - 1; i >= 0; --i) {
        if (U[i] == t0) {
            start_span = i;
            break;
        }
    }

    int end_span = -1;

    for (int i = 0; i < full_nurbsknot_count; ++i) {
        if (U[i] == t1) {
            end_span = i;
            break;
        }
    }

    if (start_span < 0 || end_span < 0 || start_span >= end_span)
        return false;

    const int first_cv = std::max(0, start_span - p);
    const int last_cv = std::min(end_span - 1, m_cv_count - 1);
    int new_cv_count = last_cv - first_cv + 1;

    if (new_cv_count < m_order) {
        new_cv_count = m_order;

        if (first_cv + new_cv_count > m_cv_count)
            return false;
    }

    std::vector<double> new_nurbsknot = trimmed_nurbsknots(
        U,
        start_span,
        new_cv_count,
        t0,
        t1
    );
    std::vector<double> new_cv(new_cv_count * m_cv_stride);

    for (int i = 0; i < new_cv_count; ++i)
        std::copy(
            &m_cv[(first_cv + i) * m_cv_stride],
            &m_cv[(first_cv + i) * m_cv_stride] + m_cv_stride,
            &new_cv[i * m_cv_stride]
        );

    m_cv_count = new_cv_count;
    m_cv = std::move(new_cv);
    m_nurbsknot = std::move(new_nurbsknot);

    return true;
}

std::vector<double> NurbsCurve::trimmed_nurbsknots(
    const std::vector<double>& U,
    int start_span,
    int new_cv_count,
    double t0,
    double t1
) const {

    const int p = degree();
    const int full_nurbsknot_count = static_cast<int>(U.size());
    const int new_nurbsknot_count = new_cv_count + m_order - 2;
    std::vector<double> new_nurbsknot(new_nurbsknot_count);

    for (int i = 0; i < p - 1; ++i)
        new_nurbsknot[i] = t0;

    const int mid_count = new_nurbsknot_count - 2 * (p - 1);

    for (int i = 0; i < mid_count; ++i) {
        const int src_idx = start_span + i;

        if (src_idx < full_nurbsknot_count)
            new_nurbsknot[p - 1 + i] = U[src_idx];
        else
            new_nurbsknot[p - 1 + i] = t1;
    }

    for (int i = 0; i < p - 1; ++i)
        new_nurbsknot[new_nurbsknot_count - p + 1 + i] = t1;

    return new_nurbsknot;
}

int NurbsCurve::first_nurbsknot_above(double value) const {

    const int kc = nurbsknot_count();

    for (int i = 0; i < kc; i++)
        if (m_nurbsknot[i] > value)
            return i;

    return -1;
}

int NurbsCurve::seam_nurbsknot_index(double t, int nurbsknot_index) {

    const double d0 = t - m_nurbsknot[nurbsknot_index - 1];
    const double d1 = m_nurbsknot[nurbsknot_index] - t;

    if (d0 <= d1 && d0 < 1e-12)
        return nurbsknot_index - 1;

    if (d0 > d1 && d1 < 1e-12)
        return nurbsknot_index;

    if (!insert_nurbsknot(t, 1))
        return -1;

    return first_nurbsknot_above(t + 1e-12);
}

bool NurbsCurve::rotate_periodic_seam(int nurbsknot_index, double t, double dom_len) {

    const int p = degree();
    const int sc = span_count();
    const int cvc = m_cv_count;
    const int distinct_cvc = cvc - p;
    const int cvdim = cv_size();
    const std::vector<double> old_nurbsknots = m_nurbsknot;
    const std::vector<double> old_cv = m_cv;
    int curr = p - 1;

    for (int i = nurbsknot_index; i < sc + p - 1; i++) {
        m_nurbsknot[curr] = old_nurbsknots[i];
        curr++;
    }

    for (int i = 0; i <= nurbsknot_index - p + 1; i++) {
        m_nurbsknot[curr] = old_nurbsknots[p - 1 + i] + dom_len;
        curr++;
    }

    for (int i = 0; i < p - 1; i++) {
        m_nurbsknot[curr + i] = m_nurbsknot[curr + i - 1] + m_nurbsknot[p + i] -
            m_nurbsknot[p + i - 1];
        m_nurbsknot[p - 2 - i] = m_nurbsknot[p - i - 1] - m_nurbsknot[curr - 1 - i] +
            m_nurbsknot[curr - 2 - i];
    }

    int cv_id = nurbsknot_index - p + 1;

    for (int i = 0; i < cvc; i++) {
        int src = cv_id % distinct_cvc;

        if (src < 0)
            src += distinct_cvc;

        for (int j = 0; j < cvdim; j++)
            m_cv[i * m_cv_stride + j] = old_cv[src * m_cv_stride + j];

        cv_id++;
    }

    return set_domain(t, t + dom_len);
}

bool NurbsCurve::split_seam(double t, double dom_len) {

    NurbsCurve left_crv;
    NurbsCurve right_crv;

    if (!split(t, left_crv, right_crv))
        return false;

    const int order = m_order;
    const int cvdim = cv_size();
    const int new_cv_count = right_crv.m_cv_count + left_crv.m_cv_count - 1;
    const int new_kc = order + new_cv_count - 2;
    std::vector<double> new_cv(new_cv_count * m_cv_stride);
    std::vector<double> new_nurbsknots(new_kc);

    for (int i = 0; i < right_crv.m_cv_count; i++)
        for (int j = 0; j < cvdim; j++)
            new_cv[i * m_cv_stride + j] = right_crv.m_cv[i * right_crv.m_cv_stride + j];

    for (int i = 1; i < left_crv.m_cv_count; i++) {
        const int dst = right_crv.m_cv_count + i - 1;

        for (int j = 0; j < cvdim; j++)
            new_cv[dst * m_cv_stride + j] = left_crv.m_cv[i * left_crv.m_cv_stride + j];
    }

    const int rkc = right_crv.nurbsknot_count();

    for (int i = 0; i < rkc; i++)
        new_nurbsknots[i] = right_crv.m_nurbsknot[i];

    const int lkc = left_crv.nurbsknot_count();

    for (int i = order - 1; i < lkc; i++)
        new_nurbsknots[rkc + i - (order - 1)] = left_crv.m_nurbsknot[i] + dom_len;

    m_cv_count = new_cv_count;
    m_cv = std::move(new_cv);
    m_nurbsknot = std::move(new_nurbsknots);

    return set_domain(t, t + dom_len);
}

}
