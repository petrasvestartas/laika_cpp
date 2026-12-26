#include "nurbssurface.h"
#include "nurbs_offset.h"
#include "brep.h"
#include "closest.h"
#include "intersection.h"
#include "line.h"
#include "nurbsknot.h"
#include "nurbssurface.pb.h"
#include "nurbssurface_trimmed.h"
#include "remesh_nurbssurface_adaptive.h"
#include "remesh_nurbssurface_grid.h"
#include "fmt/core.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace laika_cpp {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// File helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Repeat each distinct knot by its multiplicity.
std::vector<double> expand_nurbsknots(
    const std::vector<double>& knots,
    const std::vector<int>& mults
) {

    std::vector<double> full;

    for (size_t i = 0; i < knots.size(); i++)
        for (int m = 0; m < mults[i]; m++)
            full.push_back(knots[i]);

    return full;
}

/// Throw unless the degrees, the control counts and the number of points fit each other.
void require_uniform_layout(
    int degree_u,
    int degree_v,
    int cv_count_u,
    int cv_count_v,
    size_t point_count
) {

    if (degree_u < 1 || degree_v < 1)
        throw std::invalid_argument(
            fmt::format(
                "NurbsSurface::create: degree must be >= 1, got degree_u={}, degree_v={}",
                degree_u,
                degree_v
            )
        );

    if (cv_count_u < degree_u + 1)
        throw std::invalid_argument(
            fmt::format(
                "NurbsSurface::create: cv_count_u ({}) must be >= degree_u+1 ({})",
                cv_count_u,
                degree_u + 1
            )
        );

    if (cv_count_v < degree_v + 1)
        throw std::invalid_argument(
            fmt::format(
                "NurbsSurface::create: cv_count_v ({}) must be >= degree_v+1 ({})",
                cv_count_v,
                degree_v + 1
            )
        );

    const int expected = cv_count_u * cv_count_v;

    if (static_cast<int>(point_count) != expected)
        throw std::invalid_argument(
            fmt::format(
                "NurbsSurface::create: expected {} points ({}x{}), got {}",
                expected,
                cv_count_u,
                cv_count_v,
                static_cast<int>(point_count)
            )
        );
}

/// Set the controls from points[j][i], times their weights when there are any but one.
void set_weighted_cvs(
    const std::vector<std::vector<Point>>& points,
    const std::vector<std::vector<double>>& weights,
    NurbsSurface& surface
) {

    for (int i = 0; i < surface.m_cv_count[0]; i++)
        for (int j = 0; j < surface.m_cv_count[1]; j++) {
            const Point& p = points[j][i];

            if (surface.m_is_rat) {
                const double w = weights[j][i];
                surface.set_cv_4d(
                    i,
                    j,
                    p[0] * w,
                    p[1] * w,
                    p[2] * w,
                    w
                );
            } else {
                surface.set_cv(i, j, p);
            }
        }
}

/// Return whether any weight differs from one.
bool is_rational_weights(const std::vector<std::vector<double>>& weights) {

    for (const std::vector<double>& row : weights)
        for (double w : row)
            if (std::abs(w - 1.0) > 1e-12)
                return true;

    return false;
}

/// Return the bounding box of a 7 x 7 sample of the surface.
std::pair<std::array<double, 3>, std::array<double, 3>> surface_aabb(const NurbsSurface& srf) {

    const int n = 6;
    const std::pair<double, double> domain_u = srf.domain(0);
    const std::pair<double, double> domain_v = srf.domain(1);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    std::array<double, 3> lo = {1e30, 1e30, 1e30};
    std::array<double, 3> hi = {-1e30, -1e30, -1e30};

    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) {
            const Point p = srf.point_at(u0 + (u1 - u0) * i / n, v0 + (v1 - v0) * j / n);

            for (int k = 0; k < 3; k++) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        }

    return {lo, hi};
}

/// Return whether two boxes overlap once a is padded by a thousandth of its longest side.
bool aabb_overlap_pad(
    const std::pair<std::array<double, 3>, std::array<double, 3>>& a,
    const std::pair<std::array<double, 3>, std::array<double, 3>>& b
) {

    const double x = a.second[0] - a.first[0];
    const double y = a.second[1] - a.first[1];
    const double z = a.second[2] - a.first[2];
    const double m = std::max({x, y, z}) * 1e-3;

    for (int k = 0; k < 3; k++)
        if (a.first[k] - m > b.second[k] || b.first[k] - m > a.second[k])
            return false;

    return true;
}

/// Flatten colors to r, g, b, a values.
nlohmann::ordered_json colors_to_json(const std::vector<Color>& colors) {

    nlohmann::ordered_json arr = nlohmann::ordered_json::array();

    for (const Color& c : colors) {
        arr.push_back(c.r);
        arr.push_back(c.g);
        arr.push_back(c.b);
        arr.push_back(c.a);
    }

    return arr;
}

/// Read colors from a flat r, g, b, a list under key.
std::vector<Color> colors_from_json(const nlohmann::json& data, const std::string& key) {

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

/// Append colors to a repeated proto field.
void colors_to_proto(
    const std::vector<Color>& colors,
    google::protobuf::RepeatedPtrField<laika_proto::Color>* field
) {

    for (const Color& c : colors) {
        laika_proto::Color* cp = field->Add();
        cp->set_r(c.r);
        cp->set_g(c.g);
        cp->set_b(c.b);
        cp->set_a(c.a);
    }
}

/// Read colors from a repeated proto field.
std::vector<Color> colors_from_proto(
    const google::protobuf::RepeatedPtrField<laika_proto::Color>& field
) {

    std::vector<Color> colors;

    for (const laika_proto::Color& c : field)
        colors.push_back(Color(
            c.r(),
            c.g(),
            c.b(),
            c.a()
        ));

    return colors;
}

/// Copy the name, the flags and the display values.
void copy_display(const NurbsSurface& from, NurbsSurface& to) {

    to.name = from.name;
    to.is_visible = from.is_visible;
    to.is_locked = from.is_locked;
    to.width = from.width;
    to.pointcolors = from.pointcolors;
    to.facecolors = from.facecolors;
    to.linecolors = from.linecolors;
}

/// Return control i along a direction and k across it.
const double* cv_along(
    const NurbsSurface& surface,
    int dir,
    int i,
    int k
) {

    if (dir == 0)
        return surface.cv(i, k);

    return surface.cv(k, i);
}

/// Return the writable control i along a direction and k across it.
double* cv_along(
    NurbsSurface& surface,
    int dir,
    int i,
    int k
) {

    if (dir == 0)
        return surface.cv(i, k);

    return surface.cv(k, i);
}

/// Return the place of control i along a direction and k across it.
xyz control_along(
    const NurbsSurface& surface,
    int dir,
    int i,
    int k
) {

    if (dir == 0)
        return surface.control(i, k);

    return surface.control(k, i);
}

/// Return a weight to divide by, one in place of zero.
double divisor(double weight) {

    if (weight != 0.0)
        return weight;

    return 1.0;
}

/// Return a coordinate of a control, zero past its dimension.
double coordinate_of(const double* cv, int dimension, int index) {

    if (index < dimension)
        return cv[index];

    return 0.0;
}

/// Divide homogeneous sums by their weight, zero past the dimension.
xyz projected(const xyz& sum, double weight, int dimension) {

    xyz value{sum[0] / weight, 0.0, 0.0};

    if (dimension > 1) {
        value[1] = sum[1] / weight;
    }

    if (dimension > 2) {
        value[2] = sum[2] / weight;
    }

    return value;
}

/// Return step i of n from one parameter to another, the first one when there are no steps.
double stepped(
    double from,
    double to,
    int i,
    int n
) {

    if (n <= 0)
        return from;

    return from + (to - from) * i / n;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurface::NurbsSurface() {
    initialize();
}

NurbsSurface::NurbsSurface(
    int dimension,
    bool is_rational,
    int order0,
    int order1,
    int cv_count0,
    int cv_count1
) {

    initialize();
    create_raw(
        dimension,
        is_rational,
        order0,
        order1,
        cv_count0,
        cv_count1
    );
}

NurbsSurface::NurbsSurface(const NurbsSurface& other)
    : name(other.name),
    is_visible(other.is_visible),
    is_locked(other.is_locked),
    width(other.width),
    pointcolors(other.pointcolors),
    facecolors(other.facecolors),
    linecolors(other.linecolors),
    m_dim(other.m_dim),
    m_is_rat(other.m_is_rat),
    m_order{other.m_order[0], other.m_order[1]},
    m_cv_count{other.m_cv_count[0], other.m_cv_count[1]},
    m_cv_stride{other.m_cv_stride[0], other.m_cv_stride[1]},
    m_nurbsknot{other.m_nurbsknot[0], other.m_nurbsknot[1]},
    m_cv(other.m_cv),
    m_mesh(other.m_mesh),
    m_mesh_key(other.m_mesh_key) {
}

NurbsSurface& NurbsSurface::operator=(const NurbsSurface& other) {

    if (this != &other)
        deep_copy_from(other);

    return *this;
}

NurbsSurface::~NurbsSurface() = default;

// ═══════════════════════════════════════════════════════════════════════════
// Static constructors
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurface NurbsSurface::create(
    bool periodic_u,
    bool periodic_v,
    int degree_u,
    int degree_v,
    int cv_count_u,
    int cv_count_v,
    const std::vector<Point>& points
) {

    require_uniform_layout(
        degree_u,
        degree_v,
        cv_count_u,
        cv_count_v,
        points.size()
    );

    NurbsSurface surface;
    surface.create_raw(
        3,
        false,
        degree_u + 1,
        degree_v + 1,
        cv_count_u,
        cv_count_v,
        periodic_u,
        periodic_v
    );

    for (int i = 0; i < cv_count_u; i++)
        for (int j = 0; j < cv_count_v; j++)
            surface.set_cv(i, j, points[i * cv_count_v + j]);

    return surface;
}

NurbsSurface NurbsSurface::create_from_parameters(
    const std::vector<std::vector<Point>>& points,
    const std::vector<std::vector<double>>& weights,
    const std::vector<double>& knots_u,
    const std::vector<double>& knots_v,
    const std::vector<int>& mults_u,
    const std::vector<int>& mults_v,
    int degree_u,
    int degree_v,
    bool periodic_u,
    bool periodic_v
) {

    const int nv = static_cast<int>(points.size());
    int nu = 0;

    if (nv > 0)
        nu = static_cast<int>(points[0].size());

    const int order_u = degree_u + 1;
    const int order_v = degree_v + 1;

    if (nu < order_u || nv < order_v || periodic_u || periodic_v)
        return NurbsSurface();

    if (knots_u.size() != mults_u.size() || knots_v.size() != mults_v.size())
        return NurbsSurface();

    const bool rational = is_rational_weights(weights);
    const std::vector<double> full_u = expand_nurbsknots(knots_u, mults_u);
    const std::vector<double> full_v = expand_nurbsknots(knots_v, mults_v);
    const int kc_u = order_u + nu - 2;
    const int kc_v = order_v + nv - 2;

    if (static_cast<int>(full_u.size()) != kc_u + 2 || static_cast<int>(full_v.size()) != kc_v + 2)
        return NurbsSurface();

    NurbsSurface surface;

    if (!surface.create_raw(
        3,
        rational,
        order_u,
        order_v,
        nu,
        nv
    ))
        return NurbsSurface();

    for (int i = 0; i < kc_u; i++)
        surface.set_nurbsknot(0, i, full_u[i + 1]);

    for (int i = 0; i < kc_v; i++)
        surface.set_nurbsknot(1, i, full_v[i + 1]);

    set_weighted_cvs(points, weights, surface);

    return surface;
}

// ═══════════════════════════════════════════════════════════════════════════
// Operators
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsSurface::operator==(const NurbsSurface& other) const {

    if (name != other.name || width != other.width)
        return false;

    if (pointcolors != other.pointcolors || facecolors != other.facecolors ||
        linecolors != other.linecolors)
        return false;

    if (m_dim != other.m_dim || m_is_rat != other.m_is_rat)
        return false;

    if (m_order[0] != other.m_order[0] || m_order[1] != other.m_order[1])
        return false;

    if (m_cv_count[0] != other.m_cv_count[0] || m_cv_count[1] != other.m_cv_count[1])
        return false;

    if (m_cv_stride[0] != other.m_cv_stride[0] || m_cv_stride[1] != other.m_cv_stride[1])
        return false;

    if (m_nurbsknot[0] != other.m_nurbsknot[0] || m_nurbsknot[1] != other.m_nurbsknot[1])
        return false;

    return m_cv == other.m_cv;
}

bool NurbsSurface::operator!=(const NurbsSurface& other) const {
    return !(*this == other);
}

// ═══════════════════════════════════════════════════════════════════════════
// Transformation
// ═══════════════════════════════════════════════════════════════════════════
NurbsSurface NurbsSurface::offset(double distance, double tolerance) const {
    return nurbs_offset::surface(*this, distance, tolerance);
}

bool NurbsSurface::transform(const Xform& xform) {

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            Point p = get_cv(i, j);
            p.transform(xform);
            set_cv(i, j, p);
        }

    return true;
}

NurbsSurface NurbsSurface::transformed(const Xform& xform) const {

    NurbsSurface result = without_mesh();
    result.transform(xform);

    return result;
}

NurbsSurface NurbsSurface::bare() const {

    NurbsSurface copy;
    copy.m_dim = m_dim;
    copy.m_is_rat = m_is_rat;

    for (int d = 0; d < 2; ++d) {
        copy.m_order[d] = m_order[d];
        copy.m_cv_count[d] = m_cv_count[d];
        copy.m_cv_stride[d] = m_cv_stride[d];
        copy.m_nurbsknot[d] = m_nurbsknot[d];
    }

    copy.m_cv = m_cv;

    return copy;
}

// ═══════════════════════════════════════════════════════════════════════════
// Initialization
// ═══════════════════════════════════════════════════════════════════════════
void NurbsSurface::initialize() {

    const Changing changing{m_kept};
    _guid.clear();
    name = "my_nurbssurface";
    width = 1.0;
    pointcolors.clear();
    facecolors.clear();
    linecolors.clear();
    m_dim = 0;
    m_is_rat = 0;
    m_order[0] = 0;
    m_order[1] = 0;
    m_cv_count[0] = 0;
    m_cv_count[1] = 0;
    m_cv_stride[0] = 0;
    m_cv_stride[1] = 0;
    m_nurbsknot[0].clear();
    m_nurbsknot[1].clear();
    m_cv.clear();
}

bool NurbsSurface::create_raw(
    int dimension,
    bool is_rational,
    int order0,
    int order1,
    int cv_count0,
    int cv_count1,
    bool is_periodic_u,
    bool is_periodic_v,
    double nurbsknot_delta_u,
    double nurbsknot_delta_v
) {

    if (dimension < 1 || order0 < 2 || order1 < 2 || cv_count0 < order0 || cv_count1 < order1)
        return false;

    destroy();
    m_dim = dimension;
    m_is_rat = static_cast<int>(is_rational);
    m_order[0] = order0;
    m_order[1] = order1;
    m_cv_count[0] = cv_count0;
    m_cv_count[1] = cv_count1;
    m_cv_stride[1] = cv_size();
    m_cv_stride[0] = cv_size() * cv_count1;
    m_nurbsknot[0].resize(order0 + cv_count0 - 2, 0.0);
    m_nurbsknot[1].resize(order1 + cv_count1 - 2, 0.0);
    m_cv.resize(cv_count0 * cv_count1 * cv_size(), 0.0);
    zero_cvs();

    if (is_periodic_u)
        set_periodic_uniform_nurbsknot_vector(0, nurbsknot_delta_u);
    else
        set_clamped_uniform_nurbsknot_vector(0, nurbsknot_delta_u);

    if (is_periodic_v)
        set_periodic_uniform_nurbsknot_vector(1, nurbsknot_delta_v);
    else
        set_clamped_uniform_nurbsknot_vector(1, nurbsknot_delta_v);

    return true;
}

bool NurbsSurface::create_clamped_uniform(
    int dimension,
    int order0,
    int order1,
    int cv_count0,
    int cv_count1,
    double nurbsknot_delta0,
    double nurbsknot_delta1
) {

    return create_raw(
        dimension,
        false,
        order0,
        order1,
        cv_count0,
        cv_count1,
        false,
        false,
        nurbsknot_delta0,
        nurbsknot_delta1
    );
}

void NurbsSurface::destroy() {
    initialize();
}

// ═══════════════════════════════════════════════════════════════════════════
// Boolean queries
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsSurface::is_valid() const {

    if (m_dim < 1 || m_order[0] < 2 || m_order[1] < 2)
        return false;

    if (m_cv_count[0] < m_order[0] || m_cv_count[1] < m_order[1])
        return false;

    if (!is_valid_nurbsknot_vector(0) || !is_valid_nurbsknot_vector(1))
        return false;

    if (static_cast<int>(m_cv.size()) < cv_count() * cv_size())
        return false;

    return nurbsknot::all_finite(m_cv.data(), m_cv.size());
}

bool NurbsSurface::still_valid() const {

    if (m_kept.valid.load(std::memory_order_relaxed) && has_evaluation_tables())
        return true;

    const bool valid = is_valid();
    m_kept.valid.store(valid, std::memory_order_relaxed);

    return valid;
}

bool NurbsSurface::has_evaluation_tables() const {

    return m_dim >= 1 && m_order[0] >= 2 && m_order[1] >= 2 && m_cv_count[0] >= m_order[0] &&
        m_cv_count[1] >= m_order[1] &&
        static_cast<int>(m_nurbsknot[0].size()) == nurbsknot_count(0) &&
        static_cast<int>(m_nurbsknot[1].size()) == nurbsknot_count(1) &&
        static_cast<int>(m_cv.size()) >= cv_count() * cv_size();
}

bool NurbsSurface::is_valid_nurbsknot_vector(int dir) const {

    if (dir < 0 || dir > 1)
        return false;

    const int kc = nurbsknot_count(dir);

    if (m_order[dir] < 2 || m_cv_count[dir] < m_order[dir] ||
        static_cast<int>(m_nurbsknot[dir].size()) != kc)
        return false;

    if (!nurbsknot::all_finite(m_nurbsknot[dir].data(), kc))
        return false;

    bool sorted = true;

    for (int i = 1; i < kc; i++)
        sorted &= !(m_nurbsknot[dir][i] < m_nurbsknot[dir][i - 1]);

    return sorted && m_nurbsknot[dir][m_order[dir] - 2] < m_nurbsknot[dir][m_cv_count[dir] - 1];
}

bool NurbsSurface::is_closed(int dir) const {

    if (dir < 0 || dir > 1 || !still_valid())
        return false;

    if (!is_clamped(dir, 2))
        return is_periodic(dir);

    const int last = m_cv_count[dir] - 1;

    for (int k = 0; k < m_cv_count[1 - dir]; k++) {
        const xyz a = control_along(
            *this,
            dir,
            0,
            k
        );
        const xyz b = control_along(
            *this,
            dir,
            last,
            k
        );

        if (a.distance(b) > 1e-12)
            return false;
    }

    return true;
}

bool NurbsSurface::is_periodic(int dir) const {

    if (dir < 0 || dir > 1 || !still_valid())
        return false;

    if (!nurbsknot::is_periodic(m_order[dir], m_cv_count[dir], m_nurbsknot[dir]))
        return false;

    const int deg = degree(dir);
    const int n = m_cv_count[dir];

    for (int k = 0; k < m_cv_count[1 - dir]; k++)
        for (int i = 0; i < deg; i++) {
            const Point a(control_along(
                *this,
                dir,
                i,
                k
            ));
            const Point b(control_along(
                *this,
                dir,
                n - deg + i,
                k
            ));

            if (a.distance(b) > 1e-12)
                return false;
        }

    return true;
}

bool NurbsSurface::is_planar(Plane* plane, double tolerance) const {

    if (!is_valid())
        return false;

    std::vector<Point> points;

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++)
            points.push_back(get_cv(i, j));

    return Plane::is_planar(points, tolerance, plane);
}

bool NurbsSurface::is_singular(int side) const {

    if (side < 0 || side > 3 || !still_valid())
        return false;

    const int fix = 1 - side % 2;
    const int end = static_cast<int>(side == 1 || side == 2);

    if (!is_clamped(fix, end))
        return false;

    const int at = end * (m_cv_count[fix] - 1);
    const Point first(control_along(
        *this,
        fix,
        at,
        0
    ));

    for (int k = 1; k < m_cv_count[1 - fix]; k++) {
        const Point p(control_along(
            *this,
            fix,
            at,
            k
        ));

        if (p.distance(first) > 1e-12)
            return false;
    }

    return true;
}

bool NurbsSurface::is_clamped(int dir, int end) const {

    if (dir < 0 || dir > 1)
        return false;

    return nurbsknot::is_clamped(
        m_order[dir],
        m_cv_count[dir],
        m_nurbsknot[dir],
        end
    );
}

bool NurbsSurface::is_duplicate(
    const NurbsSurface& other,
    bool ignore_parameterization,
    double tolerance
) const {

    if (!is_valid() || !other.is_valid())
        return false;

    if (m_dim != other.m_dim || m_is_rat != other.m_is_rat)
        return false;

    if (m_order[0] != other.m_order[0] || m_order[1] != other.m_order[1])
        return false;

    if (m_cv_count[0] != other.m_cv_count[0] || m_cv_count[1] != other.m_cv_count[1])
        return false;

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            if (get_cv(i, j).distance(other.get_cv(i, j)) > tolerance)
                return false;

            if (std::abs(weight(i, j) - other.weight(i, j)) > tolerance)
                return false;
        }

    if (ignore_parameterization)
        return true;

    for (int dir = 0; dir < 2; dir++)
        for (int i = 0; i < nurbsknot_count(dir); i++)
            if (std::abs(nurbsknot(dir, i) - other.nurbsknot(dir, i)) > tolerance)
                return false;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════
int NurbsSurface::order(int dir) const {

    if (dir < 0 || dir > 1)
        return 0;

    return m_order[dir];
}

int NurbsSurface::degree(int dir) const {

    if (dir < 0 || dir > 1)
        return 0;

    return m_order[dir] - 1;
}

int NurbsSurface::cv_count(int dir) const {

    if (dir < 0 || dir > 1)
        return 0;

    return m_cv_count[dir];
}

int NurbsSurface::cv_count() const {
    return m_cv_count[0] * m_cv_count[1];
}

int NurbsSurface::cv_size() const {

    if (m_is_rat)
        return m_dim + 1;

    return m_dim;
}

int NurbsSurface::nurbsknot_count(int dir) const {

    if (dir < 0 || dir > 1)
        return 0;

    return m_order[dir] + m_cv_count[dir] - 2;
}

int NurbsSurface::span_count(int dir) const {

    if (dir < 0 || dir > 1)
        return 0;

    return m_cv_count[dir] - m_order[dir] + 1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Control vertex access
// ═══════════════════════════════════════════════════════════════════════════
double* NurbsSurface::cv(int i, int j) {

    if (i < 0 || i >= m_cv_count[0] || j < 0 || j >= m_cv_count[1])
        return nullptr;

    m_kept.valid.store(false, std::memory_order_relaxed);

    return &m_cv[i * m_cv_stride[0] + j * m_cv_stride[1]];
}

const double* NurbsSurface::cv(int i, int j) const {

    if (i < 0 || i >= m_cv_count[0] || j < 0 || j >= m_cv_count[1])
        return nullptr;

    return &m_cv[i * m_cv_stride[0] + j * m_cv_stride[1]];
}

Point NurbsSurface::get_cv(int i, int j) const {
    return Point(control(i, j));
}

xyz NurbsSurface::control(int i, int j) const {

    const double* cv_ptr = cv(i, j);

    if (!cv_ptr)
        return {0.0, 0.0, 0.0};

    double w = 1.0;

    if (m_is_rat)
        w = divisor(cv_ptr[m_dim]);

    const double y = coordinate_of(cv_ptr, m_dim, 1);
    const double z = coordinate_of(cv_ptr, m_dim, 2);

    return projected({cv_ptr[0], y, z}, w, m_dim);
}

bool NurbsSurface::get_cv_4d(
    int i,
    int j,
    double& x,
    double& y,
    double& z,
    double& w
) const {

    const double* cv_ptr = cv(i, j);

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

bool NurbsSurface::set_cv(int i, int j, const Point& point) {

    double* cv_ptr = cv(i, j);

    if (!cv_ptr)
        return false;

    double w = 1.0;

    if (m_is_rat)
        w = divisor(cv_ptr[m_dim]);

    cv_ptr[0] = point[0] * w;

    if (m_dim > 1)
        cv_ptr[1] = point[1] * w;

    if (m_dim > 2)
        cv_ptr[2] = point[2] * w;

    m_mesh = Mesh();

    return true;
}

bool NurbsSurface::set_cv_4d(
    int i,
    int j,
    double x,
    double y,
    double z,
    double w
) {

    double* cv_ptr = cv(i, j);

    if (!cv_ptr)
        return false;

    cv_ptr[0] = x;

    if (m_dim > 1)
        cv_ptr[1] = y;

    if (m_dim > 2)
        cv_ptr[2] = z;

    if (m_is_rat)
        cv_ptr[m_dim] = w;

    m_mesh = Mesh();

    return true;
}

double NurbsSurface::weight(int i, int j) const {

    const double* cv_ptr = cv(i, j);

    if (!m_is_rat || !cv_ptr)
        return 1.0;

    return cv_ptr[m_dim];
}

bool NurbsSurface::set_weight(int i, int j, double weight) {

    double* cv_ptr = cv(i, j);

    if (!m_is_rat || !cv_ptr)
        return false;

    const double old_w = divisor(cv_ptr[m_dim]);
    const double new_w = divisor(weight);
    const double scale = new_w / old_w;

    for (int d = 0; d < m_dim; d++)
        cv_ptr[d] *= scale;

    cv_ptr[m_dim] = new_w;
    m_mesh = Mesh();

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// NurbsKnot access
// ═══════════════════════════════════════════════════════════════════════════
double NurbsSurface::nurbsknot(int dir, int nurbsknot_index) const {

    if (dir < 0 || dir > 1 || nurbsknot_index < 0 ||
        nurbsknot_index >= static_cast<int>(m_nurbsknot[dir].size()))
        return 0.0;

    return m_nurbsknot[dir][nurbsknot_index];
}

bool NurbsSurface::set_nurbsknot(int dir, int nurbsknot_index, double nurbsknot_value) {

    if (dir < 0 || dir > 1 || nurbsknot_index < 0 ||
        nurbsknot_index >= static_cast<int>(m_nurbsknot[dir].size()))
        return false;

    const Changing changing{m_kept};
    m_nurbsknot[dir][nurbsknot_index] = nurbsknot_value;

    return true;
}

int NurbsSurface::nurbsknot_multiplicity(int dir, int nurbsknot_index) const {

    if (dir < 0 || dir > 1)
        return 0;

    return nurbsknot::multiplicity(
        m_order[dir],
        m_cv_count[dir],
        m_nurbsknot[dir],
        nurbsknot_index
    );
}

std::vector<double> NurbsSurface::get_nurbsknots(int dir) const {

    if (dir < 0 || dir > 1)
        return std::vector<double>();

    return m_nurbsknot[dir];
}

bool NurbsSurface::insert_nurbsknot(int dir, double nurbsknot_value, int nurbsknot_mult) {

    if (dir < 0 || dir > 1 || !is_valid() || !std::isfinite(nurbsknot_value))
        return false;

    if (nurbsknot_mult <= 0 || nurbsknot_mult >= m_order[dir])
        return false;

    const std::pair<double, double> interval = domain(dir);

    if (nurbsknot_value < interval.first || nurbsknot_value > interval.second)
        return false;

    NurbsCurve crv = take_curve(dir);

    if (!crv.insert_nurbsknot(nurbsknot_value, nurbsknot_mult)) {
        if (m_cv.empty())
            from_curve(std::move(crv), dir);

        return false;
    }

    return from_curve(std::move(crv), dir);
}

// ═══════════════════════════════════════════════════════════════════════════
// Domain
// ═══════════════════════════════════════════════════════════════════════════
std::pair<double, double> NurbsSurface::domain(int dir) const {

    if (!is_valid_nurbsknot_vector(dir))
        return {0.0, 0.0};

    return {m_nurbsknot[dir][m_order[dir] - 2], m_nurbsknot[dir][m_cv_count[dir] - 1]};
}

bool NurbsSurface::set_domain(int dir, double t0, double t1) {

    if (dir < 0 || dir > 1 || !is_valid() || t0 >= t1)
        return false;

    const Changing changing{m_kept};

    const std::pair<double, double> interval = domain(dir);
    const double d0 = interval.first;
    const double d1 = interval.second;

    if (std::abs(d1 - d0) < 1e-14)
        return false;

    const double scale = (t1 - t0) / (d1 - d0);

    for (double& k : m_nurbsknot[dir])
        k = t0 + (k - d0) * scale;

    return true;
}

std::vector<double> NurbsSurface::get_span_vector(int dir) const {

    if (dir < 0 || dir > 1 || !still_valid())
        return {};

    return nurbsknot::span_vector(m_order[dir], m_cv_count[dir], m_nurbsknot[dir]);
}

// ═══════════════════════════════════════════════════════════════════════════
// Division
// ═══════════════════════════════════════════════════════════════════════════
std::tuple<
    std::vector<std::vector<Point>>,
    std::vector<std::vector<Vector>>,
    std::vector<std::vector<std::pair<double, double>>>>
    NurbsSurface::divide_by_count_points(int nu, int nv) const {

    std::vector<std::vector<Point>> grid;
    std::vector<std::vector<Vector>> normals;
    std::vector<std::vector<std::pair<double, double>>> params;

    if (!is_valid())
        return {grid, normals, params};

    const std::pair<double, double> domain_u = domain(0);
    const std::pair<double, double> domain_v = domain(1);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    grid.resize(nu + 1);
    normals.resize(nu + 1);
    params.resize(nu + 1);

    for (int i = 0; i <= nu; i++) {
        const double u = stepped(
            u0,
            u1,
            i,
            nu
        );

        for (int j = 0; j <= nv; j++) {
            const double v = stepped(
                v0,
                v1,
                j,
                nv
            );
            grid[i].push_back(point_at(u, v));
            normals[i].push_back(normal_at(u, v));
            params[i].push_back({u, v});
        }
    }

    return {grid, normals, params};
}

std::pair<std::vector<std::vector<Plane>>, std::vector<std::vector<std::pair<double, double>>>>
    NurbsSurface::divide_by_count_planes(int nu, int nv) const {

    std::vector<std::vector<Plane>> grid;
    std::vector<std::vector<std::pair<double, double>>> params;

    if (!is_valid())
        return {grid, params};

    const std::pair<double, double> domain_u = domain(0);
    const std::pair<double, double> domain_v = domain(1);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    grid.resize(nu + 1);
    params.resize(nu + 1);

    for (int i = 0; i <= nu; i++) {
        const double u = stepped(
            u0,
            u1,
            i,
            nu
        );

        for (int j = 0; j <= nv; j++) {
            const double v = stepped(
                v0,
                v1,
                j,
                nv
            );
            const std::vector<Vector> derivs = evaluate(u, v, 1);
            Vector x_axis = derivs[2];
            Vector y_axis = derivs[1];

            if (x_axis.magnitude() > 1e-14)
                x_axis = x_axis.normalized();

            if (y_axis.magnitude() > 1e-14)
                y_axis = y_axis.normalized();

            grid[i].push_back(
                Plane::from_frame(
                    point_at(u, v),
                    x_axis,
                    y_axis,
                    normal_at(u, v)
                )
            );
            params[i].push_back({u, v});
        }
    }

    return {grid, params};
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════
Point NurbsSurface::point_at(double u, double v) const {

    if (!still_valid())
        return Point(0, 0, 0);

    return Point(point(u, v));
}

namespace {

/// Sum the controls of a span against two rows of basis values, and return the weight sum.
double tensor_sum(
    const NurbsSurface& surface,
    const int (&span)[2],
    const double* nu,
    const double* nv,
    xyz& sum
) {
    const int dim = surface.m_dim;
    const bool rational = surface.m_is_rat;
    const int order_u = surface.m_order[0];
    const int order_v = surface.m_order[1];
    const int stride_u = surface.m_cv_stride[0];
    const int stride_v = surface.m_cv_stride[1];
    const double* cvs = surface.m_cv.data() + span[0] * stride_u + span[1] * stride_v;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double w = 0.0;

    if (dim == 3 && rational) {
        for (int i = 0; i < order_u; ++i) {
            const double* cv_ptr = cvs + i * stride_u;
            const double bu = nu[i];
            for (int j = 0; j < order_v; ++j, cv_ptr += stride_v) {
                const double c = bu * nv[j];
                x += c * cv_ptr[0];
                y += c * cv_ptr[1];
                z += c * cv_ptr[2];
                w += c * cv_ptr[3];
            }
        }
        sum = {x, y, z};
        return w;
    }

    for (int i = 0; i < order_u; i++) {
        const double* cv_ptr = cvs + i * stride_u;
        for (int j = 0; j < order_v; j++, cv_ptr += stride_v) {
            const double c = nu[i] * nv[j];
            x += c * cv_ptr[0];
            if (dim > 1) {
                y += c * cv_ptr[1];
            }
            if (dim > 2) {
                z += c * cv_ptr[2];
            }
            if (rational) {
                w += c * cv_ptr[dim];
            }
        }
    }
    sum = {x, y, z};
    return w;
}

/// Evaluate basis values and first derivatives in one 1D Cox-de Boor pass for orders above six.
void high_order_first_derivatives(
    int order,
    const double* knot,
    double t,
    double* values,
    double* scratch
) {
    const int degree = order - 1;
    double* left = scratch;
    double* right = left + order;
    values[0] = 1.0;

    for (int j = 1; j < degree; ++j) {
        left[j] = t - knot[degree - j];
        right[j] = knot[degree + j - 1] - t;
        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            const double denom = right[r + 1] + left[j - r];
            const double temp = values[r] / denom;
            values[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        values[j] = saved;
    }

    left[degree] = t - knot[0];
    right[degree] = knot[2 * degree - 1] - t;
    double* derivs = values + order;
    const double deg = static_cast<double>(degree);
    double saved = 0.0;
    double prev_temp = 0.0;
    for (int r = 0; r < degree; ++r) {
        const double denom = right[r + 1] + left[degree - r];
        const double temp = values[r] / denom;
        values[r] = saved + right[r + 1] * temp;
        saved = left[degree - r] * temp;
        derivs[r] = deg * (prev_temp - temp);
        prev_temp = temp;
    }
    values[degree] = saved;
    derivs[degree] = deg * prev_temp;
}

/// Write the basis values and derivatives of both spans up to order n, zero on one without length.
void basis_rows(
    const NurbsSurface& surface,
    const int (&span)[2],
    const double (&t)[2],
    int n,
    double* const (&rows)[2],
    double* work
) {

    for (int dir = 0; dir < 2; dir++) {
        const int order = surface.m_order[dir];
        const double* knot = surface.m_nurbsknot[dir].data() + span[dir];

        if (knot[order - 2] == knot[order - 1]) {
            std::fill_n(rows[dir], (n + 1) * order, 0.0);
        } else if (n == 1 && (order == 5 || order > 6)) {
            high_order_first_derivatives(
                order,
                knot,
                t[dir],
                rows[dir],
                work
            );
        } else {
            nurbsknot::basis_derivatives(
                order,
                knot,
                t[dir],
                n,
                rows[dir],
                work
            );
        }
    }
}

/// Return where the partial of orders k in u and m in v is stored for total order n.
int partial_index(int n, int k, int m) {
    return k * (n + 1) - k * (k - 1) / 2 + m;
}

/// Turn homogeneous partials into rational ones by the quotient rule, zero without a weight.
void divide_by_weights(
    const std::array<xyz, 6>& sums,
    const std::array<double, 6>& weights,
    int n,
    std::array<xyz, 6>& out
) {

    if (weights[0] == 0.0) {
        std::fill_n(out.begin(), (n + 1) * (n + 2) / 2, xyz{0.0, 0.0, 0.0});

        return;
    }

    constexpr double choose[3][3] = {{1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {1.0, 2.0, 1.0}};

    for (int k = 0; k <= n; k++)
        for (int m = 0; m <= n - k; m++) {
            const int index = partial_index(n, k, m);
            xyz a = sums[index];

            for (int i = 0; i <= k; i++)
                for (int j = 0; j <= m; j++) {
                    if (i == 0 && j == 0)
                        continue;

                    const double weight = weights[partial_index(n, i, j)];
                    const double c = choose[k][i] * choose[m][j] * weight;
                    a -= out[partial_index(n, k - i, m - j)] * c;
                }

            out[index] = a / weights[0];
        }
}

/// Evaluate general-order surface jet sums and apply rational weight division when rational.
void evaluate_jet_general(
    const NurbsSurface& surface,
    const int (&span)[2],
    int n,
    double* const (&ders)[2],
    std::array<xyz, 6>& out
) {
    const std::size_t order_u = static_cast<std::size_t>(surface.m_order[0]);
    const std::size_t order_v = static_cast<std::size_t>(surface.m_order[1]);
    std::array<xyz, 6> sums;
    std::array<double, 6> weights;
    int count = 0;
    for (int k = 0; k <= n; k++) {
        for (int m = 0; m <= n - k; m++) {
            const double* du = ders[0] + k * order_u;
            const double* dv = ders[1] + m * order_v;
            weights[count] = tensor_sum(
                surface,
                span,
                du,
                dv,
                sums[count]
            );
            count++;
        }
    }
    if (surface.m_is_rat) {
        divide_by_weights(
            sums,
            weights,
            n,
            out
        );
    } else {
        std::copy_n(sums.begin(), count, out.begin());
    }
}

}

xyz NurbsSurface::point(double u, double v) const {

    if (!has_evaluation_tables())
        return {0.0, 0.0, 0.0};

    const int span[2] = {find_span(0, u), find_span(1, v)};
    const int order_u = m_order[0];
    const int order_v = m_order[1];
    const std::size_t widest = static_cast<std::size_t>(std::max(order_u, order_v));
    nurbsknot::Scratch<double, 640> scratch(order_u + order_v + 2 * widest);
    double* nu = scratch.data;
    double* nv = nu + order_u;
    nurbsknot::basis_values(
        order_u,
        m_nurbsknot[0].data() + span[0],
        u,
        nu,
        nv + order_v
    );
    nurbsknot::basis_values(
        order_v,
        m_nurbsknot[1].data() + span[1],
        v,
        nv,
        nv + order_v
    );
    xyz sum;
    double w = tensor_sum(
        *this,
        span,
        nu,
        nv,
        sum
    );

    if (!m_is_rat || w == 0.0)
        w = 1.0;

    return projected(sum, w, m_dim);
}

bool NurbsSurface::jet(
    double u,
    double v,
    int num_derivs,
    std::array<xyz, 6>& out
) const {

    if (!has_evaluation_tables() || num_derivs < 0)
        return false;

    const int n = std::min(num_derivs, 2);
    const double t[2] = {u, v};
    const int span[2] = {find_span(0, u), find_span(1, v)};
    const std::size_t order_u = static_cast<std::size_t>(m_order[0]);
    const std::size_t order_v = static_cast<std::size_t>(m_order[1]);
    const std::size_t widest = std::max(order_u, order_v);
    const std::size_t rows = static_cast<std::size_t>(n) + 1;
    const std::size_t work_size = widest * (widest + 4);
    nurbsknot::Scratch<double, 640> scratch(rows * (order_u + order_v) + work_size);
    double* const ders[2] = {scratch.data, scratch.data + rows * order_u};
    double* work = ders[1] + rows * order_v;

    basis_rows(
        *this,
        span,
        t,
        n,
        ders,
        work
    );

    evaluate_jet_general(
        *this,
        span,
        n,
        ders,
        out
    );
    return true;
}

std::pair<double, double> NurbsSurface::closest_parameters(const Point& test_point) const {

    const std::tuple<double, double, double> hit = Closest::surface_point(*this, test_point);

    return {std::get<0>(hit), std::get<1>(hit)};
}

Point NurbsSurface::closest_point(const Point& test_point) const {

    const std::pair<double, double> uv = closest_parameters(test_point);

    return point_at(uv.first, uv.second);
}

double NurbsSurface::gaussian_curvature(double u, double v) const {

    double E;
    double F;
    double G;
    double L;
    double M;
    double N;

    if (!fundamental_forms(
        u,
        v,
        E,
        F,
        G,
        L,
        M,
        N
    ))
        return 0.0;

    const double denom = E * G - F * F;

    if (std::abs(denom) < 1e-12)
        return 0.0;

    return (L * N - M * M) / denom;
}

double NurbsSurface::mean_curvature(double u, double v) const {

    double E;
    double F;
    double G;
    double L;
    double M;
    double N;

    if (!fundamental_forms(
        u,
        v,
        E,
        F,
        G,
        L,
        M,
        N
    ))
        return 0.0;

    const double denom = E * G - F * F;

    if (std::abs(denom) < 1e-12)
        return 0.0;

    return (E * N - 2.0 * F * M + G * L) / (2.0 * denom);
}

Vector NurbsSurface::normal_at(double u, double v) const {

    std::array<xyz, 6> derivs;

    if (!still_valid() ||
        !jet(
            u,
            v,
            1,
            derivs
        ))
        return Vector(0, 0, 1);

    const xyz normal = derivs[2].cross(derivs[1]);
    const double len = normal.length();

    if (len < 1e-14)
        return Vector(0, 0, 1);

    return Vector(normal / len);
}

Plane NurbsSurface::frame_at(double u, double v) const {

    const std::vector<Vector> derivs = evaluate(u, v, 1);

    if (derivs.size() < 3)
        return Plane(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0));

    return Plane(Point(derivs[0][0], derivs[0][1], derivs[0][2]), derivs[2], derivs[1]);
}

/// Return whether a point lies within tolerance of one of the points.
static bool is_among(const std::vector<Point>& points, const Point& p, double tolerance) {

    for (const Point& q : points)
        if (p.distance(q) < tolerance)
            return true;

    return false;
}

std::vector<Point> NurbsSurface::intersections_with_line(const Line& line) const {

    std::vector<Point> results;

    if (!is_valid())
        return results;

    const Point p0 = line.start();
    const Point pe = line.end();
    Vector d = pe - p0;

    if (d.magnitude() < 1e-14)
        return results;

    d = d.normalized();
    Vector helper(0, 1, 0);

    if (std::abs(d[0]) < 0.9)
        helper = Vector(1, 0, 0);

    const Vector n1 = d.cross(helper).normalized();
    const Vector n2 = d.cross(n1).normalized();
    const std::pair<double, double> domain_u = domain(0);
    const std::pair<double, double> domain_v = domain(1);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    const int nu = std::max(12, cv_count(0) * 4);
    const int nv = std::max(12, cv_count(1) * 4);

    for (int a = 0; a <= nu; a++)
        for (int b = 0; b <= nv; b++) {
            double u = u0 + (u1 - u0) * a / nu;
            double v = v0 + (v1 - v0) * b / nv;

            if (!line_newton(
                u,
                v,
                p0,
                n1,
                n2
            ))
                continue;

            const Point p = point_at(u, v);
            const Vector r = p - p0;

            if (std::abs(n1.dot(r)) > 1e-7 || std::abs(n2.dot(r)) > 1e-7)
                continue;

            if (!is_among(results, p, 1e-6))
                results.push_back(p);
        }

    return results;
}

std::vector<Vector> NurbsSurface::evaluate(double u, double v, int num_derivs) const {

    std::vector<Vector> result;
    std::array<xyz, 6> values;

    if (!still_valid() ||
        !jet(
            u,
            v,
            num_derivs,
            values
        ))
        return result;

    const int n = std::min(num_derivs, 2);
    const int count = (n + 1) * (n + 2) / 2;
    result.reserve(count);

    for (int i = 0; i < count; i++)
        result.emplace_back(values[i]);

    return result;
}

Point NurbsSurface::point_at_corner(int u_end, int v_end) const {

    int i = 0;
    int j = 0;

    if (u_end != 0)
        i = m_cv_count[0] - 1;

    if (v_end != 0)
        j = m_cv_count[1] - 1;

    return get_cv(i, j);
}

NurbsCurve NurbsSurface::iso_curve(int dir, double c) const {

    if (dir < 0 || dir > 1 || !is_valid())
        return NurbsCurve();

    NurbsCurve crv(
        m_dim,
        m_is_rat != 0,
        m_order[dir],
        m_cv_count[dir]
    );

    for (int i = 0; i < crv.nurbsknot_count(); i++)
        crv.set_nurbsknot(i, nurbsknot(dir, i));

    const int other = 1 - dir;
    const int span = find_span(other, c);
    const std::vector<double> basis = nurbsknot::eval_basis(
        m_order[other],
        m_nurbsknot[other],
        span,
        c
    );
    const int size = cv_size();

    for (int i = 0; i < m_cv_count[dir]; i++) {
        std::vector<double> sum(size, 0.0);

        for (int k = 0; k < m_order[other]; k++) {
            const double* cv_ptr = cv_along(
                *this,
                dir,
                i,
                span + k
            );

            for (int d = 0; d < size; d++)
                sum[d] += basis[k] * cv_ptr[d];
        }

        const double y = coordinate_of(sum.data(), m_dim, 1);
        const double z = coordinate_of(sum.data(), m_dim, 2);
        const Point p(sum[0], y, z);

        if (m_is_rat)
            crv.set_cv_4d(
                i,
                p[0],
                p[1],
                p[2],
                sum[m_dim]
            );
        else
            crv.set_cv(i, p);
    }

    return crv;
}

// ═══════════════════════════════════════════════════════════════════════════
// Modifications
// ═══════════════════════════════════════════════════════════════════════════
bool NurbsSurface::reverse(int dir) {

    if (dir < 0 || dir > 1 || !is_valid())
        return false;

    const Changing changing{m_kept};

    nurbsknot::reverse(m_order[dir], m_cv_count[dir], m_nurbsknot[dir]);
    const int n = m_cv_count[dir];
    const int size = cv_size();

    for (int k = 0; k < m_cv_count[1 - dir]; k++)
        for (int i = 0; i < n / 2; i++) {
            double* a = cv_along(
                *this,
                dir,
                i,
                k
            );
            double* b = cv_along(
                *this,
                dir,
                n - 1 - i,
                k
            );

            for (int d = 0; d < size; d++)
                std::swap(a[d], b[d]);
        }

    return true;
}

bool NurbsSurface::transpose() {

    if (!is_valid())
        return false;

    const Changing changing{m_kept};

    const int size = cv_size();
    std::vector<double> new_cv(m_cv.size());

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const double* src = cv(i, j);
            double* dst = &new_cv[(j * m_cv_count[0] + i) * size];

            for (int d = 0; d < size; d++)
                dst[d] = src[d];
        }

    m_cv = new_cv;
    std::swap(m_order[0], m_order[1]);
    std::swap(m_cv_count[0], m_cv_count[1]);
    std::swap(m_nurbsknot[0], m_nurbsknot[1]);
    m_cv_stride[0] = size * m_cv_count[1];

    return true;
}

bool NurbsSurface::swap_coordinates(int axis_i, int axis_j) {

    if (axis_i < 0 || axis_i >= m_dim || axis_j < 0 || axis_j >= m_dim)
        return false;

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            double* cv_ptr = cv(i, j);
            std::swap(cv_ptr[axis_i], cv_ptr[axis_j]);
        }

    return true;
}

bool NurbsSurface::trim(int dir, const std::pair<double, double>& domain_pair) {
    return dir >= 0 && dir <= 1 && is_valid() && trim_valid(dir, domain_pair);
}

bool NurbsSurface::trim_valid(int dir, const std::pair<double, double>& domain_pair) {

    NurbsCurve crv = take_curve(dir);

    if (!crv.trim_valid(domain_pair.first, domain_pair.second)) {
        if (m_cv.empty())
            from_curve(std::move(crv), dir);

        return false;
    }

    return from_curve(std::move(crv), dir);
}

namespace {

/// Return the parameter slack the knots leave to rounding.
double knot_slack(const std::vector<double>& knots) {

    const double span = knots.back() - knots.front();
    const double reach = std::max({std::abs(knots.front()), std::abs(knots.back()), span});

    return 4.0 * std::numeric_limits<double>::epsilon() * reach;
}

/// Return an empty surface with the dimension of another and its layout in one direction.
NurbsSurface with_layout_of(const NurbsSurface& surface, int dir) {

    NurbsSurface piece;
    piece.m_dim = surface.m_dim;
    piece.m_is_rat = surface.m_is_rat;
    piece.m_order[dir] = surface.m_order[dir];
    piece.m_cv_count[dir] = surface.m_cv_count[dir];
    piece.m_nurbsknot[dir] = surface.m_nurbsknot[dir];

    return piece;
}

/// Return whether a parameter that is no knot lies within a distance of one.
bool is_beside_knot(const std::vector<double>& knots, double t, double near) {

    const std::vector<double>::const_iterator above =
        std::lower_bound(knots.begin(), knots.end(), t);

    if (*above == t)
        return false;

    if (*above - t <= near)
        return true;

    return above != knots.begin() && t - *(above - 1) <= near;
}

/// Return whether a cut lies between ends of full multiplicity and clear of the knots it is not on.
bool is_clean_cut(
    const std::vector<double>& knots,
    int degree,
    double first,
    double last
) {

    const std::size_t end = knots.size() - degree;
    const double near = knot_slack(knots);

    if (knots.front() != knots[degree - 1] || knots[end] != knots.back())
        return false;

    if (first < knots.front() || last > knots.back() || !(last - first > near))
        return false;

    return !is_beside_knot(knots, first, near) && !is_beside_knot(knots, last, near);
}

/// Return whether the last inner span is as short as a wrapped curve's repeated end leaves it.
bool may_be_wrapped(const std::vector<double>& knots, int degree, int cv_count) {

    const double reach = std::abs(knots.front()) + std::abs(knots.back());
    const double tolerance = (reach + (knots.back() - knots.front())) * 1.490116119385e-8;

    if (degree < 2 || cv_count < 2 * degree)
        return false;

    return std::abs(knots[cv_count - 2] - knots[cv_count - 1]) <= tolerance;
}

/// Return whether a span between two knot indices is longer than zero but not than the slack.
bool has_tiny_span(const std::vector<double>& knots, int first, int last) {

    const double near = knot_slack(knots);

    for (int i = first + 1; i <= last; ++i)
        if (knots[i] > knots[i - 1] && knots[i] - knots[i - 1] <= near)
            return true;

    return false;
}

/// Find the knots lo - 1 and hi around a cut, a span wider on each side when possible.
bool find_span_range(
    const std::vector<double>& knots,
    int degree,
    double first,
    double last,
    int& lo,
    int& hi
) {

    const int end = static_cast<int>(knots.size()) - degree;
    lo = static_cast<int>(std::upper_bound(knots.begin(), knots.end(), first) - knots.begin());
    hi = static_cast<int>(std::lower_bound(knots.begin(), knots.end(), last) - knots.begin());

    if (lo < degree || hi > end || lo > hi)
        return false;

    if (lo > degree)
        --lo;

    while (lo > degree && !(knots[lo - 1] < knots[lo]))
        --lo;

    if (hi < end)
        ++hi;

    while (hi < end && !(knots[hi - 1] < knots[hi]))
        ++hi;

    if (first == knots[lo - 1] && knots[lo - degree] != knots[lo - 1])
        return false;

    return !(last == knots[hi] && knots[hi] != knots[hi + degree - 1]);
}

}

bool NurbsSurface::trim_piece(
    int dir,
    const std::pair<double, double>& domain_pair,
    NurbsSurface& piece
) const {

    if (dir < 0 || dir > 1 || !still_valid())
        return false;

    const int p = degree(dir);
    const int n = m_cv_count[dir];
    const std::vector<double>& knots = m_nurbsknot[dir];
    const double first = domain_pair.first;
    const double last = domain_pair.second;

    if (n <= m_order[dir])
        return false;

    if (!is_clean_cut(
        knots,
        p,
        first,
        last
    ))
        return false;

    if (may_be_wrapped(knots, p, n) && to_curve(dir).is_wrapped())
        return false;

    int lo = 0;
    int hi = 0;

    if (!find_span_range(
        knots,
        p,
        first,
        last,
        lo,
        hi
    ))
        return false;

    const int count = hi - lo + p + 1;

    if (count == n)
        return false;

    if (has_tiny_span(knots, lo - p, hi + p - 1))
        return false;

    NurbsCurve crv = to_curve(dir, lo - p, count);

    if (crv.is_wrapped() || !crv.trim_valid(first, last))
        return false;

    piece = with_layout_of(*this, 1 - dir);

    return piece.from_curve(std::move(crv), dir);
}

bool NurbsSurface::trimmed_bare(
    int dir,
    const std::pair<double, double>& domain_pair,
    NurbsSurface& out
) const {

    if (trim_piece(dir, domain_pair, out))
        return true;

    out = bare();

    return out.trim(dir, domain_pair);
}

std::pair<NurbsSurface, NurbsSurface> NurbsSurface::split(int dir, double c) const {

    if (dir < 0 || dir > 1 || !is_valid())
        return {NurbsSurface(), NurbsSurface()};

    const std::pair<double, double> interval = domain(dir);
    const double t0 = interval.first;
    const double t1 = interval.second;

    if (c <= t0 || c >= t1)
        return {NurbsSurface(), NurbsSurface()};

    const std::array<double, 3> bounds = {t0, c, t1};
    std::array<NurbsSurface, 2> parts;

    for (int k = 0; k < 2; ++k) {
        const std::pair<double, double> range{bounds[k], bounds[k + 1]};

        if (trim_piece(dir, range, parts[k])) {
            copy_display(*this, parts[k]);
            continue;
        }

        parts[k] = without_mesh();

        if (!parts[k].trim_valid(dir, range))
            return {NurbsSurface(), NurbsSurface()};
    }

    return {std::move(parts[0]), std::move(parts[1])};
}

bool NurbsSurface::to_rational() {

    if (m_is_rat)
        return true;

    const Changing changing{m_kept};
    std::vector<double> new_cv(cv_count() * (m_dim + 1));

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const double* src = cv(i, j);
            double* dst = &new_cv[(i * m_cv_count[1] + j) * (m_dim + 1)];

            for (int d = 0; d < m_dim; d++)
                dst[d] = src[d];

            dst[m_dim] = 1.0;
        }

    m_cv = new_cv;
    m_is_rat = 1;
    m_cv_stride[1] = m_dim + 1;
    m_cv_stride[0] = (m_dim + 1) * m_cv_count[1];

    return true;
}

bool NurbsSurface::to_non_rational() {

    if (!m_is_rat)
        return true;

    const Changing changing{m_kept};
    std::vector<double> new_cv(cv_count() * m_dim);

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const double* src = cv(i, j);
            double* dst = &new_cv[(i * m_cv_count[1] + j) * m_dim];
            double w = 1.0;

            if (std::abs(src[m_dim]) > 1e-14)
                w = src[m_dim];

            for (int d = 0; d < m_dim; d++)
                dst[d] = src[d] / w;
        }

    m_cv = new_cv;
    m_is_rat = 0;
    m_cv_stride[1] = m_dim;
    m_cv_stride[0] = m_dim * m_cv_count[1];

    return true;
}

bool NurbsSurface::increase_degree(int dir, int desired_degree) {

    if (dir < 0 || dir > 1 || !is_valid() || desired_degree < degree(dir))
        return false;

    if (desired_degree == degree(dir))
        return true;

    NurbsCurve crv = take_curve(dir);

    if (!crv.increase_degree(desired_degree)) {
        if (m_cv.empty())
            from_curve(std::move(crv), dir);

        return false;
    }

    return from_curve(std::move(crv), dir);
}

// ═══════════════════════════════════════════════════════════════════════════
// Splitting
// ═══════════════════════════════════════════════════════════════════════════
std::vector<NurbsSurfaceTrimmed> NurbsSurface::split_by_plane(
    const Plane& plane,
    double tolerance
) const {

    std::vector<NurbsCurve> pcurves;

    const std::vector<std::pair<NurbsCurve, NurbsCurve>> sections = Intersection::surface_plane_uv(
        *this,
        plane,
        tolerance
    );

    for (const std::pair<NurbsCurve, NurbsCurve>& pair : sections)
        pcurves.push_back(pair.second);

    return NurbsSurfaceTrimmed::split_by_uv_curves(*this, pcurves, tolerance);
}

std::vector<NurbsSurfaceTrimmed> NurbsSurface::split_by_curves(
    const std::vector<NurbsCurve>& curves,
    double tolerance
) const {

    std::vector<NurbsCurve> pcurves;

    for (const NurbsCurve& crv : curves)
        for (const NurbsCurve& pcurve : Closest::surface_curve(
            *this,
            crv,
            0.0,
            0.0,
            tolerance
        ))
            pcurves.push_back(pcurve);

    return NurbsSurfaceTrimmed::split_by_uv_curves(*this, pcurves, tolerance);
}

std::vector<NurbsSurfaceTrimmed> NurbsSurface::split_by_line(
    const Line& line,
    double tolerance
) const {

    const std::vector<Point> points = {line.start(), line.end()};

    return split_by_curves({NurbsCurve::create(false, 1, points)}, tolerance);
}

std::vector<NurbsSurfaceTrimmed> NurbsSurface::split_by_surface(
    const NurbsSurface& cutter,
    double tolerance
) const {

    std::vector<NurbsCurve> pcurves;

    const std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> sections =
        Intersection::surface_surface(*this, cutter, tolerance);

    for (const std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>& triple : sections)
        pcurves.push_back(std::get<1>(triple));

    return NurbsSurfaceTrimmed::split_by_uv_curves(*this, pcurves, tolerance);
}

std::vector<NurbsSurfaceTrimmed> NurbsSurface::split_by_brep(
    const BRep& brep,
    double tolerance
) const {

    const std::pair<std::array<double, 3>, std::array<double, 3>> target_bb = surface_aabb(*this);
    std::vector<NurbsCurve> pcurves;

    for (const NurbsSurface& cutter : nurbs(brep.m_surfaces)) {
        if (!aabb_overlap_pad(target_bb, surface_aabb(cutter)))
            continue;

        for (const NurbsCurve& pcurve :
            Intersection::cut_curves_on_surface(*this, cutter, tolerance))
            pcurves.push_back(pcurve);
    }

    return NurbsSurfaceTrimmed::split_by_uv_curves(*this, pcurves, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Meshing
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return the layout, the knots and the controls the tessellation reads.
std::vector<double> mesh_key(const NurbsSurface& surface) {

    std::vector<double> key = surface.m_cv;
    key.push_back(surface.m_dim);
    key.push_back(surface.m_is_rat);

    for (int dir = 0; dir < 2; ++dir) {
        key.push_back(surface.m_order[dir]);
        key.push_back(surface.m_cv_count[dir]);
        key.push_back(surface.m_cv_stride[dir]);
        key.insert(key.end(), surface.m_nurbsknot[dir].begin(), surface.m_nurbsknot[dir].end());
    }

    return key;
}

}

Mesh NurbsSurface::mesh_adaptive(
    double max_angle,
    double max_edge_length,
    double min_edge_length,
    double max_chord_height
) const {

    std::vector<double> key = mesh_key(*this);

    if ((m_mesh.number_of_vertices() == 0 || key != m_mesh_key) && is_valid()) {
        RemeshNurbsSurfaceAdaptive mesher(*this);
        mesher.set_max_angle(max_angle)
            .set_max_edge_length(max_edge_length)
            .set_min_edge_length(min_edge_length)
            .set_max_chord_height(max_chord_height);

        m_mesh = mesher.mesh();
        m_mesh_key = std::move(key);
    }

    return m_mesh;
}

Mesh NurbsSurface::mesh() const {

    std::vector<double> key = mesh_key(*this);

    if ((m_mesh.number_of_vertices() == 0 || key != m_mesh_key) && is_valid()) {
        const bool linear = degree(0) == 1 && degree(1) == 1;
        const bool bilinear = linear && cv_count(0) == 2 && cv_count(1) == 2;

        if (bilinear && is_planar(nullptr, 1e-6))
            m_mesh = mesh_planar();
        else
            m_mesh = RemeshNurbsSurfaceGrid::from_u_v(*this, 0, 0);

        m_mesh_key = std::move(key);
    }

    return m_mesh;
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════
nlohmann::ordered_json NurbsSurface::jsondump() const {

    std::vector<double> control_points;

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const double* cv_ptr = cv(i, j);

            for (int d = 0; d < cv_size(); d++)
                control_points.push_back(cv_ptr[d]);
        }

    nlohmann::ordered_json j;
    j["control_points"] = control_points;
    j["cv_count_u"] = m_cv_count[0];
    j["cv_count_v"] = m_cv_count[1];
    j["dimension"] = m_dim;
    j["facecolors"] = colors_to_json(facecolors);
    j["guid"] = guid();
    j["is_rational"] = m_is_rat != 0;
    j["linecolors"] = colors_to_json(linecolors);

    j["is_locked"] = is_locked;
    j["is_visible"] = is_visible;
    j["name"] = name;
    j["nurbsknots_u"] = m_nurbsknot[0];
    j["nurbsknots_v"] = m_nurbsknot[1];
    j["order_u"] = m_order[0];
    j["order_v"] = m_order[1];
    j["pointcolors"] = colors_to_json(pointcolors);
    j["type"] = "NurbsSurface";
    j["width"] = width;

    return j;
}

NurbsSurface NurbsSurface::jsonload(const nlohmann::json& data) {

    NurbsSurface surface;

    if (!data.contains("dimension") || !data.contains("order_u") || !data.contains("order_v") ||
        !data.contains("cv_count_u") || !data.contains("cv_count_v"))
        return surface;

    const bool created = surface.create_raw(
        data["dimension"],
        data.value("is_rational", false),
        data["order_u"],
        data["order_v"],
        data["cv_count_u"],
        data["cv_count_v"]
    );

    surface.guid() = data.value("guid", ::guid());
    surface.name = data.value("name", "my_nurbssurface");
    surface.is_visible = data.value("is_visible", true);
    surface.is_locked = data.value("is_locked", false);
    surface.width = data.value("width", 1.0);
    surface.pointcolors = colors_from_json(data, "pointcolors");
    surface.facecolors = colors_from_json(data, "facecolors");
    surface.linecolors = colors_from_json(data, "linecolors");

    if (!created)
        return surface;

    if (data.contains("nurbsknots_u"))
        surface.m_nurbsknot[0] = data["nurbsknots_u"].get<std::vector<double>>();

    if (data.contains("nurbsknots_v"))
        surface.m_nurbsknot[1] = data["nurbsknots_v"].get<std::vector<double>>();

    if (data.contains("control_points"))
        surface.m_cv = data["control_points"].get<std::vector<double>>();

    return surface;
}

std::string NurbsSurface::file_json_dumps() const {
    return jsondump().dump();
}

NurbsSurface NurbsSurface::file_json_loads(const std::string& json_string) {
    return jsonload(nlohmann::ordered_json::parse(json_string));
}

void NurbsSurface::file_json_dump(const std::string& filename) const {

    std::ofstream file(filename);
    file << jsondump().dump(4);
}

NurbsSurface NurbsSurface::file_json_load(const std::string& filename) {

    std::ifstream file(filename);
    nlohmann::json data;
    file >> data;

    return jsonload(data);
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════
laika_proto::NurbsSurface NurbsSurface::to_proto() const {

    laika_proto::NurbsSurface proto;

    if (has_guid())
        proto.set_guid(guid());

    proto.set_name(name);

    if (!is_visible)
        proto.set_is_visible(false);

    if (is_locked)
        proto.set_is_locked(true);

    proto.set_dimension(m_dim);
    proto.set_is_rational(m_is_rat != 0);
    proto.set_order_u(m_order[0]);
    proto.set_order_v(m_order[1]);
    proto.set_cv_count_u(m_cv_count[0]);
    proto.set_cv_count_v(m_cv_count[1]);
    proto.set_cv_stride_u(m_cv_stride[0]);
    proto.set_cv_stride_v(m_cv_stride[1]);

    for (double k : m_nurbsknot[0])
        proto.add_nurbsknots_u(k);

    for (double k : m_nurbsknot[1])
        proto.add_nurbsknots_v(k);

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const double* cv_ptr = cv(i, j);

            for (int d = 0; d < cv_size(); d++)
                proto.add_cvs(cv_ptr[d]);
        }

    proto.set_width(width);
    colors_to_proto(pointcolors, proto.mutable_pointcolors());
    colors_to_proto(facecolors, proto.mutable_facecolors());
    colors_to_proto(linecolors, proto.mutable_linecolors());

    return proto;
}

NurbsSurface NurbsSurface::from_proto(const laika_proto::NurbsSurface& proto) {

    NurbsSurface surface;
    const bool created = surface.create_raw(
        proto.dimension(),
        proto.is_rational(),
        proto.order_u(),
        proto.order_v(),
        proto.cv_count_u(),
        proto.cv_count_v()
    );

    if (!proto.guid().empty())
        surface.guid() = proto.guid();

    surface.name = proto.name();
    surface.is_visible = !proto.has_is_visible() || proto.is_visible();
    surface.is_locked = proto.is_locked();
    surface.width = proto.width();
    surface.pointcolors = colors_from_proto(proto.pointcolors());
    surface.facecolors = colors_from_proto(proto.facecolors());
    surface.linecolors = colors_from_proto(proto.linecolors());

    if (!created)
        return surface;

    const int knots_u = std::min(proto.nurbsknots_u_size(), surface.nurbsknot_count(0));
    const int knots_v = std::min(proto.nurbsknots_v_size(), surface.nurbsknot_count(1));

    for (int i = 0; i < knots_u; i++)
        surface.m_nurbsknot[0][i] = proto.nurbsknots_u(i);

    for (int i = 0; i < knots_v; i++)
        surface.m_nurbsknot[1][i] = proto.nurbsknots_v(i);

    const int size = surface.cv_size();
    int stride_u = proto.cv_stride_u();
    int stride_v = proto.cv_stride_v();

    if (stride_u <= 0)
        stride_u = size * surface.m_cv_count[1];

    if (stride_v <= 0)
        stride_v = size;

    for (int i = 0; i < surface.m_cv_count[0]; i++)
        for (int j = 0; j < surface.m_cv_count[1]; j++) {
            const int src = i * stride_u + j * stride_v;
            double* dst = surface.cv(i, j);

            for (int d = 0; d < size && src + d < proto.cvs_size(); d++)
                dst[d] = proto.cvs(src + d);
        }

    return surface;
}

std::string NurbsSurface::pb_dumps() const {
    return to_proto().SerializeAsString();
}

NurbsSurface NurbsSurface::pb_loads(const std::string& data) {

    laika_proto::NurbsSurface proto;

    if (!proto.ParseFromString(data))
        throw std::runtime_error("Failed to parse NurbsSurface protobuf data");

    return from_proto(proto);
}

void NurbsSurface::pb_dump(const std::string& filename) const {

    const std::string data = pb_dumps();
    std::ofstream file(filename, std::ios::binary);
    file.write(data.data(), data.size());
}

NurbsSurface NurbsSurface::pb_load(const std::string& filename) {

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
std::string NurbsSurface::str() const {

    return fmt::format(
        "NurbsSurface(name={}, degree=({},{}), cvs=({},{}))",
        name,
        degree(0),
        degree(1),
        m_cv_count[0],
        m_cv_count[1]
    );
}

std::string NurbsSurface::repr() const {

    std::string result = "NurbsSurface(\n";
    result += fmt::format("  name={},\n", name);
    result += fmt::format("  degree=({},{}),\n", degree(0), degree(1));
    result += fmt::format("  cvs=({},{}),\n", m_cv_count[0], m_cv_count[1]);
    result += fmt::format("  rational={},\n", m_is_rat != 0);
    result += "  control_points=[\n";

    for (int i = 0; i < m_cv_count[0]; i++)
        for (int j = 0; j < m_cv_count[1]; j++) {
            const Point p = get_cv(i, j);
            result += fmt::format(
                "    {}, {}, {}\n",
                p[0],
                p[1],
                p[2]
            );
        }

    result += "  ]\n)";

    return result;
}

std::ostream& operator<<(std::ostream& os, const NurbsSurface& surface) {

    os << surface.str();

    return os;
}

// ═══════════════════════════════════════════════════════════════════════════
// Private helpers
// ═══════════════════════════════════════════════════════════════════════════
void NurbsSurface::deep_copy_from(const NurbsSurface& src) {

    const Changing changing{m_kept};
    _guid.clear();
    name = src.name;
    is_visible = src.is_visible;
    is_locked = src.is_locked;
    width = src.width;
    pointcolors = src.pointcolors;
    facecolors = src.facecolors;
    linecolors = src.linecolors;
    m_dim = src.m_dim;
    m_is_rat = src.m_is_rat;
    m_order[0] = src.m_order[0];
    m_order[1] = src.m_order[1];
    m_cv_count[0] = src.m_cv_count[0];
    m_cv_count[1] = src.m_cv_count[1];
    m_cv_stride[0] = src.m_cv_stride[0];
    m_cv_stride[1] = src.m_cv_stride[1];
    m_nurbsknot[0] = src.m_nurbsknot[0];
    m_nurbsknot[1] = src.m_nurbsknot[1];
    m_cv = src.m_cv;
    m_mesh = src.m_mesh;
    m_mesh_key = src.m_mesh_key;
}

NurbsSurface NurbsSurface::without_mesh() const {

    NurbsSurface copy = bare();
    copy_display(*this, copy);

    return copy;
}

bool NurbsSurface::zero_cvs() {

    const Changing changing{m_kept};
    std::fill(m_cv.begin(), m_cv.end(), 0.0);

    if (m_is_rat)
        for (int i = 0; i < m_cv_count[0]; i++)
            for (int j = 0; j < m_cv_count[1]; j++)
                cv(i, j)[m_dim] = 1.0;

    return true;
}

bool NurbsSurface::set_clamped_uniform_nurbsknot_vector(int dir, double delta) {

    if (dir < 0 || dir > 1 || delta <= 0.0)
        return false;

    const Changing changing{m_kept};
    m_nurbsknot[dir] = nurbsknot::compute_clamped_uniform(m_order[dir], m_cv_count[dir], delta);

    return !m_nurbsknot[dir].empty();
}

bool NurbsSurface::set_periodic_uniform_nurbsknot_vector(int dir, double delta) {

    if (dir < 0 || dir > 1 || delta <= 0.0)
        return false;

    const Changing changing{m_kept};
    m_nurbsknot[dir] = nurbsknot::compute_periodic_uniform(m_order[dir], m_cv_count[dir], delta);

    return !m_nurbsknot[dir].empty();
}

int NurbsSurface::find_span(int dir, double t) const {
    return nurbsknot::find_span(
        m_order[dir],
        m_cv_count[dir],
        m_nurbsknot[dir],
        t
    );
}

bool NurbsSurface::line_newton(
    double& u,
    double& v,
    const Point& p0,
    const Vector& n1,
    const Vector& n2
) const {

    const std::pair<double, double> domain_u = domain(0);
    const std::pair<double, double> domain_v = domain(1);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;

    for (int it = 0; it < 40; it++) {
        const std::vector<Vector> der = evaluate(u, v, 1);

        if (der.size() < 3)
            return false;

        const Vector r(der[0][0] - p0[0], der[0][1] - p0[1], der[0][2] - p0[2]);
        const double f1 = n1.dot(r);
        const double f2 = n2.dot(r);

        if (std::abs(f1) < 1e-12 && std::abs(f2) < 1e-12)
            return true;

        const double j11 = n1.dot(der[2]);
        const double j12 = n1.dot(der[1]);
        const double j21 = n2.dot(der[2]);
        const double j22 = n2.dot(der[1]);
        const double det = j11 * j22 - j12 * j21;

        if (std::abs(det) < 1e-14)
            return false;

        const double du = -(j22 * f1 - j12 * f2) / det;
        const double dv = -(-j21 * f1 + j11 * f2) / det;
        u += du;
        v += dv;

        if (u < u0 || u > u1 || v < v0 || v > v1)
            return false;

        if (std::abs(du) < 1e-13 && std::abs(dv) < 1e-13)
            return true;
    }

    return true;
}

bool NurbsSurface::fundamental_forms(
    double u,
    double v,
    double& E,
    double& F,
    double& G,
    double& L,
    double& M,
    double& N
) const {

    const std::vector<Vector> d = evaluate(u, v, 2);

    if (d.size() < 6)
        return false;

    const Vector& sv = d[1];
    const Vector& svv = d[2];
    const Vector& su = d[3];
    const Vector& suv = d[4];
    const Vector& suu = d[5];
    const Vector cr = su.cross(sv);

    if (cr.magnitude() < 1e-12)
        return false;

    const Vector n = cr.normalized();
    E = su.dot(su);
    F = su.dot(sv);
    G = sv.dot(sv);
    L = suu.dot(n);
    M = suv.dot(n);
    N = svv.dot(n);

    return true;
}

Mesh NurbsSurface::mesh_planar() const {

    Mesh result;
    const std::pair<double, double> du = domain(0);
    const std::pair<double, double> dv = domain(1);
    const double us[4] = {du.first, du.second, du.second, du.first};
    const double vs[4] = {dv.first, dv.first, dv.second, dv.second};
    const bool triangle = point_at_corner(0, 0).distance(point_at_corner(0, 1)) < 1e-10;
    int count = 4;

    if (triangle)
        count = 3;

    std::vector<size_t> keys;

    for (int k = 0; k < count; k++) {
        keys.push_back(result.add_vertex(point_at(us[k], vs[k])));
        result.vertex[keys[k]].attributes["u"] = us[k];
        result.vertex[keys[k]].attributes["v"] = vs[k];
    }

    result.add_face({keys[0], keys[1], keys[2]});

    if (!triangle)
        result.add_face({keys[0], keys[2], keys[3]});

    const std::vector<Vector> derivs = evaluate(
        0.5 * (du.first + du.second),
        0.5 * (dv.first + dv.second),
        1
    );
    Vector normal = derivs[1].cross(derivs[2]);

    if (normal.magnitude() > 1e-15)
        normal = normal.normalized();

    for (std::pair<const size_t, VertexData>& entry : result.vertex)
        entry.second.set_normal(normal[0], normal[1], normal[2]);

    return result;
}

NurbsCurve NurbsSurface::to_curve(int dir, int first, int count) const {

    const int other = 1 - dir;
    const int m = m_cv_count[other];
    const int size = cv_size();
    NurbsCurve crv;
    crv.m_dim = size * m;
    crv.m_is_rat = 0;
    crv.m_order = m_order[dir];
    crv.m_cv_count = count;
    crv.m_cv_stride = crv.m_dim;
    const std::vector<double>::const_iterator knot = m_nurbsknot[dir].begin() + first;
    crv.m_nurbsknot.assign(knot, knot + count + m_order[dir] - 2);
    crv.m_cv.resize(static_cast<std::size_t>(count) * crv.m_dim);

    double* dst = crv.m_cv.data();

    if (dir == 0 && m_cv_stride[1] == size && m_cv_stride[0] == crv.m_dim) {
        const double* src = m_cv.data() + static_cast<std::size_t>(first) * crv.m_dim;
        std::copy_n(src, static_cast<std::size_t>(count) * crv.m_dim, dst);

        return crv;
    }

    if (dir == 1 && m_cv_stride[1] == size) {
        const double* src = m_cv.data() + static_cast<std::size_t>(first) * size;
        const std::size_t row = m_cv_stride[0];

        for (int i = 0; i < count; ++i, src += size)
            for (int j = 0; j < m; ++j, dst += size)
                std::copy_n(src + j * row, size, dst);

        return crv;
    }

    for (int i = 0; i < count; ++i)
        for (int j = 0; j < m; ++j, dst += size)
            std::copy_n(
                cv_along(
                    *this,
                    dir,
                    first + i,
                    j
                ),
                size,
                dst
            );

    return crv;
}

NurbsCurve NurbsSurface::to_curve(int dir) const {
    return to_curve(dir, 0, m_cv_count[dir]);
}

NurbsCurve NurbsSurface::take_curve(int dir) {

    const int size = cv_size();
    const int row = size * m_cv_count[1];

    if (dir != 0 || m_cv_stride[1] != size || m_cv_stride[0] != row ||
        m_cv.size() != static_cast<std::size_t>(m_cv_count[0]) * row)
        return to_curve(dir);

    NurbsCurve crv;
    crv.m_dim = row;
    crv.m_is_rat = 0;
    crv.m_order = m_order[0];
    crv.m_cv_count = m_cv_count[0];
    crv.m_cv_stride = row;
    crv.m_nurbsknot = std::move(m_nurbsknot[0]);
    crv.m_cv = std::move(m_cv);

    return crv;
}

bool NurbsSurface::from_curve(NurbsCurve&& crv, int dir) {

    const int other = 1 - dir;
    const int size = cv_size();
    const int count = crv.m_cv_count;

    if (crv.m_is_rat || crv.m_dim != size * m_cv_count[other] || m_dim < 1)
        return false;

    if (crv.m_order < 2 || count < crv.m_order)
        return false;

    if (m_order[other] < 2 || m_cv_count[other] < m_order[other])
        return false;

    int row = size * m_cv_count[1];

    if (dir == 1)
        row = size * count;

    if (dir == 0 && crv.m_cv_stride == row &&
        crv.m_cv.size() == static_cast<std::size_t>(count) * row) {
        m_cv = std::move(crv.m_cv);
    } else {
        std::size_t along = row;
        std::size_t across = size;

        if (dir == 1)
            std::swap(along, across);

        m_cv.resize(static_cast<std::size_t>(count) * m_cv_count[other] * size);

        for (int i = 0; i < count; ++i) {
            const double* src = crv.cv(i);

            for (int j = 0; j < m_cv_count[other]; ++j)
                std::copy_n(src + j * size, size, &m_cv[i * along + j * across]);
        }
    }

    const Changing changing{m_kept};
    m_order[dir] = crv.m_order;
    m_cv_count[dir] = count;
    m_cv_stride[0] = row;
    m_cv_stride[1] = size;
    m_nurbsknot[dir] = std::move(crv.m_nurbsknot);

    if (!m_mesh.vertex.empty() || !m_mesh_key.empty()) {
        m_mesh = Mesh();
        m_mesh_key.clear();
    }

    return true;
}

}
