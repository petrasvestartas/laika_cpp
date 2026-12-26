#include "brep_offset_join.h"
#include "brep_offset_inward.h"
#include "brep_assemble.h"
#include "curve_surface_intersection.h"
#include "split.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace laika_cpp::brep_offset {

namespace {

constexpr BRepOrientation Forward = BRepOrientation::Forward;
constexpr BRepOrientation Reversed = BRepOrientation::Reversed;

/// Throw a message where a condition fails.
void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::runtime_error(std::string(message));
}

/// A curve over the unit range.
NurbsCurve normalized(NurbsCurve curve) {

    require(curve.set_domain(0.0, 1.0), "BRep offset could not synchronize boundary parameters");

    return curve;
}

/// The curve in space of an edge.
const NurbsCurve& world(const BRep& source, int edge) {
    return source.m_curves_3d[source.m_edges[edge].curve_3d_index].nurbs();
}

/// The use of an edge by a displaced face.
struct Use {
    int face; // Place in the displaced faces.
    int edge; // Displaced edge.
    BRepOrientation orientation; // Orientation in the original wire.
};

/// The arc that ends a tube at a vertex.
struct End {
    int vertex; // Original vertex.
    int first; // First displaced face.
    int second; // Second displaced face.
    NurbsCurve arc; // Arc between the two faces.
};

/// The pieces of the joined shell.
struct Parts {
    std::vector<BRep> shapes; // One face each.
    std::vector<std::vector<split::EdgePiece>> pieces; // Edge identities of each shape.
    std::vector<NurbsCurve> representatives; // One curve of each identity.
};

/// Number shared by all curves that equal this one over the unit range.
int identity(Parts& parts, const NurbsCurve& curve) {

    const NurbsCurve key = normalized(curve);

    for (size_t i = 0; i < parts.representatives.size(); ++i) {
        const NurbsCurve& previous = parts.representatives[i];

        if (previous.is_rational() == key.is_rational() && previous.order() == key.order() &&
            previous.m_cv == key.m_cv && previous.m_nurbsknot == key.m_nurbsknot)
            return static_cast<int>(i);
    }

    parts.representatives.push_back(key);

    return static_cast<int>(parts.representatives.size()) - 1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Certificates
// ═══════════════════════════════════════════════════════════════════════════

/// Require a curve and a parameter curve to agree at every parameter.
void certify(
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            curve,
            pcurve,
            surface,
            tolerance
        );

    if (match != curve_surface_intersection::ParameterMatch::Matched)
        throw brep_assemble::ParameterError(
            "BRep offset cannot certify shared boundary parameters",
            curve,
            pcurve,
            surface,
            tolerance,
            match
        );
}

/// Require a curve to agree with every parameter curve of an edge.
void certify_edge(
    const BRep& brep,
    int edge,
    const NurbsCurve& curve,
    double tolerance
) {

    for (const BRepCurveOnSurface& relation : brep.m_edges[edge].pcurves)
        for (int index : {relation.curve_2d_index, relation.curve_2d_index_2}) {
            if (index < 0)
                continue;

            const NurbsSurface& surface = brep.m_surfaces[relation.surface_index].nurbs();
            certify(
                curve,
                brep.m_curves_2d[index].nurbs(),
                surface,
                tolerance
            );
        }
}

/// Whether the displaced edge of the first use also bounds the second face.
bool smooth(
    const std::vector<OffsetFace>& faces,
    const Use& first,
    const Use& second,
    double tolerance
) {

    const BRep& brep = faces[second.face].brep;
    const NurbsCurve& curve = world(faces[first.face].brep, first.edge);

    for (const BRepCurveOnSurface& relation : brep.m_edges[second.edge].pcurves) {
        for (int index : {relation.curve_2d_index, relation.curve_2d_index_2}) {
            if (index < 0)
                continue;

            const NurbsSurface& surface = brep.m_surfaces[relation.surface_index].nurbs();
            const curve_surface_intersection::ParameterMatch match =
                curve_surface_intersection::same_parameter(
                    curve,
                    brep.m_curves_2d[index].nurbs(),
                    surface,
                    tolerance
                );

            if (match != curve_surface_intersection::ParameterMatch::Matched)
                return false;
        }
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Source edges
// ═══════════════════════════════════════════════════════════════════════════

/// Outward normal of a face at a fraction of one of its edges.
Vector normal(
    const BRep& source,
    int face,
    int edge,
    BRepOrientation orientation,
    double t
) {

    const int index = source.pcurve_index(edge, face, orientation);
    require(index >= 0, "BRep offset lacks an incident face pcurve");
    const NurbsCurve& pcurve = source.m_curves_2d[index].nurbs();
    const double span = pcurve.domain_end() - pcurve.domain_start();
    const Point uv = pcurve.point_at(pcurve.domain_start() + t * span);
    const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
    const std::vector<Vector> derivatives = surface.evaluate(uv[0], uv[1], 1);
    Vector result = derivatives[2].cross(derivatives[1]);
    require(result.normalize_self(), "BRep offset has an unresolved incident face normal");

    if (source.face_orientation(face) == Reversed)
        return -result;

    return result;
}

/// Require every displaced face to be reached from the first across shared edges.
void require_connected(const std::vector<std::vector<Use>>& edges, size_t faces) {

    std::vector<bool> reached(faces, false);
    reached[0] = true;
    bool changed = true;

    while (changed) {
        changed = false;

        for (const std::vector<Use>& edge : edges)
            if (edge.size() == 2 && reached[edge[0].face] != reached[edge[1].face]) {
                reached[edge[0].face] = true;
                reached[edge[1].face] = true;
                changed = true;
            }
    }

    const bool is_connected = std::find(reached.begin(), reached.end(), false) == reached.end();
    require(is_connected, "BRep offset requires a connected source shell");
}

/// The uses of every original edge, two each on a closed connected shell.
std::vector<std::vector<Use>> incidence(const BRep& source, const std::vector<OffsetFace>& faces) {

    std::vector<std::vector<Use>> result(source.edge_count());

    for (int i = 0; i < static_cast<int>(faces.size()); ++i)
        for (const BRepRef& wire : source.m_faces[faces[i].source].wires)
            for (const BRepRef& edge : source.wire_edges(wire))
                result[edge.index].push_back({i, faces[i].edges.at(edge.index), edge.orientation});

    for (int edge = 0; edge < source.edge_count(); ++edge)
        if (!result[edge].empty() && !source.m_edges[edge].degenerated)
            require(
                result[edge].size() == 2,
                "BRep offset requires a closed two-manifold source shell"
            );

    require_connected(result, faces.size());

    return result;
}

/// Require an edge to be sharp and convex along its whole length.
void check_convex(
    const BRep& source,
    const std::vector<OffsetFace>& faces,
    int edge,
    const Use& a,
    const Use& b,
    double distance,
    double tolerance
) {

    require(distance > 0.0, "BRep offset inward sharp joins require surface intersection cleanup");
    const NurbsCurve& spine = world(source, edge);
    const int first = faces[a.face].source;
    const int second = faces[b.face].source;
    double sign = -1.0;

    if (brep_compose(source.face_orientation(first), a.orientation) == Forward)
        sign = 1.0;

    const double angular = std::min(0.01, tolerance / distance);

    for (int i = 1; i < 48; ++i) {
        const double t = i / 48.0;
        const double span = spine.domain_end() - spine.domain_start();
        Vector tangent = spine.evaluate(spine.domain_start() + t * span, 1)[1];
        require(tangent.normalize_self(), "BRep offset sharp edge has an undefined tangent");
        const Vector na = normal(
            source,
            first,
            edge,
            a.orientation,
            t
        );
        const Vector nb = normal(
            source,
            second,
            edge,
            b.orientation,
            t
        );
        require(
            sign * tangent.dot(na.cross(nb)) > angular,
            "BRep offset concave, tangent-transition or mixed sharp joins "
                "require intersection cleanup"
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Arcs
// ═══════════════════════════════════════════════════════════════════════════

/// Controls of an arc as a rational quadratic.
struct ArcControls {
    std::array<Point, 3> poles; // Positions.
    double weight; // Weight of the middle one.
};

/// Controls of the arc between two points about a centre.
ArcControls arc_controls(const Point& center, const Point& first, const Point& last) {

    const Vector a = first - center;
    const Vector b = last - center;
    const double ra = a.magnitude();
    const double rb = b.magnitude();
    require(ra > 0.0 && rb > 0.0, "BRep offset corner has a collapsed radial direction");
    const Vector na = a / ra;
    const Vector nb = b / rb;
    const double cosine = std::clamp(na.dot(nb), -1.0, 1.0);
    require(cosine > -1.0 + 1e-10, "BRep offset corner spans an unresolved half circle");
    const Point middle = center + (na + nb) * ((ra + rb) * 0.5 / (1.0 + cosine));

    return {{first, middle, last}, std::sqrt((1.0 + cosine) * 0.5)};
}

/// Point at a fraction of the arc between two points about a centre.
Point arc_point(
    const Point& center,
    const Point& first,
    const Point& last,
    double t
) {

    const ArcControls controls = arc_controls(center, first, last);
    const std::array<Point, 3>& poles = controls.poles;
    const double a = (1.0 - t) * (1.0 - t);
    const double b = 2.0 * t * (1.0 - t) * controls.weight;
    const double c = t * t;
    Point result;

    for (int d = 0; d < 3; ++d)
        result[d] = (a * poles[0][d] + b * poles[1][d] + c * poles[2][d]) / (a + b + c);

    return result;
}

/// The arc between two points about a centre.
NurbsCurve arc(const Point& center, const Point& first, const Point& last) {

    const ArcControls controls = arc_controls(center, first, last);
    const std::array<double, 3> weights = {1.0, controls.weight, 1.0};
    NurbsCurve result(
        3,
        true,
        3,
        3
    );
    result.m_nurbsknot = {0, 0, 1, 1};

    for (int i = 0; i < 3; ++i) {
        double* cv = result.cv(i);
        cv[3] = weights[i];

        for (int d = 0; d < 3; ++d)
            cv[d] = controls.poles[i][d] * cv[3];
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Exact tube
// ═══════════════════════════════════════════════════════════════════════════

/// Binomial coefficient.
double choose(int n, int k) {

    double value = 1.0;

    for (int i = 1; i <= k; ++i)
        value *= double(n + 1 - i) / i;

    return value;
}

/// Whether two curves have the same knots and, to one scale, the same weights.
bool same_basis(const NurbsCurve& a, const NurbsCurve& b) {

    if (a.order() != b.order() || a.cv_count() != b.cv_count() || a.m_nurbsknot != b.m_nurbsknot)
        return false;

    for (int i = 0; i < a.cv_count(); ++i)
        if (a.weight(i) / a.weight(0) != b.weight(i) / b.weight(0))
            return false;

    return true;
}

/// Homogeneous Bezier controls of a spine and of the two unit directions carried along it.
struct TubeNet {
    int degree; // Degree of the spine.
    std::vector<Vector> a{}; // First directions.
    std::vector<Vector> b{}; // Second directions.
    std::vector<Vector> x{}; // Spine, from its start.
    std::vector<double> w{}; // Weights, from one.

    /// Whether both directions stay unit and at one angle.
    bool has_constant_angle(double cosine, double epsilon) const {

        const int p = degree;

        for (int k = 0; k <= 2 * p; ++k) {
            double aa = 0.0;
            double bb = 0.0;
            double ab = 0.0;
            double scale = 0.0;

            for (int i = std::max(0, k - p); i <= std::min(p, k); ++i) {
                const int j = k - i;
                const double coefficient = choose(p, i) * choose(p, j) / choose(2 * p, k);
                aa += coefficient * (a[i].dot(a[j]) - w[i] * w[j]);
                bb += coefficient * (b[i].dot(b[j]) - w[i] * w[j]);
                ab += coefficient * (a[i].dot(b[j]) - cosine * w[i] * w[j]);
                scale += coefficient *
                    (a[i].magnitude() * a[j].magnitude() + b[i].magnitude() * b[j].magnitude() +
                    w[i] * w[j]);
            }

            if (std::max({std::abs(aa), std::abs(bb), std::abs(ab)}) > epsilon * scale)
                return false;
        }

        return true;
    }

    /// Whether both directions stay square to the spine.
    bool is_square(double epsilon) const {

        const int p = degree;
        std::vector<Vector> tangent(2 * p);
        double scale = 0.0;

        for (int k = 0; k < 2 * p; ++k)
            for (int i = std::max(0, k - p); i <= std::min(p - 1, k); ++i) {
                const int j = k - i;
                const double coefficient = choose(p - 1, i) * choose(p, j) / choose(2 * p - 1, k);
                const Vector value = ((x[i + 1] - x[i]) * w[j] - x[j] * (w[i + 1] - w[i])) * p;
                tangent[k] += value * coefficient;
                scale = std::max(scale, value.magnitude());
            }

        for (int k = 0; k < 3 * p; ++k) {
            double first = 0.0;
            double second = 0.0;

            for (int i = std::max(0, k - 2 * p + 1); i <= std::min(p, k); ++i) {
                const double coefficient = choose(p, i) * choose(2 * p - 1, k - i) /
                    choose(3 * p - 1, k);
                first += coefficient * a[i].dot(tangent[k - i]);
                second += coefficient * b[i].dot(tangent[k - i]);
            }

            if (std::max(std::abs(first), std::abs(second)) > epsilon * scale)
                return false;
        }

        return true;
    }
};

/// Whether two Bezier curves keep a radius and an angle about a spine, in planes square to it.
bool radial_identity(
    const NurbsCurve& spine,
    const NurbsCurve& first,
    const NurbsCurve& second,
    double radius,
    double cosine
) {

    const int p = spine.degree();

    if (spine.cv_count() != p + 1 || p > 8)
        return false;

    TubeNet net{p};
    const Point origin = spine.get_cv(0);

    for (int i = 0; i <= p; ++i) {
        const double weight = spine.weight(i) / spine.weight(0);
        const Point pole = spine.get_cv(i);
        net.w.push_back(weight);
        net.a.push_back((first.get_cv(i) - pole) * (weight / radius));
        net.b.push_back((second.get_cv(i) - pole) * (weight / radius));
        net.x.push_back((pole - origin) * weight);
    }

    const double epsilon = 4096.0 * std::numeric_limits<double>::epsilon();

    return net.has_constant_angle(cosine, epsilon) && net.is_square(epsilon);
}

/// Whether two curves keep a radius and an angle about a spine over every knot span.
bool is_tube(
    const NurbsCurve& spine,
    const NurbsCurve& first,
    const NurbsCurve& second,
    double radius,
    double cosine
) {

    const std::vector<double> knots = spine.get_span_vector();

    for (size_t i = 1; i < knots.size(); ++i) {
        NurbsCurve c = spine;
        NurbsCurve x = first;
        NurbsCurve y = second;

        if (!c.trim(knots[i - 1], knots[i]) || !x.trim(knots[i - 1], knots[i]) ||
            !y.trim(knots[i - 1], knots[i]))
            return false;

        if (!radial_identity(
            c,
            x,
            y,
            radius,
            cosine
        ))
            return false;
    }

    return true;
}

/// The surface of arcs of one angle between two curves about a spine.
NurbsSurface tube_surface(
    const NurbsCurve& spine,
    const NurbsCurve& first,
    const NurbsCurve& second,
    double cosine
) {

    const std::array<double, 3> weights = {1.0, std::sqrt((1.0 + cosine) * 0.5), 1.0};
    NurbsSurface result(
        3,
        true,
        spine.order(),
        3,
        spine.cv_count(),
        3
    );
    result.m_nurbsknot[0] = spine.m_nurbsknot;
    result.m_nurbsknot[1] = {0, 0, 1, 1};

    for (int i = 0; i < spine.cv_count(); ++i) {
        const Point center = spine.get_cv(i);
        const Vector sum = (first.get_cv(i) - center) + (second.get_cv(i) - center);
        const Point middle = center + sum / (1.0 + cosine);
        const std::array<Point, 3> poles = {first.get_cv(i), middle, second.get_cv(i)};

        for (int j = 0; j < 3; ++j) {
            double* cv = result.cv(i, j);
            cv[3] = spine.weight(i) / spine.weight(0) * weights[j];

            for (int d = 0; d < 3; ++d)
                cv[d] = poles[j][d] * cv[3];
        }
    }

    return result;
}

/// The surface of arcs between two curves about a line or closed conic, where that is exact.
bool exact_tube(
    const NurbsCurve& spine,
    const NurbsCurve& first,
    const NurbsCurve& second,
    NurbsSurface& result
) {

    const bool is_line = spine.degree() == 1 && spine.cv_count() == 2;

    if (!is_line && (!spine.is_closed() || spine.degree() != 2))
        return false;

    if (!same_basis(spine, first) || !same_basis(spine, second))
        return false;

    const Vector a = first.point_at_start() - spine.point_at_start();
    const Vector b = second.point_at_start() - spine.point_at_start();
    const double radius = a.magnitude();

    if (!(radius > 0.0))
        return false;

    const double cosine = a.dot(b) / (radius * radius);

    if (!(cosine > -1.0 + 1e-10 && cosine < 1.0 - 1e-10))
        return false;

    if (!is_tube(
        spine,
        first,
        second,
        radius,
        cosine
    ))
        return false;

    result = tube_surface(
        spine,
        first,
        second,
        cosine
    );

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Exact corner
// ═══════════════════════════════════════════════════════════════════════════

/// Bezier coefficients of degree two by one.
struct CornerFactor {
    std::array<std::array<double, 2>, 3> c{}; // Coefficients.
};

/// Bezier coefficients of degree four by two.
struct CornerProduct {
    std::array<std::array<double, 3>, 5> c{}; // Coefficients.
};

/// Product of two functions in Bezier form.
CornerProduct multiply(const CornerFactor& a, const CornerFactor& b) {

    const std::array<double, 3> cu = {1, 2, 1};
    const std::array<double, 5> cu4 = {1, 4, 6, 4, 1};
    const std::array<double, 3> cv2 = {1, 2, 1};
    CornerProduct result;

    for (int i1 = 0; i1 < 3; ++i1)
        for (int i2 = 0; i2 < 3; ++i2)
            for (int j1 = 0; j1 < 2; ++j1)
                for (int j2 = 0; j2 < 2; ++j2) {
                    const double across = cu[i1] * cu[i2] / cu4[i1 + i2];
                    const double along = 1.0 / cv2[j1 + j2];
                    result.c[i1 + i2][j1 + j2] += across * along * a.c[i1][j1] * b.c[i2][j2];
                }

    return result;
}

/// A patch of a sphere by its stereographic image from the point opposite a pole.
struct CornerImage {
    Vector e1; // First axis of the image.
    Vector e2; // Second axis of the image.
    Vector e3; // Direction of the pole.
    CornerFactor x; // First coordinate.
    CornerFactor y; // Second coordinate.
    CornerFactor w; // Weight.

    /// Set the three axes from the direction of the pole.
    void set_axes(const Vector& pole) {

        e3 = pole;
        Vector side(0, 1, 0);

        if (std::abs(e3[0]) < 0.9)
            side = Vector(1, 0, 0);

        e1 = side.cross(e3).normalized();
        e2 = e3.cross(e1);
    }

    /// Set the image of the arc opposite the pole, false where it comes near the projection point.
    bool set_base(const Point& center, double radius, const NurbsCurve& base) {

        std::array<double, 3> height{};

        for (int i = 0; i < 3; ++i) {
            const Vector direction = (base.get_cv(i) - center) * (1.0 / radius);
            const double weight = base.weight(i);
            height[i] = direction.dot(e3);

            if (1.0 + height[i] <= 1e-4)
                return false;

            x.c[i][1] = weight * direction.dot(e1);
            y.c[i][1] = weight * direction.dot(e2);
            w.c[i][1] = weight * (1.0 + height[i]);
        }

        const double left = std::sqrt(0.5 * (1.0 + height[0]));
        const double right = std::sqrt(0.5 * (1.0 + height[2]));
        w.c[0][0] = w.c[0][1] / left;
        w.c[2][0] = w.c[2][1] / right;
        w.c[1][0] = 0.5 * (w.c[0][0] + w.c[2][0]) * base.weight(1);

        return true;
    }

    /// The patch as a rational surface, false where a weight is not positive.
    bool surface(const Point& center, double radius, NurbsSurface& result) const {

        const CornerProduct xx = multiply(x, x);
        const CornerProduct yy = multiply(y, y);
        const CornerProduct ww = multiply(w, w);
        const CornerProduct xw = multiply(x, w);
        const CornerProduct yw = multiply(y, w);
        result = NurbsSurface(
            3,
            true,
            5,
            3,
            5,
            3
        );
        result.m_nurbsknot[0] = {0, 0, 0, 0, 1, 1, 1, 1};
        result.m_nurbsknot[1] = {0, 0, 1, 1};

        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 3; ++j) {
                const double weight = ww.c[i][j] + xx.c[i][j] + yy.c[i][j];

                if (!(weight > 0.0))
                    return false;

                const Vector flat = e1 * (2.0 * xw.c[i][j]) + e2 * (2.0 * yw.c[i][j]);
                const Vector up = e3 * (ww.c[i][j] - xx.c[i][j] - yy.c[i][j]);
                const Vector off = (flat + up) * radius;
                result.set_cv_4d(
                    i,
                    j,
                    center[0] * weight + off[0],
                    center[1] * weight + off[1],
                    center[2] * weight + off[2],
                    weight
                );
            }

        return true;
    }
};

/// The patch of a sphere between a pole and an arc, where the arc is one conic on the sphere.
bool exact_corner(
    const Point& center,
    const Point& pole,
    const NurbsCurve& base,
    NurbsSurface& result
) {

    if (base.order() != 3 || base.cv_count() != 3 ||
        base.m_nurbsknot != std::vector<double>{0, 0, 1, 1})
        return false;

    const double radius = pole.distance(center);

    if (!(radius > 0.0))
        return false;

    CornerImage image;
    image.set_axes((pole - center) * (1.0 / radius));

    if (!image.set_base(center, radius, base))
        return false;

    if (std::abs(base.get_cv(0).distance(center) - radius) > 1e-7 * radius ||
        std::abs(base.get_cv(2).distance(center) - radius) > 1e-7 * radius)
        return false;

    return image.surface(center, radius, result);
}

// ═══════════════════════════════════════════════════════════════════════════
// Fitted patch
// ═══════════════════════════════════════════════════════════════════════════

/// A patch given by its points over the unit square.
struct Field {
    virtual ~Field() = default;

    /// Point at two parameters.
    virtual Point at(double u, double v) const = 0;
};

/// The arcs between two curves about a spine.
struct TubeField : Field {
    const NurbsCurve& spine; // Centres.
    const NurbsCurve& first; // Starts.
    const NurbsCurve& second; // Ends.

    /// Hold the three curves.
    TubeField(const NurbsCurve& c, const NurbsCurve& a, const NurbsCurve& b)
        : spine(c),
        first(a),
        second(b) {}

    Point at(double u, double v) const override {
        return arc_point(
            spine.point_at(u),
            first.point_at(u),
            second.point_at(u),
            v
        );
    }
};

/// The arcs from a pole to a curve about a centre.
struct CornerField : Field {
    const Point& center; // Centre.
    const Point& pole; // Start of every arc.
    const NurbsCurve& base; // Ends.

    /// Hold the centre, pole and curve.
    CornerField(const Point& c, const Point& p, const NurbsCurve& b)
        : center(c),
        pole(p),
        base(b) {}

    Point at(double u, double v) const override {
        return arc_point(
            center,
            pole,
            base.point_at(u),
            v
        );
    }
};

/// Evenly spaced parameters over the unit range.
std::vector<double> parameters(int count) {

    std::vector<double> result;

    for (int i = 0; i < count; ++i)
        result.push_back(double(i) / (count - 1));

    return result;
}

/// The bicubic surface through a patch at a grid of parameters.
NurbsSurface interpolate(
    const Field& field,
    const std::vector<double>& u,
    const std::vector<double>& v
) {

    std::vector<NurbsCurve> rows;

    for (double x : u) {
        std::vector<Point> points;

        for (double y : v)
            points.push_back(field.at(x, y));

        rows.push_back(NurbsCurve::create_interpolated(points, v));
        require(rows.back().is_valid(), "BRep offset join interpolation failed");
    }

    std::vector<NurbsCurve> columns;

    for (int j = 0; j < rows[0].cv_count(); ++j) {
        std::vector<Point> points;

        for (const NurbsCurve& row : rows)
            points.push_back(row.get_cv(j));

        columns.push_back(NurbsCurve::create_interpolated(points, u));
        require(columns.back().is_valid(), "BRep offset join interpolation failed");
    }

    NurbsSurface result(
        3,
        false,
        4,
        4,
        columns[0].cv_count(),
        rows[0].cv_count()
    );
    result.m_nurbsknot[0] = columns[0].m_nurbsknot;
    result.m_nurbsknot[1] = rows[0].m_nurbsknot;

    for (int i = 0; i < result.cv_count(0); ++i)
        for (int j = 0; j < result.cv_count(1); ++j)
            result.set_cv(i, j, columns[j].get_cv(i));

    return result;
}

/// The parameter directions in which a fitted surface needs more points.
struct Refinement {
    bool u = false; // First direction.
    bool v = false; // Second direction.

    /// Compare a fitted surface with its patch at five by five points of one grid cell.
    void check_cell(
        const Field& field,
        const NurbsSurface& surface,
        const std::array<int, 2>& cell,
        const std::array<int, 2>& count,
        double tolerance
    ) {

        for (int a = 0; a <= 4; ++a)
            for (int b = 0; b <= 4; ++b) {
                const double x = (cell[0] + a / 4.0) / (count[0] - 1);
                const double y = (cell[1] + b / 4.0) / (count[1] - 1);

                if (field.at(x, y).distance(Point(surface.point(x, y))) <= tolerance)
                    continue;

                require(
                    a % 4 != 0 || b % 4 != 0,
                    "BRep offset join interpolation exceeds tolerance at a grid node"
                );
                u = u || a % 4 != 0;
                v = v || b % 4 != 0;
            }
    }
};

/// A bicubic surface within tolerance of a patch at sampled points.
NurbsSurface approximate(const Field& field, double tolerance) {

    std::array<int, 2> count = {5, 5};

    while (count[0] <= 129 && count[1] <= 129) {
        NurbsSurface result = interpolate(field, parameters(count[0]), parameters(count[1]));
        Refinement refine;

        for (int i = 0; i < count[0] - 1; ++i)
            for (int j = 0; j < count[1] - 1; ++j)
                refine.check_cell(
                    field,
                    result,
                    {i, j},
                    count,
                    tolerance * 0.0625
                );

        if (!refine.u && !refine.v)
            return result;

        if (refine.u)
            count[0] = count[0] * 2 - 1;

        if (refine.v)
            count[1] = count[1] * 2 - 1;
    }

    throw std::runtime_error("BRep offset join cannot meet sampled surface tolerance");
}

// ═══════════════════════════════════════════════════════════════════════════
// Patches
// ═══════════════════════════════════════════════════════════════════════════

/// Parameter curve of one side of the unit square.
NurbsCurve pcurve(int side) {

    const std::array<Point, 4> first =
        {Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 0)};
    const std::array<Point, 4> last =
        {Point(1, 0, 0), Point(1, 1, 0), Point(1, 1, 0), Point(0, 1, 0)};

    return NurbsCurve::create(false, 1, {first[side], last[side]});
}

/// The vertex at a point, added where there is none.
int vertex(BRep& brep, const Point& point, double tolerance) {

    for (int i = 0; i < brep.vertex_count(); ++i)
        if (brep.m_vertices[i].point.distance(point) <= tolerance)
            return i;

    return brep.add_vertex(point, tolerance);
}

/// Append a four-sided face, its first side collapsed where it starts at a pole.
void append_patch(
    Parts& parts,
    const NurbsSurface& surface,
    const std::array<NurbsCurve, 4>& curves,
    const Point& center,
    double tolerance,
    bool pole
) {

    const std::array<BRepOrientation, 4> turns = {Forward, Forward, Reversed, Reversed};
    BRep result;
    result.add_surface(surface);
    std::vector<BRepRef> edges;
    std::vector<split::EdgePiece> pieces;

    for (int i = 0; i < 4; ++i) {
        const NurbsCurve pc = pcurve(i);
        certify(
            curves[i],
            pc,
            surface,
            tolerance * 0.5
        );
        const int a = vertex(result, curves[i].point_at_start(), tolerance);
        int b = a;
        int curve = -1;

        if (!pole || i != 0) {
            b = vertex(result, curves[i].point_at_end(), tolerance);
            curve = result.add_curve_3d(curves[i]);
        }

        const int edge = result.add_edge(
            curve,
            a,
            b,
            tolerance
        );
        result.add_pcurve(edge, 0, result.add_curve_2d(pc));
        edges.push_back({edge, turns[i]});
        pieces.push_back({-1, identity(parts, curves[i]), edge, 0, 1});
    }

    result.add_face(0, {{result.add_wire(edges), Forward}}, tolerance);
    const Point middle = surface.point_at(0.5, 0.5);
    BRepOrientation orientation = Reversed;

    if (surface.normal_at(0.5, 0.5).dot(middle - center) > 0.0)
        orientation = Forward;

    result.add_shell({{0, orientation}});
    parts.shapes.push_back(std::move(result));
    parts.pieces.push_back(std::move(pieces));
}

/// Append the tube between the displaced images of an edge and note the arcs at its ends.
void tube(
    Parts& parts,
    std::vector<End>& ends,
    const BRep& source,
    const std::vector<OffsetFace>& faces,
    int edge,
    const Use& first,
    const Use& second,
    double tolerance
) {

    const NurbsCurve spine = normalized(world(source, edge));
    const NurbsCurve a = normalized(world(faces[first.face].brep, first.edge));
    const NurbsCurve b = normalized(world(faces[second.face].brep, second.edge));
    const NurbsCurve start = arc(spine.point_at_start(), a.point_at_start(), b.point_at_start());
    const NurbsCurve finish = arc(spine.point_at_end(), a.point_at_end(), b.point_at_end());
    NurbsSurface surface;

    if (!exact_tube(
        spine,
        a,
        b,
        surface
    ))
        surface = approximate(TubeField(spine, a, b), tolerance);

    append_patch(
        parts,
        surface,
        {a, finish, b, start},
        spine.point_at_middle(),
        tolerance,
        false
    );
    const BRepEdge& original = source.m_edges[edge];
    ends.push_back({original.start_vertex, first.face, second.face, start});
    ends.push_back({original.end_vertex, first.face, second.face, finish});
}

// ═══════════════════════════════════════════════════════════════════════════
// Corners
// ═══════════════════════════════════════════════════════════════════════════

/// Place of the first point within tolerance of another, the number of points where there is none.
int point_place(const std::vector<Point>& points, const Point& point, double tolerance) {

    int place = 0;

    while (place < static_cast<int>(points.size()) && !(points[place].distance(point) <= tolerance))
        ++place;

    return place;
}

/// The two neighbours of every corner point along the arcs that end there.
std::vector<std::vector<int>> corner_neighbors(
    const std::vector<const End*>& borders,
    const std::vector<Point>& points,
    double tolerance
) {

    const int count = static_cast<int>(points.size());
    std::vector<std::vector<int>> adjacent(points.size());

    for (const End* border : borders) {
        const int first = point_place(points, border->arc.point_at_start(), tolerance);
        const int second = point_place(points, border->arc.point_at_end(), tolerance);
        require(
            first < count && second < count && first != second,
            "BRep offset corner has a collapsed or unmatched tube boundary"
        );
        adjacent[first].push_back(second);
        adjacent[second].push_back(first);
    }

    return adjacent;
}

/// Require the arcs at a vertex to form one closed loop.
void check_corner(
    const std::vector<const End*>& borders,
    const std::vector<Point>& points,
    double tolerance
) {

    const std::vector<std::vector<int>> adjacent = corner_neighbors(borders, points, tolerance);
    std::vector<bool> reached(points.size(), false);
    int current = 0;
    int previous = -1;

    for (size_t i = 0; i < points.size(); ++i) {
        require(
            !reached[current] && adjacent[current].size() == 2,
            "BRep offset corner does not have one cyclic tube neighborhood"
        );
        reached[current] = true;
        int next = adjacent[current][0];

        if (next == previous)
            next = adjacent[current][1];

        previous = current;
        current = next;
    }

    require(current == 0, "BRep offset corner has an open tube neighborhood");
}

/// Append a patch between every arc at a vertex and the pole above it.
void append_corner(
    Parts& parts,
    const std::vector<const End*>& borders,
    const Point& center,
    const Point& pole,
    double tolerance
) {

    for (const End* border : borders) {
        const NurbsCurve& base = border->arc;
        const NurbsCurve left = arc(center, pole, base.point_at_start());
        const NurbsCurve right = arc(center, pole, base.point_at_end());
        const NurbsCurve collapsed = NurbsCurve::create(false, 1, {pole, pole});
        NurbsSurface surface;

        if (!exact_corner(
            center,
            pole,
            base,
            surface
        ))
            surface = approximate(CornerField(center, pole, base), tolerance);

        append_patch(
            parts,
            surface,
            {collapsed, right, base, left},
            center,
            tolerance,
            true
        );
    }
}

/// Close the shell at every vertex where three or more tubes end.
void corners(
    Parts& parts,
    const BRep& source,
    const std::vector<End>& ends,
    double distance,
    double tolerance
) {

    for (int vertex = 0; vertex < source.vertex_count(); ++vertex) {
        std::vector<const End*> borders;
        std::vector<Point> points;

        for (const End& end : ends) {
            if (end.vertex != vertex)
                continue;

            borders.push_back(&end);

            for (const Point& point : {end.arc.point_at_start(), end.arc.point_at_end()})
                if (point_place(points, point, tolerance) == static_cast<int>(points.size()))
                    points.push_back(point);
        }

        if (points.empty())
            continue;

        check_corner(borders, points, tolerance);

        if (points.size() < 3)
            continue;

        require(
            borders.size() == points.size(),
            "BRep offset vertex requires mixed-join intersection cleanup"
        );
        const Point center = source.m_vertices[vertex].point;
        Vector normal;

        for (const Point& point : points)
            normal += point - center;

        require(
            normal.normalize_self(),
            "BRep offset corner has no resolved interior radial direction"
        );
        append_corner(
            parts,
            borders,
            center,
            center + normal * distance,
            tolerance
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Join
// ═══════════════════════════════════════════════════════════════════════════

/// Give the second face the displaced edge of the first.
void share_smooth(
    std::vector<OffsetFace>& faces,
    const Use& first,
    const Use& second,
    double tolerance
) {

    BRep& target = faces[second.face].brep;
    NurbsCurve curve = world(faces[first.face].brep, first.edge);
    const NurbsCurve& previous = world(target, second.edge);
    require(
        curve.set_domain(previous.domain_start(), previous.domain_end()),
        "BRep offset could not share a smooth boundary"
    );
    certify_edge(
        target,
        second.edge,
        curve,
        tolerance * 0.5
    );
    target.m_curves_3d[target.m_edges[second.edge].curve_3d_index] = curve;
}

/// Whether two different displaced faces part along any edge.
bool has_sharp_edge(
    const std::vector<OffsetFace>& faces,
    const std::vector<std::vector<Use>>& edges,
    double tolerance
) {

    for (const std::vector<Use>& edge : edges)
        if (edge.size() == 2 && edge[0].face != edge[1].face &&
            !smooth(
                faces,
                edge[0],
                edge[1],
                tolerance
            ))
            return true;

    return false;
}

/// Join two displaced faces along their shared edge or by a tube.
void join_edge(
    Parts& parts,
    std::vector<End>& ends,
    const BRep& source,
    std::vector<OffsetFace>& faces,
    int edge,
    const Use& a,
    const Use& b,
    double distance,
    double tolerance
) {

    certify_edge(
        source,
        edge,
        world(source, edge),
        tolerance * 0.5
    );

    if (smooth(
        faces,
        a,
        b,
        tolerance * 0.25
    )) {
        share_smooth(
            faces,
            a,
            b,
            tolerance
        );

        return;
    }

    check_convex(
        source,
        faces,
        edge,
        a,
        b,
        distance,
        tolerance
    );
    tube(
        parts,
        ends,
        source,
        faces,
        edge,
        a,
        b,
        tolerance
    );
}

/// Append the displaced faces themselves.
void append_faces(Parts& parts, std::vector<OffsetFace>& faces) {

    for (OffsetFace& face : faces) {
        std::vector<split::EdgePiece> pieces;

        for (const std::pair<const int, int>& edge : face.edges)
            if (!face.brep.m_edges[edge.second].degenerated) {
                const int section = identity(parts, world(face.brep, edge.second));
                pieces.push_back({-1, section, edge.second, 0, 1});
            }

        parts.shapes.push_back(std::move(face.brep));
        parts.pieces.push_back(std::move(pieces));
    }
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Entry points
// ═══════════════════════════════════════════════════════════════════════════

OffsetFace inward_tube(
    const BRep& source,
    const std::vector<OffsetFace>& faces,
    int edge,
    int first,
    int second,
    double tolerance
) {

    const Use a{first, faces[first].edges.at(edge), Forward};
    const Use b{second, faces[second].edges.at(edge), Forward};
    Parts parts;
    std::vector<End> ends;
    tube(
        parts,
        ends,
        source,
        faces,
        edge,
        a,
        b,
        tolerance
    );
    BRep result = std::move(parts.shapes[0]);
    BRepRef& face = result.m_shells[0].faces[0];
    face.orientation = brep_reverse(face.orientation);
    require(result.is_valid(), "Inward tube has invalid boundary geometry");

    return {std::move(result), -1, {}};
}

BRep join(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance
) {

    require(
        source.solid_count() == 1,
        "Native multi-face offset currently requires one closed solid"
    );
    const std::vector<std::vector<Use>> edges = incidence(source, faces);

    if (distance < 0.0 && has_sharp_edge(faces, edges, tolerance * 0.25))
        return inward(
            source,
            std::move(faces),
            distance,
            tolerance
        );

    Parts parts;
    std::vector<End> ends;

    for (int edge = 0; edge < source.edge_count(); ++edge) {
        const std::vector<Use>& uses = edges[edge];

        if (uses.empty() || source.m_edges[edge].degenerated || uses[0].face == uses[1].face)
            continue;

        join_edge(
            parts,
            ends,
            source,
            faces,
            edge,
            uses[0],
            uses[1],
            distance,
            tolerance
        );
    }

    corners(
        parts,
        source,
        ends,
        distance,
        tolerance
    );
    append_faces(parts, faces);
    std::vector<brep_assemble::FaceUse> selected;

    for (size_t i = 0; i < parts.shapes.size(); ++i)
        selected.push_back({&parts.shapes[i], 0, false, &parts.pieces[i], -1});

    return brep_assemble::assemble(selected, tolerance);
}

}
