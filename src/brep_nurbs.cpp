#include "brep.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <optional>

namespace laika_cpp {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Knots
// ═══════════════════════════════════════════════════════════════════════════

/// Knots of the NURBS of an arc or segment from a0 to a1, as Curve::arc cuts it.
std::vector<double> span_knots(double a0, double a1, bool angular) {

    int spans = 1;

    if (angular)
        spans = std::max(1, static_cast<int>(std::ceil((a1 - a0) / (Tolerance::PI / 2) - 1e-9)));

    std::vector<double> knots;

    for (int k = 0; k < spans; ++k)
        knots.push_back(a0 + (a1 - a0) * k / spans);

    knots.push_back(a1);

    return knots;
}

/// The parameter of a hyperbola over [a0, a1] at a parameter of its NURBS, as Curve::angle.
double hyperbolic(double parameter, double a0, double a1) {

    const int spans = std::max(1, static_cast<int>(std::ceil(a1 - a0 - 1e-9)));
    const double step = (a1 - a0) / spans;
    const int k = std::clamp(static_cast<int>(std::floor((parameter - a0) / step)), 0, spans - 1);
    const double local = 2.0 * (parameter - a0 - k * step) / step - 1.0;

    return a0 + (k + 0.5) * step + 2.0 * std::atanh(local * std::tanh(0.25 * step));
}

/// Whether a parameter of a surface is an angle.
bool is_angular(const Surface& surface, int direction) {
    return surface.period(direction) > 0.0 ||
        (direction == 1 && surface.kind() == Surface::Kind::Sphere);
}

/// Distance in space a fitted pcurve may leave.
double fit_slack(const Surface& surface) {
    return 2e-9 + 1e-10 * surface.radius();
}

// ═══════════════════════════════════════════════════════════════════════════
// Cubic fit
// ═══════════════════════════════════════════════════════════════════════════

/// The image of a curve in the parameters of a surface.
struct Image {
    virtual ~Image() = default;

    /// Parameters of the surface at a parameter of the curve.
    virtual std::array<double, 2> at(double t) const = 0;

    /// Distance in space between two parameter points.
    virtual double apart(const std::array<double, 2>& p, const std::array<double, 2>& q) const = 0;
};

/// A value of an image with its slopes from either side.
struct Node {
    double t; // Parameter of the curve.
    std::array<double, 2> f; // Value.
    std::array<double, 2> d_in; // Slope before.
    std::array<double, 2> d_out; // Slope after.
};

/// A cubic piece between two nodes.
struct Piece {
    Node start; // First node.
    Node end; // Last node.
    int depth; // Times halved.

    /// Value of the cubic at a fraction of the piece.
    std::array<double, 2> at(double x) const {

        const double dt = end.t - start.t;
        std::array<double, 2> value;

        for (int c = 0; c < 2; ++c) {
            const double s0 = start.d_out[c] * dt;
            const double s1 = end.d_in[c] * dt;
            value[c] = (2 * x * x * x - 3 * x * x + 1) * start.f[c] +
                (x * x * x - 2 * x * x + x) * s0 + (3 * x * x - 2 * x * x * x) * end.f[c] +
                (x * x * x - x * x) * s1;
        }

        return value;
    }
};

/// Slope at t from four values on one side, over a thousandth of the reach apart.
std::array<double, 2> one_sided(
    const Image& image,
    double t,
    const std::array<double, 2>& f0,
    double reach
) {

    std::array<std::array<double, 2>, 4> f;

    for (int k = 1; k <= 4; ++k)
        f[k - 1] = image.at(t + 1e-3 * k * reach);

    std::array<double, 2> d;

    for (int c = 0; c < 2; ++c)
        d[c] = (-25.0 * f0[c] + 48.0 * f[0][c] - 36.0 * f[1][c] + 16.0 * f[2][c] - 3.0 * f[3][c]) /
            (12e-3 * reach);

    return d;
}

/// Slope at t from two values on either side.
std::array<double, 2> central(const Image& image, double t, double step) {

    const std::array<double, 2> fm2 = image.at(t - 2.0 * step);
    const std::array<double, 2> fm1 = image.at(t - step);
    const std::array<double, 2> fp1 = image.at(t + step);
    const std::array<double, 2> fp2 = image.at(t + 2.0 * step);
    std::array<double, 2> d;

    for (int c = 0; c < 2; ++c)
        d[c] = (fm2[c] - 8.0 * fm1[c] + 8.0 * fp1[c] - fp2[c]) / (12.0 * step);

    return d;
}

/// Whether a piece keeps within slack of the image, given the image at its middle.
bool fits(
    const Image& image,
    const Piece& piece,
    const std::array<double, 2>& middle,
    double slack
) {

    if (image.apart(piece.at(0.5), middle) > slack)
        return false;

    const double dt = piece.end.t - piece.start.t;

    for (double x : {0.2, 0.85})
        if (image.apart(piece.at(x), image.at(piece.start.t + x * dt)) > slack)
            return false;

    return true;
}

/// Times a piece may be halved: more where an angle turns, as beside a pole or an apex.
int depth_limit(const Piece& piece, const std::array<bool, 2>& angular) {

    for (int c = 0; c < 2; ++c)
        if (angular[c] && std::abs(piece.end.f[c] - piece.start.f[c]) > 0.01)
            return 40;

    return 10;
}

/// Append the nodes of a piece halved until each part fits.
void refine(
    const Image& image,
    const Piece& whole,
    const std::array<bool, 2>& angular,
    double slack,
    std::vector<Node>& nodes
) {

    std::vector<Piece> pending = {whole};

    while (!pending.empty()) {
        const Piece piece = pending.back();
        pending.pop_back();
        const double dt = piece.end.t - piece.start.t;
        const double middle = 0.5 * (piece.start.t + piece.end.t);
        const std::array<double, 2> value = image.at(middle);

        const bool is_fitted = fits(
            image,
            piece,
            value,
            slack
        );

        if (is_fitted || piece.depth >= depth_limit(piece, angular)) {
            nodes.push_back({piece.end.t, piece.end.f, piece.end.d_in, piece.end.d_in});
            continue;
        }

        const std::array<double, 2> slope = central(image, middle, 1e-4 * dt);
        const Node node = {middle, value, slope, slope};
        pending.push_back({node, piece.end, piece.depth + 1});
        pending.push_back({piece.start, node, piece.depth + 1});
    }
}

/// Control a third of the way from a node along one of its slopes.
Point slope_control(const Node& node, const std::array<double, 2>& slope, double dt) {
    return Point(node.f[0] + slope[0] * dt / 3.0, node.f[1] + slope[1] * dt / 3.0, 0.0);
}

/// Cubic NURBS curve through the nodes with their slopes.
NurbsCurve hermite(const std::vector<Node>& nodes) {

    const int count = static_cast<int>(nodes.size());
    NurbsCurve c(
        3,
        false,
        4,
        3 * count - 2
    );

    for (int i = 0; i < count; ++i)
        for (int k = 0; k < 3; ++k)
            c.set_nurbsknot(3 * i + k, nodes[i].t);

    for (int i = 0; i < count; ++i) {
        c.set_cv(3 * i, Point(nodes[i].f[0], nodes[i].f[1], 0.0));

        if (i > 0)
            c.set_cv(
                3 * i - 1,
                slope_control(nodes[i], nodes[i].d_in, nodes[i - 1].t - nodes[i].t)
            );

        if (i + 1 < count)
            c.set_cv(
                3 * i + 1,
                slope_control(nodes[i], nodes[i].d_out, nodes[i + 1].t - nodes[i].t)
            );
    }

    return c;
}

/// Cubic curve within slack of an image; its slope may turn at the breaks.
NurbsCurve cubic(
    const Image& image,
    const std::vector<double>& breaks,
    const std::array<bool, 2>& angular,
    double slack
) {

    const std::array<double, 2> start = image.at(breaks[0]);
    std::vector<Node> nodes = {
        {
            breaks[0],
            start,
            {},
            one_sided(
                image,
                breaks[0],
                start,
                breaks[1] - breaks[0]
            )
        }
    };

    for (size_t i = 0; i + 1 < breaks.size(); ++i) {
        const double lo = breaks[i];
        const double hi = breaks[i + 1];

        if (i > 0)
            nodes.back().d_out = one_sided(
                image,
                lo,
                nodes.back().f,
                hi - lo
            );

        const std::array<double, 2> value = image.at(hi);
        const std::array<double, 2> slope = one_sided(
            image,
            hi,
            value,
            lo - hi
        );
        refine(
            image,
            {nodes.back(), {hi, value, slope, slope}, 0},
            angular,
            slack,
            nodes
        );
    }

    return hermite(nodes);
}

// ═══════════════════════════════════════════════════════════════════════════
// Pcurves of a NURBS surface
// ═══════════════════════════════════════════════════════════════════════════

/// A pcurve in the parameter of its surface's NURBS, over the parameter of its edge's NURBS.
struct NurbsImage : Image {
    const Surface& surface; // Surface in its true parameters.
    const NurbsSurface& support; // Its NURBS.
    const Curve* world; // Curve of the edge, null for a degenerated one.
    const Curve2d& pcurve; // Curve in true parameters.
    std::array<bool, 2> angular; // Whether u and v are angles.
    std::array<std::pair<double, double>, 2> window; // Domain of the surface.
    std::pair<double, double> own; // Domain of the pcurve.
    double a; // Start of the edge.
    double b; // End of the edge.

    NurbsImage(
        const Surface& s,
        const NurbsSurface& n,
        const Curve* edge,
        const Curve2d& c
    )
        : surface(s),
        support(n),
        world(edge),
        pcurve(c),
        angular{is_angular(s, 0), is_angular(s, 1)},
        window{s.domain(0), s.domain(1)},
        own(c.domain()),
        a(own.first),
        b(own.second) {
        if (world) {
            a = world->domain().first;
            b = world->domain().second;
        }
    }

    bool is_round() const {
        return world && world->period() > 0.0;
    }

    bool is_hyperbola() const {
        return world && world->kind() == Curve::Kind::Hyperbola;
    }

    /// True parameters of the surface at a parameter of the edge's NURBS.
    std::array<double, 2> truth(double t) const {

        double tau = t;

        if (is_round())
            tau = Curve::angle(t, a, b);
        else if (is_hyperbola())
            tau = hyperbolic(t, a, b);

        const Point uv = pcurve.point_at(
            own.first + (tau - a) / (b - a) * (own.second - own.first)
        );

        return {uv[0], uv[1]};
    }

    std::array<double, 2> at(double t) const override {

        std::array<double, 2> uv = truth(t);

        for (int d = 0; d < 2; ++d)
            if (angular[d])
                uv[d] = Curve::rational(
                    std::clamp(uv[d], window[d].first, window[d].second),
                    window[d].first,
                    window[d].second
                );

        return uv;
    }

    double apart(const std::array<double, 2>& p, const std::array<double, 2>& q) const override {
        return support.point_at(p[0], p[1]).distance(support.point_at(q[0], q[1]));
    }

    /// Size of the parameters of the surface.
    double scale() const {
        return 1.0 + std::abs(window[0].first) + std::abs(window[0].second) +
            std::abs(window[1].first) + std::abs(window[1].second);
    }
};

/// Parameter between lo and hi where the pcurve crosses a knot line of the surface, halved to it.
double crossing(
    const NurbsImage& image,
    int d,
    double knot,
    double lo,
    double hi
) {

    for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; ++it) {
        const double middle = 0.5 * (lo + hi);

        if ((image.truth(middle)[d] - knot) * (image.truth(lo)[d] - knot) > 0.0)
            lo = middle;
        else
            hi = middle;
    }

    return 0.5 * (lo + hi);
}

/// Add where the pcurve crosses a knot line of the surface, sought in sixteenths of each piece.
void add_crossings(
    const NurbsImage& image,
    int d,
    double knot,
    std::vector<double>& breaks
) {

    const size_t count = breaks.size();

    for (size_t i = 0; i + 1 < count; ++i)
        for (int k = 0; k < 16; ++k) {
            const double lo = breaks[i] + (breaks[i + 1] - breaks[i]) * k / 16;
            const double hi = breaks[i] + (breaks[i + 1] - breaks[i]) * (k + 1) / 16;

            if ((image.truth(lo)[d] - knot) * (image.truth(hi)[d] - knot) < 0.0)
                breaks.push_back(crossing(
                    image,
                    d,
                    knot,
                    lo,
                    hi
                ));
        }
}

/// Knots of the edge's NURBS and crossings of the surface's knot lines, none beside another.
std::vector<double> image_breaks(const NurbsImage& image) {

    const double a = image.a;
    const double b = image.b;
    std::vector<double> breaks = span_knots(a, b, image.is_round());

    if (image.is_hyperbola())
        breaks = image.world->nurbs().get_span_vector();

    for (int d = 0; d < 2; ++d)
        for (double knot :
            span_knots(image.window[d].first, image.window[d].second, image.angular[d]))
            add_crossings(
                image,
                d,
                knot,
                breaks
            );

    std::sort(breaks.begin(), breaks.end());
    const double margin = std::max(1e-9 * (b - a), 1e-11);
    std::vector<double> kept;

    for (double x : breaks) {
        if (x != a && x != b && std::min(x - a, b - x) <= margin)
            continue;

        if (kept.empty() || !(x - kept.back() <= 1e-12 * (b - a)))
            kept.push_back(x);
    }

    return kept;
}

/// Straight pieces with a rational-linear parameter.
struct RationalPieces {
    std::vector<std::array<double, 2>> ends; // Points between the pieces.
    std::vector<double> weights; // Their weights.
    bool exact = true; // Whether the image is these pieces.
};

/// Pieces whose weight ratio carries the middle to its image, exact where the quarter points agree.
RationalPieces rational_pieces(const NurbsImage& image, const std::vector<double>& breaks) {

    const double slack = 1e-13 * image.scale();
    RationalPieces pieces{{image.at(breaks[0])}, {1.0}};

    for (size_t i = 0; i + 1 < breaks.size() && pieces.exact; ++i) {
        const std::array<double, 2> first = pieces.ends.back();
        const std::array<double, 2> last = image.at(breaks[i + 1]);
        const std::array<double, 2> middle = image.at(0.5 * (breaks[i] + breaks[i + 1]));
        int d = 1;

        if (std::abs(last[0] - first[0]) >= std::abs(last[1] - first[1]))
            d = 0;

        double ratio = 1.0;

        if (last[d] != first[d])
            ratio = (middle[d] - first[d]) / (last[d] - middle[d]);

        pieces.exact = ratio > 0.0 && std::isfinite(ratio);

        for (double f : {0.25, 0.5, 0.75}) {
            const std::array<double, 2> value = image.at(
                breaks[i] + f * (breaks[i + 1] - breaks[i])
            );

            for (int c = 0; c < 2 && pieces.exact; ++c)
                pieces.exact = std::abs(
                    ((1.0 - f) * first[c] + f * ratio * last[c]) /
                        ((1.0 - f) + f * ratio) -
                        value[c]
                ) <= slack;
        }

        pieces.ends.push_back(last);
        pieces.weights.push_back(pieces.weights.back() * ratio);
    }

    return pieces;
}

/// Whether unweighted pieces are one line at one speed.
bool is_straight(
    const NurbsImage& image,
    const RationalPieces& pieces,
    const std::vector<double>& breaks
) {

    const std::array<double, 2>& first = pieces.ends.front();
    const std::array<double, 2>& last = pieces.ends.back();

    for (size_t i = 1; i + 1 < pieces.ends.size(); ++i)
        for (int d = 0; d < 2; ++d) {
            const double value = first[d] +
                (last[d] - first[d]) * (breaks[i] - image.a) / (image.b - image.a);

            if (!(std::abs(value - pieces.ends[i][d]) <= 1e-14 * image.scale()))
                return false;
        }

    return true;
}

/// Degree one NURBS of the pieces; breaks are reduced to the ends where they are one line.
NurbsCurve rational_curve(
    const NurbsImage& image,
    RationalPieces pieces,
    std::vector<double>& breaks
) {

    bool rational = false;

    for (double w : pieces.weights)
        rational = rational || std::abs(w - 1.0) > 1e-14;

    if (!rational && is_straight(image, pieces, breaks)) {
        pieces.ends = {pieces.ends.front(), pieces.ends.back()};
        breaks = {image.a, image.b};
    }

    const int count = static_cast<int>(pieces.ends.size());
    NurbsCurve c(
        3,
        rational,
        2,
        count
    );

    for (int i = 0; i < count; ++i) {
        const std::array<double, 2>& end = pieces.ends[i];
        const double w = pieces.weights[i];
        c.set_nurbsknot(i, breaks[i]);

        if (rational)
            c.set_cv_4d(
                i,
                end[0] * w,
                end[1] * w,
                0.0,
                w
            );
        else
            c.set_cv(i, Point(end[0], end[1], 0.0));
    }

    return c;
}

/// Largest distance found between the lifted pcurve and the edge, 0 for a degenerated edge.
double largest_gap(
    const NurbsImage& image,
    const std::vector<double>& breaks,
    const NurbsCurve& c
) {

    if (!image.world)
        return 0.0;

    const NurbsCurve world = image.world->nurbs();
    double worst = 0.0;

    for (size_t i = 0; i + 1 < breaks.size(); ++i)
        for (double f : {0.0, 0.31, 0.5, 0.73, 1.0}) {
            const double t = breaks[i] + f * (breaks[i + 1] - breaks[i]);
            const Point uv = c.point_at(t);
            worst = std::max(
                worst,
                image.support.point_at(uv[0], uv[1]).distance(world.point_at(t))
            );
        }

    return worst;
}

/// Whether edge and pcurve are one line or conic of one extent, so that its own NURBS serves.
bool same_conic(const NurbsImage& image) {

    if (image.angular[0] || image.angular[1] || !image.world)
        return false;

    if (image.pcurve.kind() != image.world->kind() || image.pcurve.kind() == Curve::Kind::Nurbs)
        return false;

    const double length = image.b - image.a;

    return std::abs((image.own.second - image.own.first) - length) <= 1e-12 * length;
}

/// Whether edge and pcurve are both freeform on a surface without an angle.
bool both_freeform(const NurbsImage& image) {
    return !image.angular[0] && !image.angular[1] && image.world &&
        image.world->kind() == Curve::Kind::Nurbs && image.pcurve.kind() == Curve::Kind::Nurbs;
}

/// The image as a NURBS curve, exact where it can be, else fitted; deviation is what it leaves.
NurbsCurve nurbs_pcurve(const NurbsImage& image, double& deviation) {

    std::vector<double> breaks = image_breaks(image);
    NurbsCurve c;
    RationalPieces pieces;
    pieces.exact = false;
    const bool conic = same_conic(image);

    if (!conic)
        pieces = rational_pieces(image, breaks);

    if (pieces.exact)
        c = rational_curve(image, std::move(pieces), breaks);
    else if (conic || both_freeform(image)) {
        c = image.pcurve.nurbs();
        c.set_domain(image.a, image.b);
    } else
        c = cubic(
            image,
            breaks,
            image.angular,
            fit_slack(image.surface)
        );

    deviation = largest_gap(image, breaks, c);

    return c;
}

// ═══════════════════════════════════════════════════════════════════════════
// Pcurves by inversion
// ═══════════════════════════════════════════════════════════════════════════

/// An edge curve in the true parameters of a surface, each period on the turn nearest a guess.
struct TrueImage : Image {
    const Surface& surface; // Surface.
    const Curve& world; // Curve of the edge.
    const std::function<Point(double)>& guess; // Rough parameters at a parameter of the edge.

    TrueImage(const Surface& s, const Curve& c, const std::function<Point(double)>& g)
        : surface(s),
        world(c),
        guess(g) {}

    std::array<double, 2> at(double t) const override {

        const Point p = world.point_at(t);
        const Point g = guess(t);
        const Vector d = p - surface.origin();
        std::pair<double, double> uv = surface.closest_parameters(p);

        if (surface.period(0) > 0.0 &&
            (d - surface.z() * d.dot(surface.z())).magnitude() <= 1e-9 * (1.0 + d.magnitude()))
            uv.first = g[0];

        uv = surface.adjusted(uv.first, uv.second, {g[0], g[0], g[1], g[1]});

        return {uv.first, uv.second};
    }

    double apart(const std::array<double, 2>& p, const std::array<double, 2>& q) const override {
        return surface.point_at(p[0], p[1]).distance(surface.point_at(q[0], q[1]));
    }
};

/// Whether an image is a line at even speed, tried at uneven places between its ends.
bool runs_straight(
    const TrueImage& image,
    const std::array<double, 2>& first,
    const std::array<double, 2>& last
) {

    const std::pair<double, double> t = image.world.domain();
    const std::pair<double, double> u = image.surface.domain(0);
    const std::pair<double, double> v = image.surface.domain(1);
    const double scale = 1.0 + std::abs(u.first) + std::abs(u.second) + std::abs(v.first) +
        std::abs(v.second);
    bool straight = std::hypot(last[0] - first[0], last[1] - first[1]) > 1e-12 * scale;

    for (double f : {0.071, 0.137, 0.29, 0.41, 0.5, 0.553, 0.683, 0.79, 0.93}) {
        const std::array<double, 2> uv = image.at(t.first + (t.second - t.first) * f);

        for (int d = 0; d < 2; ++d)
            straight = straight &&
                std::abs(first[d] + (last[d] - first[d]) * f - uv[d]) <= 1e-10 * scale;
    }

    return straight;
}

/// Coordinates of a vector along the axes of a plane.
Vector in_plane(const Surface& plane, const Vector& v) {
    return Vector(v.dot(plane.x()), v.dot(plane.y()), 0.0);
}

/// Affine image of the controls of a curve in the parameters of a plane.
NurbsCurve controls_in_plane(const Surface& plane, const NurbsCurve& n) {

    NurbsCurve image(
        3,
        n.is_rational(),
        n.order(),
        n.cv_count()
    );
    image.m_nurbsknot = n.m_nurbsknot;

    for (int i = 0; i < n.cv_count(); ++i) {
        const Vector q = in_plane(plane, n.get_cv(i) - plane.origin());

        if (n.is_rational()) {
            const double w = n.weight(i);
            image.set_cv_4d(
                i,
                q[0] * w,
                q[1] * w,
                0.0,
                w
            );
        } else
            image.set_cv(i, Point(q[0], q[1], 0.0));
    }

    return image;
}

}

Curve2d plane_pcurve(const Surface& plane, const Curve& c) {

    const Vector o = in_plane(plane, c.origin() - plane.origin());
    const Point origin(o[0], o[1], 0.0);
    const Vector x = in_plane(plane, c.x());
    const Vector y = in_plane(plane, c.y());
    const std::pair<double, double> t = c.domain();

    if (c.kind() == Curve::Kind::Line)
        return Curve::line(
            origin,
            x,
            t.first,
            t.second
        );

    if (c.kind() == Curve::Kind::Circle)
        return Curve::circle(
            origin,
            x,
            y,
            c.radius(),
            t.first,
            t.second
        );

    if (c.kind() == Curve::Kind::Ellipse)
        return Curve::ellipse(
            origin,
            x,
            y,
            c.radius(),
            c.minor(),
            t.first,
            t.second
        );

    if (c.kind() == Curve::Kind::Hyperbola)
        return Curve::hyperbola(
            origin,
            x,
            y,
            c.radius(),
            c.minor(),
            t.first,
            t.second
        );

    return controls_in_plane(plane, c.nurbs());
}

Curve2d true_pcurve(
    const Surface& surface,
    const Curve& world,
    const std::function<Point(double)>& guess,
    double& deviation
) {

    const TrueImage image(surface, world, guess);
    const std::pair<double, double> t = world.domain();
    deviation = 0.0;

    for (double f : {0.0, 0.071, 0.137, 0.29, 0.41, 0.5, 0.553, 0.683, 0.79, 0.93, 1.0}) {
        const double at = t.first + (t.second - t.first) * f;
        const std::array<double, 2> uv = image.at(at);
        deviation = std::max(
            deviation,
            surface.point_at(uv[0], uv[1]).distance(world.point_at(at))
        );
    }

    if (surface.kind() == Surface::Kind::Plane && world.kind() != Curve::Kind::Nurbs)
        return plane_pcurve(surface, world);

    const std::array<double, 2> first = image.at(t.first);
    const std::array<double, 2> last = image.at(t.second);

    if (runs_straight(image, first, last))
        return Curve2d::line(
            first[0],
            first[1],
            last[0],
            last[1]
        );

    const std::array<bool, 2> angular = {surface.period(0) > 0.0, surface.period(1) > 0.0};

    return cubic(
        image,
        {t.first, t.second},
        angular,
        fit_slack(surface)
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Ranges
// ═══════════════════════════════════════════════════════════════════════════

Curve BRep::edge_curve(int edge_index) const {

    const BRepEdge& e = m_edges[edge_index];
    Curve c = m_curves_3d[e.curve_3d_index];

    if (e.range[0] < e.range[1])
        c.set_domain(e.range[0], e.range[1]);

    return c;
}

Curve2d BRep::pcurve(const BRepCurveOnSurface& use, bool second) const {

    int index = use.curve_2d_index;
    std::array<double, 2> range = use.range;

    if (second) {
        index = use.curve_2d_index_2;
        range = use.range_2;
    }

    Curve2d c = m_curves_2d[index];

    if (range[0] < range[1])
        c.set_domain(range[0], range[1]);

    return c;
}

BRep BRep::unshared() const {

    BRep b = *this;

    for (size_t i = 0; i < m_edges.size(); ++i) {
        BRepEdge& e = b.m_edges[i];

        if (e.range[0] < e.range[1])
            e.curve_3d_index = b.add_curve_3d(edge_curve(static_cast<int>(i)));

        for (BRepCurveOnSurface& use : e.pcurves) {
            const BRepCurveOnSurface original = use;

            if (original.range[0] < original.range[1])
                use.curve_2d_index = b.add_curve_2d(pcurve(original));

            if (original.range_2[0] < original.range_2[1])
                use.curve_2d_index_2 = b.add_curve_2d(pcurve(original, true));

            use.range = {0.0, 0.0};
            use.range_2 = {0.0, 0.0};
        }

        e.range = {0.0, 0.0};
    }

    return b;
}

bool BRep::is_freeform() const {

    for (const Surface& s : m_surfaces)
        if (s.kind() != Surface::Kind::Nurbs)
            return false;

    for (const Curve& c : m_curves_3d)
        if (c.kind() != Curve::Kind::Nurbs)
            return false;

    for (const Curve2d& c : m_curves_2d)
        if (c.kind() != Curve::Kind::Nurbs)
            return false;

    return true;
}

bool BRep::is_nurbs() const {
    return !has_ranges() && is_freeform();
}

// ═══════════════════════════════════════════════════════════════════════════
// Conversion to NURBS
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// A solid of whole curves on its way to NURBS, a quarter turn as one unit of the parameter.
struct Conversion {
    const BRep& source; // The solid as it was.
    bool unit_lengths; // Whether lengths run from 0 to 1 too.
    std::vector<std::optional<NurbsSurface>>
        supports; // NURBS of each surface, made when asked for.

    const NurbsSurface& support(int index) {

        if (!supports[index])
            supports[index] = source.m_surfaces[index].nurbs();

        return *supports[index];
    }

    /// Factor on a parameter of a surface.
    double stretch(const Surface& s, int d) const {

        if (is_angular(s, d))
            return 1.0 / Tolerance::HALF_PI;

        if (unit_lengths)
            return 1.0 / (s.domain(d).second - s.domain(d).first);

        return 1.0;
    }

    /// Offset of a parameter of a surface before the factor.
    double shift(const Surface& s, int d) const {

        if (is_angular(s, d) || unit_lengths)
            return -s.domain(d).first;

        return 0.0;
    }
};

/// Move the knots of evenly cut spans to run from 0 to end, whole where a span is one unit.
void move_to_units(std::vector<double>& knots, double end) {

    const double first = knots.front();
    const double last = knots.back();
    int inner = 0;

    for (double k : knots)
        if (k != first)
            ++inner;

    const int spans = std::max(1, static_cast<int>(std::round(inner / 2.0)));

    for (double& k : knots) {
        const double j = std::round((k - first) / (last - first) * spans);

        if (j == spans)
            k = end;
        else
            k = end * j / spans;
    }
}

/// Make knots within rounding of a whole number other than 0 that number.
void round_knots(std::vector<double>& knots) {
    for (double& k : knots)
        if (std::abs(k - std::round(k)) < 1e-12 && std::round(k) > 0.0)
            k = std::round(k);
}

/// A pcurve in the parameters of its surface's NURBS, moved to their units.
NurbsCurve converted_pcurve(
    Conversion& conversion,
    int surface_index,
    const Curve* world,
    const Curve2d& pcurve,
    double& deviation
) {

    const Surface& s = conversion.source.m_surfaces[surface_index];
    NurbsCurve c = nurbs_pcurve(
        NurbsImage(
            s,
            conversion.support(surface_index),
            world,
            pcurve
        ),
        deviation
    );

    if (s.kind() != Surface::Kind::Nurbs)
        c.transform(
            Xform::scale_xyz(conversion.stretch(s, 0), conversion.stretch(s, 1), 1.0) *
                Xform::translation(conversion.shift(s, 0), conversion.shift(s, 1), 0.0)
        );

    if (world && world->period() > 0.0) {
        c.set_domain(0.0, (world->domain().second - world->domain().first) / Tolerance::HALF_PI);
        round_knots(c.m_nurbsknot);
    }

    return c;
}

/// Convert the pcurves of an edge and raise its tolerance to what they leave.
void convert_pcurves(Conversion& conversion, BRep& b, BRepEdge& e) {

    const Curve* world = nullptr;

    if (e.curve_3d_index >= 0)
        world = &conversion.source.m_curves_3d[e.curve_3d_index];

    const bool freeform_edge = !world || world->kind() == Curve::Kind::Nurbs;

    for (BRepCurveOnSurface& use : e.pcurves)
        for (int* index : {&use.curve_2d_index, &use.curve_2d_index_2}) {
            if (*index < 0)
                continue;

            const Curve2d& pcurve = conversion.source.m_curves_2d[*index];
            const bool freeform_surface = conversion.source.m_surfaces[use.surface_index].kind() ==
                Surface::Kind::Nurbs;

            if (freeform_surface && pcurve.kind() == Curve::Kind::Nurbs && freeform_edge)
                continue;

            double deviation = 0.0;
            *index = b.add_curve_2d(converted_pcurve(
                conversion,
                use.surface_index,
                world,
                pcurve,
                deviation
            ));

            if (deviation > 1e-9)
                e.tolerance = std::max(e.tolerance, deviation);
        }
}

/// Whether a parameter runs along a freeform profile, whose knots are of any spacing.
bool along_freeform(const Surface& s, int d) {

    int along = 1;

    if (s.kind() == Surface::Kind::Extrusion)
        along = 0;

    const Curve profile = s.profile();

    return d == along && profile.is_valid() && profile.kind() == Curve::Kind::Nurbs;
}

/// NURBS of a surface with its knots moved to the units of its parameters.
Surface converted_surface(Conversion& conversion, int index) {

    const Surface& s = conversion.source.m_surfaces[index];
    NurbsSurface n = conversion.support(index);

    for (int d = 0; d < 2; ++d) {
        const double stretch = conversion.stretch(s, d);
        const std::pair<double, double> domain = s.domain(d);

        if (along_freeform(s, d)) {
            for (double& k : n.m_nurbsknot[d])
                k = (k + conversion.shift(s, d)) * stretch;
        } else if (is_angular(s, d) || conversion.unit_lengths)
            move_to_units(n.m_nurbsknot[d], (domain.second - domain.first) * stretch);
        else
            n.m_nurbsknot[d] = {domain.first * stretch, domain.second * stretch};
    }

    return Surface(n);
}

Curve converted_curve(const Curve& c) {

    NurbsCurve n = c.nurbs();

    if (c.period() > 0.0)
        move_to_units(n.m_nurbsknot, (c.domain().second - c.domain().first) / Tolerance::HALF_PI);

    return Curve(n);
}

/// New index of a curve, moved to the kept ones when first asked for; -1 stays.
template <typename Kind>
int kept_index(
    int index,
    const std::vector<Kind>& curves,
    std::vector<int>& map,
    std::vector<Kind>& kept
) {

    if (index < 0)
        return index;

    if (map[index] < 0) {
        map[index] = static_cast<int>(kept.size());
        kept.push_back(curves[index]);
    }

    return map[index];
}

/// Drop the curves no edge uses.
void drop_unused_curves(BRep& b) {

    std::vector<int> map_3d(b.m_curves_3d.size(), -1);
    std::vector<int> map_2d(b.m_curves_2d.size(), -1);
    std::vector<Curve> curves_3d;
    std::vector<Curve2d> curves_2d;

    for (BRepEdge& e : b.m_edges) {
        e.curve_3d_index = kept_index(
            e.curve_3d_index,
            b.m_curves_3d,
            map_3d,
            curves_3d
        );

        for (BRepCurveOnSurface& use : e.pcurves) {
            use.curve_2d_index = kept_index(
                use.curve_2d_index,
                b.m_curves_2d,
                map_2d,
                curves_2d
            );
            use.curve_2d_index_2 = kept_index(
                use.curve_2d_index_2,
                b.m_curves_2d,
                map_2d,
                curves_2d
            );
        }
    }

    b.m_curves_3d = std::move(curves_3d);
    b.m_curves_2d = std::move(curves_2d);
}

}

BRep BRep::as_nurbs(bool unit_lengths) const {

    if (is_nurbs())
        return *this;

    BRep b = unshared();
    const BRep source = b;
    Conversion conversion{
        source,
        unit_lengths,
        std::vector<std::optional<NurbsSurface>>(source.m_surfaces.size())
    };

    for (BRepEdge& e : b.m_edges)
        convert_pcurves(conversion, b, e);

    for (size_t i = 0; i < b.m_surfaces.size(); ++i)
        if (b.m_surfaces[i].kind() != Surface::Kind::Nurbs)
            b.m_surfaces[i] = converted_surface(conversion, static_cast<int>(i));

    for (Curve& c : b.m_curves_3d)
        if (c.kind() != Curve::Kind::Nurbs)
            c = converted_curve(c);

    for (Curve2d& c : b.m_curves_2d)
        if (c.kind() != Curve::Kind::Nurbs)
            c = Curve2d(c.nurbs());

    drop_unused_curves(b);

    return b;
}

}
