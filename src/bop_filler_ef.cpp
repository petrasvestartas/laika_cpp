#include "bop_filler_internal.h"
#include "intersection_analytic.h"

namespace laika_cpp::bop::detail {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Shared measures
// ═══════════════════════════════════════════════════════════════════════════
/// Tolerance shallow crossings are told apart within.
constexpr double APART = 3e-7;

/// Tolerance above which shallow crossings of an edge and a face may run into one.
constexpr double LOOSE = 1e-6;

/// How far points lie from a surface.
struct SurfaceGap {
    const Surface& surface; // Surface measured against.

    /// The distance of a point from the surface.
    double operator()(const Point& q) const {
        return surface.closest_point(q).distance(q);
    }
};

/// How far points of an edge lie off a face it runs on.
struct FaceGap {
    const Filler& filler; // Filler the edge belongs to.
    int edge = -1; // DS edge index.
    const Surface& surface; // Surface of the face.
    double tolerance = 0.0; // Working tolerance of edge and face.

    /// The distance of a point of the edge off the face.
    double operator()(const Point& q) const {
        return filler.off_face(
            edge,
            surface,
            q,
            tolerance
        );
    }
};

/// Whether parameters lie within parts of an edge.
struct WithinParts {
    const std::vector<std::array<double, 2>>& parts; // Parameter ranges.

    /// Whether t lies inside any of the parts, their ends left out.
    bool operator()(double t) const {

        for (const std::array<double, 2>& part : parts)
            if (t > part[0] && t < part[1])
                return true;

        return false;
    }
};

/// The ids of a tree whose boxes meet a box, in order.
std::vector<int> met_ids(const FlatBvh& tree, const Box& box, double fuzzy) {

    std::vector<int> ids;
    tree.query_box(
        box.lo,
        box.hi,
        fuzzy,
        Collect{ids}
    );
    std::sort(ids.begin(), ids.end());

    return ids;
}

/// Surface parameters as a point.
Point uv_point(const std::pair<double, double>& uv) {
    return Point(uv.first, uv.second, 0);
}

/// The distance of a curve from a surface at t, and the surface parameters there in uv.
double measured(
    const Curve& curve,
    const Surface& surface,
    double t,
    Point& uv
) {

    const Point p = curve.point_at(t);
    uv = uv_point(surface.closest_parameters(p));

    return surface.point_at(uv[0], uv[1]).distance(p);
}

/// A vector scaled to unit length, or as it is where it has no direction.
Vector direction(const Vector& v) {

    Vector unit = v;

    if (unit.normalize_self())
        return unit;

    return v;
}

/// Whether a list holds a value.
bool holds(const std::vector<int>& list, int value) {
    return std::find(list.begin(), list.end(), value) != list.end();
}

/// The root of an entry in a union-find forest, halving the path to it.
int root_of(std::vector<int>& parent, int v) {

    while (parent[v] != v) {
        parent[v] = parent[parent[v]];
        v = parent[v];
    }

    return v;
}

// ═══════════════════════════════════════════════════════════════════════════
// An edge within the tolerance of a face
// ═══════════════════════════════════════════════════════════════════════════
/// An edge measured against a face at its parameters.
struct Meeting {
    int e = -1; // DS edge index.
    int fid = -1; // DS face index.
    const Edge& edge; // The edge.
    const Face& face; // The face.
    const Curve& curve; // Curve of the edge.
    const Surface& surface; // Surface of the face.
    double tolerance = 0.0; // Working tolerance.

    /// The distance from the surface at t, and the parameters there in uv.
    double measure(double t, Point& uv) const {
        return measured(
            curve,
            surface,
            t,
            uv
        );
    }

    /// The parameters of the surface nearest to the edge at t.
    Point uv_at(double t) const {
        return uv_point(surface.closest_parameters(curve.point_at(t)));
    }

    /// The place of nearest approach between two parameters, by ternary search.
    double nearest(double lo, double hi) const {

        Point uv;

        for (int k = 0; k < 60; ++k) {
            const double m1 = lo + (hi - lo) / 3;
            const double m2 = hi - (hi - lo) / 3;

            if (measure(m1, uv) < measure(m2, uv))
                hi = m2;
            else
                lo = m1;
        }

        return 0.5 * (lo + hi);
    }

    /// Where the edge leaves the face between a parameter on it and one off it.
    double leaves(double on, double off) const {

        Point uv;

        for (int k = 0; k < 40; ++k) {
            const double mid = 0.5 * (on + off);

            if (measure(mid, uv) <= tolerance && face.region.state(uv) >= 0)
                on = mid;
            else
                off = mid;
        }

        return on;
    }

    /// Whether the stretch between two paves lies on the face, by 24 points of it (IsCoincident).
    bool lies_between(double from, double to) const {

        const double shift = 0.01 * (to - from);

        if (!(shift > 0.0))
            return false;

        int on = 0;
        bool classified = false;

        for (int i = 0; i <= 23; ++i) {
            Point uv;
            const double distance = measure(from + shift + 98.0 * shift * i / 23, uv);

            if (!(distance <= 100.0 * tolerance))
                return false;

            if (distance > tolerance)
                continue;

            ++on;
            const bool middle = i >= 6 && i <= 18 && !classified;

            if (i != 0 && i != 23 && !middle)
                continue;

            if (face.region.state(uv) < 0)
                return false;

            classified = classified || i > 0;
        }

        return on > 12;
    }
};

/// Even samples of an edge against a face.
struct Samples {
    std::vector<double> t; // Parameters.
    std::vector<double> d; // Distances from the surface.
    std::vector<int> state; // State on the face, or -1 off its surface.

    /// The last sample of the run on the face that starts at one.
    size_t run_end(size_t i) const {

        while (i + 1 < state.size() && state[i + 1] >= 0)
            ++i;

        return i;
    }
};

/// The number of even samples an edge is looked at with.
int ef_sample_count(const Curve& c) {

    int points = 9;

    if (c.kind() == Curve::Kind::Line)
        points = 2;
    else if (c.kind() == Curve::Kind::Nurbs)
        points = c.nurbs().cv_count();

    return std::clamp(4 * points + 8, 16, 96);
}

/// Sample an edge against a face, held parameters taken as off it.
template <class Held>
Samples sampled(const Meeting& m, const Held& held) {

    const int n = ef_sample_count(m.curve);
    Samples samples{
        std::vector<double>(n + 1),
        std::vector<double>(n + 1),
        std::vector<int>(n + 1)
    };

    for (int i = 0; i <= n; ++i) {
        const double t = m.edge.t0 + (m.edge.t1 - m.edge.t0) * i / n;
        samples.t[i] = t;
        samples.state[i] = -1;
        samples.d[i] = 1e300;

        if (held(t))
            continue;

        Point uv;
        samples.d[i] = m.measure(t, uv);

        if (samples.d[i] <= m.tolerance)
            samples.state[i] = m.face.region.state(uv);
    }

    return samples;
}

/// Take every sample of a stretch between paves that lies on the face as on it.
template <class Held>
void mark_coincident(const Meeting& m, const Held& held, Samples& samples) {

    std::vector<double> cuts{m.edge.t0, m.edge.t1};

    for (const Pave& pave : m.edge.paves)
        cuts.push_back(pave.t);

    std::sort(cuts.begin(), cuts.end());

    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        if (!m.lies_between(cuts[k], cuts[k + 1]))
            continue;

        for (size_t i = 0; i < samples.t.size(); ++i) {
            const double t = samples.t[i];

            if (t > cuts[k] && t < cuts[k + 1] && samples.state[i] < 0 && !held(t)) {
                samples.state[i] = 0;
                samples.d[i] = m.tolerance;
            }
        }
    }
}

/// Whether the exact intersection has a common part over a parameter.
bool overlapped(const curve_surface_intersection::Result& exact, double t) {

    for (const curve_surface_intersection::Overlap& run : exact.overlaps)
        if (t >= std::min(run.t0, run.t1) - 1e-9 && t <= std::max(run.t0, run.t1) + 1e-9)
            return true;

    return false;
}

/// Whether the exact intersection has a point between two parameters.
bool hit_between(const curve_surface_intersection::Result& exact, double from, double to) {

    for (const curve_surface_intersection::Hit& hit : exact.points)
        if (hit.t >= from && hit.t <= to)
            return true;

    return false;
}

/// Whether an edge may touch a surface at a sample off it that is nearer than its neighbours.
bool may_touch(
    const Meeting& m,
    const Samples& samples,
    size_t i,
    const curve_surface_intersection::Result& exact
) {

    if (i == 0 || i + 1 >= samples.t.size())
        return false;

    const double d = samples.d[i];

    if (!(d > m.tolerance && d <= samples.d[i - 1] && d <= samples.d[i + 1]))
        return false;

    const double from = samples.t[i - 1];
    const double to = samples.t[i + 1];

    if (!(d <= m.tolerance + 1.5 * m.curve.point_at(from).distance(m.curve.point_at(to))))
        return false;

    return !hit_between(exact, from, to);
}

/// Meet an edge with a face at their nearest approach, or at the middle of a flat contact.
void touch(
    Filler& filler,
    const Meeting& m,
    double lo,
    double hi,
    bool flat
) {

    double spot = m.nearest(lo, hi);
    Point uv;

    if (m.measure(spot, uv) > m.tolerance)
        return;

    if (flat) {
        const std::array<double, 2> part = Filler::common_part(
            m.curve,
            m.edge,
            spot,
            m.tolerance,
            SurfaceGap{m.surface}
        );

        if (part[0] > m.edge.t0 && part[1] < m.edge.t1) {
            spot = 0.5 * (part[0] + part[1]);
            uv = m.uv_at(spot);
        }
    }

    filler.ef_point(
        m.e,
        m.fid,
        spot,
        uv,
        m.tolerance
    );
}

/// Meet an edge with a face around a sample, between its neighbours.
void touch_around(
    Filler& filler,
    const Meeting& m,
    const Samples& samples,
    size_t i,
    bool flat
) {

    const double before = samples.t[std::max<size_t>(i, 1) - 1];
    const double after = samples.t[std::min(i + 1, samples.t.size() - 1)];
    touch(
        filler,
        m,
        before,
        after,
        flat
    );
}

/// Meet an edge with a face over a run of samples on it that is neither whole nor crossed.
void meet_run(
    Filler& filler,
    const Meeting& m,
    const Samples& samples,
    size_t i,
    size_t j,
    const curve_surface_intersection::Result& exact
) {

    const size_t n = samples.t.size() - 1;
    double from = samples.t[i];
    double to = samples.t[j];

    if (i > 0)
        from = m.leaves(from, samples.t[i - 1]);

    if (j < n)
        to = m.leaves(to, samples.t[j + 1]);

    if ((i == 0 && j == n) || overlapped(exact, 0.5 * (from + to)) || hit_between(exact, from, to))
        return;

    const double spot = m.nearest(from, to);
    filler.ef_point(
        m.e,
        m.fid,
        spot,
        m.uv_at(spot),
        m.tolerance
    );
}

}

/// Meet an edge with a face within the tolerance, where the exact intersection sees nothing.
template <class Held>
void Filler::tolerant_ef(
    int e,
    int fid,
    double tolerance,
    const curve_surface_intersection::Result& exact,
    const Held& held
) {

    const Edge& edge = ds.edges[e];
    const Face& f = ds.faces[fid];
    const Meeting m{e, fid, edge, f, ds.curve_of(edge), ds.surface_of(f), tolerance};
    Samples samples = sampled(m, held);
    mark_coincident(m, held, samples);

    for (size_t i = 0; i < samples.t.size(); ++i) {
        if (samples.state[i] < 0) {
            if (may_touch(
                m,
                samples,
                i,
                exact
            ))
                touch_around(
                    *this,
                    m,
                    samples,
                    i,
                    true
                );

            continue;
        }

        const size_t j = samples.run_end(i);

        if (j > i)
            meet_run(
                *this,
                m,
                samples,
                i,
                j,
                exact
            );
        else if (!overlapped(exact, samples.t[i]))
            touch_around(
                *this,
                m,
                samples,
                i,
                false
            );

        i = j;
    }
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Closed forms
// ═══════════════════════════════════════════════════════════════════════════
/// The points of an edge's and a face's forms, shallow crossings that run into one told apart.
intersection_analytic::Result crossings(
    const Curve& curve,
    const Surface& surface,
    double tolerance
) {

    const intersection_analytic::Result wide = intersection_analytic::curve_surface(
        curve,
        surface,
        tolerance
    );
    bool tangent = false;

    for (const intersection_analytic::Hit& hit : wide.points)
        tangent = tangent || hit.tangent;

    if (tolerance <= LOOSE || !tangent)
        return wide;

    const intersection_analytic::Result exact = intersection_analytic::curve_surface(
        curve,
        surface,
        APART
    );

    if (exact.points.size() > wide.points.size())
        return exact;

    return wide;
}

/// A place where an edge meets a surface.
struct Contact {
    double t = 0.0; // Parameter on the edge.
    double u = 0.0; // First parameter on the surface.
    double v = 0.0; // Second parameter on the surface.
};

/// Bring a crossing onto the NURBS of an edge or a face by Newton steps that come closer.
Contact refined(
    const Edge& edge,
    const Curve& c,
    const Surface& s,
    const Point& hit,
    double tolerance,
    Contact at
) {

    double best = c.point_at(at.t).distance(s.point_at(at.u, at.v));
    const std::pair<double, double> range_u = s.domain(0);
    const std::pair<double, double> range_v = s.domain(1);

    for (int it = 0; it < 8 && best > 1e-12 && best <= tolerance; ++it) {
        const std::vector<Vector> cd = c.evaluate(at.t, 1);
        const std::vector<Vector> sd = s.evaluate(at.u, at.v, 1);
        const Vector r3 = cd[0] - sd[0];
        const Vector c0 = cd[1];
        const Vector c1 = sd[2] * -1.0;
        const Vector c2 = sd[1] * -1.0;
        const Vector cr = c1.cross(c2);
        const double det = c0.dot(cr);
        const double scale = c0.magnitude() * c1.magnitude() * c2.magnitude();

        if (!(scale > 0.0) || std::abs(det) <= 1e-14 * scale)
            break;

        Contact next;
        next.t = std::clamp(at.t - r3.dot(cr) / det, edge.t0, edge.t1);
        next.u = at.u - c0.dot(r3.cross(c2)) / det;
        next.v = at.v - c0.dot(c1.cross(r3)) / det;

        if (s.kind() == Surface::Kind::Nurbs) {
            next.u = std::clamp(next.u, range_u.first, range_u.second);
            next.v = std::clamp(next.v, range_v.first, range_v.second);
        }

        const Point on_edge = c.point_at(next.t);
        const double off = on_edge.distance(s.point_at(next.u, next.v));

        if (!std::isfinite(off) || off >= best || on_edge.distance(hit) > tolerance)
            break;

        at = next;
        best = off;
    }

    return at;
}

/// The clean crossings among the points of the forms, and whether any other is left.
std::vector<curve_surface_intersection::Hit> clean_hits(
    const Meeting& m,
    const Curve& form,
    const std::vector<intersection_analytic::Hit>& points,
    bool& need_tolerant
) {

    const std::pair<double, double> domain = form.domain();
    const double slack = 1e-9 * (domain.second - domain.first);
    const bool numeric = m.curve.kind() == Curve::Kind::Nurbs ||
        m.surface.kind() == Surface::Kind::Nurbs;
    std::vector<curve_surface_intersection::Hit> hits;

    for (const intersection_analytic::Hit& hit : points) {
        if (hit.t < domain.first - slack || hit.t > domain.second + slack)
            continue;

        const std::pair<double, double> uv = m.surface.closest_parameters(hit.point);
        Contact at{
            parameter(
                m.curve,
                hit.point,
                m.edge.t0,
                m.edge.t1
            ),
            uv.first,
            uv.second
        };

        if (!hit.tangent && numeric)
            at = refined(
                m.edge,
                m.curve,
                m.surface,
                hit.point,
                m.tolerance,
                at
            );

        const Point p = m.curve.point_at(at.t);
        const bool off = p.distance(hit.point) > m.tolerance ||
            m.surface.point_at(at.u, at.v).distance(p) > m.tolerance;

        if (hit.tangent || off) {
            need_tolerant = true;
            continue;
        }

        const Vector along = direction(m.curve.tangent_at(at.t));
        const Vector normal = direction(m.surface.normal_at(at.u, at.v));
        need_tolerant = need_tolerant || std::abs(along.dot(normal)) < 0.02;
        hits.push_back({p, at.t, at.u, at.v, false});
    }

    return hits;
}

/// Whether an end of a straight edge comes near a plane away from every crossing.
bool end_grazes(
    const Meeting& m,
    const Surface& form,
    const std::vector<curve_surface_intersection::Hit>& hits
) {

    for (double t : {m.edge.t0, m.edge.t1}) {
        const Point p = m.curve.point_at(t);
        bool clear = form.distance(p) > m.tolerance;

        for (const curve_surface_intersection::Hit& hit : hits)
            clear = clear || hit.point.distance(p) <= 100.0 * m.tolerance;

        if (!clear)
            return true;
    }

    return false;
}

/// The most an edge runs over a unit of its parameter.
double speed_of(const Curve& c) {

    if (c.kind() == Curve::Kind::Line)
        return 1.0;

    if (c.kind() == Curve::Kind::Circle)
        return c.radius();

    if (c.kind() == Curve::Kind::Ellipse)
        return std::max(c.radius(), c.minor());

    return 1e300;
}

/// Tells stretches of an edge clear of a surface from single distances and its speed.
struct Clearance {
    const Meeting& m; // Edge and face.
    const Surface& form; // Form of the face.
    const std::vector<curve_surface_intersection::Hit>& hits; // Crossings found.
    double speed = 0.0; // Most the edge runs over a unit of its parameter.

    /// Whether a gap stays above the tolerance within reach of its parameter.
    bool clear(double gap, double reach) const {
        return gap - speed * std::abs(reach) > 1.001 * m.tolerance;
    }

    /// Whether all within reach of a point is near a crossing.
    bool crossed(const xyz& p, double reach) const {

        for (const curve_surface_intersection::Hit& hit : hits)
            if ((xyz(hit.point) - p).length() + speed * std::abs(reach) <= 100.0 * m.tolerance)
                return true;

        return false;
    }

    /// Whether the edge comes within the tolerance between two parameters away from every crossing.
    bool grazes_between(double lo, double hi) const {

        for (int k = 0; k < 50; ++k) {
            const double m1 = lo + (hi - lo) / 3;
            const double m2 = hi - (hi - lo) / 3;
            const xyz p1 = m.curve.point(m1);
            const double g1 = form.distance(p1);
            const double g2 = form.distance(m.curve.point(m2));

            if (clear(std::min(g1, g2), (hi - lo) / 3) || crossed(p1, hi - lo))
                return false;

            if (g1 < g2)
                hi = m2;
            else
                lo = m1;
        }

        const xyz p = m.curve.point(0.5 * (lo + hi));

        return !(form.distance(p) > m.tolerance) && !crossed(p, 0.0);
    }

    /// Whether the edge comes within the tolerance anywhere away from every crossing.
    bool grazes() const {

        constexpr int n = 32;
        const double start = m.edge.t0;
        const double range = m.edge.t1 - m.edge.t0;

        if (clear(form.distance(m.curve.point(start + 0.5 * range)), 0.5 * range))
            return false;

        std::array<double, n + 1> d{};

        for (int i = 0; i <= n; ++i)
            d[i] = form.distance(m.curve.point(start + range * i / n));

        for (int i = 0; i <= n; ++i) {
            if ((i > 0 && d[i] > d[i - 1]) || (i < n && d[i] > d[i + 1]) || clear(d[i], range / n))
                continue;

            const double lo = start + range * std::max(i - 1, 0) / n;
            const double hi = start + range * std::min(i + 1, n) / n;

            if (grazes_between(lo, hi))
                return true;
        }

        return false;
    }
};

}

/// Intersect an edge and a face by their forms; false where they have none or coincide.
bool Filler::closed_form_ef(
    int e,
    int fid,
    double tolerance,
    curve_surface_intersection::Result& r,
    bool& need_tolerant
) {

    need_tolerant = false;
    const Edge& edge = ds.edges[e];
    const Face& f = ds.faces[fid];
    const Curve& curve = form(e);
    const Surface& surface = form(f, fid);

    if (curve.kind() == Curve::Kind::Nurbs || surface.kind() == Surface::Kind::Nurbs)
        return false;

    const intersection_analytic::Result exact = crossings(curve, surface, tolerance);

    if (!exact.done || exact.coincident)
        return false;

    const Meeting m{e, fid, edge, f, ds.curve_of(edge), ds.surface_of(f), tolerance};
    std::vector<curve_surface_intersection::Hit> hits = clean_hits(
        m,
        curve,
        exact.points,
        need_tolerant
    );

    if (curve.kind() == Curve::Kind::Line && surface.kind() == Surface::Kind::Plane)
        need_tolerant = need_tolerant || end_grazes(m, surface, hits);
    else if (!need_tolerant)
        need_tolerant = Clearance{m, surface, hits, speed_of(m.curve)}.grazes();

    r.points = std::move(hits);

    return true;
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Vertices on faces
// ═══════════════════════════════════════════════════════════════════════════
/// The box of a vertex within its tolerance.
Box vertex_box(const Filler& filler, int v) {

    Box box;
    box.add(filler.at(v), filler.tol(v));

    return box;
}

/// The distance of a vertex from a face it lies newly inside, negative where it does not.
double depth_in(const Filler& filler, const Face& f, int v) {

    if (holds(filler.face_vertices(f), v))
        return -1.0;

    const Surface& s = filler.ds.surface_of(f);
    const Point& p = filler.at(v);
    const Point uv = uv_point(s.closest_parameters(p));
    const double d = s.point_at(uv[0], uv[1]).distance(p);

    if (d > filler.tol(v) + f.tolerance + filler.ds.fuzzy || f.region.state(uv) != 1)
        return -1.0;

    return d;
}

/// Whether a vertex lies on an edge of a face.
bool on_boundary(const Filler& filler, const Face& f, int v) {

    const Point& p = filler.at(v);
    const double fuzzy = filler.ds.fuzzy;

    for (int e : f.edges) {
        const Edge& edge = filler.ds.edges[e];

        if (edge.degenerated) {
            const int pole = edge.paves[0].vertex;

            if (filler.at(pole).distance(p) <= filler.tol(v) + filler.tol(pole) + fuzzy)
                return true;

            continue;
        }

        const Curve& c = filler.ds.curve_of(edge);
        const double t = parameter(
            c,
            p,
            edge.t0,
            edge.t1
        );

        if (c.point_at(t).distance(p) <= filler.tol(v) + edge.tolerance + f.tolerance + fuzzy)
            return true;
    }

    return false;
}

/// Put a vertex of one operand into the faces of the other it lies inside.
void put_in_faces(Filler& filler, int v, int other) {

    DS& ds = filler.ds;

    for (int fi : met_ids(filler.f_bvh[other], vertex_box(filler, v), ds.fuzzy)) {
        Face& f = ds.faces[ds.face_offset[other] + fi];

        if (!vertex_box(filler, v).overlaps(f.box, ds.fuzzy))
            continue;

        const double d = depth_in(filler, f, v);

        if (d < 0.0)
            continue;

        filler.grow(v, d + f.tolerance);
        f.in_vertices.push_back(v);
    }
}

/// Put a vertex that edges made into the faces it lies inside, away from their edges.
void put_made_in_faces(Filler& filler, int v) {

    DS& ds = filler.ds;
    const Box box = vertex_box(filler, v);

    for (int o = 0; o < 2; ++o)
        for (int fi : met_ids(filler.f_bvh[o], box, ds.fuzzy)) {
            Face& f = ds.faces[ds.face_offset[o] + fi];

            if (!box.overlaps(f.box, ds.fuzzy))
                continue;

            const double d = depth_in(filler, f, v);

            if (d < 0.0 || on_boundary(filler, f, v))
                continue;

            filler.grow(v, d + f.tolerance);
            f.in_vertices.push_back(v);
        }
}

}

/// Put the vertices of either operand, and those edges made, into the faces they lie inside.
void Filler::perform_vf() {

    for (int o = 0; o < 2; ++o)
        for (int v : real_vertices(o))
            put_in_faces(*this, v, 1 - o);

    for (int v = 0; v < static_cast<int>(ds.vertices.size()); ++v)
        if (ds.vertices[v].operand < 0 && ds.real(v) == v)
            put_made_in_faces(*this, v);
}

/// The vertex of an edge or a face at a point, or a new one, fused where both are made.
int Filler::vertex_at(
    int e,
    const Face& f,
    const Point& p,
    double tolerance
) {

    std::vector<int> candidates = edge_vertices(e);
    const std::vector<int> more = face_vertices(f);
    candidates.insert(candidates.end(), more.begin(), more.end());
    const int v = find_vertex(candidates, p, tolerance);

    if (v < 0)
        return ds.add_vertex(p, tolerance);

    if (ds.vertices[v].operand >= 0 || at(v).distance(p) + tolerance <= tol(v))
        return v;

    return ds.merge({v, ds.add_vertex(p, tolerance)});
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Parts of an edge on a face
// ═══════════════════════════════════════════════════════════════════════════
/// Whether a curve runs along a surface at t, within a tolerance of it and not through it.
bool runs_along(
    const Curve& c,
    const Surface& s,
    double t,
    double tolerance
) {

    const Point q = c.point_at(t);
    const std::pair<double, double> uv = s.closest_parameters(q);
    const Vector tangent = direction(c.tangent_at(t));
    const Vector normal = direction(s.normal_at(uv.first, uv.second));

    return s.point_at(uv.first, uv.second).distance(q) <= tolerance &&
        std::abs(tangent.dot(normal)) <= 0.05;
}

/// Which of nine even places of an edge run along a surface, all false where no odd one does.
std::array<bool, 9> places_along(
    const Curve& c,
    const Surface& s,
    const std::array<double, 9>& t,
    double tolerance
) {

    std::array<bool, 9> within{};
    bool any = false;

    for (int i = 1; i < 9; i += 2) {
        within[i] = runs_along(
            c,
            s,
            t[i],
            tolerance
        );
        any = any || within[i];
    }

    for (int i = 0; i < 9 && any; i += 2)
        within[i] = runs_along(
            c,
            s,
            t[i],
            tolerance
        );

    return within;
}

}

/// The parts of an edge, an eighth of it or more, that run on a face's surface.
std::vector<std::array<double, 2>> Filler::on_parts(int e, int fid, double tolerance) const {

    const Edge& edge = ds.edges[e];
    const Curve& c = ds.curve_of(edge);
    const Surface& s = ds.surface_of(ds.faces[fid]);
    std::array<double, 9> t{};

    for (int i = 0; i < 9; ++i)
        t[i] = edge.t0 + (edge.t1 - edge.t0) * i / 8;

    const std::array<bool, 9> within = places_along(
        c,
        s,
        t,
        tolerance
    );
    std::vector<std::array<double, 2>> parts;

    for (int i = 0; i < 8; ++i) {
        if (!within[i] || !within[i + 1] || (!parts.empty() && !(t[i] > parts.back()[1])))
            continue;

        const std::array<double, 2> part = common_part(
            c,
            edge,
            t[i],
            tolerance,
            SurfaceGap{s}
        );

        if (!(part[1] - part[0] > 2.0 * probe(c, edge, tolerance)))
            continue;

        for (const std::array<double, 2>& piece : unbroken(
            c,
            part,
            tolerance,
            FaceGap{*this, e, s, tolerance}
        ))
            parts.push_back(piece);
    }

    return parts;
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Following an edge beside a surface
// ═══════════════════════════════════════════════════════════════════════════
/// A place of an edge beside a surface.
struct EfPlace {
    Point p; // Point of the edge.
    double t = 0.0; // Parameter on the edge.
    double u = 0.0; // First parameter of the nearest point of the surface.
    double v = 0.0; // Second parameter of the nearest point of the surface.
    double off = 0.0; // Distance from the surface, negative under it.
    int side = 0; // 1 above the surface, -1 under it, 0 beyond its rim.
};

/// Follows an edge beside a surface for the places where it changes sides.
struct Follower {
    const Curve& c; // Curve of the edge.
    const Surface& s; // The surface.
    std::vector<curve_surface_intersection::Hit>& hits; // Crossings found.
    std::vector<double> us{}; // Knots of the surface in its first parameter.
    std::vector<double> vs{}; // Knots of the surface in its second parameter.
    double none = 0.0; // Distance that counts as none.
    int left = 0; // Steps left.
    EfPlace last{}; // Last place off the surface.

    /// The place of the edge at t.
    EfPlace place(double t) const {

        const Point p = c.point_at(t);
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector off = p - s.point_at(uv.first, uv.second);
        const double d = off.magnitude();
        const double up = off.dot(s.normal_at(uv.first, uv.second).normalized());
        EfPlace at{p, t, uv.first, uv.second, d, 0};

        if (std::abs(up) > 0.5 * d)
            at.side = static_cast<int>(std::copysign(1.0, up));

        if (at.side < 0)
            at.off = -d;

        return at;
    }

    /// Take the knots of the surface.
    void take_knots() {

        if (s.kind() == Surface::Kind::Nurbs) {
            us = s.nurbs().get_span_vector(0);
            vs = s.nurbs().get_span_vector(1);

            return;
        }

        const Curve profile = s.profile();

        if (profile.kind() != Curve::Kind::Nurbs)
            return;

        if (s.kind() == Surface::Kind::Extrusion)
            us = profile.nurbs().get_span_vector();
        else
            vs = profile.nurbs().get_span_vector();
    }

    /// Whether the edge keeps to its side of the surface between two places, given their middle.
    bool clear(
        const EfPlace& a,
        const EfPlace& m,
        const EfPlace& b,
        double nearest,
        double bend
    ) const {

        if (nearest > 2.0 * a.p.distance(b.p) + none)
            return true;

        if (!(nearest > none + bend) || a.side != m.side || b.side != m.side)
            return false;

        return !Filler::parted(us, a.u, b.u) && !Filler::parted(vs, a.v, b.v);
    }

    /// Take a place, and the crossing between it and the last one on the other side.
    void take(const EfPlace& b) {

        if (std::abs(b.off) <= none)
            return;

        if (last.side * b.side < 0) {
            EfPlace from = last;
            EfPlace to = b;

            for (int k = 0; k < 60; ++k) {
                const EfPlace mid = place(0.5 * (from.t + to.t));

                if (mid.side == last.side)
                    from = mid;
                else
                    to = mid;
            }

            if (std::abs(to.off) <= none)
                hits.push_back({to.p, to.t, to.u, to.v, false});
        }

        last = b;
    }

    /// Look for crossings between two places, halving until each stretch is clear.
    void search(const EfPlace& first, const EfPlace& end) {

        std::vector<std::pair<EfPlace, EfPlace>> stretches{{first, end}};

        while (!stretches.empty()) {
            const EfPlace a = stretches.back().first;
            const EfPlace b = stretches.back().second;
            stretches.pop_back();
            const EfPlace m = place(0.5 * (a.t + b.t));
            const double bend = 2.0 * std::abs(m.off - 0.5 * (a.off + b.off));
            const std::array<double, 3> off{std::abs(a.off), std::abs(m.off), std::abs(b.off)};
            const double nearest = *std::min_element(off.begin(), off.end());
            const double farthest = *std::max_element(off.begin(), off.end());
            const bool settled = clear(
                a,
                m,
                b,
                nearest,
                bend
            );
            --left;

            if (left > 0 && !settled && farthest + bend > 1.01 * none && a.p.distance(b.p) > none) {
                stretches.push_back({m, b});
                stretches.push_back({a, m});
                continue;
            }

            take(b);
        }
    }
};

}

/// Find where an edge changes sides of a surface it runs beside; false where it cannot be followed.
bool Filler::follow(
    const Edge& edge,
    const Surface& s,
    double tolerance,
    std::vector<curve_surface_intersection::Hit>& hits
) const {

    const Curve& c = ds.curve_of(edge);
    const std::vector<double> stops = spans(c, edge);
    Follower follower{c, s, hits};
    follower.take_knots();
    EfPlace first = follower.place(edge.t0);
    double size = extent(c, edge);

    for (int k = 0; k < 3; ++k)
        size = std::max(size, std::abs(first.p[k]));

    follower.none = std::max(
        1e-2 * tolerance,
        64.0 * std::numeric_limits<double>::epsilon() * size
    );
    follower.left = 2000 * static_cast<int>(stops.size());
    follower.last = first;

    if (!(std::abs(first.off) > follower.none))
        follower.last.side = 0;

    hits.clear();

    for (size_t k = 0; k + 1 < stops.size(); ++k)
        for (int i = 1; i <= 16; ++i) {
            const EfPlace next = follower.place(stops[k] + (stops[k + 1] - stops[k]) * i / 16);
            follower.search(first, next);
            first = next;
        }

    return follower.left > 0;
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Edges against faces
// ═══════════════════════════════════════════════════════════════════════════
/// The search for where an edge of one operand meets a face of the other.
struct EdgeFaceSearch {
    Filler& filler; // Filler the shapes belong to.
    int e = -1; // DS edge index.
    int fid = -1; // DS face index.
    const Edge& edge; // The edge.
    Face& f; // The face.
    const Curve& c; // Curve of the edge.
    const Surface& s; // Surface of the face.
    double tolerance = 0.0; // Working tolerance of both.
    std::vector<std::array<double, 2>> common{}; // Parts in common blocks with edges of the face.
    std::vector<std::array<double, 2>> parts{}; // Parts on the surface, no crossing in them.
    std::vector<std::array<double, 2>> rises{}; // Short gaps between two parts, widened.
    curve_surface_intersection::Result r{}; // What the intersection found.
    bool whole = false; // Whether the edge lies on the surface at every place looked at.
    bool hopeless = true; // Whether the edge runs beside the surface at every place looked at.
    bool exact = false; // Whether the closed form answered.
    bool numeric = false; // Whether the numeric intersection is needed.
    bool need_tolerant = false; // Whether the closed form left a touch or a near miss.
    bool searched = false; // Whether the intersection was complete before following.
    bool many = false; // Whether a loose edge has more than one hit on the face.

    /// Gather the common blocks; true where they hold the whole edge.
    bool in_common_blocks() {

        for (int g : f.edges) {
            const auto found = filler.lying.find({e, g});

            if (found != filler.lying.end())
                common.insert(common.end(), found->second.begin(), found->second.end());
        }

        common = Filler::merged(common);

        return common.size() == 1 && common[0][0] <= edge.t0 && common[0][1] >= edge.t1;
    }

    /// Look at five places of the edge for whether it lies on the surface or runs beside it.
    void look() {

        int on = 0;

        for (double k : {0.5, 0.3, 0.7, 0.1, 0.9}) {
            const Point p = c.point_at(edge.t0 + k * (edge.t1 - edge.t0));
            const double d = s.closest_point(p).distance(p);

            if (d <= tolerance)
                ++on;

            hopeless = hopeless && d <= std::max(tolerance, Filler::beside(edge));

            if (k == 0.5 && !hopeless)
                break;
        }

        whole = on == 5;
    }

    /// Try the closed form where the edge does not lie on the surface.
    void solve_exactly() {

        if (whole)
            return;

        try {
            exact = filler.closed_form_ef(
                e,
                fid,
                tolerance,
                r,
                need_tolerant
            );
        } catch (const std::exception&) {
            r = {};
        }
    }

    /// Find the parts of the edge on the surface, and whether anything is left to intersect.
    void find_parts() {

        if (whole)
            parts = Filler::unbroken(
                c,
                {edge.t0, edge.t1},
                tolerance,
                FaceGap{filler, e, s, tolerance}
            );
        else if (!exact)
            parts = filler.on_parts(e, fid, tolerance);

        numeric = !exact;

        if (whole && parts.size() < 2) {
            parts.clear();
            numeric = false;
        }

        if (numeric) {
            parts.insert(parts.end(), common.begin(), common.end());
            parts = Filler::merged(parts);

            if (!f.patch.is_valid())
                f.patch = patch(s, f.region);
        }

        for (size_t k = 1; k < parts.size(); ++k) {
            const double width = parts[k][0] - parts[k - 1][1];

            if (16.0 * width < edge.t1 - edge.t0)
                rises.push_back({parts[k - 1][1] - width, parts[k][0] + width});
        }
    }

    /// Intersect a piece of the edge with the patch, back at the true parameters.
    void cross(const Curve& piece) {

        curve_surface_intersection::Result found = curve_surface_intersection::intersect(
            piece.nurbs(),
            f.patch,
            tolerance
        );

        for (curve_surface_intersection::Hit& hit : found.points) {
            hit.t = true_parameter(piece, hit.t);

            if (s.kind() != Surface::Kind::Nurbs) {
                const std::pair<double, double> uv = s.closest_parameters(c.point_at(hit.t));
                hit.u = uv.first;
                hit.v = uv.second;
            }

            r.points.push_back(hit);
        }

        for (curve_surface_intersection::Overlap& run : found.overlaps) {
            run.t0 = true_parameter(piece, run.t0);
            run.t1 = true_parameter(piece, run.t1);
            r.overlaps.push_back(run);
        }

        if (!found.complete) {
            r.complete = false;
            r.failure = found.failure;
        }
    }

    /// Intersect what lies between the parts, reaching a little into each.
    void cross_between_parts() {

        const double length = std::max(Filler::extent(c, edge), 1e-300);
        const double step = (edge.t1 - edge.t0) * std::min(1e-2, 4.0 * tolerance / length);

        for (size_t k = 0; k <= parts.size(); ++k) {
            double lo = edge.t0;
            double hi = edge.t1;
            bool open = true;

            if (k > 0) {
                lo = parts[k - 1][1] - step;
                open = parts[k - 1][1] < edge.t1;
            }

            if (k < parts.size()) {
                hi = parts[k][0] + step;
                open = open && parts[k][0] > edge.t0;
            }

            Curve piece = c;

            if (open && hi > lo && piece.set_domain(lo, hi))
                cross(piece);
        }
    }

    /// Intersect numerically where that is needed and there is hope.
    void solve_numerically() {

        if (!numeric)
            return;

        if (hopeless) {
            r.complete = false;
            r.failure = "an edge runs beside a face";

            return;
        }

        try {
            if (parts.empty())
                cross(c);
            else
                cross_between_parts();
        } catch (const std::exception& error) {
            r.complete = false;
            r.failure = error.what();
        }
    }

    /// Follow the edge where the intersection was not complete, and log where that fails too.
    void complete() {

        searched = r.complete;

        if (!searched &&
            filler.follow(
                edge,
                s,
                tolerance,
                r.points
            ))
            r.complete = true;

        if (!r.complete)
            filler.ds.log.push_back("EF incomplete: " + r.failure);
    }

    /// Whether a hit lies in the face or on its boundary.
    bool on_face(const curve_surface_intersection::Hit& hit) const {
        return f.region.state(Point(hit.u, hit.v, 0)) >= 0;
    }

    /// The tolerance a hit is met within, smaller where its common part holds another.
    double nearness(double t) const {

        if (!many)
            return tolerance;

        const std::array<double, 2> wide = Filler::common_part(
            c,
            edge,
            t,
            tolerance,
            SurfaceGap{s}
        );
        const double eps = 1e-9 * (edge.t1 - edge.t0);
        int near = 0;

        for (const curve_surface_intersection::Hit& hit : r.points)
            if (on_face(hit) && hit.t >= wide[0] - eps && hit.t <= wide[1] + eps)
                ++near;

        if (near > 1)
            return APART;

        return tolerance;
    }

    /// Meet the edge with the face at the hits outside the parts, twice where it rises.
    void meet_hits() {

        int inside = 0;

        for (const curve_surface_intersection::Hit& hit : r.points)
            if (tolerance > LOOSE && on_face(hit))
                ++inside;

        many = inside > 1;
        int passes = 1;

        if (!rises.empty())
            passes = 2;

        for (int pass = 0; pass < passes; ++pass)
            for (const curve_surface_intersection::Hit& hit : r.points) {
                if (WithinParts{common}(hit.t))
                    continue;

                if (!WithinParts{parts}(hit.t) || WithinParts{rises}(hit.t))
                    filler.ef_point(
                        e,
                        fid,
                        hit.t,
                        Point(hit.u, hit.v, 0),
                        nearness(hit.t)
                    );
            }
    }

    /// Whether another run or a pave on the surface goes on from the end of a run.
    bool joined(const curve_surface_intersection::Overlap& run, double t) const {

        for (const curve_surface_intersection::Overlap& other : r.overlaps) {
            const double apart = std::min(std::abs(other.t0 - t), std::abs(other.t1 - t));

            if (&other != &run && apart <= 1e-9 * (edge.t1 - edge.t0))
                return true;
        }

        for (const Pave& pave : edge.paves) {
            const Point p = c.point_at(pave.t);

            if (p.distance(c.point_at(t)) <= 100.0 * tolerance &&
                s.closest_point(p).distance(p) <= tolerance)
                return true;
        }

        return false;
    }

    /// The surface parameters of an end of a run.
    Point run_end(const curve_surface_intersection::Overlap& run, bool last, double t) const {

        if (s.kind() != Surface::Kind::Nurbs)
            return uv_point(s.closest_parameters(c.point_at(t)));

        if (last)
            return run.pcurve.point_at_end();

        return run.pcurve.point_at_start();
    }

    /// Put a vertex where a run leaves the surface inside the face.
    void meet_run_end(const curve_surface_intersection::Overlap& run, bool last) {

        double t = run.t0;

        if (last)
            t = run.t1;

        if (joined(run, t) || f.region.state(run_end(run, last, t)) != 1)
            return;

        const std::array<double, 2> part = Filler::common_part(
            c,
            edge,
            t,
            tolerance,
            SurfaceGap{s}
        );

        if (c.point_at(part[last]).distance(c.point_at(t)) <= 100.0 * tolerance)
            filler.add_pave(
                e,
                filler.vertex_at(
                    e,
                    f,
                    c.point_at(t),
                    edge.tolerance
                ),
                t
            );
    }

    /// Meet the edge with the face within the tolerance where the intersection leaves that open.
    void meet_tolerantly() {

        bool open = !searched || !parts.empty() || need_tolerant || tolerance > LOOSE;

        if (!open && numeric)
            open = filler.form(e).kind() != Curve::Kind::Nurbs &&
                filler.form(f, fid).kind() != Surface::Kind::Nurbs;

        if (open)
            filler.tolerant_ef(
                e,
                fid,
                tolerance,
                r,
                WithinParts{common}
            );
    }

    /// Whether the edge has a pave between two parameters.
    bool pave_between(double lo, double hi) const {

        for (const Pave& pave : edge.paves)
            if (pave.t >= lo && pave.t <= hi)
                return true;

        return false;
    }

    /// Whether the edge rises off the face between two parts with no vertices to keep it.
    bool rises_between(double from, double to) const {

        const double middle = 0.5 * (from + to);
        const double range = edge.t1 - edge.t0;
        const bool narrow = 16.0 * (to - from) < range;
        double reach = 0.02 * range;

        if (narrow)
            reach = to - from;

        const Point top = c.point_at(middle);
        const double off = filler.off_face(
            e,
            s,
            top,
            tolerance
        );

        if (off <= tolerance || (!narrow && !whole && off > 1000.0 * tolerance))
            return false;

        if (!(f.region.state(uv_point(s.closest_parameters(top))) > 0))
            return false;

        if (whole)
            return true;

        const bool start = pave_between(from - reach, std::min(middle, from + reach));

        return !(start && pave_between(std::max(middle, to - reach), to + reach));
    }

    /// Run the search and put what it finds into the filler.
    void run() {

        look();
        solve_exactly();
        find_parts();
        solve_numerically();
        complete();
        meet_hits();

        for (const curve_surface_intersection::Overlap& run : r.overlaps) {
            meet_run_end(run, false);
            meet_run_end(run, true);
        }

        meet_tolerantly();

        for (size_t k = 1; k < parts.size(); ++k)
            if (rises_between(parts[k - 1][1], parts[k][0]))
                filler.ds.log.push_back("EF incomplete: an edge rises off a face it lies on");
    }
};

/// Meet an edge of one operand with the faces of the other near it.
void meet_edge(Filler& filler, int e, int other) {

    DS& ds = filler.ds;
    const Edge& edge = ds.edges[e];

    for (int fi : met_ids(filler.f_bvh[other], edge.box, ds.fuzzy)) {
        const int fid = ds.face_offset[other] + fi;
        Face& f = ds.faces[fid];

        if (edge.degenerated || !edge.box.overlaps(f.box, ds.fuzzy))
            continue;

        const double tolerance = edge.tolerance + f.tolerance + ds.fuzzy;
        EdgeFaceSearch
            search{filler, e, fid, edge, f, ds.curve_of(edge), ds.surface_of(f), tolerance};

        if (!search.in_common_blocks())
            search.run();
    }
}

}

/// Meet the edges of either operand with the faces of the other.
void Filler::perform_ef() {

    ef_start = static_cast<int>(ds.vertices.size());
    ef_spans.clear();
    ef_held = snapshot_tolerances();

    for (int o = 0; o < 2; ++o)
        for (int e : act_e[o])
            if (!ds.edges[e].degenerated)
                meet_edge(*this, e, 1 - o);

    treat_ef_vertices();
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Vertices of edges and faces fused
// ═══════════════════════════════════════════════════════════════════════════
/// The reach of every vertex edges and faces made that was not there before, by its real index.
std::map<int, double> made_spans(const Filler& filler) {

    const DS& ds = filler.ds;
    std::set<int> before;

    for (int i = 0; i < filler.ef_start; ++i)
        before.insert(ds.real(i));

    std::map<int, double> spans;

    for (const std::pair<int, double>& made : filler.ef_spans) {
        const int v = ds.real(made.first);

        if (v >= filler.ef_start && ds.vertices[v].operand < 0 && !before.count(v))
            spans[v] = std::max(spans[v], std::max(filler.tol(v), made.second));
    }

    return spans;
}

/// The box of a vertex within its reach.
Box span_box(const Filler& filler, const std::pair<const int, double>& span) {

    Box box;
    box.add(filler.at(span.first), span.second);

    return box;
}

/// Groups of vertices whose reaches meet, by the root of each.
std::map<int, std::vector<int>> span_groups(
    const Filler& filler,
    const std::map<int, double>& spans
) {

    const DS& ds = filler.ds;
    std::vector<FlatBvh::Item> items;
    items.reserve(spans.size());

    for (const std::pair<const int, double>& span : spans) {
        const Box box = span_box(filler, span);
        items.push_back({box.lo, box.hi, span.first});
    }

    FlatBvh bvh;
    bvh.build(std::move(items));
    std::vector<int> parent(ds.vertices.size());
    std::iota(parent.begin(), parent.end(), 0);

    for (const std::pair<const int, double>& span : spans) {
        const int v = span.first;

        for (int w : met_ids(bvh, span_box(filler, span), ds.fuzzy)) {
            if (v >= w ||
                !(filler.at(v).distance(filler.at(w)) < span.second + spans.at(w) + ds.fuzzy))
                continue;

            const int into = root_of(parent, w);
            parent[root_of(parent, v)] = into;
        }
    }

    std::map<int, std::vector<int>> groups;

    for (const std::pair<const int, double>& span : spans)
        groups[root_of(parent, span.first)].push_back(span.first);

    return groups;
}

/// Move a pave on a fused vertex to the place of its edge nearest to that, between its neighbours.
void move_pave(
    Filler& filler,
    const Edge& edge,
    const std::vector<Pave>& ord,
    Pave& pave
) {

    double lo = edge.t0;
    double hi = edge.t1;

    for (const Pave& q : ord) {
        if (q.vertex == pave.vertex)
            continue;

        if (q.t < pave.t)
            lo = std::max(lo, q.t);
        else if (q.t > pave.t)
            hi = std::min(hi, q.t);
    }

    const Curve& c = filler.ds.curve_of(edge);
    const Point& p = filler.at(pave.vertex);
    pave.t = std::clamp(
        parameter(
            c,
            p,
            lo,
            hi
        ),
        edge.t0,
        edge.t1
    );
    filler.grow(pave.vertex, c.point_at(pave.t).distance(p) + edge.tolerance);
}

/// Move the paves of an edge that stand on fused vertices.
void move_paves(Filler& filler, Edge& edge, const std::set<int>& fused) {

    const DS& ds = filler.ds;
    bool any = false;

    for (size_t k = 2; k < edge.paves.size() && !edge.degenerated; ++k)
        any = any || fused.count(ds.real(edge.paves[k].vertex)) > 0;

    if (!any)
        return;

    std::vector<Pave> ord = Filler::ordered(edge);

    for (Pave& pave : ord)
        pave.vertex = ds.real(pave.vertex);

    for (Pave& pave : edge.paves)
        pave.vertex = ds.real(pave.vertex);

    for (size_t k = 2; k < edge.paves.size(); ++k)
        if (fused.count(edge.paves[k].vertex))
            move_pave(
                filler,
                edge,
                ord,
                edge.paves[k]
            );
}

}

/// Fuse the vertices edges and faces made whose reaches meet, and move their paves.
void Filler::treat_ef_vertices() {

    const std::map<int, double> spans = made_spans(*this);

    if (spans.size() < 2)
        return;

    std::set<int> fused;

    for (const std::pair<const int, std::vector<int>>& group : span_groups(*this, spans))
        if (group.second.size() > 1)
            fused.insert(ds.merge(group.second));

    if (fused.empty())
        return;

    for (int o = 0; o < 2; ++o)
        for (int e : act_e[o])
            move_paves(*this, ds.edges[e], fused);

    for (Face& f : ds.faces) {
        std::vector<int> unique;

        for (int v : f.in_vertices)
            if (!holds(unique, ds.real(v)))
                unique.push_back(ds.real(v));

        f.in_vertices = std::move(unique);
    }
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// A point of an edge on a face
// ═══════════════════════════════════════════════════════════════════════════
/// How a pave of the block takes a crossing.
enum class Taken {
    No, // The pave does not reach the crossing, or is off the face.
    Yes, // The pave stands for the crossing.
    Apart, // The pave reaches it, but the crossing needs a vertex of its own.
};

/// How near a vertex is to a crossing.
struct Nearness {
    double held = 0.0; // Tolerance of the vertex before edges met faces.
    double distance = 0.0; // Distance from the crossing.
    double limit = 0.0; // Farthest the vertex may grow to.
};

/// A place where an edge meets a face, looked at within its pave block.
struct Meet {
    Filler& filler; // Filler the shapes belong to.
    int e = -1; // DS edge index.
    int fid = -1; // DS face index.
    const Edge& edge; // The edge.
    Face& f; // The face.
    const Curve& c; // Curve of the edge.
    const Surface& s; // Surface of the face.
    double tolerance = 0.0; // Working tolerance of both.
    double t = 0.0; // Parameter on the edge.
    Point uv; // Parameters on the surface.
    Edge block; // The edge over the pave block around t.
    int first = -1; // Real vertex at the start of the block.
    int last = -1; // Real vertex at the end of the block.
    double sine = 0.0; // Sine of the angle between edge and surface.
    double reach = 0.0; // Length of the common part to either side.
    std::array<double, 2> part{}; // Common part around t.
    bool through = false; // Whether the edge passes through the surface in the common part.
    int state = 0; // State of the point on the face.
    Point p{}; // The point.
    std::vector<int> known{}; // Vertices of the face.

    /// The distance of the edge from the surface at a parameter.
    double gap(double at) const {
        return SurfaceGap{s}(c.point_at(at));
    }

    /// Whether the edge is above the surface at a parameter.
    bool above(double at) const {

        const Point q = c.point_at(at);
        const std::pair<double, double> foot = s.closest_parameters(q);
        const Vector off = q - s.point_at(foot.first, foot.second);

        return s.normal_at(foot.first, foot.second).dot(off) > 0.0;
    }

    /// Whether the common part ends inside the block at both ends.
    bool part_inside() const {
        return part[0] > block.t0 && part[1] < block.t1;
    }

    /// Take the pave block around t.
    void take_block() {

        const std::vector<Pave> paves = Filler::ordered(edge);
        size_t k = 0;

        while (k + 2 < paves.size() && paves[k + 1].t < t)
            ++k;

        block.t0 = paves[k].t;
        block.t1 = paves[k + 1].t;
        first = filler.ds.real(paves[k].vertex);
        last = filler.ds.real(paves[k + 1].vertex);
    }

    /// Move to where the edge passes through the surface in the common part.
    void move_through() {

        double lo = part[0];
        double hi = part[1];
        const bool start = above(lo);

        for (int k = 0; k < 60; ++k) {
            const double mid = 0.5 * (lo + hi);

            if (above(mid) == start)
                lo = mid;
            else
                hi = mid;
        }

        t = 0.5 * (lo + hi);
        uv = uv_point(s.closest_parameters(c.point_at(t)));
    }

    /// Whether the common part lies on the surface at more than three of seven places of it.
    bool lies_flat() const {

        int on = 0;

        for (int k = 1; k < 8; ++k)
            if (gap(part[0] + 0.125 * k * (part[1] - part[0])) <= 0.01 * tolerance)
                ++on;

        return on > 3;
    }

    /// Measure the common part of the crossing; false where it is a stretch on the surface.
    bool measure_part(double nearness) {

        const Vector tangent = direction(c.tangent_at(t));
        const Vector normal = direction(s.normal_at(uv[0], uv[1]));
        sine = std::abs(tangent.dot(normal));
        reach = std::min(tolerance / std::max(sine, 0.05), Filler::extent(c, block));
        part = {t, t};

        if (!(sine <= 0.05))
            return true;

        part = Filler::common_part(
            c,
            block,
            t,
            nearness,
            SurfaceGap{s}
        );
        through = part_inside() && above(part[0]) != above(part[1]);

        if (through)
            move_through();
        else if (part_inside() && lies_flat())
            return false;

        reach = Filler::reach_of(c, t, part);

        return true;
    }

    /// Whether the edge lies on the surface to both ends of its block.
    bool fills_block() const {

        double step = 0.0;

        if (sine > 0.05)
            step = 1.5 * reach * (block.t1 - block.t0) / std::max(Filler::extent(c, block), 1e-300);

        step = std::max(Filler::probe(c, block, tolerance), step);

        if (through || !(t - step > block.t0) || !(t + step < block.t1))
            return false;

        if (!(gap(t - step) <= tolerance) || !(gap(t + step) <= tolerance))
            return false;

        const std::array<double, 2> around = Filler::common_part(
            c,
            block,
            t,
            tolerance,
            SurfaceGap{s}
        );

        return around[0] <= block.t0 && around[1] >= block.t1;
    }

    /// How near a vertex is to the crossing.
    Nearness nearness_of(int v) const {

        const double held = filler.held_tol(filler.ef_held, v);
        double limit = 1e4 * held;

        if (held < 0.01)
            limit = std::min(limit, 0.1);

        return {held, filler.at(v).distance(p), limit};
    }

    /// Whether a crossing of this edge with a face made a vertex.
    bool made_by_edge(int v) const {

        for (const std::array<int, 3>& made : filler.ds.ef_vertices)
            if (made[0] == e && filler.ds.real(made[2]) == v)
                return true;

        return false;
    }

    /// Whether an edge-crossing vertex with a boundary edge of the face holds the point.
    bool held_by_bound(int v, double off) const {

        const DS& ds = filler.ds;
        const int rv = ds.real(v);

        for (const Filler::Extent& extent : filler.extents) {
            if (extent.kind != 1 || ds.real(extent.vertex) != rv || off > extent.reach)
                continue;

            int g = -1;

            if (extent.s1 == e)
                g = extent.s2;
            else if (extent.s2 == e)
                g = extent.s1;

            if (g < 0 || ds.edges[g].degenerated || !holds(f.edges, g))
                continue;

            const Edge& bound = ds.edges[g];
            const double limit = edge.tolerance + bound.tolerance + ds.fuzzy;

            if (filler.nearest(bound, p).distance(p) <= limit)
                return true;
        }

        return false;
    }

    /// How far the common part stops short of a vertex of the block.
    double offset_from(int v, const Nearness& near) const {

        if (sine > 0.05 || first == last)
            return near.distance - reach;

        return c.point_at(part[v == last]).distance(filler.at(v));
    }

    /// Whether the common part reaches a vertex of the block.
    bool reaches(int v) const {

        const Nearness near = nearness_of(v);
        const double off = offset_from(v, near);

        if (held_by_bound(v, off))
            return true;

        if (!(off <= near.held) && (!(off <= filler.ds.vertices[v].reach) || made_by_edge(v)))
            return false;

        return !through || near.distance < near.limit;
    }

    /// Whether the block runs on the face between two vertices of it.
    bool runs_on_face() const {

        if (first == last || !holds(known, first) || !holds(known, last))
            return false;

        const bool start = reaches(first);
        const bool end = reaches(last);

        return (start && end) || (straight(c) && Filler::flat(s) && (start || end));
    }

    /// Whether a vertex lies on the face, put into it where it only just does.
    bool put_on_face(int v, const Nearness& near) {

        if (holds(known, v))
            return true;

        const DS& ds = filler.ds;
        const Point& q = filler.at(v);

        for (int g : f.edges) {
            const Edge& bound = ds.edges[g];

            if (!bound.degenerated &&
                filler.nearest(bound, q).distance(q) <= near.held + bound.tolerance + ds.fuzzy)
                return true;
        }

        const Point at = uv_point(s.closest_parameters(q));
        const int inside = f.region.state(at);
        const double d = s.point_at(at[0], at[1]).distance(q);

        if (inside < 0 || !(d < near.limit))
            return false;

        filler.grow(v, d + f.tolerance);

        if (inside == 1 && !holds(f.in_vertices, v))
            f.in_vertices.push_back(v);

        return true;
    }

    /// Whether edge and surface truly meet at the point.
    bool meets() const {
        return s.point_at(uv[0], uv[1]).distance(p) <
            std::max(1e-9, 1e-11 * Filler::extent(c, block));
    }

    /// Whether two edges made a vertex.
    bool made_by_edges(int v) const {

        for (const Filler::Extent& extent : filler.extents)
            if (extent.kind == 1 && filler.ds.real(extent.vertex) == filler.ds.real(v))
                return true;

        return false;
    }

    /// Whether a vertex holds a point of the edge and one of the surface at a tolerance.
    bool on_both(int v, double held) const {

        const Point& q = filler.at(v);

        return SurfaceGap{s}(q) <= held && filler.nearest(edge, q).distance(q) <= held;
    }

    /// Let a vertex of the block stand for the crossing where it reaches it.
    Taken take(int v, int other) {

        if (!reaches(v))
            return Taken::No;

        const Nearness near = nearness_of(v);

        if (!put_on_face(v, near))
            return Taken::No;

        const DS& ds = filler.ds;

        if (near.distance <= near.held && ds.vertices[ds.real(v)].operand < 0)
            filler.extents.push_back({e, fid, v, reach, 3});

        const bool refused = near.distance > near.held && on_both(v, confusion);

        if (near.distance < near.limit && meets() && !refused) {
            if (made_by_edges(v))
                filler.avoid_extension.push_back({ds.real(v), near.distance > near.held});

            filler.grow(v, near.distance);
        }

        const double off = offset_from(v, near);
        const bool long_part = part[1] - part[0] > 0.25 * (block.t1 - block.t0);

        if (!held_by_bound(v, off) && near.distance >= near.limit && long_part &&
            SurfaceGap{s}(filler.at(other)) <= tolerance && meets()) {
            reach = std::min(c.point_at(part[0]).distance(p), c.point_at(part[1]).distance(p));

            return Taken::Apart;
        }

        return Taken::Yes;
    }

    /// Let the vertices of the block stand for the crossing, the nearest first.
    bool taken() {

        int near = first;
        int far = last;

        if (filler.at(far).distance(p) < filler.at(near).distance(p))
            std::swap(near, far);

        Taken by = take(near, far);

        if (by == Taken::No && near != far)
            by = take(far, near);

        return by == Taken::Yes;
    }

    /// Put a vertex of its own at the crossing, where it is near enough to the surface.
    void put_vertex() {

        double span = edge.tolerance + f.tolerance + 1e-12;

        if (straight(c) && Filler::flat(s))
            span = std::max(span, reach);

        if (s.point_at(uv[0], uv[1]).distance(p) >= span)
            return;

        const int v = filler.vertex_at(
            e,
            f,
            p,
            edge.tolerance
        );
        filler.add_pave(e, v, t);
        filler.ds.ef_vertices.push_back({e, fid, v});
        Vertex& made = filler.ds.vertices[filler.ds.real(v)];

        if (made.operand < 0) {
            made.reach = std::max(made.reach, reach);
            std::vector<Point> ends;

            if (through)
                ends = {c.point_at(part[0]), c.point_at(part[1])};

            filler.extents.push_back({e, fid, v, reach, 2, ends});
            filler.ef_spans.push_back({v, std::max(filler.tol(v), span)});
        }

        if (state == 1 && !holds(f.in_vertices, v))
            f.in_vertices.push_back(v);
    }
};

}

/// Meet an edge with a face at a point, by a vertex of its block or a new one.
void Filler::ef_point(
    int e,
    int fid,
    double t,
    Point uv,
    double nearness
) {

    Face& f = ds.faces[fid];

    if (f.region.state(uv) < 0)
        return;

    for (int g : f.edges)
        if (held(e, g, t))
            return;

    const Edge& edge = ds.edges[e];
    const double tolerance = edge.tolerance + f.tolerance + ds.fuzzy;
    Meet meet{*this, e, fid, edge, f, ds.curve_of(edge), ds.surface_of(f), tolerance, t, uv, edge};
    meet.take_block();

    if (!meet.measure_part(nearness))
        return;

    meet.state = f.region.state(meet.uv);

    if (meet.state < 0)
        return;

    meet.p = meet.c.point_at(meet.t);

    if (meet.fills_block())
        return;

    meet.known = face_vertices(f);

    if (!meet.runs_on_face() && !meet.taken())
        meet.put_vertex();
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Blocks on faces
// ═══════════════════════════════════════════════════════════════════════════
/// How far a block rises over a tolerance near its ends, where its middle lies in the face.
double widening(
    const Filler& filler,
    const PaveBlock& block,
    const Curve& c,
    const Face& f,
    double tolerance,
    bool plain
) {

    const Surface& s = filler.ds.surface_of(f);
    const double check = 2.0 *
        std::max(filler.tol(block.first.vertex), filler.tol(block.last.vertex));
    const double span = block.last.t - block.first.t;
    const double mid = 0.5 * (block.first.t + block.last.t);
    Point uv;

    if (!(measured(
        c,
        s,
        mid,
        uv
    ) <= check + filler.ds.fuzzy) ||
        f.region.state(uv) != 1)
        return 0.0;

    const Vector across = c.point_at(mid) - s.point_at(uv[0], uv[1]);
    const Vector along = c.tangent_at(mid);

    if (!plain && across.magnitude() > 1e-15 && along.magnitude() > 1e-15)
        if (!(std::abs(across.normalized().dot(along.normalized())) <= 0.4226))
            return 0.0;

    double add = 0.0;

    for (double t : {block.first.t + 0.01 * span, block.last.t - 0.01 * span}) {
        const double d = measured(
            c,
            s,
            t,
            uv
        );

        if (d < check)
            add = std::max(add, d - tolerance);
    }

    return add;
}

/// The number of steps a block is looked at with, few where edge and face are plain.
int place_count(bool plain) {

    if (plain)
        return 2;

    return 23;
}

/// The distance a curve is taken to lie on a surface within, from the tolerances of both.
double coincidence_criterion(const Curve& c, double te, double tf) {

    if (c.kind() != Curve::Kind::Nurbs)
        return te + tf;

    if (te > 100.0 * tf || tf > 100.0 * te)
        return std::max(te, tf);

    return 1.5 * te + tf;
}

}

/// Whether a block between two vertices of a face runs on it, by even places of it (IsCoincident).
bool Filler::coincident_on_face(
    const PaveBlock& block,
    const Curve& c,
    double btol,
    const Face& f,
    bool flat,
    bool strict_interior
) const {

    const Surface& s = ds.surface_of(f);
    const bool plain = flat && straight(c);
    const double add = widening(
        *this,
        block,
        c,
        f,
        btol + f.tolerance,
        plain
    );
    const double fuzz = 0.5 * (ds.fuzzy + add);
    const double criterion = coincidence_criterion(c, btol + fuzz, f.tolerance + fuzz);
    const int n = place_count(plain);
    const int lo = (n + 1) / 4;
    const int hi = 3 * (n + 1) / 4;
    int on = 0;
    bool inside = false;

    for (int i = 0; i <= n; ++i) {
        Point uv;
        const double t = block.first.t + (0.01 + 0.98 * i / n) * (block.last.t - block.first.t);
        const double d = measured(
            c,
            s,
            t,
            uv
        );

        if (d > 100.0 * criterion)
            return false;

        if (d > criterion)
            continue;

        ++on;
        const bool end = i == 0 || i == n;
        const int state = f.region.state(uv);

        if (state < 0)
            return false;

        if (!end && i >= lo && i <= hi && strict_interior && state != 1)
            return false;

        inside = inside || state == 1;
    }

    return (inside || !strict_interior) && 2 * on > n + 1;
}

namespace {

/// Whether a sorted list holds both vertices.
bool holds_both(const std::vector<int>& sorted, int v0, int v1) {
    return std::binary_search(sorted.begin(), sorted.end(), v0) &&
        std::binary_search(sorted.begin(), sorted.end(), v1);
}

/// Whether any sample of a block projects strictly inside a face's UV boundary.
bool ef_enters_face(
    const DS& ds,
    const PaveBlock& block,
    const Curve& c,
    const Face& f
) {

    const Surface& s = ds.surface_of(f);
    constexpr int n = 23;

    for (int i = 0; i <= n; ++i) {
        Point uv;
        const double t = block.first.t + (0.01 + 0.98 * i / n) * (block.last.t - block.first.t);
        measured(
            c,
            s,
            t,
            uv
        );

        if (f.region.state(uv) == 1)
            return true;
    }

    return false;
}

/// Make a block an In block of a face, with its curve on that.
void put_block_in(
    DS& ds,
    int b,
    int fid,
    const Curve& c
) {

    const PaveBlock& block = ds.blocks[b];
    Face& f = ds.faces[fid];
    f.in_blocks.push_back(b);
    ds.pcurves[{b, fid}] = owned(project(
        c,
        block.first.t,
        block.last.t,
        ds.surface_of(f)
    ));
}

}

/// Make In blocks of the blocks that run on a face of the other operand between two vertices of it.
void Filler::make_in_blocks() {
    for (int o = 0; o < 2; ++o)
        for (int fi : act_f[1 - o]) {
            const int fid = ds.face_offset[1 - o] + fi;
            Face& f = ds.faces[fid];
            const std::vector<int> hits = met_ids(e_bvh[o], f.box, ds.fuzzy);

            if (hits.empty())
                continue;

            std::vector<int> known = face_vertices(f);
            std::sort(known.begin(), known.end());
            const bool plane = flat(ds.surface_of(f));

            for (int e : hits) {
                const Edge& edge = ds.edges[e];

                if (edge.degenerated || !edge.box.overlaps(f.box, ds.fuzzy))
                    continue;

                const Curve& c = ds.curve_of(edge);

                for (int b : edge.blocks) {
                    const PaveBlock& block = ds.blocks[b];

                    if (!holds_both(known, block.first.vertex, block.last.vertex) || face_has(f, b))
                        continue;

                    if (coincident_on_face(
                        block,
                        c,
                        edge.tolerance,
                        f,
                        plane,
                        false
                    ) &&
                        ef_enters_face(
                            ds,
                            block,
                            c,
                            f
                        ))
                        put_block_in(
                            ds,
                            b,
                            fid,
                            c
                        );
                }
            }
        }
}

/// Whether a block lies on a face from end to end, and somewhere inside its boundary.
bool Filler::runs_inside(const PaveBlock& block, const Face& face) const {

    constexpr int samples = 24;
    const Surface& surface = ds.surface_of(face);
    const double tolerance = ds.block_tolerance(block) + face.tolerance + ds.fuzzy;
    bool inside = false;

    for (int i = 0; i < samples; ++i) {
        const Point p = ds.block_point(block, (i + 0.5) / samples);
        const Point uv = uv_point(surface.closest_parameters(p));
        const int state = face.region.state(uv);

        if (state < 0 || surface.point_at(uv[0], uv[1]).distance(p) > tolerance)
            return false;

        inside = inside || state == 1;
    }

    return inside;
}

/// Put the pieces a section cut off an edge into the section's other face where they lie on it.
void Filler::put_cut_blocks_in_faces() {
    for (const CutStretch& cut : cut_stretches) {
        const Edge& edge = ds.edges[cut.edge];
        const Face& face = ds.faces[cut.face];

        for (int b : edge.blocks) {
            const PaveBlock& block = ds.blocks[b];
            const bool within = block.first.t >= cut.t0 && block.last.t <= cut.t1;

            if (within && !face_has(face, b) && runs_inside(block, face))
                put_block_in(
                    ds,
                    b,
                    cut.face,
                    ds.curve_of(edge)
                );
        }
    }
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Section blocks on other faces
// ═══════════════════════════════════════════════════════════════════════════
/// The vertices of a face and of the blocks in it, in order.
std::vector<int> vertices_on(const Filler& filler, const Face& f) {

    const DS& ds = filler.ds;
    std::vector<int> known = filler.face_vertices(f);

    for (const std::vector<int>* blocks : {&f.sc_blocks, &f.in_blocks})
        for (int b : *blocks) {
            known.push_back(ds.real(ds.blocks[b].first.vertex));
            known.push_back(ds.real(ds.blocks[b].last.vertex));
        }

    std::sort(known.begin(), known.end());

    return known;
}

/// Whether a block of a face already runs through the middle of a section block.
bool repeated(
    const Filler& filler,
    const Face& f,
    const PaveBlock& block,
    double check
) {

    const DS& ds = filler.ds;
    const double tolerance = ds.block_tolerance(block);
    const Point middle = ds.block_curve(block).point_at(0.5 * (block.first.t + block.last.t));

    for (int b : filler.face_blocks(f)) {
        const double limit = tolerance + ds.block_tolerance(ds.blocks[b]) + ds.fuzzy + check;

        if (filler.off_block(ds.blocks[b], middle, limit) <= limit)
            return true;
    }

    return false;
}

/// Widen a section block to hold a face it runs on, and its vertices to hold it.
void widen_onto(Filler& filler, PaveBlock& block, const Face& f) {

    DS& ds = filler.ds;
    const Surface& s = ds.surface_of(f);

    for (int i = 1; i <= 11; ++i) {
        const Point p = ds.block_point(block, i / 12.0);
        const std::pair<double, double> uv = s.closest_parameters(p);
        block.tolerance = std::max(
            block.tolerance,
            f.tolerance + s.point_at(uv.first, uv.second).distance(p)
        );
    }

    filler.grow(ds.real(block.first.vertex), ds.block_tolerance(block));
    filler.grow(ds.real(block.last.vertex), ds.block_tolerance(block));
}

/// Make a section block an In block of a third face it runs on between two vertices there.
void put_section_in(
    Filler& filler,
    int b,
    int fid,
    const std::vector<int>& known
) {

    DS& ds = filler.ds;
    const Face& f = ds.faces[fid];
    PaveBlock& block = ds.blocks[b];

    if (block.curve >= 0 &&
        (fid == ds.curves[block.curve].face_a || fid == ds.curves[block.curve].face_b))
        return;

    const int v0 = ds.real(block.first.vertex);
    const int v1 = ds.real(block.last.vertex);

    if (v0 == v1 || !holds_both(known, v0, v1) || filler.face_has(f, b))
        return;

    const Curve& c = ds.block_curve(block);
    const double check = 2.0 * std::max(filler.tol(v0), filler.tol(v1));
    const bool plane = Filler::flat(ds.surface_of(f));

    if (!filler.coincident_on_face(
        block,
        c,
        ds.block_tolerance(block),
        f,
        plane,
        true
    ))
        return;

    if (repeated(
        filler,
        f,
        block,
        check
    ))
        return;

    put_block_in(
        ds,
        b,
        fid,
        c
    );
    widen_onto(filler, block, f);
}

}

/// Make In blocks of the section blocks that run on a third face between two vertices there.
void Filler::put_se_in_other_faces() {

    const std::vector<int> sections = active_sections();

    if (sections.empty())
        return;

    std::vector<Box> boxes(sections.size());
    std::vector<FlatBvh::Item> items;
    items.reserve(sections.size());

    for (size_t i = 0; i < sections.size(); ++i) {
        boxes[i] = section_box(sections[i]);
        items.push_back({boxes[i].lo, boxes[i].hi, static_cast<int>(i)});
    }

    FlatBvh bvh;
    bvh.build(std::move(items));

    for (int o = 0; o < 2; ++o)
        for (int fi : act_f[o]) {
            const int fid = ds.face_offset[o] + fi;
            const Face& f = ds.faces[fid];
            const std::vector<int> hits = met_ids(bvh, f.box, ds.fuzzy);

            if (hits.empty())
                continue;

            const std::vector<int> known = vertices_on(*this, f);

            for (int i : hits)
                if (boxes[i].overlaps(f.box, ds.fuzzy))
                    put_section_in(
                        *this,
                        sections[i],
                        fid,
                        known
                    );
        }
}

}
