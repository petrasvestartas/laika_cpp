#include "brep.h"
#include "closest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_cpp {

namespace {

const int SAMPLES = 32; // Segments a pcurve is cut into for the inside test.
const int STEPS = 100; // Alternating projections at most.
const int NEWTON = 50; // Newton steps of a foot at most.
const double ENDLESS = std::numeric_limits<double>::infinity(); // Past any distance.

/// Boundary of a face in its surface's parameters.
struct Trim {
    std::vector<std::vector<Point>> chains; // Points along the pcurve of each edge use.
    std::array<double, 4> bounds = {0.0, 0.0, 0.0, 0.0}; // Box u0, u1, v0, v1 of the chains.
};

/// Return the pcurve an edge use runs over on a face, invalid when the edge has none there.
Curve2d use_pcurve(const BRep& b, int face_index, const BRepRef& use) {

    const int surface_index = b.m_faces[face_index].surface_index;
    const bool reversed = use.orientation == BRepOrientation::Reversed;

    for (const BRepCurveOnSurface& pc : b.m_edges[use.index].pcurves)
        if (pc.surface_index == surface_index)
            return b.pcurve(pc, reversed && pc.curve_2d_index_2 >= 0);

    return Curve2d();
}

/// Return the trim of every face, in face order.
std::vector<Trim> face_trims(const BRep& b) {

    std::vector<Trim> trims(b.m_faces.size());

    for (int f = 0; f < b.face_count(); ++f) {
        Trim& trim = trims[f];
        trim.bounds = {ENDLESS, -ENDLESS, ENDLESS, -ENDLESS};

        for (const BRepRef& wire : b.m_faces[f].wires)
            for (const BRepRef& use : b.wire_edges(wire)) {
                const Curve2d pcurve = use_pcurve(b, f, use);

                if (!pcurve.is_valid())
                    continue;

                const std::pair<double, double> domain = pcurve.domain();
                const double span = domain.second - domain.first;
                std::vector<Point> chain;

                for (int i = 0; i <= SAMPLES; ++i) {
                    const Point uv = pcurve.point_at(domain.first + span * i / SAMPLES);
                    trim.bounds[0] = std::min(trim.bounds[0], uv[0]);
                    trim.bounds[1] = std::max(trim.bounds[1], uv[0]);
                    trim.bounds[2] = std::min(trim.bounds[2], uv[1]);
                    trim.bounds[3] = std::max(trim.bounds[3], uv[1]);
                    chain.push_back(uv);
                }

                trim.chains.push_back(chain);
            }
    }

    return trims;
}

/// Return whether a ray along +u from (u, v) crosses the chains of a trim an odd number of times.
bool inside(const Trim& trim, double u, double v) {

    if (u < trim.bounds[0] || u > trim.bounds[1] || v < trim.bounds[2] || v > trim.bounds[3])
        return false;

    bool odd = false;

    for (const std::vector<Point>& chain : trim.chains)
        for (size_t i = 1; i < chain.size(); ++i) {
            const Point& a = chain[i - 1];
            const Point& b = chain[i];

            if ((a[1] > v) == (b[1] > v))
                continue;

            if (a[0] + (v - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) > u)
                odd = !odd;
        }

    return odd;
}

/// Return parameters near the foot of a point from its nearest mesh polygon, if that has any.
std::optional<std::pair<double, double>> uv_seed(const Mesh& mesh, const Point& point) {

    const std::tuple<Point, size_t, double> hit = Closest::mesh_point(mesh, point);
    const std::optional<std::vector<size_t>> keys = mesh.face_vertices(std::get<1>(hit));
    double weights = 0.0;
    double u = 0.0;
    double v = 0.0;

    if (!keys)
        return std::nullopt;

    for (size_t key : *keys) {
        const std::optional<double> ku = mesh.vertex_attribute(key, "u");
        const std::optional<double> kv = mesh.vertex_attribute(key, "v");

        if (!ku || !kv)
            return std::nullopt;

        const double gap = mesh.vertex_point(key)->distance(std::get<0>(hit));

        if (gap < 1e-12)
            return std::make_pair(*ku, *kv);

        weights += 1.0 / gap;
        u += *ku / gap;
        v += *kv / gap;
    }

    return std::make_pair(u / weights, v / weights);
}

/// Squared distance of a point from a surface to second order at (u, v).
struct DistanceForm {
    double gu; // Derivative along u.
    double gv; // Derivative along v.
    double huu; // Second derivative along u.
    double huv; // Mixed derivative.
    double hvv; // Second derivative along v.
    double gap; // Distance of the point.
};

/// Return the distance form at (u, v), positive definite.
DistanceForm distance_form(
    const Surface& surface,
    const Point& point,
    double u,
    double v
) {

    const std::vector<Vector> d = surface.evaluate(u, v, 2);
    const Vector r = surface.point_at(u, v) - point;
    DistanceForm form;
    form.gu = r.dot(d[3]);
    form.gv = r.dot(d[1]);
    form.huu = d[3].dot(d[3]) + r.dot(d[5]);
    form.huv = d[3].dot(d[1]) + r.dot(d[4]);
    form.hvv = d[1].dot(d[1]) + r.dot(d[2]);

    if (form.huu <= 0.0 || form.hvv <= 0.0 || form.huu * form.hvv <= form.huv * form.huv) {
        form.huu = d[3].dot(d[3]);
        form.huv = d[3].dot(d[1]);
        form.hvv = d[1].dot(d[1]);
    }

    const double damping = 1e-12 * (form.huu + form.hvv) + 1e-300;
    form.huu += damping;
    form.hvv += damping;
    form.gap = r.magnitude();

    return form;
}

/// Return the parameters of the foot of a point by damped Newton steps from (u, v).
std::pair<double, double> surface_foot(
    const Surface& surface,
    const Point& point,
    double u,
    double v
) {

    const std::pair<double, double> range_u = surface.domain(0);
    const std::pair<double, double> range_v = surface.domain(1);

    for (int i = 0; i < NEWTON; ++i) {
        const DistanceForm f = distance_form(
            surface,
            point,
            u,
            v
        );
        const double det = f.huu * f.hvv - f.huv * f.huv;
        double du = (f.hvv * f.gu - f.huv * f.gv) / det;
        double dv = (f.huu * f.gv - f.huv * f.gu) / det;
        double nu = u;
        double nv = v;

        for (int k = 0; k < NEWTON; ++k) {
            nu = std::clamp(u - du, range_u.first, range_u.second);
            nv = std::clamp(v - dv, range_v.first, range_v.second);

            if (surface.point_at(nu, nv).distance(point) <= f.gap)
                break;

            du *= 0.5;
            dv *= 0.5;
        }

        const bool done = std::abs(nu - u) + std::abs(nv - v) <=
            1e-15 * (1.0 + std::abs(u) + std::abs(v));
        u = nu;
        v = nv;

        if (done)
            break;
    }

    return {u, v};
}

/// Return the parameters near a trim of the foot of a point on its surface.
std::pair<double, double> face_foot(
    const Surface& surface,
    const Trim& trim,
    const Mesh& mesh,
    const Point& point
) {

    if (surface.kind() != Surface::Kind::Nurbs) {
        const std::pair<double, double> uv = surface.closest_parameters(point);

        return surface.adjusted(uv.first, uv.second, trim.bounds);
    }

    std::optional<std::pair<double, double>> seed = uv_seed(mesh, point);

    if (!seed)
        seed = surface.closest_parameters(point);

    return surface_foot(
        surface,
        point,
        seed->first,
        seed->second
    );
}

/// Point nearest to a target so far.
struct Nearest {
    const Point& target; // Point to measure from.
    Point best; // Nearest point.
    double gap = ENDLESS; // Its distance.

    /// Take a point where it is nearer.
    void take(const Point& candidate) {

        const double distance = candidate.distance(target);

        if (distance < gap) {
            best = candidate;
            gap = distance;
        }
    }
};

/// A BRep with the trims and meshes of its faces.
struct Target {
    const BRep& b; // BRep.
    std::vector<Trim> trims; // Trim of each face.
    std::vector<Mesh> meshes; // Mesh of each face.
};

/// Return the closest point of a BRep to a point, over its faces, edges and vertices.
Point closest_point(const Target& target, const Point& point) {

    const BRep& b = target.b;
    Nearest nearest{point, point};

    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& surface = b.m_surfaces[b.m_faces[f].surface_index];
        const std::pair<double, double> uv = face_foot(
            surface,
            target.trims[f],
            target.meshes[f],
            point
        );

        if (inside(target.trims[f], uv.first, uv.second))
            nearest.take(surface.point_at(uv.first, uv.second));
    }

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated)
            continue;

        const Curve curve = b.edge_curve(e);
        const std::pair<double, double> domain = curve.domain();
        const double t = std::clamp(curve.closest_parameter(point), domain.first, domain.second);
        nearest.take(curve.point_at(t));
    }

    for (const BRepVertex& v : b.m_vertices)
        nearest.take(v.point);

    return nearest.best;
}

/// Return the nearest pair of a vertex of either mesh and its closest point on the other.
std::pair<Point, Point> nearest_samples(const Mesh& mesh_a, const Mesh& mesh_b) {

    const std::vector<Point> points_a = mesh_a.to_vertices_and_faces().first;
    const std::vector<Point> points_b = mesh_b.to_vertices_and_faces().first;
    std::pair<Point, Point> best = {Point(0, 0, 0), Point(0, 0, 0)};
    double gap = ENDLESS;

    for (const Point& p : points_a) {
        const std::tuple<Point, size_t, double> hit = Closest::mesh_point(mesh_b, p);

        if (std::get<2>(hit) < gap) {
            best = {p, std::get<0>(hit)};
            gap = std::get<2>(hit);
        }
    }

    for (const Point& p : points_b) {
        const std::tuple<Point, size_t, double> hit = Closest::mesh_point(mesh_a, p);

        if (std::get<2>(hit) < gap) {
            best = {std::get<0>(hit), p};
            gap = std::get<2>(hit);
        }
    }

    return best;
}

/// Return the winding number of a closed mesh about a point.
double winding(const Mesh& mesh, const Point& point) {

    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> data =
        mesh.to_vertices_and_faces();
    double angle = 0.0;

    for (const std::vector<size_t>& face : data.second)
        for (size_t i = 2; i < face.size(); ++i) {
            const Vector a = data.first[face[0]] - point;
            const Vector b = data.first[face[i - 1]] - point;
            const Vector c = data.first[face[i]] - point;
            const double la = a.magnitude();
            const double lb = b.magnitude();
            const double lc = c.magnitude();
            const double base = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
            angle += 2.0 * std::atan2(a.dot(b.cross(c)), base);
        }

    return angle / (4.0 * Tolerance::PI);
}

/// Return whether a solid, given with its mesh, holds a point.
bool encloses(const BRep& b, const Mesh& mesh, const Point& point) {
    return b.is_solid() && std::abs(winding(mesh, point)) > 0.5;
}

}

std::tuple<double, Point, Point> BRep::distance_to_brep(const BRep& other, double tolerance) const {

    const Mesh& mesh_a = mesh();
    const Mesh& mesh_b = other.mesh();
    const Target target_a{*this, face_trims(*this), face_meshes()};
    const Target target_b{other, face_trims(other), other.face_meshes()};
    const std::pair<Point, Point> seed = nearest_samples(mesh_a, mesh_b);
    Point a = closest_point(target_a, seed.first);
    Point b = closest_point(target_b, a);
    double gap = a.distance(b);

    for (int step = 0; step < STEPS && gap > tolerance; ++step) {
        const Point next_a = closest_point(target_a, b);
        const Point next_b = closest_point(target_b, next_a);
        const double next_gap = next_a.distance(next_b);

        if (next_gap >= gap)
            break;

        const bool done = gap - next_gap <= 0.01 * tolerance;
        a = next_a;
        b = next_b;
        gap = next_gap;

        if (done)
            break;
    }

    if (gap <= tolerance)
        return {0.0, a, b};

    if (encloses(other, mesh_b, a))
        return {0.0, a, a};

    if (encloses(*this, mesh_a, b))
        return {0.0, b, b};

    return {gap, a, b};
}

}
