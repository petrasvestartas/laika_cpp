#include "brep.h"
#include "closest.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace laika_cpp {

namespace {

const int SAMPLES = 32; // Segments a pcurve is cut into for the inside test.
const int STEPS = 100; // Alternating projections at most.
const int NEWTON = 50; // Newton steps of a foot at most.

/// The boundary of a face in its surface's parameters: every pcurve of its wires as a chain of points, and their box {u0, u1, v0, v1}
struct Trim {
    std::vector<std::vector<Point>> chains; // One per edge use.
    std::array<double, 4> bounds = {0.0, 0.0, 0.0, 0.0}; // Parameter box of the chains.
};

/// The pcurve an edge use runs over on a face, invalid when the edge has none there
Curve2d use_pcurve(const BRep& b, int face_index, const BRepRef& use) {

    const int surface_index = b.m_faces[face_index].surface_index;

    for (const BRepCurveOnSurface& pc : b.m_edges[use.index].pcurves)
        if (pc.surface_index == surface_index)
            return b.pcurve(pc, use.orientation == BRepOrientation::Reversed && pc.curve_2d_index_2 >= 0);

    return Curve2d();
}

/// The trim of every face, in face order
std::vector<Trim> face_trims(const BRep& b) {

    std::vector<Trim> trims(b.m_faces.size());

    for (int f = 0; f < b.face_count(); ++f) {
        Trim& trim = trims[f];
        trim.bounds = {std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};

        for (const BRepRef& wire : b.m_faces[f].wires)
            for (const BRepRef& use : b.wire_edges(wire)) {
                const Curve2d pcurve = use_pcurve(b, f, use);

                if (!pcurve.is_valid())
                    continue;

                const std::pair<double, double> domain = pcurve.domain();
                std::vector<Point> chain;

                for (int i = 0; i <= SAMPLES; ++i) {
                    const Point uv = pcurve.point_at(domain.first + (domain.second - domain.first) * i / SAMPLES);
                    trim.bounds = {std::min(trim.bounds[0], uv[0]), std::max(trim.bounds[1], uv[0]), std::min(trim.bounds[2], uv[1]), std::max(trim.bounds[3], uv[1])};
                    chain.push_back(uv);
                }

                trim.chains.push_back(chain);
            }
    }

    return trims;
}

/// Whether (u, v) lies inside a trim: a ray along +u crosses its chains an odd number of times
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

/// Parameters near the foot of a point on a face, from the corners of the face mesh polygon nearest to it; none without parameters on the mesh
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

/// Parameters of the foot of a point on a surface: damped Newton on the squared distance from (u, v), within the domain
std::pair<double, double> surface_foot(const Surface& surface, const Point& point, double u, double v) {

    const std::pair<double, double> range_u = surface.domain(0);
    const std::pair<double, double> range_v = surface.domain(1);

    for (int i = 0; i < NEWTON; ++i) {
        const std::vector<Vector> d = surface.evaluate(u, v, 2);
        const Vector r = surface.point_at(u, v) - point;
        const double gu = r.dot(d[3]);
        const double gv = r.dot(d[1]);
        double huu = d[3].dot(d[3]) + r.dot(d[5]);
        double huv = d[3].dot(d[1]) + r.dot(d[4]);
        double hvv = d[1].dot(d[1]) + r.dot(d[2]);

        if (huu <= 0.0 || hvv <= 0.0 || huu * hvv <= huv * huv) {
            huu = d[3].dot(d[3]);
            huv = d[3].dot(d[1]);
            hvv = d[1].dot(d[1]);
        }

        const double damping = 1e-12 * (huu + hvv) + 1e-300;
        huu += damping;
        hvv += damping;
        const double det = huu * hvv - huv * huv;
        double du = (hvv * gu - huv * gv) / det;
        double dv = (huu * gv - huv * gu) / det;
        const double gap = r.magnitude();
        double nu = u;
        double nv = v;

        for (int k = 0; k < NEWTON; ++k) {
            nu = std::clamp(u - du, range_u.first, range_u.second);
            nv = std::clamp(v - dv, range_v.first, range_v.second);

            if (surface.point_at(nu, nv).distance(point) <= gap)
                break;

            du *= 0.5;
            dv *= 0.5;
        }

        const bool done = std::abs(nu - u) + std::abs(nv - v) <= 1e-15 * (1.0 + std::abs(u) + std::abs(v));
        u = nu;
        v = nv;

        if (done)
            break;
    }

    return {u, v};
}

/// The foot of a point on a face's surface in parameters near its trim: closed form on an analytic surface, Newton from the face mesh on a freeform one
std::pair<double, double> face_foot(const Surface& surface, const Trim& trim, const Mesh& mesh, const Point& point) {

    if (surface.kind() != Surface::Kind::Nurbs) {
        const std::pair<double, double> uv = surface.closest_parameters(point);

        return surface.adjusted(uv.first, uv.second, trim.bounds);
    }

    std::optional<std::pair<double, double>> seed = uv_seed(mesh, point);

    if (!seed)
        seed = surface.closest_parameters(point);

    return surface_foot(surface, point, seed->first, seed->second);
}

/// Closest point of a BRep to a point: the foot on a face's surface where it lies inside the face, else the nearest point of an edge or vertex
Point closest_point(const BRep& b, const std::vector<Trim>& trims, const std::vector<Mesh>& meshes, const Point& point) {

    Point best = point;
    double gap = std::numeric_limits<double>::infinity();

    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& surface = b.m_surfaces[b.m_faces[f].surface_index];
        const std::pair<double, double> moved = face_foot(surface, trims[f], meshes[f], point);

        if (!inside(trims[f], moved.first, moved.second))
            continue;

        const Point foot = surface.point_at(moved.first, moved.second);

        if (foot.distance(point) < gap) {
            best = foot;
            gap = foot.distance(point);
        }
    }

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated)
            continue;

        const Curve curve = b.edge_curve(e);
        const std::pair<double, double> domain = curve.domain();
        const Point foot = curve.point_at(std::clamp(curve.closest_parameter(point), domain.first, domain.second));

        if (foot.distance(point) < gap) {
            best = foot;
            gap = foot.distance(point);
        }
    }

    for (const BRepVertex& v : b.m_vertices)
        if (v.point.distance(point) < gap) {
            best = v.point;
            gap = v.point.distance(point);
        }

    return best;
}

/// The nearest pair among every vertex of either mesh and its closest point on the other
std::pair<Point, Point> nearest_samples(const Mesh& mesh_a, const Mesh& mesh_b) {

    const std::vector<Point> points_a = mesh_a.to_vertices_and_faces().first;
    const std::vector<Point> points_b = mesh_b.to_vertices_and_faces().first;
    std::pair<Point, Point> best = {
        Point(0, 0, 0),
        Point(0, 0, 0)
    };
    double gap = std::numeric_limits<double>::infinity();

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

/// Winding number of a closed mesh about a point: the signed solid angles of its triangles over 4 pi
double winding(const Mesh& mesh, const Point& point) {

    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> data = mesh.to_vertices_and_faces();
    double angle = 0.0;

    for (const std::vector<size_t>& face : data.second)
        for (size_t i = 2; i < face.size(); ++i) {
            const Vector a = data.first[face[0]] - point;
            const Vector b = data.first[face[i - 1]] - point;
            const Vector c = data.first[face[i]] - point;
            const double la = a.magnitude();
            const double lb = b.magnitude();
            const double lc = c.magnitude();
            angle += 2.0 * std::atan2(a.dot(b.cross(c)), la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la);
        }

    return angle / (4.0 * Tolerance::PI);
}

} // namespace

std::tuple<double, Point, Point> BRep::distance_to_brep(const BRep& other, double tolerance) const {

    const Mesh& mesh_a = mesh();
    const Mesh& mesh_b = other.mesh();
    const std::vector<Mesh> meshes_a = face_meshes();
    const std::vector<Mesh> meshes_b = other.face_meshes();
    const std::vector<Trim> trims_a = face_trims(*this);
    const std::vector<Trim> trims_b = face_trims(other);
    const std::pair<Point, Point> seed = nearest_samples(mesh_a, mesh_b);
    Point a = closest_point(*this, trims_a, meshes_a, seed.first);
    Point b = closest_point(other, trims_b, meshes_b, a);
    double gap = a.distance(b);

    for (int step = 0; step < STEPS && gap > tolerance; ++step) {
        const Point next_a = closest_point(*this, trims_a, meshes_a, b);
        const Point next_b = closest_point(other, trims_b, meshes_b, next_a);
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

    if (other.is_solid() && std::abs(winding(mesh_b, a)) > 0.5)
        return {0.0, a, a};

    if (is_solid() && std::abs(winding(mesh_a, b)) > 0.5)
        return {0.0, b, b};

    return {gap, a, b};
}

} // namespace laika_cpp
