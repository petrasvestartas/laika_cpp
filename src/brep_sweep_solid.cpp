#include "bop.h"
#include "bop_builder_solid.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace laika_cpp::brep_sweep {
namespace {

constexpr double HALF_TURN = 3.14159265358979323846;

void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

BRep combined(const BRep& a, const BRep& b, bop::Operation operation, const char* what) {
    bop::Report report;
    BRep result = bop::apply(a, b, operation, 0.0, &report);
    require(report.failure.empty(), std::string(what) + ": " + report.failure);
    return result;
}

struct Cut {
    Point origin;
    Vector normal;
};

/// The outward normal's part along the velocity at points spread over a face: the least and the most, each as the cosine of the angle between them.
std::pair<double, double> lead(const BRep& b, int f, const Mesh& mesh, const std::function<Vector(const Point&)>& velocity) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const double out = b.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
    const auto [points, triangles] = mesh.to_vertices_and_faces();
    double least = 1.0, most = -1.0;
    for (const auto& t : triangles) {
        Point p(0, 0, 0);
        for (size_t i : t)
            p = p + (points[i] - Point(0, 0, 0)) * (1.0 / t.size());
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector v = velocity(s.point_at(uv.first, uv.second));
        if (v.magnitude() < 1e-12)
            continue;
        const double d = s.normal_at(uv.first, uv.second).dot(v) * out / v.magnitude();
        least = std::min(least, d);
        most = std::max(most, d);
    }
    return {least, most};
}

/// Everything a solid passes through under a slide or a turn: the solid with what each face that leads the motion sweeps. `contact` gives the plane a face that leads in part is cut along, `sweep` the solid a face that leads all over sweeps.
BRep through(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<bool(const Surface&, Cut&)>& contact,
             const std::function<std::vector<BRep>(const BRep&)>& sweep) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    constexpr double edge = 1e-6;
    std::vector<Mesh> meshes = solid.face_meshes();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    for (const Mesh& mesh : meshes)
        for (const Point& p : mesh.to_vertices_and_faces().first)
            for (int i = 0; i < 3; ++i)
                low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
    const double size = low.distance(high);
    // The planes along which faces that lead in part are cut.
    std::vector<Cut> cuts;
    for (int f = 0; f < solid.face_count(); ++f) {
        const auto [least, most] = lead(solid, f, meshes[f], velocity);
        if (least >= -edge || most <= edge)
            continue;
        Cut cut;
        require(contact(solid.m_surfaces[solid.m_faces[f].surface_index], cut), "A face of the solid leads its motion in part, along a contact that is no plane");
        cut.normal = cut.normal.normalized();
        if (std::none_of(cuts.begin(), cuts.end(), [&](const Cut& c) { return c.normal.cross(cut.normal).magnitude() < 1e-9 && std::abs((c.origin - cut.origin).dot(cut.normal)) < 1e-9 * size; }))
            cuts.push_back(cut);
    }
    std::vector<BRep> pieces{solid};
    for (const Cut& cut : cuts) {
        // A box on the plane, to the side its normal points to, wider than the solid.
        const Vector z = cut.normal, x = (std::abs(z[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(z).normalized(), y = z.cross(x);
        const Point middle = low + (high - low) * 0.5, o = middle - z * (middle - cut.origin).dot(z);
        const double r = 2.0 * size;
        const BRep half = extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r})), z * r);
        std::vector<BRep> next;
        for (const BRep& piece : pieces)
            for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Difference}) {
                BRep part = combined(piece, half, operation, "A solid could not be cut along the contact of its motion");
                if (part.face_count() > 0)
                    next.push_back(std::move(part));
            }
        pieces = std::move(next);
    }
    const auto on_cut = [&](const Surface& s) {
        return s.kind() == Surface::Kind::Plane && std::any_of(cuts.begin(), cuts.end(), [&](const Cut& c) { return c.normal.cross(s.z()).magnitude() < 1e-9 && std::abs((s.origin() - c.origin).dot(c.normal)) < 1e-9 * size; });
    };
    bool shared = false;
    for (const BRepFace& f : solid.m_faces)
        shared = shared || on_cut(solid.m_surfaces[f.surface_index]);
    BRep result = solid;
    for (const BRep& piece : pieces) {
        meshes = piece.face_meshes();
        for (int f = 0; f < piece.face_count(); ++f) {
            const auto [points, triangles] = meshes[f].to_vertices_and_faces();
            if (triangles.empty())
                continue;
            // A face a cut made lies on the cut's plane, inside the solid; where the solid has a face of its own on that plane, just outside the face's middle tells the two apart.
            const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
            if (on_cut(s)) {
                const auto& t = triangles[triangles.size() / 2];
                const Point p = points[t[0]] + ((points[t[1]] - points[t[0]]) + (points[t[2]] - points[t[0]])) * (1.0 / 3.0);
                const Vector n = s.z() * (piece.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
                if (!shared || bop::winding(solid.mesh(), p + n * (1e-3 * size)) > 0.5)
                    continue;
            }
            const auto [least, most] = lead(piece, f, meshes[f], velocity);
            if (most <= edge)
                continue;
            require(least >= -edge, "A face of the solid still leads its motion in part after it is cut along its contact");
            if (least <= edge && most < 1e-3)
                continue;
            for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                result = combined(result, swept, bop::Operation::Union, "What a face sweeps could not be united with the solid");
        }
    }
    brep_make::checked(result, "The swept solid");
    return result;
}

}

BRep slide(const BRep& solid, const Vector& direction, double tolerance) {
    require(direction.magnitude() > tolerance, "A slide needs a direction with a length");
    const Vector d = direction.normalized();
    return through(
        solid, [&](const Point&) { return d; },
        [&](const Surface& s, Cut& cut) {
            // A sphere, cylinder or cone touches the slide along a plane: through the centre, the axis, the apex.
            const Vector across = d - s.z() * d.dot(s.z());
            if (s.kind() == Surface::Kind::Sphere)
                cut = {s.origin(), d};
            else if (s.kind() == Surface::Kind::Cylinder)
                cut = {s.origin(), across};
            else if (s.kind() == Surface::Kind::Cone)
                cut = {s.origin() - s.z() * (s.radius() / std::tan(s.minor())), across - s.z() * (std::tan(s.minor()) * std::tan(s.minor()) * d.dot(s.z()))};
            else
                return false;
            return true;
        },
        [&](const BRep& sheet) { return std::vector<BRep>{extrude(sheet, direction, tolerance)}; });
}

BRep turn(const BRep& solid, const Point& origin, const Vector& axis, double angle, double tolerance) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 && std::abs(angle) <= 2.0 * HALF_TURN + 1e-12, "A turn needs an axis and an angle of at most a whole turn");
    const Vector w = axis.normalized() * (angle < 0.0 ? -1.0 : 1.0);
    // At most half a turn at a time: each span starts in what the one before it swept.
    const int spans = int(std::ceil(std::abs(angle) / HALF_TURN - 1e-9));
    const double step = std::abs(angle) / spans;
    return through(
        solid, [&](const Point& p) { return w.cross(p - origin); },
        [&](const Surface& s, Cut& cut) {
            // A plane touches the turn along the plane through the axis that holds its normal; a sphere, and a cylinder along the axis, along the plane through its centre square to the centre's way.
            if (s.kind() == Surface::Kind::Plane)
                cut = {origin, s.z().cross(w)};
            else if (s.kind() == Surface::Kind::Sphere || (s.kind() == Surface::Kind::Cylinder && s.z().cross(w).magnitude() < 1e-9))
                cut = {s.origin(), w.cross(s.origin() - origin)};
            else if (s.kind() == Surface::Kind::Cylinder && std::abs((s.origin() - origin).dot(s.z().cross(w).normalized())) < tolerance)
                // A cylinder whose axis meets the turn's: along the plane of the two axes.
                cut = {s.origin(), s.z().cross(w)};
            else
                return false;
            return cut.normal.magnitude() > 1e-12;
        },
        [&](const BRep& sheet) {
            std::vector<BRep> swept;
            for (int k = 0; k < spans; ++k) {
                BRep start = sheet;
                start.transform(Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, k * step) * Xform::translation(-origin[0], -origin[1], -origin[2])));
                swept.push_back(revolve(start, origin, w, step, tolerance));
            }
            return swept;
        });
}

}
