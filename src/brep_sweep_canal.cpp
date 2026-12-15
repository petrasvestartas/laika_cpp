#include "bop.h"
#include "brep_make.h"
#include "brep_sweep.h"
#include "nurbs_hermite.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace laika_cpp::brep_sweep::canal_impl {
namespace {

constexpr double PI = 3.14159265358979323846;

void check(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

BRep unite(const BRep& a, const BRep& b) {
    bop::Report rep;
    BRep r = bop::apply(a, b, bop::Operation::Union, 0.0, &rep);
    check(rep.failure.empty(), "What the solid sweeps could not be united: " + rep.failure);
    return r;
}

}

BRep along_solid(const BRep& solid, const std::vector<Curve>& path, double tolerance) {
    check(solid.is_solid() && !path.empty(), "along_solid needs a solid and a path");
    if (solid.face_count() == 1 && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Sphere) {
        const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
        const Point c0 = s.origin(), p0 = path[0].point_at(path[0].domain().first);
        const Vector shift = c0 - p0;
        std::vector<Curve> moved = path;
        if (shift.magnitude() > 1e-15)
            for (Curve& c : moved)
                c.transform(Xform::translation(shift[0], shift[1], shift[2]));
        const Vector tan = moved[0].tangent_at(moved[0].domain().first).normalized();
        const Vector e1 = (std::abs(tan[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(tan).normalized();
        const Vector e2 = tan.cross(e1).normalized();
        return along(face({Curve::circle(c0, e1, e2, s.radius())}, {}, tolerance), moved, tolerance, true);
    }
    Xform place = Xform::identity();
    BRep acc;
    bool has = false;
    Point prev;
    for (size_t k = 0; k < path.size(); ++k) {
        const Curve& c = path[k];
        const auto [t0, t1] = c.domain();
        const Point from = c.point_at(t0), to = c.point_at(t1);
        if (k > 0)
            check(prev.distance(from) <= tolerance, "The curves of along_solid do not join end to start");
        prev = to;
        BRep cur = solid;
        cur.transform(place);
        BRep piece;
        if (c.kind() == Curve::Kind::Line) {
            const Vector d = to - from;
            piece = slide(cur, d, tolerance);
            place = Xform::translation(d[0], d[1], d[2]) * place;
        } else if (c.kind() == Curve::Kind::Circle) {
            const Point o = c.origin();
            const Vector w = c.z().normalized();
            const double ang = t1 - t0;
            piece = turn(cur, o, w, ang, tolerance);
            place = Xform::translation(o[0], o[1], o[2]) * (Xform::rotation(w, ang) * Xform::translation(-o[0], -o[1], -o[2])) * place;
        } else {
            throw std::runtime_error("along_solid on a non-spherical solid takes line and arc segments");
        }
        acc = has ? unite(acc, piece) : std::move(piece);
        has = true;
    }
    brep_make::checked(acc, "The solid swept along a path");
    return acc;
}

BRep turn_slide(const BRep& solid, const Point& origin, const Vector& axis, double angle, const Vector& translation, double tolerance) {
    check(solid.is_solid() && axis.magnitude() > 0.0, "turn_slide needs a solid and an axis");
    if (std::abs(angle) <= 1e-12)
        return slide(solid, translation, tolerance);
    const Vector w = axis.normalized();
    if ((translation - w * translation.dot(w)).magnitude() <= tolerance)
        return screw(solid, origin, w, translation.dot(w) * (2.0 * PI / angle), angle, tolerance);
    check(solid.face_count() == 1 && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Sphere,
          "turn_slide with a transverse slide takes a spherical solid");
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    const Point c = s.origin(), base = origin + w * (c - origin).dot(w);
    const Vector rx = c - base, ry = w.cross(rx);
    const int m = std::max(8, int(std::ceil(std::abs(angle) / (PI / 16.0) - 1e-9)));
    std::vector<nurbs_hermite::QuinticSpan> spans(m);
    Point kp;
    Vector dp, ddp;
    for (int k = 0; k <= m; ++k) {
        const double t = double(k) / m, th = angle * t, cs = std::cos(th), sn = std::sin(th);
        const Point np = k == 0 ? c : base + rx * cs + ry * sn + translation * t;
        const Vector ndp = (rx * (-sn) + ry * cs) * angle + translation;
        const Vector nddp = (rx * (-cs) + ry * (-sn)) * (angle * angle);
        if (k > 0)
            spans[k - 1] = {double(k - 1) / m, t, kp, np, dp, ndp, ddp, nddp};
        kp = np, dp = ndp, ddp = nddp;
    }
    return along_solid(solid, {Curve(nurbs_hermite::quintic(spans))}, tolerance);
}

}

namespace laika_cpp::brep_sweep {

BRep along_solid(const BRep& solid, const std::vector<Curve>& path, double tolerance) {
    return canal_impl::along_solid(solid, path, tolerance);
}

BRep turn_slide(const BRep& solid, const Point& origin, const Vector& axis, double angle, const Vector& translation, double tolerance) {
    return canal_impl::turn_slide(solid, origin, axis, angle, translation, tolerance);
}

}
