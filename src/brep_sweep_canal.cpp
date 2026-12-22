#include "bop.h"
#include "brep_make.h"
#include "brep_sweep.h"
#include "nurbs_hermite.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace laika_cpp::brep_sweep {
namespace {

/// Throw the reason where a condition does not hold.
void check(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Return the union of two solids.
BRep unite(const BRep& a, const BRep& b) {

    bop::Report report;
    const BRep united = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );
    check(report.failure.empty(), "What the solid sweeps could not be united: " + report.failure);

    return united;
}

/// Return whether a solid is one whole sphere.
bool is_ball(const BRep& solid) {

    if (solid.face_count() != 1)
        return false;

    return solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Sphere;
}

/// Return what a ball sweeps with its centre carried along a path.
BRep along_ball(const Surface& ball, const std::vector<Curve>& path, double tolerance) {

    const Point centre = ball.origin();
    const Vector shift = centre - path[0].point_at(path[0].domain().first);
    std::vector<Curve> moved = path;

    if (shift.magnitude() > 1e-15)
        for (Curve& c : moved)
            c.transform(Xform::translation(shift[0], shift[1], shift[2]));

    const Vector tangent = moved[0].tangent_at(moved[0].domain().first).normalized();
    Vector aside(0, 1, 0);

    if (std::abs(tangent[0]) < 0.9)
        aside = Vector(1, 0, 0);

    const Vector e1 = aside.cross(tangent).normalized();
    const Vector e2 = tangent.cross(e1).normalized();
    const BRep disk = face(
        {Curve::circle(
            centre,
            e1,
            e2,
            ball.radius()
        )},
        {},
        tolerance
    );

    return along(
        disk,
        moved,
        tolerance,
        true
    );
}

/// Return what a solid sweeps along a line or an arc and move its placement on.
BRep along_segment(
    const BRep& solid,
    const Curve& c,
    double tolerance,
    Xform& place
) {

    const std::pair<double, double> domain = c.domain();

    if (c.kind() == Curve::Kind::Line) {
        const Vector d = c.point_at(domain.second) - c.point_at(domain.first);
        BRep swept = slide(solid, d, tolerance);
        place = Xform::translation(d[0], d[1], d[2]) * place;

        return swept;
    }

    const bool arc = c.kind() == Curve::Kind::Circle;
    check(arc, "along_solid on a non-spherical solid takes line and arc segments");
    const Point o = c.origin();
    const Vector w = c.z().normalized();
    const double angle = domain.second - domain.first;
    BRep swept = turn(
        solid,
        o,
        w,
        angle,
        tolerance
    );
    const Xform back = Xform::translation(-o[0], -o[1], -o[2]);
    place = Xform::translation(o[0], o[1], o[2]) * (Xform::rotation(w, angle) * back) * place;

    return swept;
}

/// Return the path of a point that turns about an axis while it slides.
Curve turned_path(
    const Point& c,
    const Point& base,
    const Vector& w,
    double angle,
    const Vector& translation
) {

    const Vector rx = c - base;
    const Vector ry = w.cross(rx);
    const int m = std::max(8, int(std::ceil(std::abs(angle) / (Tolerance::PI / 16.0) - 1e-9)));
    std::vector<nurbs_hermite::QuinticSpan> spans(m);

    for (int k = 0; k <= m; ++k) {
        const double t = double(k) / m;
        const double cosine = std::cos(angle * t);
        const double sine = std::sin(angle * t);
        Point p = c;

        if (k > 0)
            p = base + rx * cosine + ry * sine + translation * t;

        const Vector velocity = (rx * (-sine) + ry * cosine) * angle + translation;
        const Vector acceleration = (rx * (-cosine) + ry * (-sine)) * (angle * angle);

        if (k > 0) {
            nurbs_hermite::QuinticSpan& before = spans[k - 1];
            before.last = t;
            before.end = p;
            before.end_derivative = velocity;
            before.end_second = acceleration;
        }

        if (k < m) {
            nurbs_hermite::QuinticSpan& after = spans[k];
            after.first = t;
            after.start = p;
            after.start_derivative = velocity;
            after.start_second = acceleration;
        }
    }

    return Curve(nurbs_hermite::quintic(spans));
}

}

BRep along_solid(const BRep& solid, const std::vector<Curve>& path, double tolerance) {

    check(solid.is_solid() && !path.empty(), "along_solid needs a solid and a path");

    if (is_ball(solid))
        return along_ball(solid.m_surfaces[solid.m_faces[0].surface_index], path, tolerance);

    Xform place = Xform::identity();
    BRep swept;

    for (size_t k = 0; k < path.size(); ++k) {
        if (k > 0) {
            const Point end = path[k - 1].point_at(path[k - 1].domain().second);
            const Point start = path[k].point_at(path[k].domain().first);
            const bool joined = end.distance(start) <= tolerance;
            check(joined, "The curves of along_solid do not join end to start");
        }

        BRep placed = solid;
        placed.transform(place);
        const BRep piece = along_segment(
            placed,
            path[k],
            tolerance,
            place
        );

        if (k == 0)
            swept = piece;
        else
            swept = unite(swept, piece);
    }

    brep_make::checked(swept, "The solid swept along a path");

    return swept;
}

BRep turn_slide(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    const Vector& translation,
    double tolerance
) {

    check(solid.is_solid() && axis.magnitude() > 0.0, "turn_slide needs a solid and an axis");

    if (std::abs(angle) <= 1e-12)
        return slide(solid, translation, tolerance);

    const Vector w = axis.normalized();
    const double rise = translation.dot(w);

    if ((translation - w * rise).magnitude() <= tolerance)
        return screw(
            solid,
            origin,
            w,
            rise * (2.0 * Tolerance::PI / angle),
            angle,
            tolerance
        );

    check(is_ball(solid), "turn_slide with a transverse slide takes a spherical solid");
    const Point c = solid.m_surfaces[solid.m_faces[0].surface_index].origin();
    const Point base = origin + w * (c - origin).dot(w);

    return along_solid(
        solid,
        {turned_path(
            c,
            base,
            w,
            angle,
            translation
        )},
        tolerance
    );
}

}
