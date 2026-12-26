#include "brep_edge_frame.h"
#include <algorithm>
#include <cmath>

namespace laika_cpp::brep_edge_frame {
namespace {

/// Return 1 for a forward orientation and -1 for any other.
double orientation_sign(BRepOrientation orientation) {

    if (orientation == BRepOrientation::Forward)
        return 1.0;

    return -1.0;
}

/// Return the point of the first entry of an evaluation.
Point point_of(const std::vector<Vector>& derivatives) {
    return Point(derivatives[0][0], derivatives[0][1], derivatives[0][2]);
}

/// Domains of a surface and whether a point lies on a seam of either direction.
struct Seams {
    std::array<std::pair<double, double>, 2> domain; // Domain by direction.
    std::array<bool, 2> seam; // Whether the point lies on the seam.

    /// Return whether w lies at an end of the domain of a direction.
    bool at_end(double w, int i) const {

        const double nearest = std::min(w - domain[i].first, domain[i].second - w);

        return nearest < 1e-9 * (domain[i].second - domain[i].first);
    }

    /// Return w wrapped across a seam, or kept in the domain.
    double wrapped(double w, int i) const {

        const double span = domain[i].second - domain[i].first;

        if (!seam[i])
            return std::clamp(w, domain[i].first, domain[i].second);

        if (w < domain[i].first)
            return w + span;

        if (w > domain[i].second)
            return w - span;

        return w;
    }
};

/// Return the seams of a surface at (u, v).
Seams seams_at(const Surface& s, double u, double v) {

    Seams seams{{s.domain(0), s.domain(1)}, {false, false}};
    const std::pair<double, double>& range_u = seams.domain[0];
    const std::pair<double, double>& range_v = seams.domain[1];

    if (seams.at_end(u, 0))
        seams.seam[0] = s.point_at(range_u.first, v).distance(s.point_at(range_u.second, v)) < 1e-9;

    if (seams.at_end(v, 1))
        seams.seam[1] = s.point_at(u, range_v.first).distance(s.point_at(u, range_v.second)) < 1e-9;

    return seams;
}

}

int edge_at(const BRep& b, const Point& point, double tolerance) {

    int found = -1;

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0)
            continue;

        const Curve c = b.edge_curve(e);
        const std::pair<double, double> domain = c.domain();
        const double t = c.closest_parameter(point);

        if (t < domain.first - 1e-9 || t > domain.second + 1e-9 ||
            c.point_at(t).distance(point) > tolerance)
            continue;

        require(found < 0, "Several edges pass through the point");
        found = e;
    }

    require(found >= 0, "No edge passes through the point");

    return found;
}

Spine spine(const BRep& b, int edge, int first) {

    const bool known = edge >= 0 && edge < b.edge_count() && b.m_edges[edge].curve_3d_index >= 0;
    require(known, "An edge to blend needs a curve");
    std::vector<BRepRef> faces = b.edge_faces(edge);
    const bool between = faces.size() == 2 && faces[0].index != faces[1].index;
    require(between, "An edge to blend lies between two faces");

    if (first == faces[1].index)
        std::swap(faces[0], faces[1]);

    require(first < 0 || first == faces[0].index, "The face named with an edge does not hold it");
    Spine s{b.edge_curve(edge), {}, {}, {}, {}};

    for (int i = 0; i < 2; ++i) {
        const int face = faces[i].index;
        s.face[i] = face;
        s.surface[i] = b.m_surfaces[b.m_faces[face].surface_index];
        s.out[i] = orientation_sign(b.face_orientation(face));
        s.use[i] = orientation_sign(faces[i].orientation);
    }

    return s;
}

std::pair<double, double> foot(const Surface& s, const Point& x) {

    std::pair<double, double> uv = s.closest_parameters(x);
    const Seams seams = seams_at(s, uv.first, uv.second);

    if (!seams.seam[0] && !seams.seam[1])
        return uv;

    const double span_u = seams.domain[0].second - seams.domain[0].first;
    const double span_v = seams.domain[1].second - seams.domain[1].first;

    for (int k = 0; k < 200; ++k) {
        const std::vector<Vector> D = s.evaluate(uv.first, uv.second, 1);
        const Vector r = x - point_of(D);
        const double a = D[2].dot(D[2]);
        const double b = D[2].dot(D[1]);
        const double c = D[1].dot(D[1]);
        const double det = a * c - b * b;

        if (det < 1e-300)
            break;

        const double du = (c * D[2].dot(r) - b * D[1].dot(r)) / det;
        const double dv = (a * D[1].dot(r) - b * D[2].dot(r)) / det;
        uv.first = seams.wrapped(uv.first + du, 0);
        uv.second = seams.wrapped(uv.second + dv, 1);

        if (std::abs(du) < 1e-15 * span_u && std::abs(dv) < 1e-15 * span_v)
            break;
    }

    return uv;
}

Station station(const Spine& s, double t) {

    Station st{s.curve.point_at(t), s.curve.evaluate(t, 1)[1].normalized(), {}, {}};

    for (int i = 0; i < 2; ++i) {
        const std::pair<double, double> uv = s.surface[i].closest_parameters(st.e);
        st.n[i] = s.surface[i].normal_at(uv.first, uv.second) * s.out[i];
        st.g[i] = st.n[i].cross(st.t * s.use[i]).normalized();
    }

    return st;
}

Point reach(
    const Surface& s,
    const Station& st,
    int i,
    double d
) {

    const Point guess = st.e + st.g[i] * d;

    if (s.kind() == Surface::Kind::Plane || d == 0.0)
        return guess;

    std::pair<double, double> uv = s.closest_parameters(guess);

    for (int k = 0; k < 40; ++k) {
        const std::vector<Vector> D = s.evaluate(uv.first, uv.second, 1);
        const Vector r = point_of(D) - st.e;
        const double f0 = r.dot(st.t);
        const double f1 = r.dot(r) - d * d;
        const double a = D[2].dot(st.t);
        const double b = D[1].dot(st.t);
        const double c = 2.0 * r.dot(D[2]);
        const double e = 2.0 * r.dot(D[1]);
        const double det = a * e - b * c;

        if (std::abs(det) < 1e-300)
            break;

        const double du = (f0 * e - b * f1) / det;
        const double dv = (a * f1 - c * f0) / det;
        uv.first -= du;
        uv.second -= dv;

        if (std::abs(du) + std::abs(dv) < 1e-15)
            break;
    }

    const Vector r = s.point_at(uv.first, uv.second) - st.e;
    const bool square = std::abs(r.dot(st.t)) < 1e-9 * d;
    const bool reached = std::abs(r.magnitude() - d) < 1e-9 * d && r.dot(st.g[i]) > 0.0;
    require(square && reached, "A face does not reach as far from its edge as a distance asks");

    return st.e + r;
}

}
