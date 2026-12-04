#include "brep_edge_frame.h"
#include <cmath>

namespace laika_cpp::brep_edge_frame {

int edge_at(const BRep& b, const Point& point, double tolerance) {
    int found = -1;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0)
            continue;
        const Curve c = b.edge_curve(e);
        const auto [t0, t1] = c.domain();
        const double t = c.closest_parameter(point);
        if (t < t0 - 1e-9 || t > t1 + 1e-9 || c.point_at(t).distance(point) > tolerance)
            continue;
        require(found < 0, "Several edges pass through the point");
        found = e;
    }
    require(found >= 0, "No edge passes through the point");
    return found;
}

Spine spine(const BRep& b, int edge, int first) {
    require(edge >= 0 && edge < b.edge_count() && b.m_edges[edge].curve_3d_index >= 0, "An edge to blend needs a curve");
    std::vector<BRepRef> faces = b.edge_faces(edge);
    require(faces.size() == 2 && faces[0].index != faces[1].index, "An edge to blend lies between two faces");
    if (first == faces[1].index)
        std::swap(faces[0], faces[1]);
    require(first < 0 || first == faces[0].index, "The face named with an edge does not hold it");
    Spine s{b.edge_curve(edge), {}, {}, {}, {}};
    for (int i = 0; i < 2; ++i) {
        s.face[i] = faces[i].index;
        s.surface[i] = b.m_surfaces[b.m_faces[faces[i].index].surface_index];
        s.out[i] = b.face_orientation(faces[i].index) == BRepOrientation::Forward ? 1.0 : -1.0;
        s.use[i] = faces[i].orientation == BRepOrientation::Forward ? 1.0 : -1.0;
    }
    return s;
}

Station station(const Spine& s, double t) {
    Station st{s.curve.point_at(t), s.curve.evaluate(t, 1)[1].normalized(), {}, {}}; // not tangent_at: beside the ends of a NURBS it answers for a parameter a little inside
    for (int i = 0; i < 2; ++i) {
        const auto [u, v] = s.surface[i].closest_parameters(st.e);
        st.n[i] = s.surface[i].normal_at(u, v) * s.out[i];
        st.g[i] = st.n[i].cross(st.t * s.use[i]).normalized();
    }
    return st;
}

Point reach(const Surface& s, const Station& st, int i, double d) {
    if (s.kind() == Surface::Kind::Plane || d == 0.0)
        return st.e + st.g[i] * d;
    auto [u, v] = s.closest_parameters(st.e + st.g[i] * d);
    Vector r(0, 0, 0);
    for (int k = 0; k < 40; ++k) {
        const std::vector<Vector> D = s.evaluate(u, v, 1);
        r = Point(D[0][0], D[0][1], D[0][2]) - st.e;
        const double f0 = r.dot(st.t), f1 = r.dot(r) - d * d;
        const double a = D[2].dot(st.t), b = D[1].dot(st.t), c = 2.0 * r.dot(D[2]), e = 2.0 * r.dot(D[1]), det = a * e - b * c;
        if (std::abs(det) < 1e-300)
            break;
        const double du = (f0 * e - b * f1) / det, dv = (a * f1 - c * f0) / det;
        u -= du;
        v -= dv;
        if (std::abs(du) + std::abs(dv) < 1e-15)
            break;
    }
    r = s.point_at(u, v) - st.e;
    require(std::abs(r.dot(st.t)) < 1e-9 * d && std::abs(r.magnitude() - d) < 1e-9 * d && r.dot(st.g[i]) > 0.0, "A face does not reach as far from its edge as a distance asks");
    return st.e + r;
}

}
