#include "brep_draft.h"
#include "brep_edge_frame.h"
#include "brep_tweak.h"
#include "xform.h"
#include <cmath>
#include <map>
#include <set>

namespace laika_cpp::brep_draft {

using brep_edge_frame::require;

BRep draft(const BRep& solid, const std::vector<int>& faces, const Vector& pull, const Point& neutral, double angle, double tolerance) {
    require(pull.magnitude() > 0.0 && std::abs(angle) < 1.5, "A draft needs a pull direction and an angle under a quarter turn");
    const Vector p = pull.normalized();
    std::map<int, Surface> surfaces;
    for (int f : faces) {
        require(f >= 0 && f < solid.face_count(), "A face to draft is not of the solid");
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        const double out = solid.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
        if (s.kind() == Surface::Kind::Plane) {
            // Turned about its line in the neutral plane until its outward normal leans `angle` toward the pull.
            const Vector n = s.normal_at(0, 0) * out, line = p.cross(n);
            require(line.magnitude() > 1e-9, "A plane square to the pull is not drafted");
            const Vector l = line.normalized(), level = l.cross(p), up = l.cross(n);
            const Point o = s.origin(), on = o + up * ((neutral - o).dot(p) / up.dot(p));
            const double turn = angle - std::atan2(n.dot(p), n.dot(level));
            // About l a turn takes `level` toward l x level, which is -pull.
            const Xform about = Xform::translation(on[0], on[1], on[2]) * (Xform::rotation(l, -turn) * Xform::translation(-on[0], -on[1], -on[2]));
            surfaces[f] = s.transformed(about);
        } else if (s.kind() == Surface::Kind::Cylinder) {
            require(std::abs(std::abs(s.z().dot(p)) - 1.0) < 1e-12 && s.right_handed(), "A cylinder is drafted where its axis lies along the pull");
            // The cone through the cylinder's circle in the neutral plane: its radius falls, or about a hole grows, by tan(angle) per unit along the pull.
            const double along = s.z().dot(p), h = (neutral - s.origin()).dot(s.z());
            surfaces[f] = Surface::cone(s.origin() + s.z() * h, s.z(), s.x(), s.radius(), -out * along * angle);
        } else
            throw std::runtime_error("A draft takes planes and cylinders along the pull");
    }
    // An edge two drafted faces are tangent along: the line through its point in the neutral plane that leans with them.
    std::map<int, Curve> curves;
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> beside = solid.edge_faces(e);
        if (beside.size() != 2 || beside[0].index == beside[1].index || !surfaces.count(beside[0].index) || !surfaces.count(beside[1].index))
            continue;
        const brep_edge_frame::Spine spine = brep_edge_frame::spine(solid, e);
        const auto [t0, t1] = spine.curve.domain();
        const brep_edge_frame::Station st = brep_edge_frame::station(spine, 0.5 * (t0 + t1));
        if (st.n[0].cross(st.n[1]).magnitude() > 1e-9)
            continue;
        require(spine.curve.kind() == Curve::Kind::Line && std::abs(st.t.dot(p)) > 1e-9, "Drafted faces tangent along an edge need it straight and not level");
        const Point on = st.e + st.t * ((neutral - st.e).dot(p) / st.t.dot(p));
        const Vector level = (st.n[0] - p * st.n[0].dot(p)).normalized(), d = p * std::cos(angle) - level * std::sin(angle);
        const double reach = 2.0 * (t1 - t0) + 2.0 * on.distance(st.e);
        curves[e] = Curve::line(on - d * reach, on + d * reach);
    }
    return brep_tweak::replace(solid, surfaces, curves, tolerance);
}

}
