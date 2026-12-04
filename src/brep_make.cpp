#include "brep_make.h"
#include "brep_check.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace laika_cpp::brep_make {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;

}

BRepRef face(BRep& b, int surface, std::vector<std::vector<Use>> loops, double tolerance) {
    const Surface s = b.m_surfaces[surface];
    const bool plane = s.kind() == Surface::Kind::Plane;
    std::vector<std::vector<Curve2d>> pcurves(loops.size());
    std::vector<double> areas(loops.size(), 0.0);
    std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
    for (size_t l = 0; l < loops.size(); ++l) {
        std::vector<Point> polygon;
        for (const Use& use : loops[l]) {
            const bool forward = use.orientation == F;
            const Point &a = forward ? use.from : use.to, &c = forward ? use.to : use.from;
            Curve2d pc;
            if (b.m_edges[use.edge].curve_3d_index < 0 || (use.straight && !plane))
                // On a NURBS surface as a NURBS, which file_step writes beside the edge: a surface that folds onto itself is read by it.
                pc = s.kind() == Surface::Kind::Nurbs ? Curve2d(NurbsCurve::create(false, 1, {a, c})) : Curve2d::line(a[0], a[1], c[0], c[1]);
            else if (plane)
                pc = plane_pcurve(s, b.edge_curve(use.edge));
            else {
                const Curve world = b.edge_curve(use.edge);
                const auto [t0, t1] = world.domain();
                double deviation = 0.0;
                pc = true_pcurve(s, world, [&](double t) {
                    const double f = (t - t0) / (t1 - t0);
                    return Point(a[0] + (c[0] - a[0]) * f, a[1] + (c[1] - a[1]) * f, 0.0);
                }, deviation);
                if (deviation > tolerance)
                    throw std::runtime_error("An edge lies " + std::to_string(deviation) + " off the surface of its face");
            }
            const auto [p0, p1] = pc.domain();
            for (int k = 0; k < 16; ++k)
                polygon.push_back(pc.point_at(forward ? p0 + (p1 - p0) * k / 16 : p1 - (p1 - p0) * k / 16));
            const AABB extent = pc.aabb();
            box = {std::min(box[0], extent.cx - extent.hx), std::max(box[1], extent.cx + extent.hx), std::min(box[2], extent.cy - extent.hy), std::max(box[3], extent.cy + extent.hy)};
            pcurves[l].push_back(pc);
        }
        for (size_t i = 0; i < polygon.size(); ++i) {
            const Point &p = polygon[i], &q = polygon[(i + 1) % polygon.size()];
            areas[l] += 0.5 * (p[0] * q[1] - q[0] * p[1]);
        }
    }
    const size_t outer = std::max_element(areas.begin(), areas.end(), [](double x, double y) { return std::abs(x) < std::abs(y); }) - areas.begin();
    const bool reversed = areas[outer] < 0.0;
    std::swap(loops[0], loops[outer]);
    std::swap(pcurves[0], pcurves[outer]);
    std::map<int, std::array<int, 2>> slots;
    std::vector<BRepRef> wires;
    for (size_t l = 0; l < loops.size(); ++l) {
        std::vector<BRepRef> refs;
        for (size_t k = 0; k < loops[l].size(); ++k) {
            const Use& use = loops[l][k];
            const BRepOrientation o = reversed ? brep_reverse(use.orientation) : use.orientation;
            slots.try_emplace(use.edge, std::array<int, 2>{-1, -1}).first->second[o == F ? 0 : 1] = b.add_curve_2d(pcurves[l][k]);
            refs.push_back({use.edge, o});
        }
        if (reversed)
            std::reverse(refs.begin(), refs.end());
        wires.push_back({b.add_wire(refs), F});
    }
    for (const auto& [edge, slot] : slots)
        if (slot[0] >= 0 && slot[1] >= 0)
            b.add_pcurve(edge, surface, slot[0], slot[1]);
        else
            b.add_pcurve(edge, surface, std::max(slot[0], slot[1]));
    if (s.kind() != Surface::Kind::Nurbs && s.kind() != Surface::Kind::Revolution && s.kind() != Surface::Kind::Extrusion)
        for (int d = 0; d < 2; ++d)
            b.m_surfaces[surface].set_domain(d, box[2 * d], box[2 * d + 1]);
    return {b.add_face(surface, wires), reversed ? R : F};
}

void checked(const BRep& b, const std::string& what) {
    const brep_check::Report report = brep_check::check(b);
    // The check reads a volume off samples of the faces, which a thin curved solid can turn negative: one read as inside out is measured exactly before it is believed.
    const bool only_inside_out = std::all_of(report.issues.begin(), report.issues.end(), [](const brep_check::Issue& i) { return i.status == brep_check::Status::SolidInsideOut; });
    if (!report.valid() && !(only_inside_out && b.volume_exact() > 0.0))
        throw std::runtime_error(what + " is not valid: " + report.summary());
}

void solid(BRep& b, const std::vector<BRepRef>& faces, const std::string& what) {
    b.add_solid({{b.add_shell(faces), F}});
    checked(b, what);
}

}
