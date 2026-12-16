#include "brep_sew.h"
#include "brep_check.h"
#include "brep_make.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace laika_cpp::brep_sew {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;

void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// The faces of `from` (all of them, or the chosen) appended to `b` with what they use, shells and solids left out.
void append(BRep& b, const BRep& from, const std::vector<int>* chosen = nullptr) {
    std::map<int, int> surfaces, vertices, edges;
    const auto vertex = [&](int i) {
        if (!vertices.count(i))
            vertices[i] = b.add_vertex(from.m_vertices[i].point, from.m_vertices[i].tolerance);
        return vertices[i];
    };
    std::vector<int> all(from.face_count());
    std::iota(all.begin(), all.end(), 0);
    for (int f : chosen ? *chosen : all) {
        const BRepFace& face = from.m_faces.at(f);
        if (!surfaces.count(face.surface_index))
            surfaces[face.surface_index] = b.add_surface(from.m_surfaces[face.surface_index]);
        const int si = surfaces[face.surface_index];
        std::vector<BRepRef> wires;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : from.m_wires[w.index].edges) {
                const BRepEdge& e = from.m_edges[r.index];
                if (!edges.count(r.index))
                    edges[r.index] = b.add_edge(e.degenerated ? -1 : b.add_curve_3d(from.m_curves_3d[e.curve_3d_index]), vertex(e.start_vertex), vertex(e.end_vertex), e.tolerance, e.range);
                for (const BRepCurveOnSurface& pc : e.pcurves)
                    if (pc.surface_index == face.surface_index)
                        b.add_pcurve(edges[r.index], si, b.add_curve_2d(from.m_curves_2d[pc.curve_2d_index]), pc.curve_2d_index_2 < 0 ? -1 : b.add_curve_2d(from.m_curves_2d[pc.curve_2d_index_2]), pc.range, pc.range_2);
                refs.push_back({edges[r.index], r.orientation});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }
        b.add_face(si, wires, face.tolerance);
    }
}

}

BRep face(const NurbsSurface& surface, double tolerance) {
    require(surface.is_valid(), "A face needs a valid surface");
    return face(surface, surface.domain(0), surface.domain(1), tolerance);
}

BRep face(const NurbsSurface& surface, std::pair<double, double> us, std::pair<double, double> vs, double tolerance) {
    require(surface.is_valid(), "A face needs a valid surface");
    const auto [u0, u1] = us;
    const auto [v0, v1] = vs;
    require(u0 < u1 && v0 < v1 && u0 >= surface.domain(0).first && u1 <= surface.domain(0).second && v0 >= surface.domain(1).first && v1 <= surface.domain(1).second, "The part of the surface a face takes lies in its domain");
    const std::array<Point, 4> uv{Point(u0, v0, 0), Point(u1, v0, 0), Point(u1, v1, 0), Point(u0, v1, 0)};
    const std::array<double, 4> fixed{v0, u1, v1, u0};
    // The sides in order round the surface, the third and fourth run against their curves.
    std::array<NurbsCurve, 4> side;
    std::array<bool, 4> point;
    const auto at = [&](int i, double f) {
        const auto [t0, t1] = side[i].domain();
        return side[i].point_at(t0 + (t1 - t0) * f);
    };
    for (int i = 0; i < 4; ++i) {
        side[i] = surface.iso_curve(i % 2, fixed[i]);
        side[i].trim(i % 2 ? v0 : u0, i % 2 ? v1 : u1);
        point[i] = true;
        for (int k = 1; k <= 8; ++k)
            point[i] = point[i] && at(i, k / 8.0).distance(at(i, 0.0)) <= tolerance;
    }
    const auto same = [&](int i, int j) {
        bool alike = !point[i] && !point[j];
        for (int k = 0; k <= 8; ++k)
            alike = alike && at(i, k / 8.0).distance(at(j, k / 8.0)) <= tolerance;
        return alike;
    };
    BRep b;
    b.name = "face";
    const int si = b.add_surface(Surface(surface));
    std::array<int, 4> corner, edge;
    for (int i = 0; i < 4; ++i) {
        const Point p = surface.point_at(uv[i][0], uv[i][1]);
        corner[i] = -1;
        for (int k = 0; k < i && corner[i] < 0; ++k)
            if (b.m_vertices[corner[k]].point.distance(p) <= tolerance)
                corner[i] = corner[k];
        if (corner[i] < 0)
            corner[i] = b.add_vertex(p);
    }
    std::vector<brep_make::Use> loop;
    for (int i = 0; i < 4; ++i) {
        const int from = i < 2 ? i : (i + 1) % 4, to = i < 2 ? i + 1 : i;
        edge[i] = i >= 2 && same(i, i - 2) ? edge[i - 2] : b.add_edge(point[i] ? -1 : b.add_curve_3d(side[i]), corner[from], corner[to]);
        loop.push_back({edge[i], i < 2 ? F : R, uv[i], uv[(i + 1) % 4], true});
    }
    b.add_shell({brep_make::face(b, si, {loop}, tolerance)});
    brep_make::checked(b, "The face");
    return b;
}

BRep faces(const BRep& brep, const std::vector<int>& chosen) {
    BRep b;
    b.name = "faces";
    append(b, brep, &chosen);
    std::vector<BRepRef> refs;
    for (size_t i = 0; i < chosen.size(); ++i)
        refs.push_back({(int)i, brep.face_orientation(chosen[i])});
    b.add_shell(refs);
    return b;
}

BRep solid(const std::vector<BRep>& sheets, double tolerance) {
    BRep all;
    for (const BRep& sheet : sheets)
        append(all, sheet);
    const int nv = all.vertex_count(), ne = all.edge_count(), nf = all.face_count();
    require(nf > 0, "Nothing to sew");
    // Vertices within the tolerance are one.
    std::vector<int> vertex(nv);
    for (int i = 0; i < nv; ++i) {
        vertex[i] = i;
        for (int k = 0; k < i && vertex[i] == i; ++k)
            if (vertex[k] == k && all.m_vertices[k].point.distance(all.m_vertices[i].point) <= tolerance)
                vertex[i] = k;
    }
    for (BRepEdge& e : all.m_edges) {
        e.start_vertex = vertex[e.start_vertex];
        e.end_vertex = vertex[e.end_vertex];
    }
    // Edges between the same vertices that coincide are one: `kept` and whether the edge runs against it.
    std::vector<int> kept(ne);
    std::vector<bool> against(ne, false);
    const auto planar = [&](int e) {
        return std::all_of(all.m_edges[e].pcurves.begin(), all.m_edges[e].pcurves.end(), [&](const BRepCurveOnSurface& pc) { return all.m_surfaces[pc.surface_index].kind() == Surface::Kind::Plane; });
    };
    for (int j = 0; j < ne; ++j) {
        kept[j] = j;
        const BRepEdge& ej = all.m_edges[j];
        if (ej.degenerated)
            continue;
        const Curve cj = all.edge_curve(j);
        const auto [s0, s1] = cj.domain();
        for (int i = 0; i < j && kept[j] == j; ++i) {
            const BRepEdge& ei = all.m_edges[i];
            if (kept[i] != i || ei.degenerated)
                continue;
            const bool along = ei.start_vertex == ej.start_vertex && ei.end_vertex == ej.end_vertex, back = ei.start_vertex == ej.end_vertex && ei.end_vertex == ej.start_vertex;
            if (!along && !back)
                continue;
            const Curve ci = all.edge_curve(i);
            const auto [t0, t1] = ci.domain();
            // Alike: the two at the same share of their ranges; else each sample of one on the other.
            for (int way = 0; way < 2; ++way) {
                if (way == 0 ? !along : !back)
                    continue;
                bool alike = true, on = true;
                double ahead = 0.0;
                for (double f : {0.21, 0.5, 0.83}) {
                    const double s = s0 + (s1 - s0) * f;
                    const Point p = cj.point_at(s);
                    alike = alike && p.distance(ci.point_at(way == 0 ? t0 + (t1 - t0) * f : t1 - (t1 - t0) * f)) <= tolerance;
                    const double t = std::clamp(ci.closest_parameter(p), t0, t1);
                    on = on && p.distance(ci.point_at(t)) <= tolerance;
                    ahead += cj.tangent_at(s).dot(ci.tangent_at(t));
                }
                if (!alike && !(on && (ahead > 0.0) == (way == 0)))
                    continue;
                // The edge that keeps its curve: where they run at different speeds, the one whose partner's faces are planes, which take any curve exactly.
                const bool swap = !alike && !planar(j) && planar(i);
                const int keep = swap ? j : i, drop = swap ? i : j;
                kept[drop] = keep;
                against[drop] = way == 1;
                // The pcurves of the dropped edge, on the kept edge's parameter.
                const Curve world = all.edge_curve(keep);
                const auto [w0, w1] = world.domain();
                for (BRepCurveOnSurface& pc : all.m_edges[drop].pcurves) {
                    const Surface& s = all.m_surfaces[pc.surface_index];
                    for (int second = 0; second < (pc.curve_2d_index_2 >= 0 ? 2 : 1); ++second) {
                        Curve2d old = all.pcurve(pc, second), made;
                        if (alike) {
                            made = old;
                            if (way == 1)
                                made.reverse();
                        } else if (s.kind() == Surface::Kind::Plane)
                            made = plane_pcurve(s, world);
                        else {
                            const auto [o0, o1] = old.domain();
                            double deviation = 0.0;
                            made = true_pcurve(s, world, [&](double t) {
                                const double f = (t - w0) / (w1 - w0);
                                return old.point_at(way == 0 ? o0 + (o1 - o0) * f : o1 - (o1 - o0) * f);
                            }, deviation);
                            require(deviation <= tolerance, "Two edges to sew lie apart on a face");
                        }
                        (second ? pc.curve_2d_index_2 : pc.curve_2d_index) = all.add_curve_2d(made);
                        (second ? pc.range_2 : pc.range) = {0.0, 0.0};
                    }
                    if (way == 1 && pc.curve_2d_index_2 >= 0)
                        std::swap(pc.curve_2d_index, pc.curve_2d_index_2);
                }
                break;
            }
        }
    }
    // The result: every face with its edges replaced by the kept ones, whatever is no longer used left behind.
    BRep b;
    b.name = "solid";
    std::map<int, int> vertices, edges;
    std::vector<std::vector<std::pair<int, BRepOrientation>>> uses;
    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = all.m_faces[f];
        const int si = b.add_surface(all.m_surfaces[face.surface_index]);
        std::vector<BRepRef> wires;
        std::map<int, std::array<int, 2>> slots;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : all.m_wires[w.index].edges) {
                const int keep = kept[r.index];
                const BRepEdge& e = all.m_edges[keep];
                for (int v : {e.start_vertex, e.end_vertex})
                    if (!vertices.count(v))
                        vertices[v] = b.add_vertex(all.m_vertices[v].point, all.m_vertices[v].tolerance);
                if (!edges.count(keep)) {
                    edges[keep] = b.add_edge(e.degenerated ? -1 : b.add_curve_3d(all.m_curves_3d[e.curve_3d_index]), vertices[e.start_vertex], vertices[e.end_vertex], e.tolerance, e.range);
                    uses.emplace_back();
                }
                const BRepOrientation o = against[r.index] ? brep_reverse(r.orientation) : r.orientation;
                const BRepOrientation in_face = brep_compose(w.orientation, o);
                // The pcurve this use came with: of an edge used twice here, the one of its own way round.
                for (const BRepCurveOnSurface& pc : all.m_edges[r.index].pcurves)
                    if (pc.surface_index == face.surface_index) {
                        const bool second = pc.curve_2d_index_2 >= 0 && in_face == R;
                        slots.try_emplace(edges[keep], std::array<int, 2>{-1, -1}).first->second[in_face == F ? 0 : 1] = b.add_curve_2d(all.pcurve(pc, second));
                    }
                uses[edges[keep]].push_back({f, in_face});
                refs.push_back({edges[keep], o});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }
        for (const auto& [edge, slot] : slots)
            if (slot[0] >= 0 && slot[1] >= 0)
                b.add_pcurve(edge, si, slot[0], slot[1]);
            else
                b.add_pcurve(edge, si, std::max(slot[0], slot[1]));
        b.add_face(si, wires, face.tolerance);
    }
    // Faces turned so that each edge is used once each way.
    std::vector<int> turn(nf, 0);
    std::vector<int> queue{0};
    turn[0] = 1;
    for (size_t q = 0; q < queue.size(); ++q)
        for (size_t e = 0; e < uses.size(); ++e) {
            if (b.m_edges[e].degenerated)
                continue;
            require(uses[e].size() == 2, uses[e].size() < 2 ? "The sewn faces leave an edge open" : "More than two sewn faces share an edge");
            for (int k = 0; k < 2; ++k) {
                const auto &[f, o] = uses[e][k];
                const auto &[g, p] = uses[e][1 - k];
                if (f != queue[q] || g == f)
                    continue;
                const int wanted = (o == p) ? -turn[f] : turn[f];
                require(turn[g] == 0 || turn[g] == wanted, "The sewn faces cannot be turned to agree");
                if (turn[g] == 0) {
                    turn[g] = wanted;
                    queue.push_back(g);
                }
            }
        }
    require((int)queue.size() == nf, "The sewn faces fall into more than one piece");
    b.update_tolerances();
    brep_check::Report report;
    for (int flip : {1, -1}) {
        std::vector<BRepRef> refs;
        for (int f = 0; f < nf; ++f)
            refs.push_back({f, turn[f] * flip > 0 ? F : R});
        b.m_shells.clear();
        b.m_solids.clear();
        b.add_solid({{b.add_shell(refs), F}});
        report = brep_check::check(b);
        if (!report.has(brep_check::Status::SolidInsideOut))
            break;
    }
    if (!report.valid())
        throw std::runtime_error("The sewn solid is not valid: " + report.summary());
    return b;
}

}
