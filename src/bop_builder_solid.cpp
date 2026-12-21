#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_measure.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <tuple>

namespace laika_cpp::bop {

BRep subset(const BRep& brep, const std::vector<BRepRef>& faces) {
    BRep part;
    std::map<int, int> surf_map, c3_map, c2_map, v_map, e_map, f_map;
    const auto map_v = [&](int v) {
        if (v < 0)
            return -1;
        auto [it, added] = v_map.emplace(v, static_cast<int>(part.m_vertices.size()));
        if (added)
            part.m_vertices.push_back(brep.m_vertices[v]);
        return it->second;
    };
    const auto map_s = [&](int s) {
        auto [it, added] = surf_map.emplace(s, static_cast<int>(part.m_surfaces.size()));
        if (added)
            part.m_surfaces.push_back(brep.m_surfaces[s]);
        return it->second;
    };
    const auto map_c2 = [&](int c) {
        if (c < 0)
            return -1;
        auto [it, added] = c2_map.emplace(c, static_cast<int>(part.m_curves_2d.size()));
        if (added)
            part.m_curves_2d.push_back(brep.m_curves_2d[c]);
        return it->second;
    };
    for (const BRepRef& face : faces)
        map_s(brep.m_faces[face.index].surface_index);
    std::vector<BRepRef> refs;
    for (const BRepRef& face : faces) {
        auto [fit, fadd] = f_map.emplace(face.index, part.face_count());
        if (fadd) {
            BRepFace f = brep.m_faces[face.index];
            f.surface_index = map_s(f.surface_index);
            for (BRepRef& wire : f.wires) {
                BRepWire w = brep.m_wires[wire.index];
                for (BRepRef& use : w.edges) {
                    auto [eit, added] = e_map.emplace(use.index, static_cast<int>(part.m_edges.size()));
                    if (added) {
                        BRepEdge e = brep.m_edges[use.index];
                        if (e.curve_3d_index >= 0) {
                            auto [cit, cadd] = c3_map.emplace(e.curve_3d_index, static_cast<int>(part.m_curves_3d.size()));
                            if (cadd)
                                part.m_curves_3d.push_back(brep.m_curves_3d[e.curve_3d_index]);
                            e.curve_3d_index = cit->second;
                        }
                        e.start_vertex = map_v(e.start_vertex);
                        e.end_vertex = map_v(e.end_vertex);
                        std::vector<BRepCurveOnSurface> pcs;
                        for (BRepCurveOnSurface pc : e.pcurves)
                            if (const auto sit = surf_map.find(pc.surface_index); sit != surf_map.end()) {
                                pc.surface_index = sit->second;
                                pc.curve_2d_index = map_c2(pc.curve_2d_index);
                                pc.curve_2d_index_2 = map_c2(pc.curve_2d_index_2);
                                pcs.push_back(pc);
                            }
                        e.pcurves = std::move(pcs);
                        part.m_edges.push_back(std::move(e));
                    }
                    use.index = eit->second;
                }
                wire.index = static_cast<int>(part.m_wires.size());
                part.m_wires.push_back(std::move(w));
            }
            part.m_faces.push_back(std::move(f));
        }
        refs.push_back({fit->second, face.orientation});
    }
    part.add_solid({{part.add_shell(refs), BRepOrientation::Forward}});
    return part;
}

std::vector<std::array<Point, 3>> winding_triangles(const BRep& brep) {
    std::vector<std::array<Point, 3>> out;
    const auto add = [&](const Mesh& fm) {
        const auto [points, faces] = fm.to_vertices_and_faces();
        for (const auto& face : faces)
            for (size_t k = 1; k + 1 < face.size(); ++k)
                out.push_back({points[face[0]], points[face[k]], points[face[k + 1]]});
    };
    if (brep.has_mesh())
        add(brep.mesh());
    else
        for (const Mesh& fm : brep.face_meshes_q(true, 35.0, 0.05))
            add(fm);
    return out;
}

double winding(const std::vector<std::array<Point, 3>>& triangles, const Point& p) {
    double sum = 0.0;
    for (const auto& [a, b, c] : triangles) {
        const Vector x(a[0] - p[0], a[1] - p[1], a[2] - p[2]), y(b[0] - p[0], b[1] - p[1], b[2] - p[2]), z(c[0] - p[0], c[1] - p[1], c[2] - p[2]);
        const double lx = x.magnitude(), ly = y.magnitude(), lz = z.magnitude();
        const double numerator = x.dot(y.cross(z));
        const double denominator = lx * ly * lz + x.dot(y) * lz + y.dot(z) * lx + z.dot(x) * ly;
        sum += 2.0 * std::atan2(numerator, denominator);
    }
    return sum / (4.0 * std::numbers::pi);
}

double winding(const Mesh& mesh, const Point& p) {
    const auto [points, faces] = mesh.to_vertices_and_faces();
    std::vector<std::array<Point, 3>> triangles;
    for (const auto& face : faces)
        for (size_t k = 1; k + 1 < face.size(); ++k)
            triangles.push_back({points[face[0]], points[face[k]], points[face[k + 1]]});
    return winding(triangles, p);
}

std::vector<std::array<int, 2>> face_pairs(const BRep& brep, int edge, const std::vector<FaceUse>& uses) {
    const int n = static_cast<int>(uses.size());
    if (n <= 2)
        return std::vector<std::array<int, 2>>(std::min(n, 1), {0, n - 1});
    const Span c = edge_span(brep, edge);
    const Point p = c.at(0.5);
    Vector axis = c.curve->tangent_at(0.5 * (c.t0 + c.t1));
    axis.normalize_self();
    std::vector<std::pair<double, int>> around;
    Vector reference;
    for (int i = 0; i < n; ++i) {
        const auto& [oriented, use] = uses[i];
        const BRepFace& face = brep.m_faces[oriented.index];
        const Span pc = pcurve_span(brep, edge, oriented.index, use);
        const Surface& s = brep.m_surfaces[face.surface_index];
        Point uv;
        if (pc.curve)
            uv = pc.at(0.5);
        else {
            const auto [u, v] = s.closest_parameters(p);
            uv = Point(u, v, 0);
        }
        Vector normal = s.normal_at(uv[0], uv[1]);
        normal.normalize_self();
        if (oriented.orientation == BRepOrientation::Reversed)
            normal *= -1.0;
        const double sense = brep_compose(oriented.orientation, use) == BRepOrientation::Reversed ? -1.0 : 1.0;
        Vector inward = normal.cross(axis * sense);
        // GetApproxNormalToFaceOnEdge: the face is looked at a small way in from the edge, where faces tangent along it have parted.
        const Point on = s.point_at(uv[0], uv[1]), in = s.closest_point(on + inward * (1e-3 * c.at(0.0).distance(p)));
        if (in.distance(on) > 0.0)
            inward = Vector(in[0] - on[0], in[1] - on[1], in[2] - on[2]);
        if (i == 0)
            reference = inward;
        around.push_back({std::atan2(reference.cross(inward).dot(axis), reference.dot(inward)), i});
    }
    std::sort(around.begin(), around.end());
    // Around the edge, a face whose use runs against the edge closes the material with the next face counterclockwise that runs along it.
    const auto against = [&](int i) { return brep_compose(uses[around[i].second].face.orientation, uses[around[i].second].use) == BRepOrientation::Reversed; };
    std::vector<std::array<int, 2>> pairs;
    std::vector<bool> closed(n, false);
    for (int i = 0; i < n; ++i)
        for (int k = 1; k < n && against(i); ++k)
            if (const int next = (i + k) % n; !against(next) && !closed[next]) {
                closed[next] = true;
                pairs.push_back({around[i].second, around[next].second});
                break;
            }
    return pairs;
}

void build_solids(BRep& result, const std::vector<BRepRef>& faces, const std::vector<int>& sides) {
    const size_t n = faces.size();
    std::vector<int> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](int k) {
        while (parent[k] != k)
            k = parent[k] = parent[parent[k]];
        return k;
    };
    std::map<int, std::array<std::vector<std::pair<int, BRepOrientation>>, 2>> by_edge;
    for (size_t k = 0; k < n; ++k)
        for (const BRepRef& wire : result.m_faces[faces[k].index].wires)
            for (const BRepRef& use : result.m_wires[wire.index].edges)
                if (!result.m_edges[use.index].degenerated && use.orientation != BRepOrientation::Internal && use.orientation != BRepOrientation::External)
                    by_edge[use.index][sides.empty() ? 0 : sides[k]].push_back({static_cast<int>(k), use.orientation});
    for (auto& [edge, cuts] : by_edge) {
        // The two cuts of a symmetric difference only touch, unless a face of both was left out between them.
        if (cuts[0].size() % 2 || cuts[1].size() % 2) {
            cuts[0].insert(cuts[0].end(), cuts[1].begin(), cuts[1].end());
            cuts[1].clear();
        }
        for (const auto& cut : cuts) {
            std::vector<FaceUse> uses;
            for (const auto& [k, use] : cut)
                uses.push_back({faces[k], use});
            for (const auto& [first, second] : face_pairs(result, edge, uses))
                parent[root(cut[first].first)] = root(cut[second].first);
        }
    }
    std::map<int, std::vector<BRepRef>> shells;
    for (size_t k = 0; k < n; ++k)
        shells[root(static_cast<int>(k))].push_back(faces[k]);
    // IsHole: a shell inside another one bounds a cavity of the smallest shell around it.
    std::vector<std::vector<BRepRef>> list;
    std::vector<Box> boxes;
    for (auto& [unused, shell] : shells) {
        list.push_back(shell);
        Box box;
        for (const BRepRef& face : shell) {
            if (shells.size() == 1)
                break;
            for (const BRepRef& wire : result.m_faces[face.index].wires)
                for (const BRepRef& use : result.m_wires[wire.index].edges)
                    for (int v : {result.m_edges[use.index].start_vertex, result.m_edges[use.index].end_vertex})
                        box.add(result.m_vertices[v].point);
            // A round face has few vertices, or one: its surface over the box of its pcurves tells where it reaches.
            const Surface& s = result.m_surfaces[result.m_faces[face.index].surface_index];
            if (s.kind() == Surface::Kind::Plane)
                continue;
            if (s.kind() == Surface::Kind::Nurbs) {
                const NurbsSurface& ns = s.nurbs();
                for (int i = 0; i < ns.cv_count(0); ++i)
                    for (int j = 0; j < ns.cv_count(1); ++j)
                        box.add(ns.get_cv(i, j));
                continue;
            }
            const Region region = face_region(result, face.index, 1e-7);
            for (int i = 0; i <= 8 && !region.loops.empty(); ++i)
                for (int j = 0; j <= 8; ++j)
                    box.add(s.point_at(region.lo[0] + (region.hi[0] - region.lo[0]) * i / 8, region.lo[1] + (region.hi[1] - region.lo[1]) * j / 8));
        }
        boxes.push_back(box);
    }
    const auto size = [](const Box& b) { return (b.hi[0] - b.lo[0]) * (b.hi[1] - b.lo[1]) * (b.hi[2] - b.lo[2]); };
    const auto has_point = [](const Box& out, const Point& p, double pad = 1e-4) {
        for (int d = 0; d < 3; ++d)
            if (p[d] < out.lo[d] - pad || p[d] > out.hi[d] + pad)
                return false;
        return true;
    };
    // Only a closed shell bounds a cavity or holds one; its edges are used an even number of times (BRep_Tool::IsClosed), four where it touches itself.
    std::vector<bool> closed;
    for (const std::vector<BRepRef>& shell : list) {
        std::map<int, int> count;
        for (const BRepRef& face : shell)
            for (const BRepRef& wire : result.m_faces[face.index].wires)
                for (const BRepRef& use : result.m_wires[wire.index].edges)
                    if (!result.m_edges[use.index].degenerated && use.orientation != BRepOrientation::Internal && use.orientation != BRepOrientation::External)
                        ++count[use.index];
        closed.push_back(std::all_of(count.begin(), count.end(), [](const auto& c) { return c.second % 2 == 0; }));
    }
    // PerformAreas (IsHole): only a shell with negative signed volume bounds a cavity; an outer shell is a solid of its own.
    // A volume is asked only of a shell with a point in another closed shell's box, and of that shell: no other can be or hold a cavity.
    // It is the fast one where that is well clear of nothing against its faces' shares, and the exact one where two within a factor of two are compared.
    std::vector<double> vol(list.size(), 0.0);
    std::vector<bool> hole(list.size(), false);
    std::vector<int> measured(list.size(), 0);
    std::vector<std::optional<BRep>> parts(list.size());
    const auto measure = [&](size_t k, bool exact = false) {
        if (measured[k] > exact)
            return;
        if (!parts[k])
            parts[k] = subset(result, list[k]);
        const BRep& part = *parts[k];
        double gross = 0.0;
        const double fast = exact ? std::nan("") : brep_check::solid_volume(part, &gross);
        measured[k] = std::abs(fast) > 0.1 * gross ? 1 : 2;
        vol[k] = measured[k] == 1 ? fast : 0.0;
        try {
            // The first question is the sign, which a coarse volume may answer; where two are compared within a factor of two both are weighed exactly.
            if (bool rough = false; measured[k] == 2) {
                vol[k] = brep_measure::solid_volume(part, 0, 1e-2, exact ? nullptr : &rough);
                measured[k] = rough ? 1 : 2;
            }
        } catch (const std::exception&) {
        }
        hole[k] = std::isfinite(vol[k]) && vol[k] < 0.0;
    };
    const auto compared = [&](size_t a, size_t b) {
        if (2.0 * std::min(std::abs(vol[a]), std::abs(vol[b])) > std::max(std::abs(vol[a]), std::abs(vol[b])))
            measure(a, true), measure(b, true);
    };
    std::vector<int> around(list.size(), -1);
    std::vector<std::optional<std::vector<std::array<Point, 3>>>> meshes(list.size());
    std::vector<std::optional<brep_classify::Solid>> solids(list.size());
    for (size_t h = 0; h < list.size() && list.size() > 1; ++h) {
        if (!closed[h])
            continue;
        // A point the classifier cannot decide is no answer: the next face's is tried before the mesh; one on the other shell is not inside it.
        std::vector<Point> samples;
        for (size_t i = 0; i < list[h].size() && samples.size() < 4; ++i) {
            Point uv;
            const Region region = face_region(result, list[h][i].index, 1e-7);
            const Surface& s = result.m_surfaces[result.m_faces[list[h][i].index].surface_index];
            if (region.interior(uv))
                samples.push_back(s.point_at(uv[0], uv[1]));
            // A shell of few faces is asked at more places: the first may be where it touches the shell around it.
            for (const auto& [u, v] : {std::pair{0.37, 0.63}, std::pair{0.63, 0.31}, std::pair{0.23, 0.77}})
                if (const Point q(region.lo[0] + u * (region.hi[0] - region.lo[0]), region.lo[1] + v * (region.hi[1] - region.lo[1]), 0); samples.size() < 4 && list[h].size() < 4 && region.state(q) == 1)
                    samples.push_back(s.point_at(q[0], q[1]));
        }
        const auto enclose_metric = [&](size_t o) { return (std::isfinite(vol[o]) && vol[o] > 0.0) ? vol[o] : size(boxes[o]); };
        for (size_t o = 0; o < list.size() && !samples.empty(); ++o) {
            if (o == h || !closed[o] || !has_point(boxes[o], samples[0]))
                continue;
            measure(h);
            if (!hole[h])
                break;
            measure(o);
            compared(o, h);
            if (!hole[h])
                break;
            if (hole[o])
                continue;
            if (std::isfinite(vol[o]) && std::isfinite(vol[h]) && vol[o] < (1.0 - 1e-6) * std::abs(vol[h]))
                continue;
            if (around[h] >= 0)
                compared(o, static_cast<size_t>(around[h]));
            if (around[h] >= 0 && enclose_metric(o) >= enclose_metric(static_cast<size_t>(around[h])))
                continue;
            if (!parts[o])
                parts[o] = subset(result, list[o]);
            const BRep& part = *parts[o];
            brep_classify::State state = brep_classify::State::Unknown;
            for (size_t i = 0; i < samples.size() && state != brep_classify::State::Inside && state != brep_classify::State::Outside; ++i)
                try {
                    if (!solids[o])
                        solids[o].emplace(part, 1e-7, true);
                    state = brep_classify::point(*solids[o], samples[i], 1e-7);
                } catch (const std::exception&) {
                }
            if (state == brep_classify::State::Unknown)
                try {
                    if (!meshes[o])
                        meshes[o] = winding_triangles(part);
                    state = std::abs(winding(*meshes[o], samples[0])) > 0.5 ? brep_classify::State::Inside : brep_classify::State::Outside;
                } catch (const std::exception&) {
                }
            if (state == brep_classify::State::Inside)
                around[h] = static_cast<int>(o);
        }
    }
    std::vector<std::vector<BRepRef>> outer;
    std::vector<std::vector<int>> inner;
    std::vector<int> slot(list.size(), -1);
    for (size_t k = 0; k < list.size(); ++k)
        if (!hole[k] || around[k] < 0) {
            slot[k] = static_cast<int>(outer.size());
            outer.push_back(list[k]);
            inner.push_back({});
        }
    std::vector<std::vector<BRepRef>> holes;
    for (size_t k = 0; k < list.size(); ++k)
        if (slot[k] < 0) {
            inner[slot[around[k]]].push_back(static_cast<int>(holes.size()));
            holes.push_back(list[k]);
        }
    for (size_t o = 0; o < outer.size(); ++o) {
        std::vector<BRepRef> solid{{result.add_shell(outer[o]), BRepOrientation::Forward}};
        for (int h : inner[o])
            solid.push_back({result.add_shell(holes[h]), BRepOrientation::Forward});
        result.add_solid(solid);
    }
}

}
