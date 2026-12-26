#include "brep_sew.h"
#include "brep_check.h"
#include "brep_make.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_sew {

namespace {

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;

/// Throw std::runtime_error with why when condition ok is false.
void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Map or copy vertex i from source BRep from into destination BRep b.
int map_sew_vertex(
    BRep& b,
    const BRep& from,
    std::map<int, int>& vertices,
    int i
) {
    if (!vertices.count(i))
        vertices[i] = b.add_vertex(from.m_vertices[i].point, from.m_vertices[i].tolerance);

    return vertices[i];
}

/// Append all or chosen faces of from into b with their referenced geometry, omitting shells.
void append(BRep& b, const BRep& from, const std::vector<int>* chosen = nullptr) {
    std::map<int, int> surfaces;
    std::map<int, int> vertices;
    std::map<int, int> edges;
    std::vector<int> all(static_cast<size_t>(from.face_count()));
    std::iota(all.begin(), all.end(), 0);

    const std::vector<int>* selected = &all;
    if (chosen != nullptr)
        selected = chosen;

    for (int f : *selected) {
        const BRepFace& face = from.m_faces.at(static_cast<size_t>(f));
        if (!surfaces.count(face.surface_index))
            surfaces[face.surface_index] = b.add_surface(from.m_surfaces[face.surface_index]);
        const int si = surfaces[face.surface_index];

        std::vector<BRepRef> wires;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : from.m_wires[w.index].edges) {
                const BRepEdge& e = from.m_edges[r.index];
                if (!edges.count(r.index)) {
                    int c3d = -1;
                    if (!e.degenerated)
                        c3d = b.add_curve_3d(from.m_curves_3d[e.curve_3d_index]);
                    const int v_start = map_sew_vertex(
                        b,
                        from,
                        vertices,
                        e.start_vertex
                    );
                    const int v_end = map_sew_vertex(
                        b,
                        from,
                        vertices,
                        e.end_vertex
                    );
                    edges[r.index] = b.add_edge(
                        c3d,
                        v_start,
                        v_end,
                        e.tolerance,
                        e.range
                    );
                }

                for (const BRepCurveOnSurface& pc : e.pcurves) {
                    if (pc.surface_index == face.surface_index) {
                        const int c2d_1 = b.add_curve_2d(from.m_curves_2d[pc.curve_2d_index]);
                        int c2d_2 = -1;
                        if (pc.curve_2d_index_2 >= 0)
                            c2d_2 = b.add_curve_2d(from.m_curves_2d[pc.curve_2d_index_2]);
                        b.add_pcurve(
                            edges[r.index],
                            si,
                            c2d_1,
                            c2d_2,
                            pc.range,
                            pc.range_2
                        );
                    }
                }
                refs.push_back({edges[r.index], r.orientation});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }
        b.add_face(si, wires, face.tolerance);
    }
}

/// Evaluate curve at normalized domain fraction f in [0, 1].
Point side_point_at(const NurbsCurve& curve, double f) {
    const std::pair<double, double> dom = curve.domain();
    return curve.point_at(dom.first + (dom.second - dom.first) * f);
}

/// Return true when non-pole boundary iso-curves i and j coincide across 9 uniform samples.
bool sides_coincide(
    const std::array<NurbsCurve, 4>& side,
    const std::array<bool, 4>& point,
    int i,
    int j,
    double tolerance
) {
    bool alike = !point[static_cast<size_t>(i)] && !point[static_cast<size_t>(j)];
    for (int k = 0; k <= 8; ++k) {
        const Point pi = side_point_at(side[static_cast<size_t>(i)], k / 8.0);
        const Point pj = side_point_at(side[static_cast<size_t>(j)], k / 8.0);
        alike = alike && pi.distance(pj) <= tolerance;
    }

    return alike;
}

/// Return true when every surface referenced by edge e's pcurves is planar.
bool all_pcurves_planar(const BRep& all, int e) {
    for (const BRepCurveOnSurface& pc : all.m_edges[e].pcurves) {
        if (all.m_surfaces[pc.surface_index].kind() != Surface::Kind::Plane)
            return false;
    }

    return true;
}

/// Guess callback mapping kept world parameter t onto dropped pcurve old linearly.
struct RemappedPcurveGuess {
    const Curve2d* old_curve = nullptr; // Original 2D pcurve on the dropped edge.
    double w0 = 0.0; // Kept world curve start parameter.
    double w1 = 1.0; // Kept world curve end parameter.
    double o0 = 0.0; // Dropped 2D pcurve start parameter.
    double o1 = 1.0; // Dropped 2D pcurve end parameter.
    int way = 0; // 0 for same orientation, 1 for reversed orientation.

    /// Evaluate mapped UV guess on old_curve corresponding to world parameter t.
    Point operator()(double t) const {
        const double f = (t - w0) / (w1 - w0);
        double param = o0 + (o1 - o0) * f;
        if (way != 0)
            param = o1 - (o1 - o0) * f;
        return old_curve->point_at(param);
    }
};

/// Merge vertices within tolerance and remap all edge endpoint vertex indices in place.
void merge_sew_vertices(BRep& all, double tolerance) {
    const int nv = all.vertex_count();
    std::vector<int> vertex(static_cast<size_t>(nv));
    for (int i = 0; i < nv; ++i) {
        vertex[static_cast<size_t>(i)] = i;
        for (int k = 0; k < i && vertex[static_cast<size_t>(i)] == i; ++k) {
            if (vertex[static_cast<size_t>(k)] == k) {
                const Point& pk = all.m_vertices[k].point;
                const Point& pi = all.m_vertices[i].point;
                if (pk.distance(pi) <= tolerance)
                    vertex[static_cast<size_t>(i)] = k;
            }
        }
    }

    for (BRepEdge& e : all.m_edges) {
        e.start_vertex = vertex[static_cast<size_t>(e.start_vertex)];
        e.end_vertex = vertex[static_cast<size_t>(e.end_vertex)];
    }
}

/// Reparameterize all pcurves on dropped edge drop onto kept edge keep's 3D curve domain.
void reparameterize_dropped_pcurves(
    BRep& all,
    int keep,
    int drop,
    int way,
    bool alike,
    double tolerance
) {
    const Curve world = all.edge_curve(keep);
    const std::pair<double, double> wdom = world.domain();
    for (BRepCurveOnSurface& pc : all.m_edges[drop].pcurves) {
        const Surface& s = all.m_surfaces[pc.surface_index];
        int slot_count = 1;
        if (pc.curve_2d_index_2 >= 0)
            slot_count = 2;

        for (int second = 0; second < slot_count; ++second) {
            Curve2d old = all.pcurve(pc, second != 0);
            Curve2d made;
            if (alike) {
                made = old;
                if (way == 1)
                    made.reverse();
            } else if (s.kind() == Surface::Kind::Plane) {
                made = plane_pcurve(s, world);
            } else {
                const std::pair<double, double> odom = old.domain();
                double deviation = 0.0;
                const RemappedPcurveGuess guess{
                    &old,
                    wdom.first,
                    wdom.second,
                    odom.first,
                    odom.second,
                    way,
                };
                made = true_pcurve(
                    s,
                    world,
                    guess,
                    deviation
                );
                require(deviation <= tolerance, "Two edges to sew lie apart on a face");
            }

            const int new_c2d = all.add_curve_2d(made);
            if (second != 0) {
                pc.curve_2d_index_2 = new_c2d;
                pc.range_2 = {0.0, 0.0};
            } else {
                pc.curve_2d_index = new_c2d;
                pc.range = {0.0, 0.0};
            }
        }

        if (way == 1 && pc.curve_2d_index_2 >= 0)
            std::swap(pc.curve_2d_index, pc.curve_2d_index_2);
    }
}

/// Identify coincident edges sharing endpoints and reparameterize dropped pcurves onto kept edges.
void merge_coincident_edges(
    BRep& all,
    double tolerance,
    std::vector<int>& kept,
    std::vector<bool>& against
) {
    const int ne = all.edge_count();
    kept.resize(static_cast<size_t>(ne));
    against.assign(static_cast<size_t>(ne), false);

    for (int j = 0; j < ne; ++j) {
        kept[static_cast<size_t>(j)] = j;
        const BRepEdge& ej = all.m_edges[j];
        if (ej.degenerated)
            continue;

        const Curve cj = all.edge_curve(j);
        const std::pair<double, double> sdom = cj.domain();
        const double s0 = sdom.first;
        const double s1 = sdom.second;

        for (int i = 0; i < j && kept[static_cast<size_t>(j)] == j; ++i) {
            const BRepEdge& ei = all.m_edges[i];
            if (kept[static_cast<size_t>(i)] != i || ei.degenerated)
                continue;

            const bool along =
                ei.start_vertex == ej.start_vertex && ei.end_vertex == ej.end_vertex;
            const bool back =
                ei.start_vertex == ej.end_vertex && ei.end_vertex == ej.start_vertex;
            if (!along && !back)
                continue;

            const Curve ci = all.edge_curve(i);
            const std::pair<double, double> tdom = ci.domain();
            const double t0 = tdom.first;
            const double t1 = tdom.second;

            for (int way = 0; way < 2; ++way) {
                if (way == 0 && !along)
                    continue;
                if (way != 0 && !back)
                    continue;

                bool alike = true;
                bool on = true;
                double ahead = 0.0;
                for (double f : {0.21, 0.5, 0.83}) {
                    const double s = s0 + (s1 - s0) * f;
                    const Point p = cj.point_at(s);
                    double t_prop = t0 + (t1 - t0) * f;
                    if (way != 0)
                        t_prop = t1 - (t1 - t0) * f;
                    alike = alike && p.distance(ci.point_at(t_prop)) <= tolerance;

                    const double t = std::clamp(ci.closest_parameter(p), t0, t1);
                    on = on && p.distance(ci.point_at(t)) <= tolerance;
                    ahead += cj.tangent_at(s).dot(ci.tangent_at(t));
                }

                if (!alike && !(on && (ahead > 0.0) == (way == 0)))
                    continue;

                const bool swap_keep =
                    !alike && !all_pcurves_planar(all, j) && all_pcurves_planar(all, i);
                int keep = i;
                int drop = j;
                if (swap_keep) {
                    keep = j;
                    drop = i;
                }

                kept[static_cast<size_t>(drop)] = keep;
                against[static_cast<size_t>(drop)] = way == 1;
                reparameterize_dropped_pcurves(
                    all,
                    keep,
                    drop,
                    way,
                    alike,
                    tolerance
                );
                break;
            }
        }
    }
}

/// Rebuild compact BRep referencing only kept vertices and edges while recording edge-face uses.
BRep rebuild_sewn_brep(
    const BRep& all,
    const std::vector<int>& kept,
    const std::vector<bool>& against,
    std::vector<std::vector<std::pair<int, BRepOrientation>>>& uses
) {
    const int nf = all.face_count();
    BRep b;
    b.name = "solid";
    std::map<int, int> vertices;
    std::map<int, int> edges;

    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = all.m_faces[f];
        const int si = b.add_surface(all.m_surfaces[face.surface_index]);
        std::vector<BRepRef> wires;
        std::map<int, std::array<int, 2>> slots;

        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : all.m_wires[w.index].edges) {
                const int keep = kept[static_cast<size_t>(r.index)];
                const BRepEdge& e = all.m_edges[keep];
                for (int v : {e.start_vertex, e.end_vertex}) {
                    if (!vertices.count(v)) {
                        const BRepVertex& src_v = all.m_vertices[v];
                        vertices[v] = b.add_vertex(src_v.point, src_v.tolerance);
                    }
                }

                if (!edges.count(keep)) {
                    int c3d = -1;
                    if (!e.degenerated)
                        c3d = b.add_curve_3d(all.m_curves_3d[e.curve_3d_index]);
                    edges[keep] = b.add_edge(
                        c3d,
                        vertices[e.start_vertex],
                        vertices[e.end_vertex],
                        e.tolerance,
                        e.range
                    );
                    uses.emplace_back();
                }

                BRepOrientation o = r.orientation;
                if (against[static_cast<size_t>(r.index)])
                    o = brep_reverse(r.orientation);
                const BRepOrientation in_face = brep_compose(w.orientation, o);

                for (const BRepCurveOnSurface& pc : all.m_edges[r.index].pcurves) {
                    if (pc.surface_index == face.surface_index) {
                        const bool second = pc.curve_2d_index_2 >= 0 && in_face == R;
                        size_t slot_idx = 1;
                        if (in_face == F)
                            slot_idx = 0;
                        const std::array<int, 2> empty_pair{-1, -1};
                        std::array<int, 2>& pair_slot =
                            slots.try_emplace(edges[keep], empty_pair).first->second;
                        pair_slot[slot_idx] = b.add_curve_2d(all.pcurve(pc, second));
                    }
                }

                uses[static_cast<size_t>(edges[keep])].push_back({f, in_face});
                refs.push_back({edges[keep], o});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }

        for (const std::pair<const int, std::array<int, 2>>& entry : slots) {
            const int edge = entry.first;
            const std::array<int, 2>& slot = entry.second;
            if (slot[0] >= 0 && slot[1] >= 0) {
                b.add_pcurve(
                    edge,
                    si,
                    slot[0],
                    slot[1]
                );
            } else {
                b.add_pcurve(edge, si, std::max(slot[0], slot[1]));
            }
        }
        b.add_face(si, wires, face.tolerance);
    }

    return b;
}

/// Propagate consistent face orientations by BFS across manifold 2-use sewn edges.
std::vector<int> orient_sewn_faces(
    const BRep& b,
    int nf,
    const std::vector<std::vector<std::pair<int, BRepOrientation>>>& uses
) {
    std::vector<int> turn(static_cast<size_t>(nf), 0);
    std::vector<int> queue{0};
    turn[0] = 1;

    for (size_t q = 0; q < queue.size(); ++q) {
        for (size_t e = 0; e < uses.size(); ++e) {
            if (b.m_edges[e].degenerated)
                continue;
            if (uses[e].size() < 2)
                require(false, "The sewn faces leave an edge open");
            if (uses[e].size() > 2)
                require(false, "More than two sewn faces share an edge");

            for (int k = 0; k < 2; ++k) {
                const int f = uses[e][static_cast<size_t>(k)].first;
                const BRepOrientation o = uses[e][static_cast<size_t>(k)].second;
                const int g = uses[e][static_cast<size_t>(1 - k)].first;
                const BRepOrientation p = uses[e][static_cast<size_t>(1 - k)].second;
                if (f != queue[q] || g == f)
                    continue;

                int wanted = turn[static_cast<size_t>(f)];
                if (o == p)
                    wanted = -turn[static_cast<size_t>(f)];
                const bool consistent =
                    turn[static_cast<size_t>(g)] == 0 || turn[static_cast<size_t>(g)] == wanted;
                require(consistent, "The sewn faces cannot be turned to agree");
                if (turn[static_cast<size_t>(g)] == 0) {
                    turn[static_cast<size_t>(g)] = wanted;
                    queue.push_back(g);
                }
            }
        }
    }

    require(static_cast<int>(queue.size()) == nf, "The sewn faces fall into more than one piece");
    return turn;
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════════
// Sewing
// ═══════════════════════════════════════════════════════════════════════════

/// Build a single-face BRep over the full domain of surface with pole and seam detection.
BRep face(const NurbsSurface& surface, double tolerance) {
    require(surface.is_valid(), "A face needs a valid surface");
    return face(
        surface,
        surface.domain(0),
        surface.domain(1),
        tolerance
    );
}

/// Build a single-face BRep trimmed to UV rectangle [us.first, us.second] x [vs.first, vs.second].
BRep face(
    const NurbsSurface& surface,
    std::pair<double, double> us,
    std::pair<double, double> vs,
    double tolerance
) {
    require(surface.is_valid(), "A face needs a valid surface");
    const double u0 = us.first;
    const double u1 = us.second;
    const double v0 = vs.first;
    const double v1 = vs.second;
    const std::pair<double, double> u_dom = surface.domain(0);
    const std::pair<double, double> v_dom = surface.domain(1);
    const bool in_domain =
        u0 < u1 &&
        v0 < v1 &&
        u0 >= u_dom.first &&
        u1 <= u_dom.second &&
        v0 >= v_dom.first &&
        v1 <= v_dom.second;
    require(in_domain, "The part of the surface a face takes lies in its domain");

    const std::array<Point, 4> uv{
        Point(u0, v0, 0.0),
        Point(u1, v0, 0.0),
        Point(u1, v1, 0.0),
        Point(u0, v1, 0.0),
    };
    const std::array<double, 4> fixed{v0, u1, v1, u0};
    std::array<NurbsCurve, 4> side;
    std::array<bool, 4> point{};

    for (int i = 0; i < 4; ++i) {
        const size_t idx = static_cast<size_t>(i);
        side[idx] = surface.iso_curve(i % 2, fixed[idx]);
        double trim_lo = u0;
        double trim_hi = u1;
        if (i % 2 != 0) {
            trim_lo = v0;
            trim_hi = v1;
        }
        require(side[idx].trim(trim_lo, trim_hi), "Failed to trim surface boundary iso-curve");

        point[idx] = true;
        const Point start_pt = side_point_at(side[idx], 0.0);
        for (int k = 1; k <= 8; ++k) {
            const double dist = side_point_at(side[idx], k / 8.0).distance(start_pt);
            point[idx] = point[idx] && dist <= tolerance;
        }
    }

    BRep b;
    b.name = "face";
    const int si = b.add_surface(Surface(surface));
    std::array<int, 4> corner{};
    std::array<int, 4> edge{};
    for (int i = 0; i < 4; ++i) {
        const size_t idx = static_cast<size_t>(i);
        const Point p = surface.point_at(uv[idx][0], uv[idx][1]);
        corner[idx] = -1;
        for (int k = 0; k < i && corner[idx] < 0; ++k) {
            const size_t kidx = static_cast<size_t>(k);
            if (b.m_vertices[corner[kidx]].point.distance(p) <= tolerance)
                corner[idx] = corner[kidx];
        }
        if (corner[idx] < 0)
            corner[idx] = b.add_vertex(p);
    }

    std::vector<brep_make::Use> loop;
    for (int i = 0; i < 4; ++i) {
        const size_t idx = static_cast<size_t>(i);
        int from = (i + 1) % 4;
        int to = i;
        BRepOrientation orient = R;
        if (i < 2) {
            from = i;
            to = i + 1;
            orient = F;
        }

        const bool is_seam = i >= 2 && sides_coincide(
            side,
            point,
            i,
            i - 2,
            tolerance
        );
        if (is_seam) {
            edge[idx] = edge[static_cast<size_t>(i - 2)];
        } else {
            int c3d = -1;
            if (!point[idx])
                c3d = b.add_curve_3d(side[idx]);
            edge[idx] = b.add_edge(
                c3d,
                corner[static_cast<size_t>(from)],
                corner[static_cast<size_t>(to)]
            );
        }
        loop.push_back({edge[idx], orient, uv[idx], uv[static_cast<size_t>((i + 1) % 4)], true});
    }

    b.add_shell({brep_make::face(
        b,
        si,
        {loop},
        tolerance
    )});
    brep_make::checked(b, "The face");
    return b;
}

/// Extract the chosen face indices of brep into a standalone open sheet BRep.
BRep faces(const BRep& brep, const std::vector<int>& chosen) {
    BRep b;
    b.name = "faces";
    append(b, brep, &chosen);

    std::vector<BRepRef> refs;
    for (size_t i = 0; i < chosen.size(); ++i)
        refs.push_back({static_cast<int>(i), brep.face_orientation(chosen[i])});
    b.add_shell(refs);
    return b;
}

/// Sew open sheet BReps into an outward-oriented closed manifold solid within tolerance.
BRep solid(const std::vector<BRep>& sheets, double tolerance) {
    BRep all;
    for (const BRep& sheet : sheets)
        append(all, sheet);

    const int nf = all.face_count();
    require(nf > 0, "Nothing to sew");

    merge_sew_vertices(all, tolerance);

    std::vector<int> kept;
    std::vector<bool> against;
    merge_coincident_edges(
        all,
        tolerance,
        kept,
        against
    );

    std::vector<std::vector<std::pair<int, BRepOrientation>>> uses;
    BRep b = rebuild_sewn_brep(
        all,
        kept,
        against,
        uses
    );
    const std::vector<int> turn = orient_sewn_faces(b, nf, uses);

    b.update_tolerances();
    brep_check::Report report;
    for (int flip : {1, -1}) {
        std::vector<BRepRef> refs;
        for (int f = 0; f < nf; ++f) {
            BRepOrientation orient = R;
            if (turn[static_cast<size_t>(f)] * flip > 0)
                orient = F;
            refs.push_back({f, orient});
        }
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

} // namespace laika_cpp::brep_sew
