#include "bop.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_sweep_char.h"
#include "brep_sweep_contour.h"
#include "curve_surface_intersection.h"
#include "intersection_analytic.h"
#include "nurbs_hermite.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

namespace laika_cpp::brep_sweep {

/// Revolves a 2D sheet `profile` around `(origin, axis)` by `angle` without end-turn merging.
BRep revolve_turn(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance
);

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Boolean helpers and leading-face classification
// ═══════════════════════════════════════════════════════════════════════════

/// Throws `std::runtime_error(why)` when `ok` is false.
void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Applies Boolean `operation` to `a` and `b` with `fuzzy` tolerance and validates success.
BRep combined(
    const BRep& a,
    const BRep& b,
    bop::Operation operation,
    std::string_view what,
    double fuzzy = 0.0
) {
    bop::Report report;
    BRep result = bop::apply(
        a,
        b,
        operation,
        fuzzy,
        &report
    );
    require(report.failure.empty(), std::string(what) + ": " + report.failure);
    return result;
}

/// Planar (`radius == 0`) or cylindrical (`radius > 0`) contact cut locus for `through`.
struct Cut {
    Point origin;         // Point on plane or cylinder axis
    Vector normal;        // Unit plane normal or cylinder axis direction
    double radius = 0.0;  // Cylinder radius, or zero for a planar cut
};

/// Builds a unit vector perpendicular to `z`.
Vector perp_unit_vector(const Vector& z) {
    Vector seed(0, 1, 0);
    if (std::abs(z[0]) < 0.9)
        seed = Vector(1, 0, 0);
    return seed.cross(z).normalized();
}

/// Updates `least` and `most` normal-along-velocity cosines at `(u, v)` on surface `s`.
void sample_face_lead_uv(
    const Surface& s,
    double out,
    const std::function<Vector(const Point&)>& velocity,
    double u,
    double v,
    double& least,
    double& most
) {
    const Vector vel = velocity(s.point_at(u, v));
    if (vel.magnitude() < 1e-12)
        return;
    const double d = s.normal_at(u, v).dot(vel) * out / vel.magnitude();
    least = std::min(least, d);
    most = std::max(most, d);
}

/// Unwraps triangle vertex parameters `uvs` on `s` around poles and periodic seams.
void unwrap_triangle_lead_uvs(
    const Surface& s,
    const std::vector<Point>& points,
    const std::vector<size_t>& t,
    double pu,
    double pv,
    bool v0_pole,
    bool v1_pole,
    const Point& pole_v0,
    const Point& pole_v1,
    std::vector<std::pair<double, double>>& uvs
) {
    const bool quadric_pole =
        s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Cone;
    std::vector<bool> polar(t.size(), false);
    int ref = -1;
    for (size_t k = 0; k < t.size(); ++k) {
        uvs[k] = s.closest_parameters(points[t[k]]);
        if (quadric_pole) {
            const Vector d = points[t[k]] - s.origin();
            polar[k] = (d - s.z() * d.dot(s.z())).magnitude() <= 1e-7;
        } else {
            const bool at_v0 = v0_pole && points[t[k]].distance(pole_v0) <= 1e-6;
            const bool at_v1 = v1_pole && points[t[k]].distance(pole_v1) <= 1e-6;
            polar[k] = at_v0 || at_v1;
        }
        if (!polar[k] && ref < 0)
            ref = static_cast<int>(k);
    }
    if (ref < 0)
        return;
    for (size_t k = 0; k < t.size(); ++k) {
        if (polar[k])
            uvs[k].first = uvs[ref].first;
        else if (pu > 0.0)
            uvs[k].first = uvs[ref].first + std::remainder(uvs[k].first - uvs[ref].first, pu);
        if (pv > 0.0)
            uvs[k].second = uvs[ref].second + std::remainder(uvs[k].second - uvs[ref].second, pv);
    }
}

/// Computes effective `(pu, pv)` periods and `(v0_pole, v1_pole)` flags on surface `s`.
void inspect_surface_periods_and_poles(
    const Surface& s,
    double& pu,
    double& pv,
    bool& v0_pole,
    bool& v1_pole,
    Point& pole_v0,
    Point& pole_v1
) {
    const std::pair<double, double> dom_u = s.domain(0);
    const std::pair<double, double> dom_v = s.domain(1);
    const double u0 = dom_u.first;
    const double u1 = dom_u.second;
    const double v0 = dom_v.first;
    const double v1 = dom_v.second;
    const double u_mid = 0.5 * (u0 + u1);
    const double v_mid = 0.5 * (v0 + v1);
    pu = s.period(0);
    pv = s.period(1);
    if (pu == 0.0 && s.kind() == Surface::Kind::Nurbs) {
        if (s.point_at(u0, v_mid).distance(s.point_at(u1, v_mid)) <= 1e-7)
            pu = u1 - u0;
    }
    if (pv == 0.0 && s.kind() == Surface::Kind::Nurbs) {
        if (s.point_at(u_mid, v0).distance(s.point_at(u_mid, v1)) <= 1e-7)
            pv = v1 - v0;
    }
    pole_v0 = s.point_at(u0, v0);
    pole_v1 = s.point_at(u0, v1);
    v0_pole = s.kind() == Surface::Kind::Nurbs && pole_v0.distance(s.point_at(u_mid, v0)) <= 1e-7;
    v1_pole = s.kind() == Surface::Kind::Nurbs && pole_v1.distance(s.point_at(u_mid, v1)) <= 1e-7;
}

/// Samples centroid and near-corner lead cosines over one unwrapped UV triangle `uvs`.
void sample_triangle_lead(
    const Surface& s,
    double out,
    const std::function<Vector(const Point&)>& velocity,
    const std::vector<std::pair<double, double>>& uvs,
    double& least,
    double& most
) {
    double um = 0.0;
    double vm = 0.0;
    for (const std::pair<double, double>& uv : uvs) {
        um += uv.first / uvs.size();
        vm += uv.second / uvs.size();
    }
    sample_face_lead_uv(
        s,
        out,
        velocity,
        um,
        vm,
        least,
        most
    );
    for (const std::pair<double, double>& uv : uvs)
        sample_face_lead_uv(
            s,
            out,
            velocity,
            0.05 * um + 0.95 * uv.first,
            0.05 * vm + 0.95 * uv.second,
            least,
            most
        );
}

/// Returns the minimum and maximum cosine of outward face normal against `velocity` over `mesh`.
std::pair<double, double> lead(
    const BRep& b,
    int f,
    const Mesh& mesh,
    const std::function<Vector(const Point&)>& velocity
) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    double out = -1.0;
    if (b.face_orientation(f) == BRepOrientation::Forward)
        out = 1.0;
    double pu = 0.0;
    double pv = 0.0;
    bool v0_pole = false;
    bool v1_pole = false;
    Point pole_v0;
    Point pole_v1;
    inspect_surface_periods_and_poles(
        s,
        pu,
        pv,
        v0_pole,
        v1_pole,
        pole_v0,
        pole_v1
    );
    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
        mesh.to_vertices_and_faces();
    double least = 1.0;
    double most = -1.0;
    for (const std::vector<size_t>& t : vf.second) {
        if (t.empty())
            continue;
        std::vector<std::pair<double, double>> uvs(t.size());
        unwrap_triangle_lead_uvs(
            s,
            vf.first,
            t,
            pu,
            pv,
            v0_pole,
            v1_pole,
            pole_v0,
            pole_v1,
            uvs
        );
        sample_triangle_lead(
            s,
            out,
            velocity,
            uvs,
            least,
            most
        );
    }
    return {least, most};
}

// ═══════════════════════════════════════════════════════════════════════════
// Contact cutting and leading-sheet sweep assembly (`through`)
// ═══════════════════════════════════════════════════════════════════════════

/// Tests whether two normalized `Cut` records represent the same plane or cylinder within `size`.
bool same_contact_cut(const Cut& c, const Cut& cut, double size) {
    if ((c.radius > 0.0) != (cut.radius > 0.0) || c.normal.cross(cut.normal).magnitude() >= 1e-9)
        return false;
    if (cut.radius == 0.0)
        return std::abs((c.origin - cut.origin).dot(cut.normal)) < 1e-9 * size;
    const Vector d = c.origin - cut.origin;
    const double off = (d - cut.normal * d.dot(cut.normal)).magnitude();
    return std::abs(c.radius - cut.radius) < 1e-9 * size && off < 1e-9 * size;
}

/// Tests whether `solid` contains any `Surface::Kind::Revolution` face.
bool solid_has_revolution_face(const BRep& solid) {
    for (const BRepFace& bf : solid.m_faces) {
        if (solid.m_surfaces[bf.surface_index].kind() == Surface::Kind::Revolution)
            return true;
    }
    return false;
}

/// Callable single-span sheet sweep adapter for `through_contact` inside `through`.
struct SingleSpanSheetSweep {
    const std::function<std::vector<BRep>(const BRep&)>* sweep = nullptr; // Multi-span sweep fn

    /// Sweeps `sheet` and asserts it produces a single span BRep.
    BRep operator()(const BRep& sheet, double) const {
        const std::vector<BRep> swept = (*sweep)(sheet);
        require(swept.size() == 1, "A sheet of leading faces sweeps more than one span");
        return swept[0];
    }
};

/// Appends the major-radius cylindrical cut on a torus face spanning both inner and outer sides.
void maybe_add_torus_major_cut(
    const Surface& s,
    const Mesh& face_mesh,
    std::vector<Cut>& found
) {
    if (s.kind() != Surface::Kind::Torus || !(s.radius() > 0.0))
        return;
    for (const Cut& c : found) {
        if (c.radius > 0.0 || c.normal.cross(s.z()).magnitude() < 1e-9)
            return;
    }
    bool inner = false;
    bool outer = false;
    for (const Point& p : face_mesh.to_vertices_and_faces().first) {
        const Vector d = p - s.origin();
        const double r = (d - s.z() * d.dot(s.z())).magnitude();
        inner = inner || r < s.radius() - 1e-4 * s.minor();
        outer = outer || r > s.radius() + 1e-4 * s.minor();
    }
    if (inner && outer)
        found.push_back({s.origin(), s.z(), s.radius()});
}

/// Sews a multi-span swept chain into one closed solid by dropping internal cap faces.
BRep sew_span_chain(const std::vector<BRep>& spans, int nf, double sew_tol) {
    if (spans.size() == 1)
        return spans.front();
    std::vector<std::vector<int>> kept(spans.size());
    std::vector<std::pair<const BRep*, std::vector<int>>> items;
    for (size_t k = 0; k < spans.size(); ++k) {
        for (int f = 0; f < spans[k].face_count(); ++f) {
            const bool keep_start = (k == 0 && (f % 2 == 0));
            const bool keep_end = (k + 1 == spans.size() && (f % 2 == 1));
            if (f >= 2 * nf || keep_start || keep_end)
                kept[k].push_back(f);
        }
        items.push_back({&spans[k], std::move(kept[k])});
    }
    return contour_detail::sew_sheets_outward(std::move(items), sew_tol);
}

///Splits `solid` along `cuts` into disjoint half-space / cylinder sub-solids.
std::vector<BRep> split_solid_along_cuts(
    const BRep& solid,
    const std::vector<Cut>& cuts,
    const Point& low,
    const Point& high,
    double size,
    double fuzzy
) {
    std::vector<BRep> pieces{solid};
    const Point middle = low + (high - low) * 0.5;
    const double r = 2.0 * size;
    for (const Cut& cut : cuts) {
        const Vector z = cut.normal;
        const Vector x = perp_unit_vector(z);
        const Vector y = z.cross(x);
        BRep half;
        if (cut.radius > 0.0) {
            const Point o = cut.origin + z * (middle - cut.origin).dot(z);
            half = extrude(face({Curve::circle(
                o - z * r,
                x,
                y,
                cut.radius
            )}), z * (2.0 * r));
        } else {
            const Point o = middle - z * (middle - cut.origin).dot(z);
            const std::vector<Point> corners{
                o - x * r - y * r,
                o + x * r - y * r,
                o + x * r + y * r,
                o - x * r + y * r,
            };
            half = extrude(face(polygon(corners)), z * r);
        }
        std::vector<BRep> next;
        for (const BRep& piece : pieces) {
            for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Difference}) {
                BRep part = combined(
                    piece,
                    half,
                    op,
                    "A solid could not be cut along the contact of its motion",
                    fuzzy
                );
                if (part.face_count() > 0)
                    next.push_back(std::move(part));
            }
        }
        pieces = std::move(next);
    }
    return pieces;
}

/// State and helpers for assembling swept leading faces across cut sub-pieces in `through`.
struct ThroughAssembler {
    const BRep& solid;                                      // Original uncut solid
    const std::function<Vector(const Point&)>& velocity;    // Velocity field callback
    const std::function<std::vector<BRep>(const BRep&)>& sweep; // Leading-sheet sweep callback
    const std::vector<Cut>& cuts;                           // Normalized contact cut loci
    const std::vector<BRep>& pieces;                        // Cut sub-pieces of `solid`
    double size = 0.0;                                      // Solid bounding-box diagonal
    double fuzzy = 0.0;                                     // Boolean fuzzy tolerance
    bool for_screw = false;                                 // True when sweeping a screw motion
    bool shared = false;                                    // True if `solid` has a face on a cut

    /// Tests whether surface `s` lies on one of `cuts`.
    bool on_cut(const Surface& s) const {
        for (const Cut& c : cuts) {
            if (c.radius == 0.0) {
                if (s.kind() == Surface::Kind::Plane
                    && c.normal.cross(s.z()).magnitude() < 1e-9
                    && std::abs((s.origin() - c.origin).dot(c.normal)) < 1e-9 * size)
                    return true;
            } else {
                const Vector d = s.origin() - c.origin;
                const double off = (d - c.normal * d.dot(c.normal)).magnitude();
                if (s.kind() == Surface::Kind::Cylinder
                    && std::abs(s.radius() - c.radius) < 1e-7 * (1.0 + size)
                    && c.normal.cross(s.z()).magnitude() < 1e-9
                    && off < 1e-7 * (1.0 + size))
                    return true;
            }
        }
        return false;
    }

    /// Collects strictly leading exterior face indices of `piece`.
    std::vector<int> collect_leading_faces(
        const BRep& piece,
        const std::vector<Mesh>& pmeshes,
        bool& skipped_leading_cut
    ) const {
        constexpr double edge = 1e-6;
        std::vector<int> leading;
        for (int f = 0; f < piece.face_count(); ++f) {
            const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
                pmeshes[f].to_vertices_and_faces();
            if (vf.second.empty())
                continue;
            const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
            if (on_cut(s)) {
                const std::vector<size_t>& t = vf.second[vf.second.size() / 2];
                const Point p = vf.first[t[0]]
                    + ((vf.first[t[1]] - vf.first[t[0]]) + (vf.first[t[2]] - vf.first[t[0]]))
                        * (1.0 / 3.0);
                const std::pair<double, double> uv = s.closest_parameters(p);
                double ori = -1.0;
                if (piece.face_orientation(f) == BRepOrientation::Forward)
                    ori = 1.0;
                const Vector n = s.normal_at(uv.first, uv.second) * ori;
                const Point probe = s.point_at(uv.first, uv.second) + n * (1e-3 * size);
                if (!shared || bop::winding(solid.mesh(), probe) > 0.5) {
                    if (lead(
                        piece,
                        f,
                        pmeshes[f],
                        velocity
                    ).second > edge)
                        skipped_leading_cut = true;
                    continue;
                }
            }
            const std::pair<double, double> lm = lead(
                piece,
                f,
                pmeshes[f],
                velocity
            );
            if (lm.second <= edge)
                continue;
            require(
                lm.first >= -edge,
                "A face of the solid still leads its motion in part "
                "after it is cut along its contact"
            );
            if (lm.first <= edge && lm.second < 1e-3)
                continue;
            leading.push_back(f);
        }
        return leading;
    }

    /// Attempts direct outward sewing of trailing faces with `spans` for screw sweeps.
    bool try_direct_sew_screw_piece(
        const BRep& piece,
        const std::vector<int>& comp,
        const std::vector<BRep>& spans,
        BRep& part
    ) const {
        const int nf_comp = static_cast<int>(comp.size());
        for (const BRep& b_sp : spans) {
            if (b_sp.face_count() <= 2 * nf_comp)
                return false;
        }
        try {
            std::vector<bool> in_comp(piece.face_count(), false);
            for (int f : comp)
                in_comp[f] = true;
            std::vector<int> trailing;
            for (int f = 0; f < piece.face_count(); ++f) {
                if (!in_comp[f])
                    trailing.push_back(f);
            }
            double sew_tol = 1e-7;
            for (const BRepEdge& ed : piece.m_edges)
                sew_tol = std::max(sew_tol, ed.tolerance);
            std::vector<std::pair<const BRep*, std::vector<int>>> items{
                {&piece, std::move(trailing)},
            };
            std::vector<std::vector<int>> kept(spans.size());
            for (size_t k = 0; k < spans.size(); ++k) {
                for (int f = 0; f < spans[k].face_count(); ++f) {
                    if (f >= 2 * nf_comp || (k + 1 == spans.size() && (f % 2 == 1)))
                        kept[k].push_back(f);
                }
                items.push_back({&spans[k], std::move(kept[k])});
            }
            part = contour_detail::sew_sheets_outward(std::move(items), sew_tol);
            return true;
        } catch (const std::exception&) {
            return false;
        }
    }

    /// Unions `spans` (as a sewn chain for multi-span screw sweeps or one-by-one) into `target`.
    void union_spans_into(BRep& target, const std::vector<BRep>& spans, int nf_sheet) const {
        constexpr std::string_view err = "What a face sweeps could not be united with the solid";
        if (for_screw && spans.size() > 1) {
            double sew_tol = 1e-7;
            for (const BRepEdge& ed : spans[0].m_edges)
                sew_tol = std::max(sew_tol, ed.tolerance);
            const BRep chain = sew_span_chain(spans, nf_sheet, sew_tol);
            target = combined(
                target,
                chain,
                bop::Operation::Union,
                err,
                fuzzy
            );
            return;
        }
        for (const BRep& swept : spans)
            target = combined(
                target,
                swept,
                bop::Operation::Union,
                err,
                fuzzy
            );
    }

    /// Tests whether the boundary edges of face component `comp` form simple closed loops.
    bool component_has_manifold_boundary(const BRep& piece, const std::vector<int>& comp) const {
        std::vector<int> euses(piece.edge_count(), 0);
        std::vector<int> vdeg(piece.vertex_count(), 0);
        for (int f : comp) {
            for (const BRepRef& wr : piece.m_faces[f].wires) {
                for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                    if (!piece.m_edges[er.index].degenerated)
                        ++euses[er.index];
                }
            }
        }
        for (int e = 0; e < piece.edge_count(); ++e) {
            if (euses[e] == 1 && piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
                ++vdeg[piece.m_edges[e].start_vertex];
                ++vdeg[piece.m_edges[e].end_vertex];
            }
        }
        for (int d : vdeg) {
            if (d != 0 && d != 2)
                return false;
        }
        return true;
    }

    /// Partitions `leading` face indices of `piece` into edge-connected face components.
    std::vector<std::vector<int>> build_leading_components(
        const BRep& piece,
        const std::vector<int>& leading
    ) const {
        std::vector<std::vector<int>> by_edge(piece.edge_count());
        for (int f : leading) {
            for (const BRepRef& wr : piece.m_faces[f].wires) {
                for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                    if (!piece.m_edges[er.index].degenerated)
                        by_edge[er.index].push_back(f);
                }
            }
        }
        std::vector<bool> taken(piece.face_count(), false);
        std::vector<std::vector<int>> comps;
        for (int start_f : leading) {
            if (taken[start_f])
                continue;
            std::vector<int> comp{start_f};
            taken[start_f] = true;
            for (size_t q = 0; q < comp.size(); ++q) {
                for (const BRepRef& wr : piece.m_faces[comp[q]].wires) {
                    for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                        if (piece.m_edges[er.index].degenerated)
                            continue;
                        for (int nb : by_edge[er.index]) {
                            if (!taken[nb]) {
                                taken[nb] = true;
                                comp.push_back(nb);
                            }
                        }
                    }
                }
            }
            comps.push_back(std::move(comp));
        }
        return comps;
    }

    /// Sweeps all leading face components of `piece` and unites them into `part` or `result`.
    void process_piece(
        const BRep& piece,
        bool per_piece,
        BRep& result,
        bool& has_result
    ) const {
        BRep part;
        if (per_piece)
            part = piece;
        BRep* target = &result;
        if (per_piece)
            target = &part;
        const std::vector<Mesh> pmeshes = piece.face_meshes();
        bool skipped_leading_cut = false;
        const std::vector<int> leading =
            collect_leading_faces(piece, pmeshes, skipped_leading_cut);
        for (const std::vector<int>& comp : build_leading_components(piece, leading)) {
            if (component_has_manifold_boundary(piece, comp)) {
                const std::vector<BRep> spans = sweep(brep_sew::faces(piece, comp));
                const bool can_sew = per_piece && for_screw && !skipped_leading_cut
                    && comp.size() == leading.size()
                    && static_cast<int>(comp.size()) < piece.face_count()
                    && !spans.empty();
                if (can_sew && try_direct_sew_screw_piece(
                    piece,
                    comp,
                    spans,
                    part
                ))
                    continue;
                union_spans_into(*target, spans, static_cast<int>(comp.size()));
            } else {
                for (int f : comp) {
                    const std::vector<BRep> spans = sweep(brep_sew::faces(piece, {f}));
                    union_spans_into(*target, spans, 1);
                }
            }
        }
        if (per_piece) {
            if (has_result) {
                result = combined(
                    result,
                    part,
                    bop::Operation::Union,
                    "What a face sweeps could not be united with the solid",
                    fuzzy
                );
            } else {
                result = std::move(part);
            }
            has_result = true;
        }
    }

    /// Runs full swept-volume assembly across `pieces` either globally or per-piece.
    BRep assemble(bool per_piece) const {
        BRep result;
        if (!per_piece)
            result = solid;
        bool has_result = !per_piece;
        for (const BRep& piece : pieces)
            process_piece(
                piece,
                per_piece,
                result,
                has_result
            );
        brep_make::checked(result, "The swept solid");
        return result;
    }
};

/// Fallback handler when a mixed-lead face has no planar/cylindrical contact cuts.
BRep through_nonplanar_fallback(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double fuzzy,
    double extent,
    const std::function<BRep()>& whole,
    bool for_screw,
    const std::function<BRep(const BRep&)>& whole_turn_sweep
) {
    if (!solid_has_revolution_face(solid) && (static_cast<bool>(whole) || extent > 0.0)) {
        try {
            if (whole)
                return whole();
            return through_contact(
                solid,
                velocity,
                SingleSpanSheetSweep{&sweep},
                extent
            );
        } catch (const std::exception& e) {
            const std::string msg = e.what();
            const bool sinks = msg.find("sinks into the solid") != std::string::npos;
            const bool twice = msg.find("sweep a place twice") != std::string::npos;
            if (for_screw && (sinks || twice))
                throw;
            if (!whole && twice)
                throw;
        }
    }
    return contour_detail::through_contact(
        solid,
        velocity,
        sweep,
        fuzzy,
        1e-7,
        false,
        for_screw,
        whole_turn_sweep
    );
}

/// Validates and deduplicates `found` contact cuts into `cuts`.
void append_unique_contact_cuts(
    const std::vector<Cut>& found,
    double size,
    std::vector<Cut>& cuts
) {
    require(
        !found.empty(),
        "A face of the solid leads its motion in part, along a contact that is no plane"
    );
    for (Cut cut : found) {
        require(
            cut.normal.magnitude() > 1e-12,
            "A face of the solid leads its motion in part, along a contact that is no plane"
        );
        cut.normal = cut.normal.normalized();
        bool exists = false;
        for (const Cut& c : cuts) {
            if (same_contact_cut(c, cut, size))
                exists = true;
        }
        if (!exists)
            cuts.push_back(cut);
    }
}

/// Computes the mesh vertex bounding box `[low, high]` and returns its diagonal length.
double compute_mesh_bbox(const std::vector<Mesh>& meshes, Point& low, Point& high) {
    low = Point(1e300, 1e300, 1e300);
    high = Point(-1e300, -1e300, -1e300);
    for (const Mesh& mesh : meshes) {
        for (const Point& p : mesh.to_vertices_and_faces().first) {
            for (int i = 0; i < 3; ++i) {
                low[i] = std::min(low[i], p[i]);
                high[i] = std::max(high[i], p[i]);
            }
        }
    }
    return low.distance(high);
}

/// Computes the volume swept by `solid` under `velocity` by contact cutting and leading-face sweep.
BRep through(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<bool(const Surface&, std::vector<Cut>&)>& contact,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double fuzzy = 0.0,
    bool split_pieces = false,
    double extent = 0.0,
    const std::function<BRep()>& whole = {},
    bool for_screw = false,
    const std::function<BRep(const BRep&)>& whole_turn_sweep = nullptr
) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    constexpr double edge = 1e-6;
    const std::vector<Mesh> meshes = solid.face_meshes();
    Point low;
    Point high;
    const double size = compute_mesh_bbox(meshes, low, high);
    std::vector<Cut> cuts;
    for (int f = 0; f < solid.face_count(); ++f) {
        const std::pair<double, double> lm = lead(
            solid,
            f,
            meshes[f],
            velocity
        );
        if (lm.first >= -edge || lm.second <= edge)
            continue;
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        std::vector<Cut> found;
        if (!contact(s, found))
            return through_nonplanar_fallback(
                solid,
                velocity,
                sweep,
                fuzzy,
                extent,
                whole,
                for_screw,
                whole_turn_sweep
            );
        maybe_add_torus_major_cut(s, meshes[f], found);
        append_unique_contact_cuts(found, size, cuts);
    }
    const std::vector<BRep> pieces = split_solid_along_cuts(
        solid,
        cuts,
        low,
        high,
        size,
        fuzzy
    );
    ThroughAssembler runner{solid, velocity, sweep, cuts, pieces, size, fuzzy, for_screw, false};
    for (const BRepFace& f : solid.m_faces)
        runner.shared = runner.shared || runner.on_cut(solid.m_surfaces[f.surface_index]);
    if (!split_pieces) {
        try {
            return runner.assemble(false);
        } catch (const std::runtime_error&) {
            if (!cuts.empty())
                return runner.assemble(true);
            throw;
        }
    }
    return runner.assemble(true);
}

// ═══════════════════════════════════════════════════════════════════════════
// Oblique torus and planar-contact NURBS translation helpers (`slide`)
// ═══════════════════════════════════════════════════════════════════════════

/// Tests whether face `0` of a single-face solid has no open boundary edges.
bool single_face_is_untrimmed(const BRep& solid) {
    std::vector<int> ecount(solid.edge_count(), 0);
    for (const BRepRef& wr : solid.m_faces[0].wires) {
        for (const BRepRef& er : solid.m_wires[wr.index].edges) {
            if (!solid.m_edges[er.index].degenerated)
                ++ecount[er.index];
        }
    }
    for (int c : ecount) {
        if (c != 0 && c != 2)
            return false;
    }
    return true;
}

/// Evaluates `sin(x) / x` smoothly across `x = 0`.
double sinc_fn(double x) {
    if (std::abs(x) < 1e-3)
        return 1.0 - x * x / 6.0 + x * x * x * x / 120.0;
    return std::sin(x) / x;
}

/// World point and two surface-UV samples along a contact or piercing curve on an oblique torus.
struct TorusSlideSample {
    Point p3;   // 3D world point
    Point uv_a; // First pcurve UV sample
    Point uv_b; // Second pcurve UV sample
};

/// Second-order central-difference jet of a `TorusSlideSample` curve at `t`.
struct TorusSlideJet {
    double t = 0.0;     // Curve parameter
    TorusSlideSample v; // Value at `t`
    Vector dp3;         // First derivative of `p3`
    Vector duv_a;       // First derivative of `uv_a`
    Vector duv_b;       // First derivative of `uv_b`
    Vector ddp3;        // Second derivative of `p3`
    Vector dduv_a;      // Second derivative of `uv_a`
    Vector dduv_b;      // Second derivative of `uv_b`
};

/// Oriented pcurve and edge specification for a face loop of `ObliqueTorusSlide`.
struct TorusLocalUse {
    int edge = -1;                                       // Edge index in `b`
    BRepOrientation orientation = BRepOrientation::Forward; // Loop edge orientation
    Point uv_start;                                      // Straight UV start fallback
    Point uv_end;                                        // Straight UV end fallback
    const Curve2d* given = nullptr;                      // Fitted 2D pcurve override, or null
};

/// Evaluates a 5-point central first derivative of `Point` samples spaced by `h`.
Vector fd_d1(
    const Point& m2,
    const Point& m1,
    const Point& p1,
    const Point& p2,
    double h
) {
    return ((p1 - m1) * 8.0 - (p2 - m2)) * (1.0 / (12.0 * h));
}

/// Evaluates a 5-point central second derivative of `Point` samples spaced by `h`.
Vector fd_d2(
    const Point& m2,
    const Point& m1,
    const Point& z0,
    const Point& p1,
    const Point& p2,
    double h
) {
    return ((p1 - z0) * 16.0 + (m1 - z0) * 16.0 - (p2 - z0) - (m2 - z0)) * (1.0 / (12.0 * h * h));
}

/// Evaluates a `TorusSlideJet` of `fn` at `t` using finite-difference step `h`.
TorusSlideJet eval_torus_jet(
    const std::function<TorusSlideSample(double)>& fn,
    double t,
    double h
) {
    const TorusSlideSample fm2 = fn(t - 2.0 * h);
    const TorusSlideSample fm1 = fn(t - h);
    const TorusSlideSample f0 = fn(t);
    const TorusSlideSample fp1 = fn(t + h);
    const TorusSlideSample fp2 = fn(t + 2.0 * h);
    return {
        t,
        f0,
        fd_d1(
            fm2.p3,
            fm1.p3,
            fp1.p3,
            fp2.p3,
            h
        ),
        fd_d1(
            fm2.uv_a,
            fm1.uv_a,
            fp1.uv_a,
            fp2.uv_a,
            h
        ),
        fd_d1(
            fm2.uv_b,
            fm1.uv_b,
            fp1.uv_b,
            fp2.uv_b,
            h
        ),
        fd_d2(
            fm2.p3,
            fm1.p3,
            f0.p3,
            fp1.p3,
            fp2.p3,
            h
        ),
        fd_d2(
            fm2.uv_a,
            fm1.uv_a,
            f0.uv_a,
            fp1.uv_a,
            fp2.uv_a,
            h
        ),
        fd_d2(
            fm2.uv_b,
            fm1.uv_b,
            f0.uv_b,
            fp1.uv_b,
            fp2.uv_b,
            h
        ),
    };
}

/// Exact 10-face BRep builder for an untrimmed torus slid obliquely past self-intersection.
struct ObliqueTorusSlide {
    double R = 0.0;         // Torus major radius
    double r = 0.0;         // Torus minor radius
    double L = 0.0;         // Translation distance
    double cb = 0.0;        // Cosine of angle between torus axis and slide direction
    double sb = 0.0;        // Sine of angle between torus axis and slide direction
    double den_cross = 0.0; // `r / (R * cb)` ratio
    double u_cusp = 0.0;    // Inner contact cusp azimuth
    double u_cross = 0.0;   // Self-intersection crossing azimuth
    double s_cross = 0.0;   // Crossing translation distance
    double fit_tol = 0.0;   // Quintic Hermite curve fitting tolerance
    double tolerance = 0.0; // BRep construction tolerance
    Vector ax;              // Torus unit axis oriented with `ax.dot(d) > 0`
    Vector d;               // Unit slide direction
    Vector direction;       // Full slide vector `d * L`
    Vector e1;              // In-plane major-circle X basis vector
    Vector e2;              // In-plane major-circle Y basis vector
    Point c0;               // Start torus center
    Point cL;               // End torus center
    BRep b;                 // Assembled swept BRep

    /// Evaluates the torus point around `orig` at angles `(u, v)`.
    Point torus_pt(const Point& orig, double u, double v) const {
        const double rho = R + r * std::cos(v);
        return orig + (e1 * std::cos(u) + e2 * std::sin(u)) * rho + ax * (r * std::sin(v));
    }

    /// Returns the outer contact minor angle `v` at major angle `u`.
    double v_out_at(double u) const {
        const double den = std::hypot(std::cos(u), cb * std::sin(u));
        return std::atan2(sb * std::cos(u) / den, cb / den);
    }

    /// Returns the start-cap inner contact minor angle `v in (-2 pi, 0]` at major angle `u`.
    double v_in0_at(double u) const {
        const double den = std::hypot(std::cos(u), cb * std::sin(u));
        double v = std::atan2(-sb * std::cos(u) / den, -cb / den);
        if (v > 0.0)
            v -= 2.0 * std::numbers::pi;
        return v;
    }

    /// Returns the end-cap inner contact minor angle `v in (0, 2 pi]` at major angle `u`.
    double v_inL_at(double u) const {
        return v_in0_at(u) + 2.0 * std::numbers::pi;
    }

    /// Evaluates a piercing curve point on start cap (`at_end = false`) or end cap (`true`).
    TorusSlideSample eval_pierce(bool at_end, double sign_y, double tau) const {
        const double t2 = tau * tau;
        const double u1 = u_cross + t2;
        const double den = std::hypot(std::cos(u1), cb * std::sin(u1));
        const double rad_arg =
            std::max(0.0, std::sin(u1 + u_cross) * sinc_fn(t2) / (den * (den_cross + den)));
        const double rf = R * cb * sb * tau * std::sqrt(rad_arg);
        const double s_front = 2.0 * R * sb * std::cos(u1) - 2.0 * rf;
        if (!at_end) {
            const double rho0 = R - r * cb / den;
            const double X = rho0 * std::cos(u1) - s_front * sb;
            const double Y = sign_y * rho0 * std::sin(u1);
            const double Z = -r * sb * std::cos(u1) / den + s_front * cb;
            const double u2 = std::atan2(Y, X);
            double v2 = std::atan2(Z, std::hypot(X, Y) - R);
            if (v2 > 0.0)
                v2 -= 2.0 * std::numbers::pi;
            return {
                c0 + e1 * X + e2 * Y + ax * Z,
                Point(u2, v2, 0.0),
                Point(sign_y * u1, s_front, 0.0),
            };
        }
        double u_back = -std::numbers::pi + u1;
        if (sign_y > 0.0)
            u_back = std::numbers::pi - u1;
        const double s_back = L - s_front;
        const Point q = torus_pt(c0, u_back, v_in0_at(u_back)) + d * s_back;
        const Vector rel = q - cL;
        const double X = rel.dot(e1);
        const double Y = rel.dot(e2);
        const double Z = rel.dot(ax);
        const double u2 = std::atan2(Y, X);
        double v2 = std::atan2(Z, std::hypot(X, Y) - R);
        if (v2 < 0.0)
            v2 += 2.0 * std::numbers::pi;
        return {q, Point(u2, v2, 0.0), Point(u_back, s_back, 0.0)};
    }

    /// Recursively subdivides `[ja, jb]` until the quintic Hermite span meets `fit_tol`.
    void subdiv_jet_span(
        const std::function<TorusSlideSample(double)>& fn,
        const TorusSlideJet& ja,
        const TorusSlideJet& jb,
        int depth,
        std::vector<TorusSlideJet>& jets
    ) const {
        constexpr double h_fd = 2e-5;
        bool ok = depth >= 6;
        if (!ok) {
            const NurbsCurve wc = nurbs_hermite::quintic({
                {ja.t, jb.t, ja.v.p3, jb.v.p3, ja.dp3, jb.dp3, ja.ddp3, jb.ddp3},
            });
            const NurbsCurve pca = nurbs_hermite::quintic({
                {ja.t, jb.t, ja.v.uv_a, jb.v.uv_a, ja.duv_a, jb.duv_a, ja.dduv_a, jb.dduv_a},
            });
            const NurbsCurve pcb = nurbs_hermite::quintic({
                {ja.t, jb.t, ja.v.uv_b, jb.v.uv_b, ja.duv_b, jb.duv_b, ja.dduv_b, jb.dduv_b},
            });
            ok = wc.is_valid() && pca.is_valid() && pcb.is_valid();
            for (double f : {0.25, 0.5, 0.75}) {
                if (!ok)
                    break;
                const double tm = ja.t + (jb.t - ja.t) * f;
                const TorusSlideSample ex = fn(tm);
                if (wc.point_at(tm).distance(ex.p3) > fit_tol
                    || pca.point_at(tm).distance(ex.uv_a) * (R + r) > fit_tol
                    || pcb.point_at(tm).distance(ex.uv_b) * (R + r) > fit_tol)
                    ok = false;
            }
        }
        if (ok) {
            jets.push_back(jb);
            return;
        }
        const TorusSlideJet jm = eval_torus_jet(fn, 0.5 * (ja.t + jb.t), h_fd);
        subdiv_jet_span(
            fn,
            ja,
            jm,
            depth + 1,
            jets
        );
        subdiv_jet_span(
            fn,
            jm,
            jb,
            depth + 1,
            jets
        );
    }

    /// Builds adaptive quintic Hermite 3D and UV spans for `fn` over `[ta, tb]`.
    void build_spans(
        const std::function<TorusSlideSample(double)>& fn,
        double ta,
        double tb,
        int init_segs,
        std::vector<nurbs_hermite::QuinticSpan>& ws,
        std::vector<nurbs_hermite::QuinticSpan>& psa,
        std::vector<nurbs_hermite::QuinticSpan>& psb
    ) const {
        constexpr double h_fd = 2e-5;
        std::vector<TorusSlideJet> jets{eval_torus_jet(fn, ta, h_fd)};
        TorusSlideJet prev = jets.front();
        for (int k = 1; k <= init_segs; ++k) {
            const TorusSlideJet next = eval_torus_jet(fn, ta + (tb - ta) * k / init_segs, h_fd);
            subdiv_jet_span(
                fn,
                prev,
                next,
                0,
                jets
            );
            prev = next;
        }
        for (size_t i = 0; i + 1 < jets.size(); ++i) {
            const TorusSlideJet& a = jets[i];
            const TorusSlideJet& b_jet = jets[i + 1];
            ws.push_back({a.t, b_jet.t, a.v.p3, b_jet.v.p3, a.dp3, b_jet.dp3, a.ddp3, b_jet.ddp3});
            psa.push_back({
                a.t,
                b_jet.t,
                a.v.uv_a,
                b_jet.v.uv_a,
                a.duv_a,
                b_jet.duv_a,
                a.dduv_a,
                b_jet.dduv_a,
            });
            psb.push_back({
                a.t,
                b_jet.t,
                a.v.uv_b,
                b_jet.v.uv_b,
                a.duv_b,
                b_jet.duv_b,
                a.dduv_b,
                b_jet.dduv_b,
            });
        }
    }

    /// Translates all 3D quintic Hermite spans in `sp` by `direction`.
    std::vector<nurbs_hermite::QuinticSpan> shift_spans(
        std::vector<nurbs_hermite::QuinticSpan> sp
    ) const {
        for (nurbs_hermite::QuinticSpan& q : sp) {
            q.start = q.start + direction;
            q.end = q.end + direction;
        }
        return sp;
    }

    /// Extrudes 3D curve `uc` along `direction` as an exact linear-in-`v` `Surface`.
    Surface ruled_surface(const NurbsCurve& uc) const {
        NurbsSurface surf;
        require(
            surf.create_raw(
                3,
                uc.is_rational(),
                uc.order(),
                2,
                uc.cv_count(),
                2
            ),
            "Failed to allocate ruled wall surface"
        );
        for (int k = 0; k < uc.nurbsknot_count(); ++k)
            require(surf.set_nurbsknot(0, k, uc.nurbsknot(k)), "Failed to set wall u-knot");
        require(surf.set_nurbsknot(1, 0, 0.0), "Failed to set wall v0-knot");
        require(surf.set_nurbsknot(1, 1, L), "Failed to set wall v1-knot");
        for (int i = 0; i < uc.cv_count(); ++i) {
            const Point q0 = uc.get_cv(i);
            const Point q1 = q0 + direction;
            const double wi = uc.weight(i);
            require(
                surf.set_cv_4d(
                    i,
                    0,
                    q0[0] * wi,
                    q0[1] * wi,
                    q0[2] * wi,
                    wi
                ),
                "Failed to set wall start CV"
            );
            require(
                surf.set_cv_4d(
                    i,
                    1,
                    q1[0] * wi,
                    q1[1] * wi,
                    q1[2] * wi,
                    wi
                ),
                "Failed to set wall end CV"
            );
        }
        return Surface(surf);
    }

    /// Appends a 3D curve edge between `va` and `vb` onto `b`.
    int add_ec(const Curve& c, int va, int vb) {
        return b.add_edge(
            b.add_curve_3d(c),
            va,
            vb,
            tolerance
        );
    }

    /// Builds or selects the 2D pcurve for `u` on `srf`.
    Curve2d resolve_local_pcurve(const Surface& srf, const TorusLocalUse& u) const {
        if (u.given != nullptr)
            return *u.given;
        if (srf.kind() == Surface::Kind::Nurbs)
            return Curve2d(NurbsCurve::create(false, 1, {u.uv_start, u.uv_end}));
        return Curve2d::line(
            u.uv_start[0],
            u.uv_start[1],
            u.uv_end[0],
            u.uv_end[1]
        );
    }

    /// Builds a pcurve-trimmed face on `surface` from `loop`, orienting its wire by 2D signed area.
    BRepRef make_face_local(int surface, const std::vector<TorusLocalUse>& loop) {
        const Surface srf = b.m_surfaces[surface];
        std::vector<Curve2d> pcs;
        std::vector<Point> poly;
        std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
        for (const TorusLocalUse& u : loop) {
            Curve2d pc = resolve_local_pcurve(srf, u);
            const std::pair<double, double> dom = pc.domain();
            const bool fwd = (u.orientation == BRepOrientation::Forward);
            for (int k = 0; k < 16; ++k) {
                double t = dom.second - (dom.second - dom.first) * k / 16.0;
                if (fwd)
                    t = dom.first + (dom.second - dom.first) * k / 16.0;
                poly.push_back(pc.point_at(t));
            }
            const AABB ext = pc.aabb();
            box = {
                std::min(box[0], ext.cx - ext.hx),
                std::max(box[1], ext.cx + ext.hx),
                std::min(box[2], ext.cy - ext.hy),
                std::max(box[3], ext.cy + ext.hy),
            };
            pcs.push_back(std::move(pc));
        }
        double area2d = 0.0;
        for (size_t i = 0; i < poly.size(); ++i) {
            const Point& p = poly[i];
            const Point& q = poly[(i + 1) % poly.size()];
            area2d += 0.5 * (p[0] * q[1] - q[0] * p[1]);
        }
        const bool rev = area2d < 0.0;
        std::vector<BRepRef> refs;
        for (size_t k = 0; k < loop.size(); ++k) {
            BRepOrientation o = loop[k].orientation;
            if (rev)
                o = brep_reverse(o);
            b.add_pcurve(loop[k].edge, surface, b.add_curve_2d(pcs[k]));
            refs.push_back({loop[k].edge, o});
        }
        if (rev)
            std::reverse(refs.begin(), refs.end());
        if (srf.kind() != Surface::Kind::Nurbs
            && srf.kind() != Surface::Kind::Revolution
            && srf.kind() != Surface::Kind::Extrusion) {
            b.m_surfaces[surface].set_domain(0, box[0], box[1]);
            b.m_surfaces[surface].set_domain(1, box[2], box[3]);
        }
        BRepOrientation face_ori = BRepOrientation::Forward;
        if (rev)
            face_ori = BRepOrientation::Reversed;
        const int fid = b.add_face(surface, {{b.add_wire(refs), BRepOrientation::Forward}});
        return {fid, face_ori};
    }
};

/// Callable sample evaluator for outer (`is_inner = false`) or inner (`true`) torus contact curves.
struct TorusContactSampler {
    const ObliqueTorusSlide* ts = nullptr; // Parent oblique-torus slide builder
    bool is_inner = false;                 // True for inner contact locus, false for outer

    /// Evaluates 3D contact point and start/end torus UV points at major azimuth `u`.
    TorusSlideSample operator()(double u) const {
        if (!is_inner) {
            const double vo = ts->v_out_at(u);
            return {ts->torus_pt(ts->c0, u, vo), Point(u, vo, 0.0), Point(u, vo, 0.0)};
        }
        const double v0 = ts->v_in0_at(u);
        const double vL = v0 + 2.0 * std::numbers::pi;
        return {ts->torus_pt(ts->c0, u, v0), Point(u, v0, 0.0), Point(u, vL, 0.0)};
    }
};

/// Callable sample evaluator for one of the four piercing curves of `ObliqueTorusSlide`.
struct TorusPierceSampler {
    const ObliqueTorusSlide* ts = nullptr; // Parent oblique-torus slide builder
    bool at_end = false;                   // False for start torus `T0`, true for end torus `TL`
    double sign_y = 1.0;                   // `+1.0` for `+Y` branch, `-1.0` for `-Y` branch

    /// Evaluates the piercing curve point and its torus/wall UV coordinates at `tau`.
    TorusSlideSample operator()(double tau) const {
        return ts->eval_pierce(at_end, sign_y, tau);
    }
};

/// Fitted curves, pcurves, surface indices, and edge indices for `ObliqueTorusSlide`.
struct ObliqueTorusTopology {
    int s_t0_p = -1;       // Start torus `+Y` surface index
    int s_t0_n = -1;       // Start torus `-Y` surface index
    int s_tL_p = -1;       // End torus `+Y` surface index
    int s_tL_n = -1;       // End torus `-Y` surface index
    int s_wout_p = -1;     // Outer `+Y` ruled wall surface index
    int s_wout_n = -1;     // Outer `-Y` ruled wall surface index
    int s_wfp = -1;        // Inner front `+Y` ruled wall surface index
    int s_wfn = -1;        // Inner front `-Y` ruled wall surface index
    int s_wbp = -1;        // Inner back `+Y` ruled wall surface index
    int s_wbn = -1;        // Inner back `-Y` ruled wall surface index
    double vo_0 = 0.0;     // Outer contact `v` at `u = 0`
    double vo_pi = 0.0;    // Outer contact `v` at `u = pi`
    double vi0_0 = 0.0;    // Start inner contact `v` at `u = 0`
    double vi0_pi = 0.0;   // Start inner contact `v` at `u = pi`
    double viL_0 = 0.0;    // End inner contact `v` at `u = 0`
    double viL_pi = 0.0;   // End inner contact `v` at `u = pi`
    double vi0_cusp = 0.0; // Start inner contact `v` at `u_cusp`
    double vi0_bcross = 0.0; // Start inner contact `v` at `pi - u_cross`
    double viL_fcross = 0.0; // End inner contact `v` at `u_cross`
    double viL_bcusp = 0.0;  // End inner contact `v` at `pi - u_cusp`
    Curve2d pc_out0_p;     // Outer `+Y` pcurve on `T0`
    Curve2d pc_outL_p;     // Outer `+Y` pcurve on `TL`
    Curve2d pc_out0_n;     // Outer `-Y` pcurve on `T0`
    Curve2d pc_outL_n;     // Outer `-Y` pcurve on `TL`
    Curve2d pc_in0_fp_t0;  // Inner front `+Y` pcurve on `T0`
    Curve2d pc_inL_fp_tL;  // Inner front `+Y` pcurve on `TL`
    Curve2d pc_in0_fn_t0;  // Inner front `-Y` pcurve on `T0`
    Curve2d pc_inL_fn_tL;  // Inner front `-Y` pcurve on `TL`
    Curve2d pc_in0_bp_t0;  // Inner back `+Y` pcurve on `T0`
    Curve2d pc_inL_bp_tL;  // Inner back `+Y` pcurve on `TL`
    Curve2d pc_in0_bn_t0;  // Inner back `-Y` pcurve on `T0`
    Curve2d pc_inL_bn_tL;  // Inner back `-Y` pcurve on `TL`
    Curve2d pc_prc0_p_t0;  // Start `+Y` piercing pcurve on `T0`
    Curve2d pc_prc0_p_w;   // Start `+Y` piercing pcurve on front wall
    Curve2d pc_prc0_n_t0;  // Start `-Y` piercing pcurve on `T0`
    Curve2d pc_prc0_n_w;   // Start `-Y` piercing pcurve on front wall
    Curve2d pc_prcL_p_tL;  // End `+Y` piercing pcurve on `TL`
    Curve2d pc_prcL_p_w;   // End `+Y` piercing pcurve on back wall
    Curve2d pc_prcL_n_tL;  // End `-Y` piercing pcurve on `TL`
    Curve2d pc_prcL_n_w;   // End `-Y` piercing pcurve on back wall
    int e_t0_u0 = -1;      // Start `u = 0` meridian arc edge
    int e_t0_upi = -1;     // Start `u = pi` meridian arc edge
    int e_tL_u0 = -1;      // End `u = 0` meridian arc edge
    int e_tL_upi = -1;     // End `u = pi` meridian arc edge
    int e_rout_0 = -1;     // Outer `u = 0` straight ruling edge
    int e_rout_pi = -1;    // Outer `u = pi` straight ruling edge
    int e_rin_0 = -1;      // Inner `u = 0` straight ruling edge
    int e_rin_pi = -1;     // Inner `u = pi` straight ruling edge
    int e_cr_p = -1;       // Crossing `+Y` straight ruling edge
    int e_cr_n = -1;       // Crossing `-Y` straight ruling edge
    int e_out0_p = -1;     // Start outer `+Y` contact edge
    int e_out0_n = -1;     // Start outer `-Y` contact edge
    int e_outL_p = -1;     // End outer `+Y` contact edge
    int e_outL_n = -1;     // End outer `-Y` contact edge
    int e_in0_fp = -1;     // Start inner front `+Y` contact edge
    int e_prc0_p = -1;     // Start `+Y` piercing edge
    int e_in0_bp = -1;     // Start inner back `+Y` contact edge
    int e_in0_fn = -1;     // Start inner front `-Y` contact edge
    int e_prc0_n = -1;     // Start `-Y` piercing edge
    int e_in0_bn = -1;     // Start inner back `-Y` contact edge
    int e_inL_fp = -1;     // End inner front `+Y` contact edge
    int e_prcL_p = -1;     // End `+Y` piercing edge
    int e_inL_bp = -1;     // End inner back `+Y` contact edge
    int e_inL_fn = -1;     // End inner front `-Y` contact edge
    int e_prcL_n = -1;     // End `-Y` piercing edge
    int e_inL_bn = -1;     // End inner back `-Y` contact edge
};

/// Fits a two-piece split inner contact locus `[a0, a_mid]` + `[a_mid, a1]` on `ts`.
void fit_split_inner_spans(
    const ObliqueTorusSlide& ts,
    double a0,
    double a_mid,
    double a1,
    bool keep_uv0,
    std::vector<nurbs_hermite::QuinticSpan>& ws_first,
    std::vector<nurbs_hermite::QuinticSpan>& ws_second,
    std::vector<nurbs_hermite::QuinticSpan>& ws_all,
    std::vector<nurbs_hermite::QuinticSpan>& ps_first_keep,
    std::vector<nurbs_hermite::QuinticSpan>& ps_second_keep,
    std::vector<nurbs_hermite::QuinticSpan>& ps_all_keep
) {
    const TorusContactSampler fn_in{&ts, true};
    std::vector<nurbs_hermite::QuinticSpan> ps1_0;
    std::vector<nurbs_hermite::QuinticSpan> ps1_L;
    std::vector<nurbs_hermite::QuinticSpan> ps2_0;
    std::vector<nurbs_hermite::QuinticSpan> ps2_L;
    ts.build_spans(
        fn_in,
        a0,
        a_mid,
        4,
        ws_first,
        ps1_0,
        ps1_L
    );
    ts.build_spans(
        fn_in,
        a_mid,
        a1,
        4,
        ws_second,
        ps2_0,
        ps2_L
    );
    ws_all = ws_first;
    ws_all.insert(ws_all.end(), ws_second.begin(), ws_second.end());
    if (keep_uv0) {
        ps_first_keep = ps1_L;
        ps_second_keep = ps2_L;
        ps_all_keep = ps1_0;
        ps_all_keep.insert(ps_all_keep.end(), ps2_0.begin(), ps2_0.end());
    } else {
        ps_first_keep = ps1_0;
        ps_second_keep = ps2_0;
        ps_all_keep = ps1_L;
        ps_all_keep.insert(ps_all_keep.end(), ps2_L.begin(), ps2_L.end());
    }
}

/// Builds the 10 surfaces, 16 vertices, and 26 edges of `ObliqueTorusSlide` into `top`.
void build_oblique_torus_edges(
    ObliqueTorusSlide& ts,
    const NurbsCurve& nc_out0_p,
    const NurbsCurve& nc_outL_p,
    const NurbsCurve& nc_out0_n,
    const NurbsCurve& nc_outL_n,
    const NurbsCurve& nc_in0_fp,
    const NurbsCurve& nc_inL_fp,
    const NurbsCurve& nc_in0_fn,
    const NurbsCurve& nc_inL_fn,
    const NurbsCurve& nc_in0_bp,
    const NurbsCurve& nc_inL_bp,
    const NurbsCurve& nc_in0_bn,
    const NurbsCurve& nc_inL_bn,
    const NurbsCurve& nc_prc0_p,
    const NurbsCurve& nc_prc0_n,
    const NurbsCurve& nc_prcL_p,
    const NurbsCurve& nc_prcL_n,
    ObliqueTorusTopology& top
) {
    const double pi = std::numbers::pi;
    top.vo_0 = ts.v_out_at(0.0);
    top.vo_pi = ts.v_out_at(pi);
    top.vi0_0 = ts.v_in0_at(0.0);
    top.vi0_pi = ts.v_in0_at(pi);
    top.viL_0 = ts.v_inL_at(0.0);
    top.viL_pi = ts.v_inL_at(pi);
    top.vi0_cusp = ts.v_in0_at(ts.u_cusp);
    top.vi0_bcross = ts.v_in0_at(pi - ts.u_cross);
    top.viL_fcross = ts.v_inL_at(ts.u_cross);
    top.viL_bcusp = ts.v_inL_at(pi - ts.u_cusp);

    const Point p_out0_0 = ts.torus_pt(ts.c0, 0.0, top.vo_0);
    const Point p_outL_0 = p_out0_0 + ts.direction;
    const Point p_in0_0 = ts.torus_pt(ts.c0, 0.0, top.vi0_0);
    const Point p_inL_0 = p_in0_0 + ts.direction;
    const Point p_out0_pi = ts.torus_pt(ts.c0, pi, top.vo_pi);
    const Point p_outL_pi = p_out0_pi + ts.direction;
    const Point p_in0_pi = ts.torus_pt(ts.c0, pi, top.vi0_pi);
    const Point p_inL_pi = p_in0_pi + ts.direction;
    const Point p_cross0_p = ts.torus_pt(ts.c0, pi - ts.u_cross, top.vi0_bcross);
    const Point p_crossL_p = ts.torus_pt(ts.cL, ts.u_cross, top.viL_fcross);
    const Point p_cross0_n = ts.torus_pt(ts.c0, -pi + ts.u_cross, top.vi0_bcross);
    const Point p_crossL_n = ts.torus_pt(ts.cL, -ts.u_cross, top.viL_fcross);

    const int v_out0_0 = ts.b.add_vertex(p_out0_0, ts.tolerance);
    const int v_outL_0 = ts.b.add_vertex(p_outL_0, ts.tolerance);
    const int v_in0_0 = ts.b.add_vertex(p_in0_0, ts.tolerance);
    const int v_inL_0 = ts.b.add_vertex(p_inL_0, ts.tolerance);
    const int v_out0_pi = ts.b.add_vertex(p_out0_pi, ts.tolerance);
    const int v_outL_pi = ts.b.add_vertex(p_outL_pi, ts.tolerance);
    const int v_in0_pi = ts.b.add_vertex(p_in0_pi, ts.tolerance);
    const int v_inL_pi = ts.b.add_vertex(p_inL_pi, ts.tolerance);
    const Point p_cusp0_p = ts.torus_pt(ts.c0, ts.u_cusp, top.vi0_cusp);
    const Point p_cusp0_n = ts.torus_pt(ts.c0, -ts.u_cusp, top.vi0_cusp);
    const int v_cusp0_p = ts.b.add_vertex(p_cusp0_p, ts.tolerance);
    const int v_cross0_p = ts.b.add_vertex(p_cross0_p, ts.tolerance);
    const int v_crossL_p = ts.b.add_vertex(p_crossL_p, ts.tolerance);
    const int v_cuspL_p =
        ts.b.add_vertex(ts.torus_pt(ts.cL, pi - ts.u_cusp, top.viL_bcusp), ts.tolerance);
    const int v_cusp0_n = ts.b.add_vertex(p_cusp0_n, ts.tolerance);
    const int v_cross0_n = ts.b.add_vertex(p_cross0_n, ts.tolerance);
    const int v_crossL_n = ts.b.add_vertex(p_crossL_n, ts.tolerance);
    const int v_cuspL_n =
        ts.b.add_vertex(ts.torus_pt(ts.cL, -pi + ts.u_cusp, top.viL_bcusp), ts.tolerance);

    const Curve c_m0_0 = Curve::circle(
        ts.c0 + ts.e1 * ts.R,
        ts.e1,
        ts.ax,
        ts.r,
        top.vi0_0,
        top.vo_0
    );
    const Curve c_m0_pi = Curve::circle(
        ts.c0 - ts.e1 * ts.R,
        ts.e1 * -1.0,
        ts.ax,
        ts.r,
        top.vi0_pi,
        top.vo_pi
    );
    const Curve c_mL_0 = Curve::circle(
        ts.cL + ts.e1 * ts.R,
        ts.e1,
        ts.ax,
        ts.r,
        top.vo_0,
        top.viL_0
    );
    const Curve c_mL_pi = Curve::circle(
        ts.cL - ts.e1 * ts.R,
        ts.e1 * -1.0,
        ts.ax,
        ts.r,
        top.vo_pi,
        top.viL_pi
    );
    top.e_t0_u0 = ts.add_ec(c_m0_0, v_in0_0, v_out0_0);
    top.e_t0_upi = ts.add_ec(c_m0_pi, v_in0_pi, v_out0_pi);
    top.e_tL_u0 = ts.add_ec(c_mL_0, v_outL_0, v_inL_0);
    top.e_tL_upi = ts.add_ec(c_mL_pi, v_outL_pi, v_inL_pi);
    top.e_rout_0 = ts.add_ec(Curve::line(p_out0_0, p_outL_0), v_out0_0, v_outL_0);
    top.e_rout_pi = ts.add_ec(Curve::line(p_out0_pi, p_outL_pi), v_out0_pi, v_outL_pi);
    top.e_rin_0 = ts.add_ec(Curve::line(p_in0_0, p_inL_0), v_in0_0, v_inL_0);
    top.e_rin_pi = ts.add_ec(Curve::line(p_in0_pi, p_inL_pi), v_in0_pi, v_inL_pi);
    top.e_cr_p = ts.add_ec(Curve::line(p_cross0_p, p_crossL_p), v_cross0_p, v_crossL_p);
    top.e_cr_n = ts.add_ec(Curve::line(p_cross0_n, p_crossL_n), v_cross0_n, v_crossL_n);
    top.e_out0_p = ts.add_ec(Curve(nc_out0_p), v_out0_0, v_out0_pi);
    top.e_out0_n = ts.add_ec(Curve(nc_out0_n), v_out0_pi, v_out0_0);
    top.e_outL_p = ts.add_ec(Curve(nc_outL_p), v_outL_0, v_outL_pi);
    top.e_outL_n = ts.add_ec(Curve(nc_outL_n), v_outL_pi, v_outL_0);
    top.e_in0_fp = ts.add_ec(Curve(nc_in0_fp), v_in0_0, v_cusp0_p);
    top.e_prc0_p = ts.add_ec(Curve(nc_prc0_p), v_cross0_p, v_cusp0_p);
    top.e_in0_bp = ts.add_ec(Curve(nc_in0_bp), v_cross0_p, v_in0_pi);
    top.e_in0_fn = ts.add_ec(Curve(nc_in0_fn), v_cusp0_n, v_in0_0);
    top.e_prc0_n = ts.add_ec(Curve(nc_prc0_n), v_cross0_n, v_cusp0_n);
    top.e_in0_bn = ts.add_ec(Curve(nc_in0_bn), v_in0_pi, v_cross0_n);
    top.e_inL_fp = ts.add_ec(Curve(nc_inL_fp), v_inL_0, v_crossL_p);
    top.e_prcL_p = ts.add_ec(Curve(nc_prcL_p), v_crossL_p, v_cuspL_p);
    top.e_inL_bp = ts.add_ec(Curve(nc_inL_bp), v_cuspL_p, v_inL_pi);
    top.e_inL_fn = ts.add_ec(Curve(nc_inL_fn), v_crossL_n, v_inL_0);
    top.e_prcL_n = ts.add_ec(Curve(nc_prcL_n), v_crossL_n, v_cuspL_n);
    top.e_inL_bn = ts.add_ec(Curve(nc_inL_bn), v_inL_pi, v_cuspL_n);
}

/// Emits the four torus end-cap faces of `ObliqueTorusSlide` onto `faces`.
void emit_oblique_torus_cap_faces(
    ObliqueTorusSlide& ts,
    const ObliqueTorusTopology& t,
    std::vector<BRepRef>& faces
) {
    constexpr BRepOrientation F = BRepOrientation::Forward;
    constexpr BRepOrientation Rev = BRepOrientation::Reversed;
    const double pi = std::numbers::pi;
    const double uc = ts.u_cusp;
    const double ux = ts.u_cross;
    const Point q0_bc_p(pi - ux, t.vi0_bcross, 0.0);
    const Point q0_cu_p(uc, t.vi0_cusp, 0.0);
    const Point q0_bc_n(-pi + ux, t.vi0_bcross, 0.0);
    const Point q0_cu_n(-uc, t.vi0_cusp, 0.0);
    const Point qL_cu_p(pi - uc, t.viL_bcusp, 0.0);
    const Point qL_fc_p(ux, t.viL_fcross, 0.0);
    const Point qL_cu_n(-pi + uc, t.viL_bcusp, 0.0);
    const Point qL_fc_n(-ux, t.viL_fcross, 0.0);
    faces.push_back(ts.make_face_local(t.s_t0_p, {
        {t.e_in0_fp, F, Point(0.0, t.vi0_0, 0.0), q0_cu_p, &t.pc_in0_fp_t0},
        {t.e_prc0_p, Rev, q0_bc_p, q0_cu_p, &t.pc_prc0_p_t0},
        {t.e_in0_bp, F, q0_bc_p, Point(pi, t.vi0_pi, 0.0), &t.pc_in0_bp_t0},
        {t.e_t0_upi, F, Point(pi, t.vi0_pi, 0.0), Point(pi, t.vo_pi, 0.0)},
        {t.e_out0_p, Rev, Point(0.0, t.vo_0, 0.0), Point(pi, t.vo_pi, 0.0), &t.pc_out0_p},
        {t.e_t0_u0, Rev, Point(0.0, t.vi0_0, 0.0), Point(0.0, t.vo_0, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_t0_n, {
        {t.e_in0_bn, F, Point(-pi, t.vi0_pi, 0.0), q0_bc_n, &t.pc_in0_bn_t0},
        {t.e_prc0_n, F, q0_bc_n, q0_cu_n, &t.pc_prc0_n_t0},
        {t.e_in0_fn, F, q0_cu_n, Point(0.0, t.vi0_0, 0.0), &t.pc_in0_fn_t0},
        {t.e_t0_u0, F, Point(0.0, t.vi0_0, 0.0), Point(0.0, t.vo_0, 0.0)},
        {t.e_out0_n, Rev, Point(-pi, t.vo_pi, 0.0), Point(0.0, t.vo_0, 0.0), &t.pc_out0_n},
        {t.e_t0_upi, Rev, Point(-pi, t.vi0_pi, 0.0), Point(-pi, t.vo_pi, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_tL_p, {
        {t.e_outL_p, F, Point(0.0, t.vo_0, 0.0), Point(pi, t.vo_pi, 0.0), &t.pc_outL_p},
        {t.e_tL_upi, F, Point(pi, t.vo_pi, 0.0), Point(pi, t.viL_pi, 0.0)},
        {t.e_inL_bp, Rev, qL_cu_p, Point(pi, t.viL_pi, 0.0), &t.pc_inL_bp_tL},
        {t.e_prcL_p, Rev, qL_fc_p, qL_cu_p, &t.pc_prcL_p_tL},
        {t.e_inL_fp, Rev, Point(0.0, t.viL_0, 0.0), qL_fc_p, &t.pc_inL_fp_tL},
        {t.e_tL_u0, Rev, Point(0.0, t.vo_0, 0.0), Point(0.0, t.viL_0, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_tL_n, {
        {t.e_outL_n, F, Point(-pi, t.vo_pi, 0.0), Point(0.0, t.vo_0, 0.0), &t.pc_outL_n},
        {t.e_tL_u0, F, Point(0.0, t.vo_0, 0.0), Point(0.0, t.viL_0, 0.0)},
        {t.e_inL_fn, Rev, qL_fc_n, Point(0.0, t.viL_0, 0.0), &t.pc_inL_fn_tL},
        {t.e_prcL_n, F, qL_fc_n, qL_cu_n, &t.pc_prcL_n_tL},
        {t.e_inL_bn, Rev, Point(-pi, t.viL_pi, 0.0), qL_cu_n, &t.pc_inL_bn_tL},
        {t.e_tL_upi, Rev, Point(-pi, t.vo_pi, 0.0), Point(-pi, t.viL_pi, 0.0)},
    }));
}

/// Emits the six ruled outer and inner wall faces of `ObliqueTorusSlide` onto `faces`.
void emit_oblique_torus_wall_faces(
    ObliqueTorusSlide& ts,
    const ObliqueTorusTopology& t,
    std::vector<BRepRef>& faces
) {
    constexpr BRepOrientation F = BRepOrientation::Forward;
    constexpr BRepOrientation Rev = BRepOrientation::Reversed;
    const double pi = std::numbers::pi;
    const double L = ts.L;
    const double uc = ts.u_cusp;
    const double ux = ts.u_cross;
    const double sx = ts.s_cross;
    faces.push_back(ts.make_face_local(t.s_wout_p, {
        {t.e_out0_p, F, Point(0.0, 0.0, 0.0), Point(pi, 0.0, 0.0)},
        {t.e_rout_pi, F, Point(pi, 0.0, 0.0), Point(pi, L, 0.0)},
        {t.e_outL_p, Rev, Point(0.0, L, 0.0), Point(pi, L, 0.0)},
        {t.e_rout_0, Rev, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_wout_n, {
        {t.e_out0_n, F, Point(-pi, 0.0, 0.0), Point(0.0, 0.0, 0.0)},
        {t.e_rout_0, F, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
        {t.e_outL_n, Rev, Point(-pi, L, 0.0), Point(0.0, L, 0.0)},
        {t.e_rout_pi, Rev, Point(-pi, 0.0, 0.0), Point(-pi, L, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_wfp, {
        {t.e_in0_fp, Rev, Point(0.0, 0.0, 0.0), Point(uc, 0.0, 0.0)},
        {t.e_rin_0, F, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
        {t.e_inL_fp, F, Point(0.0, L, 0.0), Point(ux, L, 0.0)},
        {t.e_cr_p, Rev, Point(ux, sx, 0.0), Point(ux, L, 0.0)},
        {t.e_prc0_p, F, Point(ux, sx, 0.0), Point(uc, 0.0, 0.0), &t.pc_prc0_p_w},
    }));
    faces.push_back(ts.make_face_local(t.s_wfn, {
        {t.e_in0_fn, Rev, Point(-uc, 0.0, 0.0), Point(0.0, 0.0, 0.0)},
        {t.e_prc0_n, Rev, Point(-ux, sx, 0.0), Point(-uc, 0.0, 0.0), &t.pc_prc0_n_w},
        {t.e_cr_n, F, Point(-ux, sx, 0.0), Point(-ux, L, 0.0)},
        {t.e_inL_fn, F, Point(-ux, L, 0.0), Point(0.0, L, 0.0)},
        {t.e_rin_0, Rev, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_wbp, {
        {t.e_in0_bp, Rev, Point(pi - ux, 0.0, 0.0), Point(pi, 0.0, 0.0)},
        {t.e_cr_p, F, Point(pi - ux, 0.0, 0.0), Point(pi - ux, L - sx, 0.0)},
        {t.e_prcL_p, F, Point(pi - ux, L - sx, 0.0), Point(pi - uc, L, 0.0), &t.pc_prcL_p_w},
        {t.e_inL_bp, F, Point(pi - uc, L, 0.0), Point(pi, L, 0.0)},
        {t.e_rin_pi, Rev, Point(pi, 0.0, 0.0), Point(pi, L, 0.0)},
    }));
    faces.push_back(ts.make_face_local(t.s_wbn, {
        {t.e_in0_bn, Rev, Point(-pi, 0.0, 0.0), Point(-pi + ux, 0.0, 0.0)},
        {t.e_rin_pi, F, Point(-pi, 0.0, 0.0), Point(-pi, L, 0.0)},
        {t.e_inL_bn, F, Point(-pi, L, 0.0), Point(-pi + uc, L, 0.0)},
        {t.e_prcL_n, Rev, Point(-pi + ux, L - sx, 0.0), Point(-pi + uc, L, 0.0), &t.pc_prcL_n_w},
        {t.e_cr_n, Rev, Point(-pi + ux, 0.0, 0.0), Point(-pi + ux, L - sx, 0.0)},
    }));
}

/// Fits the 16 3D contact and piercing curves of `ObliqueTorusSlide` and stores pcurves on `top`.
struct ObliqueTorusCurves {
    NurbsCurve out0_p; // Start outer `+Y` contact curve
    NurbsCurve outL_p; // End outer `+Y` contact curve
    NurbsCurve out0_n; // Start outer `-Y` contact curve
    NurbsCurve outL_n; // End outer `-Y` contact curve
    NurbsCurve in0_fp; // Start inner front `+Y` contact curve
    NurbsCurve inL_fp; // End inner front `+Y` contact curve
    NurbsCurve in0_fn; // Start inner front `-Y` contact curve
    NurbsCurve inL_fn; // End inner front `-Y` contact curve
    NurbsCurve in_bp_base; // Unshifted back `+Y` wall generator curve
    NurbsCurve in0_bp; // Start inner back `+Y` contact curve
    NurbsCurve inL_bp; // End inner back `+Y` contact curve
    NurbsCurve in_bn_base; // Unshifted back `-Y` wall generator curve
    NurbsCurve in0_bn; // Start inner back `-Y` contact curve
    NurbsCurve inL_bn; // End inner back `-Y` contact curve
    NurbsCurve prc0_p; // Start `+Y` piercing curve
    NurbsCurve prc0_n; // Start `-Y` piercing curve
    NurbsCurve prcL_p; // End `+Y` piercing curve
    NurbsCurve prcL_n; // End `-Y` piercing curve
};

/// Fits the outer and four split inner contact curves of `ObliqueTorusSlide`.
void fit_oblique_torus_contact_curves(
    const ObliqueTorusSlide& ts,
    ObliqueTorusTopology& top,
    ObliqueTorusCurves& crv
) {
    const double pi = std::numbers::pi;
    const TorusContactSampler fn_out{&ts, false};
    std::vector<nurbs_hermite::QuinticSpan> ws_out_p;
    std::vector<nurbs_hermite::QuinticSpan> ps_out0_p;
    std::vector<nurbs_hermite::QuinticSpan> ps_outL_p;
    std::vector<nurbs_hermite::QuinticSpan> ws_out_n;
    std::vector<nurbs_hermite::QuinticSpan> ps_out0_n;
    std::vector<nurbs_hermite::QuinticSpan> ps_outL_n;
    ts.build_spans(
        fn_out,
        0.0,
        pi,
        8,
        ws_out_p,
        ps_out0_p,
        ps_outL_p
    );
    ts.build_spans(
        fn_out,
        -pi,
        0.0,
        8,
        ws_out_n,
        ps_out0_n,
        ps_outL_n
    );
    crv.out0_p = nurbs_hermite::quintic(ws_out_p);
    crv.outL_p = nurbs_hermite::quintic(ts.shift_spans(ws_out_p));
    crv.out0_n = nurbs_hermite::quintic(ws_out_n);
    crv.outL_n = nurbs_hermite::quintic(ts.shift_spans(ws_out_n));
    top.pc_out0_p = Curve2d(nurbs_hermite::quintic(ps_out0_p));
    top.pc_outL_p = Curve2d(nurbs_hermite::quintic(ps_outL_p));
    top.pc_out0_n = Curve2d(nurbs_hermite::quintic(ps_out0_n));
    top.pc_outL_n = Curve2d(nurbs_hermite::quintic(ps_outL_n));

    std::vector<nurbs_hermite::QuinticSpan> ws1;
    std::vector<nurbs_hermite::QuinticSpan> ws2;
    std::vector<nurbs_hermite::QuinticSpan> ws_all;
    std::vector<nurbs_hermite::QuinticSpan> ps1;
    std::vector<nurbs_hermite::QuinticSpan> ps2;
    std::vector<nurbs_hermite::QuinticSpan> ps_all;
    fit_split_inner_spans(
        ts,
        0.0,
        ts.u_cross,
        ts.u_cusp,
        true,
        ws1,
        ws2,
        ws_all,
        ps1,
        ps2,
        ps_all
    );
    crv.in0_fp = nurbs_hermite::quintic(ws_all);
    crv.inL_fp = nurbs_hermite::quintic(ts.shift_spans(ws1));
    top.pc_in0_fp_t0 = Curve2d(nurbs_hermite::quintic(ps_all));
    top.pc_inL_fp_tL = Curve2d(nurbs_hermite::quintic(ps1));
}

/// Fits the two back inner contact branches (`[pi - u_cusp, pi]` and `[-pi, -pi + u_cusp]`).
void fit_oblique_torus_back_inner(
    const ObliqueTorusSlide& ts,
    ObliqueTorusTopology& top,
    ObliqueTorusCurves& crv
) {
    const double pi = std::numbers::pi;
    std::vector<nurbs_hermite::QuinticSpan> ws1;
    std::vector<nurbs_hermite::QuinticSpan> ws2;
    std::vector<nurbs_hermite::QuinticSpan> ws_all;
    std::vector<nurbs_hermite::QuinticSpan> ps1;
    std::vector<nurbs_hermite::QuinticSpan> ps2;
    std::vector<nurbs_hermite::QuinticSpan> ps_all;
    fit_split_inner_spans(
        ts,
        pi - ts.u_cusp,
        pi - ts.u_cross,
        pi,
        false,
        ws1,
        ws2,
        ws_all,
        ps1,
        ps2,
        ps_all
    );
    crv.in_bp_base = nurbs_hermite::quintic(ws_all);
    crv.in0_bp = nurbs_hermite::quintic(ws2);
    crv.inL_bp = nurbs_hermite::quintic(ts.shift_spans(ws_all));
    top.pc_in0_bp_t0 = Curve2d(nurbs_hermite::quintic(ps2));
    top.pc_inL_bp_tL = Curve2d(nurbs_hermite::quintic(ps_all));

    ws1.clear();
    ws2.clear();
    fit_split_inner_spans(
        ts,
        -pi,
        -pi + ts.u_cross,
        -pi + ts.u_cusp,
        false,
        ws1,
        ws2,
        ws_all,
        ps1,
        ps2,
        ps_all
    );
    crv.in_bn_base = nurbs_hermite::quintic(ws_all);
    crv.in0_bn = nurbs_hermite::quintic(ws1);
    crv.inL_bn = nurbs_hermite::quintic(ts.shift_spans(ws_all));
    top.pc_in0_bn_t0 = Curve2d(nurbs_hermite::quintic(ps1));
    top.pc_inL_bn_tL = Curve2d(nurbs_hermite::quintic(ps_all));
}

/// Fits the `-Y` front and both back inner contact branches of `ObliqueTorusSlide`.
void fit_oblique_torus_remaining_inner(
    const ObliqueTorusSlide& ts,
    ObliqueTorusTopology& top,
    ObliqueTorusCurves& crv
) {
    std::vector<nurbs_hermite::QuinticSpan> ws1;
    std::vector<nurbs_hermite::QuinticSpan> ws2;
    std::vector<nurbs_hermite::QuinticSpan> ws_all;
    std::vector<nurbs_hermite::QuinticSpan> ps1;
    std::vector<nurbs_hermite::QuinticSpan> ps2;
    std::vector<nurbs_hermite::QuinticSpan> ps_all;
    fit_split_inner_spans(
        ts,
        -ts.u_cusp,
        -ts.u_cross,
        0.0,
        true,
        ws1,
        ws2,
        ws_all,
        ps1,
        ps2,
        ps_all
    );
    crv.in0_fn = nurbs_hermite::quintic(ws_all);
    crv.inL_fn = nurbs_hermite::quintic(ts.shift_spans(ws2));
    top.pc_in0_fn_t0 = Curve2d(nurbs_hermite::quintic(ps_all));
    top.pc_inL_fn_tL = Curve2d(nurbs_hermite::quintic(ps2));
    fit_oblique_torus_back_inner(ts, top, crv);
}

/// Fits one piercing curve branch (`at_end`, `sign_y`) and its torus/wall pcurves.
void fit_one_piercing_branch(
    const ObliqueTorusSlide& ts,
    bool at_end,
    double sign_y,
    double tau_max,
    NurbsCurve& crv_out,
    Curve2d& pc_torus,
    Curve2d& pc_wall
) {
    std::vector<nurbs_hermite::QuinticSpan> ws;
    std::vector<nurbs_hermite::QuinticSpan> ps_t;
    std::vector<nurbs_hermite::QuinticSpan> ps_w;
    ts.build_spans(
        TorusPierceSampler{&ts, at_end, sign_y},
        0.0,
        tau_max,
        8,
        ws,
        ps_t,
        ps_w
    );
    crv_out = nurbs_hermite::quintic(ws);
    pc_torus = Curve2d(nurbs_hermite::quintic(ps_t));
    pc_wall = Curve2d(nurbs_hermite::quintic(ps_w));
}

/// Fits the four piercing curves and pcurves of `ObliqueTorusSlide`.
void fit_oblique_torus_piercing_curves(
    const ObliqueTorusSlide& ts,
    ObliqueTorusTopology& top,
    ObliqueTorusCurves& crv
) {
    const double tau_max = std::sqrt(ts.u_cusp - ts.u_cross);
    fit_one_piercing_branch(
        ts,
        false,
        1.0,
        tau_max,
        crv.prc0_p,
        top.pc_prc0_p_t0,
        top.pc_prc0_p_w
    );
    fit_one_piercing_branch(
        ts,
        false,
        -1.0,
        tau_max,
        crv.prc0_n,
        top.pc_prc0_n_t0,
        top.pc_prc0_n_w
    );
    fit_one_piercing_branch(
        ts,
        true,
        1.0,
        tau_max,
        crv.prcL_p,
        top.pc_prcL_p_tL,
        top.pc_prcL_p_w
    );
    fit_one_piercing_branch(
        ts,
        true,
        -1.0,
        tau_max,
        crv.prcL_n,
        top.pc_prcL_n_tL,
        top.pc_prcL_n_w
    );
}

/// Fits all outer, inner, and piercing contact curves and builds the 10-face oblique torus solid.
BRep build_oblique_torus_solid(ObliqueTorusSlide& ts) {
    ObliqueTorusTopology top;
    const Surface s_t0 = Surface::torus(
        ts.c0,
        ts.ax,
        ts.e1,
        ts.R,
        ts.r
    );
    const Surface s_tL = Surface::torus(
        ts.cL,
        ts.ax,
        ts.e1,
        ts.R,
        ts.r
    );
    top.s_t0_p = ts.b.add_surface(s_t0);
    top.s_t0_n = ts.b.add_surface(s_t0);
    top.s_tL_p = ts.b.add_surface(s_tL);
    top.s_tL_n = ts.b.add_surface(s_tL);

    ObliqueTorusCurves crv;
    fit_oblique_torus_contact_curves(ts, top, crv);
    fit_oblique_torus_remaining_inner(ts, top, crv);
    fit_oblique_torus_piercing_curves(ts, top, crv);

    top.s_wout_p = ts.b.add_surface(ts.ruled_surface(crv.out0_p));
    top.s_wout_n = ts.b.add_surface(ts.ruled_surface(crv.out0_n));
    top.s_wfp = ts.b.add_surface(ts.ruled_surface(crv.in0_fp));
    top.s_wfn = ts.b.add_surface(ts.ruled_surface(crv.in0_fn));
    top.s_wbp = ts.b.add_surface(ts.ruled_surface(crv.in_bp_base));
    top.s_wbn = ts.b.add_surface(ts.ruled_surface(crv.in_bn_base));

    build_oblique_torus_edges(
        ts,
        crv.out0_p,
        crv.outL_p,
        crv.out0_n,
        crv.outL_n,
        crv.in0_fp,
        crv.inL_fp,
        crv.in0_fn,
        crv.inL_fn,
        crv.in0_bp,
        crv.inL_bp,
        crv.in0_bn,
        crv.inL_bn,
        crv.prc0_p,
        crv.prc0_n,
        crv.prcL_p,
        crv.prcL_n,
        top
    );
    std::vector<BRepRef> faces;
    faces.reserve(10);
    emit_oblique_torus_cap_faces(ts, top, faces);
    emit_oblique_torus_wall_faces(ts, top, faces);
    brep_make::solid(ts.b, faces, "The swept solid");
    return ts.b;
}

/// Attempts the closed-form 10-face sweep for an untrimmed oblique torus past self-crossing.
bool try_slide_oblique_torus(
    const BRep& solid,
    const Vector& direction,
    const Vector& d,
    double tolerance,
    BRep& out_solid
) {
    if (!solid.is_solid() || solid.face_count() != 1)
        return false;
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    if (s.kind() != Surface::Kind::Torus || !single_face_is_untrimmed(solid))
        return false;
    const double R = s.radius();
    const double r = s.minor();
    Vector ax = s.z().normalized();
    if (ax.dot(d) < 0.0)
        ax = ax * -1.0;
    const double L = direction.magnitude();
    const double cb = ax.dot(d);
    if (!(R > r + 10.0 * tolerance && cb > 1e-6 && cb < 1.0 - 1e-6
          && R * cb * cb < r - 1e-5 * r && R * cb > r + 10.0 * tolerance))
        return false;
    const double sb = std::sqrt(1.0 - cb * cb);
    const double a_ell = R * cb;
    const double denom_cusp = std::pow(r * a_ell * R, 2.0 / 3.0);
    const double c2_cusp =
        std::clamp((denom_cusp - a_ell * a_ell) / (R * R - a_ell * a_ell), 0.0, 1.0);
    const double u_cusp = std::acos(std::sqrt(c2_cusp));
    const double den_cross = r / a_ell;
    const double c2_cross = std::clamp((den_cross * den_cross - cb * cb) / (sb * sb), 0.0, 1.0);
    const double u_cross = std::acos(std::sqrt(c2_cross));
    const double s_cross = 2.0 * R * sb * std::cos(u_cross);
    if (!(u_cross > 1e-4 && u_cusp > u_cross + 1e-4 && L > s_cross + 10.0 * tolerance))
        return false;
    ObliqueTorusSlide ts;
    ts.R = R;
    ts.r = r;
    ts.L = L;
    ts.cb = cb;
    ts.sb = sb;
    ts.den_cross = den_cross;
    ts.u_cusp = u_cusp;
    ts.u_cross = u_cross;
    ts.s_cross = s_cross;
    ts.fit_tol = std::min(1.5e-8 * (R + r), 0.1 * tolerance);
    ts.tolerance = tolerance;
    ts.ax = ax;
    ts.d = d;
    ts.direction = direction;
    ts.e1 = (ax * cb - d) * (1.0 / sb);
    ts.e2 = ax.cross(ts.e1);
    ts.c0 = s.origin();
    ts.cL = ts.c0 + direction;
    out_solid = build_oblique_torus_solid(ts);
    return true;
}

/// Bisects a zero-crossing of `s.normal_at(u, v).dot(d)` between `(ua, va)` and `(ub, vb)`.
Point bisect_nurbs_slide_contact(
    const Surface& s,
    const Vector& d,
    double ua,
    double va,
    double ga,
    double ub,
    double vb
) {
    for (int k = 0; k < 40; ++k) {
        const double um = 0.5 * (ua + ub);
        const double vm = 0.5 * (va + vb);
        if ((s.normal_at(um, vm).dot(d) > 0.0) == (ga > 0.0)) {
            ua = um;
            va = vm;
        } else {
            ub = um;
            vb = vm;
        }
    }
    return s.point_at(0.5 * (ua + ub), 0.5 * (va + vb));
}

/// Fits a plane `(centre, pn)` to `pts` and checks coplanarity within `10 * tolerance`.
bool fit_coplanar_contact_plane(
    const std::vector<Point>& pts,
    double tolerance,
    Point& centre,
    Vector& pn
) {
    if (pts.size() < 4)
        return false;
    centre = Point(0, 0, 0);
    for (const Point& p : pts)
        centre = centre + (p - Point(0, 0, 0)) * (1.0 / pts.size());
    Point p1 = centre;
    for (const Point& p : pts) {
        if (p.distance(centre) > p1.distance(centre))
            p1 = p;
    }
    pn = Vector(0, 0, 0);
    for (const Point& p : pts) {
        if ((p - centre).cross(p1 - centre).magnitude() > pn.magnitude())
            pn = (p - centre).cross(p1 - centre);
    }
    if (pn.magnitude() <= 1e-9)
        return false;
    pn = pn.normalized();
    for (const Point& p : pts) {
        if (std::abs((p - centre).dot(pn)) > 10.0 * tolerance)
            return false;
    }
    return true;
}

/// Detects whether a NURBS surface's silhouette along `d` lies in a single plane `(centre, pn)`.
bool detect_planar_nurbs_slide_contact(
    const Surface& s,
    const Vector& d,
    double tolerance,
    Point& centre,
    Vector& pn
) {
    const std::pair<double, double> dom_u = s.domain(0);
    const std::pair<double, double> dom_v = s.domain(1);
    constexpr int N = 24;
    std::array<std::array<double, N + 1>, N + 1> g{};
    for (int i = 0; i <= N; ++i) {
        const double u = dom_u.first + (dom_u.second - dom_u.first) * (i + 0.37) / (N + 1);
        for (int j = 0; j <= N; ++j) {
            const double v = dom_v.first + (dom_v.second - dom_v.first) * (j + 0.5) / (N + 1);
            g[i][j] = s.normal_at(u, v).dot(d);
        }
    }
    std::vector<Point> pts;
    for (int i = 0; i <= N; ++i) {
        const double ui = dom_u.first + (dom_u.second - dom_u.first) * (i + 0.37) / (N + 1);
        const double ui1 = dom_u.first + (dom_u.second - dom_u.first) * (i + 1.37) / (N + 1);
        for (int j = 0; j <= N; ++j) {
            const double vj = dom_v.first + (dom_v.second - dom_v.first) * (j + 0.5) / (N + 1);
            const double vj1 = dom_v.first + (dom_v.second - dom_v.first) * (j + 1.5) / (N + 1);
            if (i < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i + 1][j]) > 1e-6
                && (g[i][j] > 0.0) != (g[i + 1][j] > 0.0))
                pts.push_back(bisect_nurbs_slide_contact(
                    s,
                    d,
                    ui,
                    vj,
                    g[i][j],
                    ui1,
                    vj
                ));
            if (j < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i][j + 1]) > 1e-6
                && (g[i][j] > 0.0) != (g[i][j + 1] > 0.0))
                pts.push_back(bisect_nurbs_slide_contact(
                    s,
                    d,
                    ui,
                    vj,
                    g[i][j],
                    ui,
                    vj1
                ));
        }
    }
    return fit_coplanar_contact_plane(
        pts,
        tolerance,
        centre,
        pn
    );
}

/// Extrudes cut face `cf` of `front` along `direction` and sews `back`, walls, and `front`.
bool sew_planar_nurbs_slide_parts(
    const BRep& front,
    const BRep& back,
    int cf,
    const std::vector<int>& nf,
    const std::vector<int>& nb,
    const Vector& direction,
    double tolerance,
    BRep& out_solid
) {
    try {
        const BRep prism = extrude(brep_sew::faces(front, {cf}), direction, tolerance);
        std::vector<int> walls;
        for (int f = 2; f < prism.face_count(); ++f)
            walls.push_back(f);
        BRep front_end = brep_sew::faces(front, nf);
        front_end.transform(Xform::translation(direction[0], direction[1], direction[2]));
        out_solid = brep_sew::solid(
            {brep_sew::faces(back, nb), brep_sew::faces(prism, walls), front_end},
            tolerance
        );
        brep_make::checked(out_solid, "The swept solid");
        return true;
    } catch (const std::runtime_error&) {
        return false;
    }
}

/// Builds an oversized half-space box across `(centre, pn)` covering `solid`'s mesh bounds.
BRep make_default_half_box(const BRep& solid, const Point& centre, const Vector& pn) {
    Point lo;
    Point hi;
    const double r = 2.0 * compute_mesh_bbox({solid.mesh()}, lo, hi);
    Vector seed(0.0, 1.0, 0.0);
    if (std::abs(pn[0]) < 0.9)
        seed = Vector(1.0, 0.0, 0.0);
    const Vector x = seed.cross(pn).normalized();
    const Vector y = pn.cross(x);
    const Point mid = lo + (hi - lo) * 0.5;
    const Point o = mid - pn * (mid - centre).dot(pn);
    const std::vector<Point> box_pts = {
        o - x * r - y * r,
        o + x * r - y * r,
        o + x * r + y * r,
        o - x * r + y * r,
    };
    return extrude(face(polygon(box_pts)), pn * r);
}

/// Attempts direct split-extrude-sew translation for a 1-face NURBS solid with planar silhouette.
bool try_slide_planar_nurbs_solid(
    const BRep& solid,
    const Vector& direction,
    const Vector& d,
    double tolerance,
    BRep& out_solid
) {
    if (!solid.is_solid() || solid.face_count() != 1)
        return false;
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    if (s.kind() != Surface::Kind::Nurbs)
        return false;
    Point centre;
    Vector pn;
    if (!detect_planar_nurbs_slide_contact(
        s,
        d,
        tolerance,
        centre,
        pn
    ))
        return false;
    if (pn.dot(d) < 0.0)
        pn = pn * -1.0;

    const BRep half = make_default_half_box(solid, centre, pn);
    constexpr std::string_view cut_err = "A solid could not be cut along the contact of its motion";
    const BRep front = combined(
        solid,
        half,
        bop::Operation::Intersection,
        cut_err
    );
    const BRep back = combined(
        solid,
        half,
        bop::Operation::Difference,
        cut_err
    );
    int cf = -1;
    std::vector<int> nf;
    std::vector<int> nb;
    for (int f = 0; f < front.face_count(); ++f) {
        if (front.m_surfaces[front.m_faces[f].surface_index].kind() == Surface::Kind::Plane)
            cf = f;
        else
            nf.push_back(f);
    }
    for (int f = 0; f < back.face_count(); ++f) {
        if (back.m_surfaces[back.m_faces[f].surface_index].kind() != Surface::Kind::Plane)
            nb.push_back(f);
    }
    if (cf < 0 || nf.empty() || nb.empty())
        return false;
    return sew_planar_nurbs_slide_parts(
        front,
        back,
        cf,
        nf,
        nb,
        direction,
        tolerance,
        out_solid
    );
}

/// Constant translational velocity field callback for `slide`.
struct SlideVelocity {
    Vector d; // Unit slide direction

    /// Returns `d` at every point in space.
    Vector operator()(const Point&) const {
        return d;
    }
};

/// Contact plane detector for `slide` on quadrics, axis-aligned tori, and planar-contact NURBS.
struct SlideContactFinder {
    Vector d;               // Unit slide direction
    double tolerance = 0.0; // Coplanarity tolerance

    /// Populates `out` with the planar contact cut of `s` under translation along `d`.
    bool operator()(const Surface& s, std::vector<Cut>& out) const {
        const Vector across = d - s.z() * d.dot(s.z());
        if (s.kind() == Surface::Kind::Sphere) {
            out = {{s.origin(), d}};
            return true;
        }
        if (s.kind() == Surface::Kind::Cylinder) {
            out = {{s.origin(), across}};
            return true;
        }
        if (s.kind() == Surface::Kind::Cone) {
            const double t_ang = std::tan(s.minor());
            const Point apex = s.origin() - s.z() * (s.radius() / t_ang);
            out = {{apex, across - s.z() * (t_ang * t_ang * d.dot(s.z()))}};
            return true;
        }
        if (s.kind() == Surface::Kind::Torus && std::abs(d.dot(s.z())) < 1e-9) {
            out = {{s.origin(), d}};
            return true;
        }
        if (s.kind() == Surface::Kind::Torus && across.magnitude() < 1e-9) {
            out = {{s.origin(), s.z()}};
            return true;
        }
        if (s.kind() == Surface::Kind::Nurbs) {
            Point centre;
            Vector pn;
            if (!detect_planar_nurbs_slide_contact(
                    s,
                    d,
                    tolerance,
                    centre,
                    pn))
                return false;
            out = {{centre, pn}};
            return true;
        }
        return false;
    }
};

/// Leading-sheet extruder callback for `slide`.
struct SlideSheetExtruder {
    Vector direction;       // Translation vector
    double tolerance = 0.0; // Extrusion tolerance

    /// Extrudes `sheet` along `direction` as a single-element span vector.
    std::vector<BRep> operator()(const BRep& sheet) const {
        return {extrude(sheet, direction, tolerance)};
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Rotational solid sweep helpers (`turn`)
// ═══════════════════════════════════════════════════════════════════════════

/// Rotational velocity field `w x (p - origin)` for `turn`.
struct TurnVelocity {
    Point origin; // Axis origin
    Vector w;     // Signed unit rotation axis

    /// Evaluates the instantaneous rotational velocity at `p`.
    Vector operator()(const Point& p) const {
        return w.cross(p - origin);
    }
};

/// Replaces every reference to edge `ei` in `brep.m_wires` by the split pair `(ei, e2)`.
void replace_split_edge_in_wires(BRep& brep, int ei, int e2) {
    for (BRepWire& wire : brep.m_wires) {
        std::vector<BRepRef> next;
        for (const BRepRef& ref : wire.edges) {
            if (ref.index != ei) {
                next.push_back(ref);
            } else if (ref.orientation == BRepOrientation::Forward) {
                next.push_back({ei, BRepOrientation::Forward});
                next.push_back({e2, BRepOrientation::Forward});
            } else {
                next.push_back({e2, ref.orientation});
                next.push_back({ei, ref.orientation});
            }
        }
        wire.edges = std::move(next);
    }
}

/// Splits edge `ei` of `brep` at 3D curve parameter `thit` in `(t0, t1)` and updates pcurves/wires.
void split_edge_at_param(
    BRep& brep,
    int ei,
    double t0,
    double t1,
    double thit,
    const Point& p_split,
    double tol_floor
) {
    const BRepEdge e = brep.m_edges[ei];
    const double frac = (thit - t0) / (t1 - t0);
    const int vm = brep.add_vertex(p_split, std::max(e.tolerance, tol_floor));
    const int e2 = brep.add_edge(
        e.curve_3d_index,
        vm,
        e.end_vertex,
        e.tolerance,
        {thit, t1}
    );
    brep.m_edges[ei].end_vertex = vm;
    brep.m_edges[ei].range = {t0, thit};
    brep.m_edges[ei].pcurves.clear();
    for (const BRepCurveOnSurface& pc : e.pcurves) {
        std::pair<double, double> dom1 = brep.m_curves_2d[pc.curve_2d_index].domain();
        if (pc.range[0] < pc.range[1])
            dom1 = {pc.range[0], pc.range[1]};
        const double pm = dom1.first + frac * (dom1.second - dom1.first);
        std::array<double, 2> r2a = {0.0, 0.0};
        std::array<double, 2> r2b = {0.0, 0.0};
        if (pc.curve_2d_index_2 >= 0) {
            std::pair<double, double> dom2 = brep.m_curves_2d[pc.curve_2d_index_2].domain();
            if (pc.range_2[0] < pc.range_2[1])
                dom2 = {pc.range_2[0], pc.range_2[1]};
            const double qm = dom2.first + frac * (dom2.second - dom2.first);
            r2a = {dom2.first, qm};
            r2b = {qm, dom2.second};
        }
        brep.add_pcurve(
            ei,
            pc.surface_index,
            pc.curve_2d_index,
            pc.curve_2d_index_2,
            {dom1.first, pm},
            r2a
        );
        brep.add_pcurve(
            e2,
            pc.surface_index,
            pc.curve_2d_index,
            pc.curve_2d_index_2,
            {pm, dom1.second},
            r2b
        );
    }
    replace_split_edge_in_wires(brep, ei, e2);
}

/// Non-vertical 3D line segment parameterized over axial height `[za, zb]` for polyhedron turn.
struct PolyTurnSeg {
    double za = 0.0; // Lower axial Z coordinate
    double zb = 0.0; // Upper axial Z coordinate
    Vector ra;       // Radial vector from axis at `za`
    Vector dr;       // Radial delta `rb - ra`

    /// Evaluates squared radial distance from the rotation axis at height `z`.
    double r2(double z) const {
        const Vector r = ra + dr * ((z - za) / (zb - za));
        return r.dot(r);
    }
};

/// Upper-envelope segment interval `[z0, z1]` dominated by `segs[idx]`.
struct PolyTurnSpan {
    size_t idx = 0;  // Winning segment index in `segs`
    double z0 = 0.0; // Lower axial height
    double z1 = 0.0; // Upper axial height
};

/// Adds pairwise equal-radius crossing heights of `segs` into `cuts`.
void add_poly_turn_crossings(
    const std::vector<PolyTurnSeg>& segs,
    double tolerance,
    std::vector<double>& cuts
) {
    for (size_t i = 0; i < segs.size(); ++i) {
        for (size_t j = i + 1; j < segs.size(); ++j) {
            const double lo = std::max(segs[i].za, segs[j].za);
            const double hi = std::min(segs[i].zb, segs[j].zb);
            if (hi - lo <= 10.0 * tolerance)
                continue;
            double prev_z = lo;
            double prev_d = segs[i].r2(lo) - segs[j].r2(lo);
            for (int s = 1; s <= 16; ++s) {
                const double z = lo + (hi - lo) * s / 16.0;
                const double d = segs[i].r2(z) - segs[j].r2(z);
                if ((prev_d > 0.0 && d < 0.0) || (prev_d < 0.0 && d > 0.0)) {
                    double a = prev_z;
                    double b = z;
                    for (int it = 0; it < 50; ++it) {
                        const double m = 0.5 * (a + b);
                        const double dm = segs[i].r2(m) - segs[j].r2(m);
                        if ((dm > 0.0) == (prev_d > 0.0))
                            a = m;
                        else
                            b = m;
                    }
                    cuts.push_back(0.5 * (a + b));
                }
                prev_z = z;
                prev_d = d;
            }
        }
    }
}

/// Builds the 2D meridian profile outline of `spans_m` and revolves it a full turn.
BRep revolve_poly_turn_envelope(
    const std::vector<PolyTurnSeg>& segs,
    const std::vector<PolyTurnSpan>& spans_m,
    const Point& origin,
    const Vector& w,
    double tolerance
) {
    const Vector u = perp_unit_vector(w);
    std::vector<Curve> outline;
    const double z_first = spans_m.front().z0;
    const double z_last = spans_m.back().z1;
    const double r_first = std::sqrt(std::max(0.0, segs[spans_m.front().idx].r2(z_first)));
    const double r_last = std::sqrt(std::max(0.0, segs[spans_m.back().idx].r2(z_last)));
    if (r_first > tolerance)
        outline.push_back(Curve::line(origin + w * z_first, origin + u * r_first + w * z_first));
    for (const PolyTurnSpan& sp : spans_m) {
        const PolyTurnSeg& sg = segs[sp.idx];
        const double dz = sg.zb - sg.za;
        const double t0 = (sp.z0 - sg.za) / dz;
        const double t1 = (sp.z1 - sg.za) / dz;
        const double r0 = std::sqrt(std::max(0.0, sg.r2(sp.z0)));
        const double r1 = std::sqrt(std::max(0.0, sg.r2(sp.z1)));
        const double dr_len = sg.dr.magnitude();
        if (dr_len <= 1e-12 * dz
            || sg.ra.cross(sg.dr).magnitude() <= 1e-9 * dz * (sg.ra.magnitude() + dr_len)) {
            outline.push_back(
                Curve::line(origin + u * r0 + w * sp.z0, origin + u * r1 + w * sp.z1)
            );
        } else {
            const double tw = -sg.ra.dot(sg.dr) / (dr_len * dr_len);
            const double zw = sg.za + tw * dz;
            const double ah = (sg.ra + sg.dr * tw).magnitude();
            const double bh = dz * ah / dr_len;
            outline.push_back(Curve::hyperbola(
                origin + w * zw,
                u,
                w,
                ah,
                bh,
                std::asinh((t0 - tw) * dr_len / ah),
                std::asinh((t1 - tw) * dr_len / ah)
            ));
        }
    }
    if (r_last > tolerance)
        outline.push_back(Curve::line(origin + u * r_last + w * z_last, origin + w * z_last));
    outline.push_back(Curve::line(origin + w * z_last, origin + w * z_first));
    return revolve(
        face(outline, {}, tolerance),
        origin,
        w,
        2.0 * std::numbers::pi,
        tolerance
    );
}

/// Selects the winning upper-envelope segment spans across sorted height breakpoints `zs`.
bool select_poly_turn_upper_spans(
    const std::vector<PolyTurnSeg>& segs,
    const std::vector<double>& zs,
    double tolerance,
    std::vector<PolyTurnSpan>& spans_m
) {
    for (size_t k = 0; k + 1 < zs.size(); ++k) {
        const double z0 = zs[k];
        const double z1 = zs[k + 1];
        const double zm = 0.5 * (z0 + z1);
        size_t best = segs.size();
        double best_r2 = -1.0;
        for (size_t i = 0; i < segs.size(); ++i) {
            if (segs[i].za <= zm + tolerance && segs[i].zb >= zm - tolerance
                && segs[i].r2(zm) > best_r2) {
                best_r2 = segs[i].r2(zm);
                best = i;
            }
        }
        if (best == segs.size())
            return false;
        if (!spans_m.empty()) {
            const PolyTurnSeg& prev = segs[spans_m.back().idx];
            if (prev.zb >= z1 - tolerance
                && std::abs(prev.r2(zm) - best_r2) <= 1e-12 * (1.0 + best_r2)
                && std::abs(prev.r2(z1) - segs[best].r2(z1)) <= 1e-12 * (1.0 + best_r2)) {
                spans_m.back().z1 = z1;
                continue;
            }
        }
        spans_m.push_back({best, z0, z1});
    }
    return !spans_m.empty();
}

/// Collects non-vertical line segments `segs` and endpoint heights `cuts` from polyhedron `solid`.
bool collect_poly_turn_segments(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double tolerance,
    std::vector<PolyTurnSeg>& segs,
    std::vector<double>& cuts
) {
    for (const BRepEdge& e : solid.m_edges) {
        if (e.degenerated || e.curve_3d_index < 0
            || solid.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line)
            return false;
        Point pa = solid.m_vertices[e.start_vertex].point;
        Point pb = solid.m_vertices[e.end_vertex].point;
        double za = (pa - origin).dot(w);
        double zb = (pb - origin).dot(w);
        if (za > zb) {
            std::swap(pa, pb);
            std::swap(za, zb);
        }
        cuts.push_back(za);
        cuts.push_back(zb);
        if (zb - za > tolerance) {
            const Vector ra = (pa - origin) - w * za;
            const Vector rb = (pb - origin) - w * zb;
            segs.push_back({za, zb, ra, rb - ra});
        }
    }
    return !segs.empty();
}

/// Attempts an exact meridian revolution for a full turn of a polyhedron containing the axis.
bool try_whole_turn_polyhedron_with_axis(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double angle,
    double tolerance,
    BRep& out_solid
) {
    if (std::abs(angle) < 2.0 * std::numbers::pi - 1e-9 || !solid.is_solid())
        return false;
    for (const BRepFace& f : solid.m_faces) {
        if (solid.m_surfaces[f.surface_index].kind() != Surface::Kind::Plane)
            return false;
    }
    double z_lo = 1e300;
    double z_hi = -1e300;
    for (const BRepVertex& v : solid.m_vertices) {
        const double z = (v.point - origin).dot(w);
        z_lo = std::min(z_lo, z);
        z_hi = std::max(z_hi, z);
    }
    if (!(z_hi > z_lo + tolerance))
        return false;
    const Mesh smesh = solid.mesh();
    for (int k = 0; k < 16; ++k) {
        if (!(bop::winding(smesh, origin + w * (z_lo + (z_hi - z_lo) * (k + 0.5) / 16.0)) > 0.5))
            return false;
    }
    std::vector<PolyTurnSeg> segs;
    std::vector<double> cuts{z_lo, z_hi};
    if (!collect_poly_turn_segments(
            solid,
            origin,
            w,
            tolerance,
            segs,
            cuts))
        return false;
    add_poly_turn_crossings(segs, tolerance, cuts);
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> zs{cuts.front()};
    for (double z : cuts) {
        if (z - zs.back() > 10.0 * tolerance)
            zs.push_back(z);
    }
    std::vector<PolyTurnSpan> spans_m;
    if (!select_poly_turn_upper_spans(
            segs,
            zs,
            tolerance,
            spans_m))
        return false;
    out_solid = revolve_poly_turn_envelope(
        segs,
        spans_m,
        origin,
        w,
        tolerance
    );
    return true;
}

/// Attempts stadium-profile revolution for a full turn of a parallel-axis offset torus.
bool try_whole_turn_offset_torus(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double full_step,
    double tolerance,
    BRep& out_solid
) {
    if (!solid.is_solid() || full_step < 2.0 * std::numbers::pi - 1e-9 || solid.face_count() != 1)
        return false;
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    if (s.kind() != Surface::Kind::Torus || !single_face_is_untrimmed(solid))
        return false;
    const Vector off = (s.origin() - origin) - w * (s.origin() - origin).dot(w);
    const double d_off = off.magnitude();
    const double R = s.radius();
    const double r = s.minor();
    if (!(s.z().cross(w).magnitude() < 1e-9 && d_off > R + r + 10.0 * tolerance))
        return false;
    try {
        const Vector er = off * (1.0 / d_off);
        const Point cz = origin + w * (s.origin() - origin).dot(w);
        const Point p00 = cz + er * (d_off - R) - w * r;
        const Point p10 = cz + er * (d_off + R) - w * r;
        const Point p1m = cz + er * (d_off + R + r);
        const Point p11 = cz + er * (d_off + R) + w * r;
        const Point p01 = cz + er * (d_off - R) + w * r;
        const Point p0m = cz + er * (d_off - R - r);
        const std::vector<Curve> stadium{
            Curve::line(p00, p10),
            arc(p10, p1m, p11),
            Curve::line(p11, p01),
            arc(p01, p0m, p00),
        };
        BRep rev = revolve(
            face(stadium, {}, tolerance),
            origin,
            w,
            2.0 * std::numbers::pi,
            tolerance
        );
        if (!rev.is_solid())
            return false;
        out_solid = std::move(rev);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

/// Splits circular edges of `whole` where they intersect the rotation axis `(origin, w)`.
void split_circle_edges_on_turn_axis(
    BRep& whole,
    const Point& origin,
    const Vector& w,
    double sew_tol
) {
    const int orig_ne = whole.edge_count();
    for (int ei = 0; ei < orig_ne; ++ei) {
        const BRepEdge e = whole.m_edges[ei];
        if (e.degenerated || e.curve_3d_index < 0
            || whole.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Circle)
            continue;
        const Curve& c = whole.m_curves_3d[e.curve_3d_index];
        const std::pair<double, double> rng = whole.edge_range(ei);
        const double zw = c.z().dot(w);
        Point ph = origin + w * (c.origin() - origin).dot(w);
        if (std::abs(zw) > 1e-9)
            ph = origin + w * ((c.origin() - origin).dot(c.z()) / zw);
        if (std::abs(ph.distance(c.origin()) - c.radius()) > 10.0 * sew_tol)
            continue;
        const double thit = c.closest_parameter(ph);
        if (!(thit > rng.first + 10.0 * sew_tol && thit < rng.second - 10.0 * sew_tol))
            continue;
        const Point phit = c.point_at(thit);
        const Point paxis = origin + w * (phit - origin).dot(w);
        if (phit.distance(paxis) > 10.0 * sew_tol)
            continue;
        split_edge_at_param(
            whole,
            ei,
            rng.first,
            rng.second,
            thit,
            paxis,
            sew_tol
        );
    }
}

/// Cuts `solid` across `(o_cut, er)`, drops cut-plane faces, and sews the subdivided outer shell.
BRep subdivide_cylinder_across_contact(
    const BRep& solid,
    const Point& o_cut,
    const Vector& et,
    const Vector& er,
    const Vector& w,
    double r_box,
    double tolerance,
    double& sew_tol
) {
    const std::vector<Point> poly{
        o_cut - et * r_box - w * r_box,
        o_cut + et * r_box - w * r_box,
        o_cut + et * r_box + w * r_box,
        o_cut - et * r_box + w * r_box,
    };
    const BRep half_x = extrude(face(polygon(poly), {}, tolerance), er * r_box, tolerance);
    const BRep h_out = combined(
        solid,
        half_x,
        bop::Operation::Intersection,
        "A solid could not be cut along the contact of its motion"
    );
    const BRep h_in = combined(
        solid,
        half_x,
        bop::Operation::Difference,
        "A solid could not be cut along the contact of its motion"
    );
    std::vector<int> keep_out;
    std::vector<int> keep_in;
    sew_tol = std::max(tolerance, 1e-7);
    const std::array<const BRep*, 2> halves{&h_out, &h_in};
    const std::array<std::vector<int>*, 2> keeps{&keep_out, &keep_in};
    for (int pass = 0; pass < 2; ++pass) {
        const BRep& hp = *halves[pass];
        for (int f = 0; f < hp.face_count(); ++f) {
            sew_tol = std::max(sew_tol, hp.m_faces[f].tolerance);
            const Surface& s = hp.m_surfaces[hp.m_faces[f].surface_index];
            const bool on_xcut = s.kind() == Surface::Kind::Plane
                && s.z().cross(er).magnitude() < 1e-9
                && std::abs((s.origin() - o_cut).dot(er)) < 1e-6 * r_box;
            if (!on_xcut)
                keeps[pass]->push_back(f);
        }
        for (const BRepEdge& e : hp.m_edges)
            sew_tol = std::max(sew_tol, e.tolerance);
    }
    return contour_detail::sew_sheets_outward(
        {{&h_out, std::move(keep_out)}, {&h_in, std::move(keep_in)}},
        sew_tol
    );
}

/// Revolves leading faces of subdivided transverse cylinder `whole` and sews trailing faces.
bool finish_transverse_cylinder_turn(
    BRep& whole,
    const Point& origin,
    const Vector& w,
    double full_step,
    double sew_tol,
    double tolerance,
    BRep& out_solid
) {
    split_circle_edges_on_turn_axis(
        whole,
        origin,
        w,
        sew_tol
    );
    const std::vector<Mesh> wmeshes = whole.face_meshes();
    const TurnVelocity vel{origin, w};
    std::vector<int> t_ids;
    std::vector<int> l_ids;
    for (int f = 0; f < whole.face_count(); ++f) {
        if (lead(
                whole,
                f,
                wmeshes[f],
                vel
            ).second > 1e-6)
            l_ids.push_back(f);
        else
            t_ids.push_back(f);
    }
    if (t_ids.empty() || l_ids.empty())
        return false;
    const BRep rev_l = revolve_turn(
        brep_sew::faces(whole, l_ids),
        origin,
        w,
        full_step,
        tolerance
    );
    std::vector<int> keep_rev;
    const int nl = static_cast<int>(l_ids.size());
    for (int f = 0; f < nl; ++f)
        keep_rev.push_back(2 * f + 1);
    for (int f = 2 * nl; f < rev_l.face_count(); ++f)
        keep_rev.push_back(f);
    out_solid = contour_detail::sew_sheets_outward(
        {{&whole, std::move(t_ids)}, {&rev_l, std::move(keep_rev)}},
        sew_tol
    );
    brep_make::checked(out_solid, "The swept solid");
    return true;
}

/// Extracts contact frame and bounding size for a 3-face cylinder transverse to `(origin, w)`.
bool detect_transverse_cylinder_frame(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double full_step,
    double tolerance,
    Point& o_cut,
    Vector& et,
    Vector& er,
    double& r_box
) {
    if (!solid.is_solid() || solid.face_count() != 3 || full_step > std::numbers::pi + 1e-9)
        return false;
    int cyl_f = -1;
    int p0 = -1;
    int p1 = -1;
    for (int f = 0; f < 3; ++f) {
        const Surface::Kind sk = solid.m_surfaces[solid.m_faces[f].surface_index].kind();
        if (sk == Surface::Kind::Cylinder)
            cyl_f = f;
        else if (sk == Surface::Kind::Plane && p0 < 0)
            p0 = f;
        else if (sk == Surface::Kind::Plane)
            p1 = f;
    }
    if (cyl_f < 0 || p0 < 0 || p1 < 0)
        return false;
    const Surface& sc = solid.m_surfaces[solid.m_faces[cyl_f].surface_index];
    const Surface& sp0 = solid.m_surfaces[solid.m_faces[p0].surface_index];
    const Surface& sp1 = solid.m_surfaces[solid.m_faces[p1].surface_index];
    et = sc.z().normalized();
    if (!(std::abs(et.dot(w)) < 1e-9 && sp0.z().cross(et).magnitude() < 1e-9
          && sp1.z().cross(et).magnitude() < 1e-9))
        return false;
    er = et.cross(w).normalized();
    double d_r = (sc.origin() - origin).dot(er);
    if (d_r < 0.0) {
        et = et * -1.0;
        er = er * -1.0;
        d_r = -d_r;
    }
    const double y0 = std::min((sp0.origin() - origin).dot(et), (sp1.origin() - origin).dot(et));
    const double y1 = std::max((sp0.origin() - origin).dot(et), (sp1.origin() - origin).dot(et));
    if (!(d_r >= sc.radius() - 10.0 * tolerance && y0 >= -10.0 * tolerance
          && y1 > y0 + 10.0 * tolerance))
        return false;
    r_box = 4.0 * (d_r + sc.radius() + std::abs(y1) + 1.0);
    o_cut = origin + w * (sc.origin() - origin).dot(w) + er * d_r;
    return true;
}

/// Attempts direct leading-sheet revolution and sewing for a 3-face transverse cylinder (`<= pi`).
bool try_half_turn_transverse_cylinder(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double full_step,
    double tolerance,
    BRep& out_solid
) {
    Point o_cut;
    Vector et;
    Vector er;
    double r_box = 0.0;
    if (!detect_transverse_cylinder_frame(
            solid,
            origin,
            w,
            full_step,
            tolerance,
            o_cut,
            et,
            er,
            r_box))
        return false;
    try {
        double sew_tol = 0.0;
        BRep whole = subdivide_cylinder_across_contact(
            solid,
            o_cut,
            et,
            er,
            w,
            r_box,
            tolerance,
            sew_tol
        );
        return finish_transverse_cylinder_turn(
            whole,
            origin,
            w,
            full_step,
            sew_tol,
            tolerance,
            out_solid
        );
    } catch (const std::exception&) {
        return false;
    }
}

/// Rotates `b_in` around `(origin, w)` by `ang` radians.
BRep rotated_around_axis(
    const BRep& b_in,
    const Point& origin,
    const Vector& w,
    double ang
) {
    BRep cp = b_in;
    const Xform xf = Xform::translation(origin[0], origin[1], origin[2])
        * (Xform::rotation(w, ang) * Xform::translation(-origin[0], -origin[1], -origin[2]));
    cp.transform(xf);
    return cp;
}

/// Builds a half-space box of half-width `2 * size` centered on `mid` through `o_pt` along `n_raw`.
BRep make_contact_half_box(
    const Point& mid,
    const Point& o_pt,
    const Vector& n_raw,
    double size,
    double tol
) {
    const Vector z = n_raw.normalized();
    const Vector x = perp_unit_vector(z);
    const Vector y = z.cross(x);
    const Point o = mid - z * (mid - o_pt).dot(z);
    const double r = 2.0 * size;
    const std::vector<Point> poly{
        o - x * r - y * r,
        o + x * r - y * r,
        o + x * r + y * r,
        o - x * r + y * r,
    };
    return extrude(face(polygon(poly), {}, tol), z * r, tol);
}

/// Detects a coaxial revolution solid containing a slant cone whose axis intersects `(origin, w)`.
bool detect_coaxial_slant_cone_solid(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double tolerance,
    Vector& a_rev,
    Point& p_rev
) {
    if (!solid.is_solid())
        return false;
    bool has_slant_cone = false;
    a_rev = Vector(0, 0, 0);
    p_rev = Point(0, 0, 0);
    for (const BRepFace& fc : solid.m_faces) {
        const Surface& s = solid.m_surfaces[fc.surface_index];
        if (s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Cylinder
            || s.kind() == Surface::Kind::Torus) {
            const Vector sz = s.z().normalized();
            if (a_rev.magnitude() == 0.0) {
                a_rev = sz;
                p_rev = s.origin();
            } else {
                const Vector d = s.origin() - p_rev;
                if (a_rev.cross(sz).magnitude() > 1e-9
                    || (d - a_rev * d.dot(a_rev)).magnitude() > 10.0 * tolerance)
                    return false;
            }
            if (s.kind() == Surface::Kind::Cone)
                has_slant_cone = true;
        }
    }
    const Vector xw = a_rev.cross(w);
    if (!has_slant_cone || xw.magnitude() < 1e-9 || std::abs(a_rev.dot(w)) < 1e-9
        || std::abs((p_rev - origin).dot(xw.normalized())) > 10.0 * tolerance)
        return false;
    for (const BRepFace& fc : solid.m_faces) {
        const Surface& s = solid.m_surfaces[fc.surface_index];
        if (s.kind() == Surface::Kind::Plane) {
            if (s.z().cross(a_rev).magnitude() > 1e-9)
                return false;
        } else if (s.kind() == Surface::Kind::Sphere) {
            const Vector d = s.origin() - p_rev;
            if ((d - a_rev * d.dot(a_rev)).magnitude() > 10.0 * tolerance)
                return false;
        } else if (s.kind() != Surface::Kind::Cone && s.kind() != Surface::Kind::Cylinder
                   && s.kind() != Surface::Kind::Torus) {
            return false;
        }
    }
    return true;
}

/// Revolves 1-face sheet `sh` across `spans` steps around `(origin, w)` and unions into `res`.
void union_revolved_sheet_spans(
    BRep& res,
    const BRep& sh,
    const Point& origin,
    const Vector& w,
    int spans,
    double step,
    double tol
) {
    constexpr std::string_view u_err = "What a face sweeps could not be united with the solid";
    for (int k = 0; k < spans; ++k) {
        const BRep r_sh = rotated_around_axis(
            sh,
            origin,
            w,
            k * step
        );
        const BRep swept = revolve_turn(
            r_sh,
            origin,
            w,
            step,
            tol
        );
        res = combined(
            res,
            swept,
            bop::Operation::Union,
            u_err
        );
    }
}

/// Unions revolved meridian cut faces and non-cone exterior faces of `h_neg`/`h_pos` into `res`.
void union_coaxial_slant_cone_faces(
    BRep& res,
    const BRep& h_neg,
    const BRep& h_pos,
    const BRep& h_ax,
    const Point& m,
    const Vector& n_mer,
    const Point& origin,
    const Vector& w,
    int spans,
    double step,
    double size,
    double tol
) {
    for (bop::Operation op_ax : {bop::Operation::Intersection, bop::Operation::Difference}) {
        const BRep q = combined(
            h_neg,
            h_ax,
            op_ax,
            "A solid could not be cut along the contact of its motion"
        );
        for (int f = 0; f < q.face_count(); ++f) {
            const Surface& s = q.m_surfaces[q.m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Plane && s.z().cross(n_mer).magnitude() < 1e-9
                && std::abs((s.origin() - m).dot(n_mer)) < 1e-7 * (1.0 + size))
                union_revolved_sheet_spans(
                    res,
                    brep_sew::faces(q, {f}),
                    origin,
                    w,
                    spans,
                    step,
                    tol
                );
        }
    }
    for (const BRep* hb : {&h_neg, &h_pos}) {
        for (int f = 0; f < hb->face_count(); ++f) {
            const Surface& s = hb->m_surfaces[hb->m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Cone)
                continue;
            if (s.kind() == Surface::Kind::Plane && s.z().cross(n_mer).magnitude() < 1e-9
                && std::abs((s.origin() - m).dot(n_mer)) < 1e-7 * (1.0 + size))
                continue;
            union_revolved_sheet_spans(
                res,
                brep_sew::faces(*hb, {f}),
                origin,
                w,
                spans,
                step,
                tol
            );
        }
    }
}

/// Computes vertex bounding midpoint and diagonal extent of `solid`.
double compute_vertex_bbox_mid(const BRep& solid, Point& out_mid) {
    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : solid.m_vertices) {
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], v.point[k]);
            hi[k] = std::max(hi[k], v.point[k]);
        }
    }
    out_mid = lo + (hi - lo) * 0.5;
    return lo.distance(hi);
}

/// Unites `solid` with its `1..spans` rotated copies around `(origin, w)` by `step`.
BRep unite_rotated_slant_cone_steps(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    int spans,
    double step
) {
    constexpr std::string_view u_err = "What a face sweeps could not be united with the solid";
    BRep res = solid;
    for (int k = 1; k <= spans; ++k) {
        const BRep rot = rotated_around_axis(
            solid,
            origin,
            w,
            k * step
        );
        res = combined(
            res,
            rot,
            bop::Operation::Union,
            u_err
        );
    }
    return res;
}

/// Builds meridian half-sections of `solid` across `(m, n_mer)` and unites them with rotated steps.
BRep build_coaxial_slant_cone_union(
    const BRep& solid,
    const Point& mid,
    const Point& m,
    const Vector& n_mer,
    const Point& origin,
    const Vector& w,
    int spans,
    double step,
    double size,
    double tol
) {
    const BRep h_mer = make_contact_half_box(
        mid,
        m,
        n_mer,
        size,
        tol
    );
    const BRep h_ax = make_contact_half_box(
        mid,
        m,
        w.cross(n_mer).normalized(),
        size,
        tol
    );
    constexpr std::string_view c_err = "A solid could not be cut along the contact of its motion";
    const BRep h_neg = combined(
        solid,
        h_mer,
        bop::Operation::Difference,
        c_err
    );
    const BRep h_pos = combined(
        solid,
        h_mer,
        bop::Operation::Intersection,
        c_err
    );
    BRep res = unite_rotated_slant_cone_steps(
        solid,
        origin,
        w,
        spans,
        step
    );
    union_coaxial_slant_cone_faces(
        res,
        h_neg,
        h_pos,
        h_ax,
        m,
        n_mer,
        origin,
        w,
        spans,
        step,
        size,
        tol
    );
    brep_make::checked(res, "The swept solid");
    return res;
}

/// Sweeps a coaxial slant-cone solid around an intersecting skew axis via meridian section union.
bool try_coaxial_slant_cone_turn(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    int spans,
    double step,
    double tolerance,
    BRep& out_solid
) {
    Vector a_rev;
    Point p_rev;
    if (!detect_coaxial_slant_cone_solid(
        solid,
        origin,
        w,
        tolerance,
        a_rev,
        p_rev
    ))
        return false;
    Point mid;
    const double size = compute_vertex_bbox_mid(solid, mid);
    const double tol = std::max(tolerance, 1e-9 * size);
    const Vector d = p_rev - origin;
    const double aw = a_rev.dot(w);
    const Point m = origin + w * ((d.dot(w) - aw * d.dot(a_rev)) / (1.0 - aw * aw));
    const Vector n_mer = a_rev.cross(w).normalized();
    out_solid = build_coaxial_slant_cone_union(
        solid,
        mid,
        m,
        n_mer,
        origin,
        w,
        spans,
        step,
        size,
        tol
    );
    return true;
}

/// Callable full-turn sheet revolver used when `solid` clears the rotation axis in one sector.
struct WholeTurnSheetRevolver {
    Point origin;           // Axis origin
    Vector w;               // Signed unit rotation axis
    double tolerance = 0.0; // Revolution tolerance

    /// Revolves `sheet` by a full `2 pi` turn around `(origin, w)`.
    BRep operator()(const BRep& sheet) const {
        return revolve_turn(
            sheet,
            origin,
            w,
            2.0 * std::numbers::pi,
            tolerance
        );
    }
};

/// Builds `whole_turn_sweep` when `solid` clears `(origin, w)` and spans `< 2 pi`.
std::function<BRep(const BRep&)> maybe_build_whole_turn_revolver(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double full_step,
    double tolerance
) {
    if (full_step < 2.0 * std::numbers::pi - 1e-9 || !solid.is_solid())
        return nullptr;
    double r_min = 1e300;
    double phi_lo = 0.0;
    double phi_hi = 0.0;
    Vector u0(0, 0, 0);
    for (const BRepVertex& v : solid.m_vertices) {
        const Vector rad = (v.point - origin) - w * (v.point - origin).dot(w);
        if (rad.magnitude() > u0.magnitude())
            u0 = rad;
    }
    if (!u0.normalize_self())
        return nullptr;
    const Vector v0 = w.cross(u0);
    for (const Point& p : solid.mesh().to_vertices_and_faces().first) {
        const Vector rad = (p - origin) - w * (p - origin).dot(w);
        r_min = std::min(r_min, rad.magnitude());
        if (rad.magnitude() > tolerance) {
            const double phi = std::atan2(rad.dot(v0), rad.dot(u0));
            phi_lo = std::min(phi_lo, phi);
            phi_hi = std::max(phi_hi, phi);
        }
    }
    if (r_min > 10.0 * tolerance && (phi_hi - phi_lo) < 2.0 * std::numbers::pi - 1e-3)
        return WholeTurnSheetRevolver{origin, w, tolerance};
    return nullptr;
}

/// Contact plane detector for `turn` on planes, spheres, and axis-aligned or intersecting quadrics.
struct TurnContactFinder {
    const BRep* solid = nullptr; // Input solid for cone/cylinder vertex extent bounds
    Point origin;                // Rotation axis origin
    Vector w;                    // Signed unit rotation axis
    double tolerance = 0.0;      // Geometric tolerance

    /// Populates `out` with planar contact cuts of `s` under rotation about `(origin, w)`.
    bool operator()(const Surface& s, std::vector<Cut>& out) const {
        const Vector a = s.z().normalized();
        const Vector xw = a.cross(w);
        const bool parallel_quadric =
            (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone
             || s.kind() == Surface::Kind::Torus)
            && xw.magnitude() < 1e-9;
        if (s.kind() == Surface::Kind::Plane) {
            out = {{origin, xw}};
        } else if (s.kind() == Surface::Kind::Sphere || parallel_quadric) {
            const Vector off = (s.origin() - origin) - w * (s.origin() - origin).dot(w);
            out = {{s.origin(), w.cross(off)}};
            double span_r = s.radius();
            if (s.kind() == Surface::Kind::Torus)
                span_r += s.minor();
            if (s.kind() == Surface::Kind::Cone) {
                double max_z = 0.0;
                for (const BRepVertex& v : solid->m_vertices)
                    max_z = std::max(max_z, std::abs((v.point - s.origin()).dot(a)));
                span_r += max_z * std::abs(std::tan(s.minor()));
            }
            if (off.magnitude() > 1e-12 && off.magnitude() < span_r - tolerance)
                out.push_back({origin, off});
        } else if ((s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone)
                   && std::abs((s.origin() - origin).dot(xw.normalized())) < tolerance) {
            const Vector d = s.origin() - origin;
            const double aw = a.dot(w);
            const Point m = origin + w * ((d.dot(w) - aw * d.dot(a)) / (1.0 - aw * aw));
            out = {{m, xw}};
            if (s.kind() == Surface::Kind::Cylinder) {
                out.push_back({m, a});
            } else {
                const Point apex = s.origin() - s.z() * (s.radius() / std::tan(s.minor()));
                const double cs = std::cos(s.minor());
                out.push_back({apex - a * ((apex - m).dot(a) * cs * cs), a});
            }
        } else if (s.kind() == Surface::Kind::Cylinder && std::abs(a.dot(w)) < 1e-9) {
            const Point c0 = s.origin() - a * (s.origin() - origin).dot(a);
            const Vector rad = (c0 - origin) - w * (c0 - origin).dot(w);
            out = {{c0, w.cross(a)}};
            double lo_a = 1e300;
            double hi_a = -1e300;
            for (const BRepVertex& v : solid->m_vertices) {
                const double q = (v.point - origin).dot(a);
                lo_a = std::min(lo_a, q);
                hi_a = std::max(hi_a, q);
            }
            if (lo_a < -tolerance && hi_a > tolerance)
                out.push_back({origin, a});
            if (rad.magnitude() <= s.radius() + tolerance)
                out.push_back({c0, w});
        } else {
            return false;
        }
        for (const Cut& c : out) {
            if (!(c.normal.magnitude() > 1e-12))
                return false;
        }
        return true;
    }
};

/// Multi-span leading-sheet revolver for `turn` that splits axis-crossing line edges first.
struct TurnSheetRevolver {
    Point origin;           // Rotation axis origin
    Vector w;               // Signed unit rotation axis
    int spans = 1;          // Number of angular sub-spans (`<= pi` each)
    double step = 0.0;      // Angular step per span
    double tolerance = 0.0; // Geometric tolerance

    /// Splits line edges crossing `(origin, w)` and revolves `raw_sheet` across `spans` steps.
    std::vector<BRep> operator()(const BRep& raw_sheet) const {
        BRep sheet = raw_sheet;
        const int orig_ne = sheet.edge_count();
        for (int ei = 0; ei < orig_ne; ++ei) {
            const BRepEdge e = sheet.m_edges[ei];
            if (e.degenerated || e.curve_3d_index < 0)
                continue;
            const Curve& c = sheet.m_curves_3d[e.curve_3d_index];
            if (c.kind() != Curve::Kind::Line)
                continue;
            const std::pair<double, double> rng = sheet.edge_range(ei);
            const Vector dir = c.x();
            const Vector xw = dir.cross(w);
            if (xw.magnitude() <= 1e-9)
                continue;
            const Point p0 = c.point_at(rng.first);
            if (std::abs((p0 - origin).dot(xw.normalized())) > tolerance)
                continue;
            const Vector d = p0 - origin;
            const double aw = dir.dot(w);
            const double thit = rng.first + (aw * d.dot(w) - d.dot(dir)) / (1.0 - aw * aw);
            if (!(thit > rng.first + 10.0 * tolerance && thit < rng.second - 10.0 * tolerance))
                continue;
            const Point phit = c.point_at(thit);
            const Point paxis = origin + w * (phit - origin).dot(w);
            if (phit.distance(paxis) > tolerance)
                continue;
            split_edge_at_param(
                sheet,
                ei,
                rng.first,
                rng.second,
                thit,
                paxis,
                tolerance
            );
        }
        std::vector<BRep> swept;
        for (int k = 0; k < spans; ++k) {
            const BRep start = rotated_around_axis(
                sheet,
                origin,
                w,
                k * step
            );
            swept.push_back(revolve_turn(
                start,
                origin,
                w,
                step,
                tolerance
            ));
        }
        return swept;
    }
};

/// Single-part sheet revolver callback for `through_contact` inside `turn`.
struct TurnPartRevolver {
    Point origin;           // Rotation axis origin
    Vector w;               // Signed unit rotation axis
    double tolerance = 0.0; // Revolution tolerance

    /// Revolves `sheet` around `(origin, w)` by `part`.
    BRep operator()(const BRep& sheet, double part) const {
        return revolve(
            sheet,
            origin,
            w,
            part,
            tolerance
        );
    }
};

/// Whole-shell non-planar contact fallback callback for `turn`.
struct TurnWholeFallback {
    const BRep* solid = nullptr; // Input solid
    Point origin;                // Rotation axis origin
    Vector w;                    // Signed unit rotation axis
    double full_angle = 0.0;     // Total absolute turn angle
    double tolerance = 0.0;      // Revolution tolerance
    int spans = 1;               // Sub-span count

    /// Runs `through_contact` over the entire turn as one shell.
    BRep operator()() const {
        return through_contact(
            *solid,
            TurnVelocity{origin, w},
            TurnPartRevolver{origin, w, tolerance},
            full_angle,
            tolerance,
            spans
        );
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Helical sheet and solid sweep helpers (`screw`)
// ═══════════════════════════════════════════════════════════════════════════

/// Builds the rigid helical transform about `(origin, w)` with reduced pitch `c` at `angle`.
Xform screw_xform(
    const Point& origin,
    const Vector& w,
    double c,
    double angle
) {
    const Xform shift = Xform::translation(w[0] * c * angle, w[1] * c * angle, w[2] * c * angle);
    const Xform rot = Xform::translation(origin[0], origin[1], origin[2])
        * (Xform::rotation(w, angle) * Xform::translation(-origin[0], -origin[1], -origin[2]));
    return shift * rot;
}

/// Instantaneous screw velocity field `w x (p - origin) + w * c`.
struct ScrewVelocity {
    Point origin;   // Screw axis origin
    Vector w;       // Signed unit screw axis
    double c = 0.0; // Reduced pitch `pitch / (2 pi)`

    /// Evaluates the helical velocity vector at `p`.
    Vector operator()(const Point& p) const {
        return w.cross(p - origin) + w * c;
    }
};

/// Samples mesh-triangle fallback normal-along-screw-velocity bounds on `sheet`.
void sample_screw_sheet_mesh_lead(
    const BRep& sheet,
    const ScrewVelocity& velocity,
    const std::vector<BRepOrientation>& turned,
    double& least,
    double& most
) {
    const std::vector<Mesh> meshes = sheet.face_meshes();
    for (int f = 0; f < sheet.face_count(); ++f) {
        const Surface& s = sheet.m_surfaces[sheet.m_faces[f].surface_index];
        double f_sign = -1.0;
        if (turned[f] == BRepOrientation::Forward)
            f_sign = 1.0;
        const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
            meshes[f].to_vertices_and_faces();
        for (const std::vector<size_t>& t : vf.second) {
            const Point centroid = vf.first[t[0]]
                + ((vf.first[t[1]] - vf.first[t[0]]) + (vf.first[t[2]] - vf.first[t[0]]))
                    * (1.0 / 3.0);
            const std::pair<double, double> uv = s.closest_parameters(centroid);
            const double d =
                s.normal_at(uv.first, uv.second).dot(velocity(s.point_at(uv.first, uv.second)))
                * f_sign;
            least = std::min(least, d);
            most = std::max(most, d);
        }
    }
}

/// Samples normal-along-screw-velocity signs across edges and faces of `sheet`.
bool classify_screw_sheet_direction(
    const BRep& sheet,
    const ScrewVelocity& velocity,
    const std::vector<BRepOrientation>& turned,
    double tolerance,
    std::vector<int>& uses
) {
    const int nf = sheet.face_count();
    double least = 0.0;
    double most = 0.0;
    for (int f = 0; f < nf; ++f) {
        const BRepFace& fc = sheet.m_faces[f];
        const Surface& s = sheet.m_surfaces[fc.surface_index];
        double f_sign = -1.0;
        if (turned[f] == BRepOrientation::Forward)
            f_sign = 1.0;
        for (const BRepRef& wr : fc.wires) {
            for (const BRepRef& r : sheet.m_wires[wr.index].edges) {
                const BRepEdge& e = sheet.m_edges[r.index];
                if (e.degenerated)
                    continue;
                ++uses[r.index];
                for (const BRepCurveOnSurface& use : e.pcurves) {
                    if (use.surface_index != fc.surface_index)
                        continue;
                    const Curve2d pc = sheet.pcurve(use);
                    const std::pair<double, double> dom = pc.domain();
                    for (double t : {0.2, 0.5, 0.8}) {
                        const Point uv = pc.point_at(dom.first + (dom.second - dom.first) * t);
                        const double d =
                            s.normal_at(uv[0], uv[1]).dot(velocity(s.point_at(uv[0], uv[1])))
                            * f_sign;
                        least = std::min(least, d);
                        most = std::max(most, d);
                    }
                }
            }
        }
    }
    if (most <= tolerance && least >= -tolerance)
        sample_screw_sheet_mesh_lead(
            sheet,
            velocity,
            turned,
            least,
            most
        );
    const double slack = std::max(tolerance, 1e-4 * (most - least));
    require(most > tolerance || least < -tolerance, "The profile lies along its own screw motion");
    require(
        !(most > slack && least < -slack),
        "The profile's faces look both ways along the screw motion"
    );
    return most > -least;
}

/// Fits the quintic Hermite helical template `(cos t, sin t, c * t)` on `[0, amount]`.
NurbsCurve build_screw_trig_curve(
    const BRep& sheet,
    const Point& origin,
    const Vector& w,
    double c,
    double amount,
    double tolerance,
    bool refine_spans,
    double r_ref
) {
    double r_max = std::max(1.0, r_ref);
    for (const BRepVertex& v : sheet.m_vertices) {
        const Vector d = v.point - origin;
        r_max = std::max(r_max, (d - w * d.dot(w)).magnitude());
    }
    double h_max = std::numbers::pi / 12.0;
    if (refine_spans)
        h_max = std::min(
            std::numbers::pi / 7.0,
            std::pow(46080.0 * (0.5 * tolerance) / r_max, 1.0 / 6.0)
        );
    const int m = std::max(3, static_cast<int>(std::ceil(amount / h_max - 1e-9)));
    const double h = amount / m;
    std::vector<nurbs_hermite::QuinticSpan> trig_spans(m);
    Point kp;
    Vector dp;
    Vector ddp;
    double kt = 0.0;
    for (int k = 0; k <= m; ++k) {
        const double nt = k * h;
        const double cs = std::cos(nt);
        const double sn = std::sin(nt);
        const Point np(cs, sn, c * nt);
        const Vector ndp(-sn, cs, c);
        const Vector nddp(-cs, -sn, 0.0);
        if (k > 0)
            trig_spans[k - 1] = {kt, nt, kp, np, dp, ndp, ddp, nddp};
        kt = nt;
        kp = np;
        dp = ndp;
        ddp = nddp;
    }
    return nurbs_hermite::quintic(trig_spans);
}

/// Builder state for `screw_sheet` constructing start/end caps, helical rails, and tensor walls.
struct ScrewSheetBuilder {
    const BRep& sheet;                        // Input sheet profile
    Point origin;                             // Screw axis origin
    Vector w;                                 // Signed unit screw axis
    double c = 0.0;                           // Reduced pitch `pitch / (2 pi)`
    double amount = 0.0;                      // Angular sweep extent
    double tolerance = 0.0;                   // Construction tolerance
    NurbsCurve trig;                          // Fitted helical trajectory template curve
    Xform end;                                // End helical rigid transform
    BRep b;                                   // Output BRep solid under construction
    std::array<std::vector<int>, 2> vertices; // Cached start/end vertex indices
    std::array<std::vector<int>, 2> edges;    // Cached start/end edge indices
    std::vector<int> rails;                   // Cached helical rail edge indices

    /// Returns or creates vertex `i` on the start (`last = 0`) or end (`last = 1`) cap.
    int vertex(int i, int last) {
        if (vertices[last][i] < 0) {
            const BRepVertex& v = sheet.m_vertices[i];
            Point pt = v.point;
            if (last != 0)
                pt = end.transform_point(v.point);
            vertices[last][i] = b.add_vertex(pt, std::max(v.tolerance, tolerance));
        }
        return vertices[last][i];
    }

    /// Returns or creates edge `i` on the start (`last = 0`) or end (`last = 1`) cap.
    int edge(int i, int last) {
        if (edges[last][i] < 0) {
            const BRepEdge& e = sheet.m_edges[i];
            int curve = -1;
            if (!e.degenerated) {
                Curve crv = sheet.m_curves_3d[e.curve_3d_index];
                if (last != 0)
                    crv.transform(end);
                curve = b.add_curve_3d(crv);
            }
            edges[last][i] = b.add_edge(
                curve,
                vertex(e.start_vertex, last),
                vertex(e.end_vertex, last),
                std::max(e.tolerance, tolerance),
                e.range
            );
        }
        return edges[last][i];
    }

    /// Returns or creates the helical rail edge swept by sheet vertex `i`.
    int rail(int i) {
        if (rails[i] >= 0)
            return rails[i];
        const Point p = sheet.m_vertices[i].point;
        const Point base = origin + w * (p - origin).dot(w);
        const Vector rx = p - base;
        const Vector ry = w.cross(rx);
        NurbsCurve rc = trig;
        for (int j = 0; j < trig.cv_count(); ++j) {
            const Point g = trig.get_cv(j);
            Point q = base + rx * g[0] + ry * g[1] + w * g[2];
            if (j == 0)
                q = p;
            else if (j + 1 == trig.cv_count())
                q = end.transform_point(p);
            rc.set_cv(j, q);
        }
        rails[i] = b.add_edge(
            b.add_curve_3d(Curve(rc)),
            vertex(i, 0),
            vertex(i, 1),
            tolerance
        );
        return rails[i];
    }

    /// Clones face `f` of `sheet` onto the start (`last = 0`) or end (`last = 1`) cap of `b`.
    int cap(int f, int last) {
        const BRepFace& fc = sheet.m_faces[f];
        Surface s = sheet.m_surfaces[fc.surface_index];
        if (last != 0)
            s.transform(end);
        const int si = b.add_surface(s);
        std::vector<BRepRef> wires;
        for (const BRepRef& wr : fc.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : sheet.m_wires[wr.index].edges) {
                const int made = edge(r.index, last);
                for (const BRepCurveOnSurface& pc : sheet.m_edges[r.index].pcurves) {
                    if (pc.surface_index != fc.surface_index)
                        continue;
                    const int c2d_1 = b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index]);
                    int c2d_2 = -1;
                    if (pc.curve_2d_index_2 >= 0)
                        c2d_2 = b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index_2]);
                    b.add_pcurve(
                        made,
                        si,
                        c2d_1,
                        c2d_2,
                        pc.range,
                        pc.range_2
                    );
                }
                refs.push_back({made, r.orientation});
            }
            wires.push_back({b.add_wire(refs), wr.orientation});
        }
        return b.add_face(si, wires, std::max(fc.tolerance, tolerance));
    }

    /// Builds the tensor-product helical NURBS surface swept by clamped profile curve `uc`.
    NurbsSurface build_wall_surface(const NurbsCurve& uc) const {
        NurbsSurface surf;
        require(
            surf.create_raw(
                3,
                uc.is_rational(),
                uc.order(),
                trig.order(),
                uc.cv_count(),
                trig.cv_count()
            ),
            "Failed to allocate screw wall surface"
        );
        for (int k = 0; k < uc.nurbsknot_count(); ++k)
            require(surf.set_nurbsknot(0, k, uc.nurbsknot(k)), "Failed to set screw u-knot");
        for (int k = 0; k < trig.nurbsknot_count(); ++k)
            require(surf.set_nurbsknot(1, k, trig.nurbsknot(k)), "Failed to set screw v-knot");
        for (int i = 0; i < uc.cv_count(); ++i) {
            const Point pi = uc.get_cv(i);
            const Point base = origin + w * (pi - origin).dot(w);
            const Vector rx = pi - base;
            const Vector ry = w.cross(rx);
            const double wi = uc.weight(i);
            for (int j = 0; j < trig.cv_count(); ++j) {
                const Point g = trig.get_cv(j);
                Point q = base + rx * g[0] + ry * g[1] + w * g[2];
                if (j == 0)
                    q = pi;
                else if (j + 1 == trig.cv_count())
                    q = end.transform_point(pi);
                require(
                    surf.set_cv_4d(
                        i,
                        j,
                        q[0] * wi,
                        q[1] * wi,
                        q[2] * wi,
                        wi
                    ),
                    "Failed to set screw wall CV"
                );
            }
        }
        return surf;
    }

    /// Emits one helical lateral wall face for exposed boundary edge reference `r` of face `f`.
    BRepRef build_wall_face(
        const BRepRef& r,
        BRepOrientation face_ori,
        bool ahead
    ) {
        constexpr BRepOrientation F = BRepOrientation::Forward;
        constexpr BRepOrientation R = BRepOrientation::Reversed;
        BRepOrientation o = R;
        if ((brep_compose(face_ori, r.orientation) == F) == ahead)
            o = F;
        const BRepEdge& e = sheet.m_edges[r.index];
        int a = e.end_vertex;
        int cv = e.start_vertex;
        if (o == F) {
            a = e.start_vertex;
            cv = e.end_vertex;
        }
        const Curve curve = sheet.edge_curve(r.index);
        NurbsCurve uc = curve.nurbs();
        if (!uc.is_clamped())
            require(uc.clamp_end(2), "Failed to clamp screw profile edge");
        const std::pair<double, double> dom = uc.domain();
        bool on_axis = true;
        for (int i = 0; i < uc.cv_count(); ++i) {
            const Point cv_i = uc.get_cv(i);
            const Point proj = origin + w * (cv_i - origin).dot(w);
            on_axis = on_axis && (cv_i - proj).magnitude() <= tolerance;
        }
        require(!on_axis, "An edge of a leading face lies along the screw axis");
        const int si = b.add_surface(Surface(build_wall_surface(uc)));
        double ua = dom.second;
        double uc_end = dom.first;
        if (o == F) {
            ua = dom.first;
            uc_end = dom.second;
        }
        const Point a0(ua, 0.0, 0.0);
        const Point c0(uc_end, 0.0, 0.0);
        const Point c1(uc_end, amount, 0.0);
        const Point a1(ua, amount, 0.0);
        const bool affine =
            curve.kind() == Curve::Kind::Line || curve.kind() == Curve::Kind::Nurbs;
        const int ra = rail(a);
        const int rc = rail(cv);
        const std::vector<brep_make::Use> loop{
            {edge(r.index, 0), o, a0, c0, affine},
            {rc, F, c0, c1, true},
            {edge(r.index, 1), brep_reverse(o), c1, a1, affine},
            {ra, R, a1, a0, true},
        };
        return brep_make::face(
            b,
            si,
            {loop},
            tolerance
        );
    }

    /// Emits all start/end cap faces and exposed helical lateral wall faces of `b`.
    std::vector<BRepRef> emit_all_faces(
        const std::vector<BRepOrientation>& turned,
        const std::vector<int>& uses,
        bool ahead
    ) {
        const int nf = sheet.face_count();
        std::vector<BRepRef> faces;
        for (int f = 0; f < nf; ++f) {
            BRepOrientation o0 = turned[f];
            BRepOrientation o1 = brep_reverse(turned[f]);
            if (ahead) {
                o0 = brep_reverse(turned[f]);
                o1 = turned[f];
            }
            faces.push_back({cap(f, 0), o0});
            faces.push_back({cap(f, 1), o1});
        }
        for (int f = 0; f < nf; ++f) {
            for (const BRepRef& wr : sheet.m_faces[f].wires) {
                for (const BRepRef& r : sheet.wire_edges(wr)) {
                    if (sheet.m_edges[r.index].degenerated || uses[r.index] != 1)
                        continue;
                    faces.push_back(build_wall_face(r, turned[f], ahead));
                }
            }
        }
        return faces;
    }
};

/// Sweeps an open sheet `sheet` helically around `(origin, w)` with reduced pitch `c` by `amount`.
BRep screw_sheet(
    const BRep& sheet,
    const Point& origin,
    const Vector& w,
    double c,
    double amount,
    double tolerance,
    bool refine_spans = false,
    double r_ref = 0.0
) {
    const int nv = sheet.vertex_count();
    const int ne = sheet.edge_count();
    const int nf = sheet.face_count();
    require(nf > 0 && sheet.solid_count() == 0, "The profile is no sheet");
    std::vector<BRepOrientation> turned(nf, BRepOrientation::Forward);
    for (const BRepShell& shell : sheet.m_shells) {
        for (const BRepRef& r : shell.faces)
            turned[r.index] = r.orientation;
    }
    std::vector<int> uses(ne, 0);
    const bool ahead = classify_screw_sheet_direction(
        sheet,
        ScrewVelocity{origin, w, c},
        turned,
        tolerance,
        uses
    );
    const NurbsCurve trig = build_screw_trig_curve(
        sheet,
        origin,
        w,
        c,
        amount,
        tolerance,
        refine_spans,
        r_ref
    );
    const Xform end_xf = screw_xform(
        origin,
        w,
        c,
        amount
    );
    const std::vector<int> v_empty(nv, -1);
    const std::vector<int> e_empty(ne, -1);
    ScrewSheetBuilder sb{
        sheet,
        origin,
        w,
        c,
        amount,
        tolerance,
        trig,
        end_xf,
        BRep(),
        {v_empty, v_empty},
        {e_empty, e_empty},
        v_empty,
    };
    sb.b.name = "screw";
    const std::vector<BRepRef> faces = sb.emit_all_faces(turned, uses, ahead);
    brep_make::solid(sb.b, faces, "The screwed profile");
    return sb.b;
}

/// Concatenates `n_steps` copies of helical `unit_span` by binary exponentiation Boolean unions.
BRep binary_union_screw_steps(
    const BRep& unit_span,
    const Point& origin,
    const Vector& w,
    double c,
    double step,
    int n_steps,
    std::string_view err_msg,
    double fuzzy = 0.0
) {
    BRep acc;
    BRep block = unit_span;
    double block_span = step;
    double placed = 0.0;
    for (int rem = n_steps; rem > 0; rem >>= 1) {
        if ((rem & 1) != 0) {
            BRep piece = block;
            if (placed > 0.0)
                piece.transform(screw_xform(
                    origin,
                    w,
                    c,
                    placed
                ));
            if (placed == 0.0)
                acc = std::move(piece);
            else
                acc = combined(
                    acc,
                    piece,
                    bop::Operation::Union,
                    err_msg,
                    fuzzy
                );
            placed += block_span;
        }
        if (rem > 1) {
            BRep shifted = block;
            shifted.transform(screw_xform(
                origin,
                w,
                c,
                block_span
            ));
            block = combined(
                block,
                shifted,
                bop::Operation::Union,
                err_msg,
                fuzzy
            );
            block_span *= 2.0;
        }
    }
    return acc;
}

/// Builds the circular or fold-clipped cross-section disc of a screwed sphere.
BRep build_screw_sphere_section(
    const Point& c,
    const Vector& e1,
    const Vector& e2,
    double R,
    double r,
    double L,
    double kappa,
    double tol_s
) {
    if (kappa * r < 1.0 - 1e-3)
        return face({Curve::circle(
            c,
            e1,
            e2,
            r
        )}, {}, tol_s);
    const double cos_fold = -(L * L) / (R * r);
    const double cos_clip = std::max(-0.999, std::min(0.5 * cos_fold, cos_fold + 0.004));
    const double phi_clip = std::acos(cos_clip);
    const Point p_lo = c + e1 * (r * std::cos(-phi_clip)) + e2 * (r * std::sin(-phi_clip));
    const Point p_hi = c + e1 * (r * std::cos(phi_clip)) + e2 * (r * std::sin(phi_clip));
    return face({arc(p_lo, c + e1 * r, p_hi), Curve::line(p_hi, p_lo)}, {}, tol_s);
}

/// Sweeps a fold-clipped or multi-turn sphere solid by uniting per-step `screw_sheet` capsules.
BRep screw_sphere_stepped(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    const Point& c,
    const Vector& off,
    double R,
    double r,
    double kappa,
    double pitch,
    double angle,
    double tolerance
) {
    double a_sign = 1.0;
    if (angle < 0.0)
        a_sign = -1.0;
    const Vector ws = w * a_sign;
    const double total_s = std::abs(angle);
    const double cs = pitch / (2.0 * std::numbers::pi);
    const double tol_s = std::max(tolerance, 1e-9 * 2.0 * (R + r));
    const Vector vc = ws.cross(c - origin) + ws * cs;
    const Vector e1 = off * (1.0 / R);
    const Vector e2 = vc.normalized().cross(e1).normalized();
    const BRep section = build_screw_sphere_section(
        c,
        e1,
        e2,
        R,
        r,
        vc.magnitude(),
        kappa,
        tol_s
    );
    const bool refine =
        std::pow(23040.0 * tolerance / std::max(R + r, 1.0), 1.0 / 6.0) < std::numbers::pi / 16.0;
    const int steps_s =
        std::max(1, static_cast<int>(std::ceil(total_s / (std::numbers::pi / 3.0) - 1e-9)));
    const double step_s = total_s / steps_s;
    BRep end_ball = solid;
    end_ball.transform(screw_xform(
        origin,
        ws,
        cs,
        step_s
    ));
    BRep unit_s = screw_sheet(
        section,
        origin,
        ws,
        cs,
        step_s,
        tol_s,
        refine
    );
    constexpr std::string_view ball_err = "What the screwed ball sweeps could not be united";
    unit_s = combined(
        unit_s,
        solid,
        bop::Operation::Union,
        ball_err
    );
    unit_s = combined(
        unit_s,
        end_ball,
        bop::Operation::Union,
        ball_err
    );
    BRep acc_s = binary_union_screw_steps(
        unit_s,
        origin,
        ws,
        cs,
        step_s,
        steps_s,
        ball_err
    );
    brep_make::checked(acc_s, "The screwed ball");
    return acc_s;
}

/// Sweeps a single-face sphere solid along a screw motion via canal sweep or clipped-disc steps.
BRep screw_sphere_solid(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double tolerance
) {
    const double two_pi = 2.0 * std::numbers::pi;
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    const Point c = s.origin();
    const double r = s.radius();
    const Vector w = axis.normalized();
    const Vector off = (c - origin) - w * (c - origin).dot(w);
    const double R = off.magnitude();
    const double lead_val = std::abs(pitch) / two_pi;
    if (R <= tolerance)
        return slide(solid, w * (pitch * angle / two_pi), tolerance);
    const double kappa = R / (R * R + lead_val * lead_val);
    const bool no_self_overlap =
        std::abs(angle) <= two_pi || std::abs(pitch) > 2.0 * r + tolerance;
    if (kappa * r < 1.0 - 1e-4 && no_self_overlap) {
        const Curve path = spiral(
            origin,
            axis,
            pitch,
            angle,
            c
        );
        const Vector tan = path.tangent_at(path.domain().first).normalized();
        const Vector e1 = (off - tan * off.dot(tan)).normalized();
        const Vector e2 = tan.cross(e1).normalized();
        return along(
            face({Curve::circle(
                c,
                e1,
                e2,
                r
            )}, {}, tolerance),
            {path},
            tolerance,
            true
        );
    }
    return screw_sphere_stepped(
        solid,
        origin,
        w,
        c,
        off,
        R,
        r,
        kappa,
        pitch,
        angle,
        tolerance
    );
}

/// Planar contact detector for `screw` on planes, spheres, and coaxial cylinders/cones.
struct ScrewContactFinder {
    Point origin;   // Screw axis origin
    Vector w;       // Signed unit screw axis
    double c = 0.0; // Reduced pitch `pitch / (2 pi)`

    /// Populates `out` with the planar contact cut of `s` under helical motion `(origin, w, c)`.
    bool operator()(const Surface& s, std::vector<Cut>& out) const {
        Cut cut;
        if (s.kind() == Surface::Kind::Plane) {
            const Vector n = s.z().cross(w);
            if (n.magnitude() <= 1e-12)
                return false;
            cut = {origin - n * (c * s.z().dot(w) / n.dot(n)), n};
        } else if (s.kind() == Surface::Kind::Sphere) {
            cut = {s.origin(), w.cross(s.origin() - origin) + w * c};
        } else if (s.kind() == Surface::Kind::Cylinder && s.z().cross(w).magnitude() < 1e-9) {
            cut = {s.origin(), w.cross(s.origin() - origin)};
        } else if (s.kind() == Surface::Kind::Cone && s.z().cross(w).magnitude() < 1e-9) {
            const double t = std::tan(s.minor());
            const Point apex = s.origin() - s.z() * (s.radius() / t);
            cut = {apex, w.cross(apex - origin) - s.z() * (s.z().dot(w) * c * t * t)};
        } else {
            return false;
        }
        if (cut.normal.magnitude() <= 1e-12)
            return false;
        out = {cut};
        return true;
    }
};

/// Multi-span helical sheet builder for `contour_detail::through_contact` inside `screw`.
struct ScrewMultiSpanSweep {
    Point origin;            // Screw axis origin
    Vector w;                // Signed unit screw axis
    double c = 0.0;          // Reduced pitch
    double span_angle = 0.0; // Total angular span to sweep
    double tol = 0.0;        // Construction tolerance
    double r_max = 0.0;      // Maximum vertex radius from axis
    bool nonplanar = false;  // True when solid has non-planar contact faces
    bool use_refined = true; // True to subdivide spans finely

    /// Subdivides `span_angle` and sweeps `sheet` across each sub-interval via `screw_sheet`.
    std::vector<BRep> operator()(const BRep& sheet) const {
        double max_sub = 1.5 * std::numbers::pi;
        if (nonplanar)
            max_sub = 0.75 * std::numbers::pi;
        int n_sub = 1;
        if (use_refined || span_angle > max_sub)
            n_sub = std::max(1, static_cast<int>(std::ceil(span_angle / max_sub - 1e-9)));
        const double sub = span_angle / n_sub;
        std::vector<BRep> spans;
        spans.reserve(n_sub);
        for (int k = 0; k < n_sub; ++k) {
            BRep start = sheet;
            if (k > 0)
                start.transform(screw_xform(
                    origin,
                    w,
                    c,
                    k * sub
                ));
            spans.push_back(screw_sheet(
                start,
                origin,
                w,
                c,
                sub,
                tol,
                use_refined,
                r_max
            ));
        }
        return spans;
    }
};

/// Single-step helical sheet sweep callback for `through` inside `ScrewStepRunner`.
struct ScrewUnitSheetSweep {
    Point origin;        // Screw axis origin
    Vector w;            // Signed unit screw axis
    double c = 0.0;      // Reduced pitch
    double step = 0.0;   // Step angle
    double tol = 0.0;    // Construction tolerance
    bool refine = false; // Refinement flag
    double r_max = 0.0;  // Reference radius

    /// Sweeps `sheet` by `step` as a 1-element vector.
    std::vector<BRep> operator()(const BRep& sheet) const {
        return {screw_sheet(
            sheet,
            origin,
            w,
            c,
            step,
            tol,
            refine,
            r_max
        )};
    }
};

/// Variable-part helical sheet sweep callback for `through_contact` inside `ScrewWholeFallback`.
struct ScrewPartSheetSweep {
    Point origin;        // Screw axis origin
    Vector w;            // Signed unit screw axis
    double c = 0.0;      // Reduced pitch
    double tol = 0.0;    // Construction tolerance
    bool refine = false; // Refinement flag
    double r_max = 0.0;  // Reference radius

    /// Sweeps `sheet` by angular extent `part`.
    BRep operator()(const BRep& sheet, double part) const {
        return screw_sheet(
            sheet,
            origin,
            w,
            c,
            part,
            std::max(tol, 2e-8 * r_max),
            refine,
            r_max
        );
    }
};

/// Whole-turn `through_contact` fallback callback used by `ScrewStepRunner`.
struct ScrewWholeFallback {
    const BRep* solid = nullptr; // Input solid
    ScrewVelocity velocity;      // Screw velocity field
    Point origin;                // Screw axis origin
    Vector w;                    // Signed unit screw axis
    double c = 0.0;              // Reduced pitch
    double total = 0.0;          // Total screw angle
    double tol = 0.0;            // Construction tolerance
    bool refined_spans = false;  // Refinement flag
    double r_max = 0.0;          // Reference radius
    bool* whole_flag = nullptr;  // Output flag set to true when executed

    /// Sweeps the entire screw motion in one `through_contact` pass.
    BRep operator()() const {
        const int parts =
            std::max(1, static_cast<int>(std::ceil(total / (2.0 * std::numbers::pi) - 1e-9)));
        BRep out = through_contact(
            *solid,
            velocity,
            ScrewPartSheetSweep{origin, w, c, tol, refined_spans, r_max},
            total,
            1e-7,
            parts
        );
        *whole_flag = true;
        return out;
    }
};

/// Rigid motion callback adapter `t -> screw_xform(origin, w, c, t)` for polyhedral `drive`.
struct ScrewDriveMotion {
    Point origin;   // Screw axis origin
    Vector w;       // Signed unit screw axis
    double c = 0.0; // Reduced pitch

    /// Returns the screw rigid transform at angle `t`.
    Xform operator()(double t) const {
        return screw_xform(
            origin,
            w,
            c,
            t
        );
    }
};

/// Step-subdivided screw runner and fallback state for general solids in `screw`.
struct ScrewStepRunner {
    const BRep& solid;          // Input solid
    Point origin;               // Screw axis origin
    Vector w;                   // Signed unit screw axis
    double c = 0.0;             // Reduced pitch
    double total = 0.0;         // Total absolute angle
    double tol = 0.0;           // Modeling tolerance
    double r_max = 0.0;         // Maximum radial extent
    bool refined_spans = false; // Fine span subdivision flag
    bool single_pass = false;   // Single-pass piece-split flag
    ScrewVelocity velocity;     // Screw velocity callback
    ScrewContactFinder contact; // Planar contact finder

    /// Sweeps one step of `total / n_steps` and concatenates `n_steps` copies by binary union.
    BRep run_steps(int n_steps) const {
        const double step = total / n_steps;
        bool whole = false;
        const BRep unit_span = through(
            solid,
            velocity,
            contact,
            ScrewUnitSheetSweep{
                origin,
                w,
                c,
                step,
                tol,
                refined_spans || single_pass,
                r_max,
            },
            0.0,
            single_pass,
            step,
            ScrewWholeFallback{
                &solid,
                velocity,
                origin,
                w,
                c,
                total,
                tol,
                refined_spans,
                r_max,
                &whole,
            },
            true
        );
        if (whole)
            return unit_span;
        BRep acc = binary_union_screw_steps(
            unit_span,
            origin,
            w,
            c,
            step,
            n_steps,
            "What the screw sweeps could not be united",
            0.0
        );
        brep_make::checked(acc, "The screwed solid");
        return acc;
    }
};

/// Computes radial, axial, and angular extent metrics of `solid` around `(origin, w)`.
void analyze_screw_solid_bounds(
    const BRep& solid,
    const std::vector<Mesh>& solid_meshes,
    const Point& origin,
    const Vector& w,
    double tolerance,
    double& tol,
    double& r_min,
    double& r_max,
    double& dphi,
    double& height
) {
    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);
    r_max = 0.0;
    r_min = 1e300;
    double z_lo = 1e300;
    double z_hi = -1e300;
    Vector u0(0, 0, 0);
    for (const BRepVertex& v : solid.m_vertices) {
        for (int a = 0; a < 3; ++a) {
            lo[a] = std::min(lo[a], v.point[a]);
            hi[a] = std::max(hi[a], v.point[a]);
        }
        const double z = (v.point - origin).dot(w);
        const Vector rad = (v.point - origin) - w * z;
        z_lo = std::min(z_lo, z);
        z_hi = std::max(z_hi, z);
        r_max = std::max(r_max, rad.magnitude());
        if (rad.magnitude() > u0.magnitude())
            u0 = rad;
    }
    tol = std::max(tolerance, 1e-9 * std::max(lo.distance(hi), 2.0 * r_max));
    double phi_lo = 0.0;
    double phi_hi = 0.0;
    if (u0.normalize_self()) {
        const Vector v0 = w.cross(u0);
        for (const Mesh& mesh : solid_meshes) {
            for (const Point& p : mesh.to_vertices_and_faces().first) {
                const double z = (p - origin).dot(w);
                const Vector rad = (p - origin) - w * z;
                z_lo = std::min(z_lo, z);
                z_hi = std::max(z_hi, z);
                r_min = std::min(r_min, rad.magnitude());
                if (rad.magnitude() > tol) {
                    const double phi = std::atan2(rad.dot(v0), rad.dot(u0));
                    phi_lo = std::min(phi_lo, phi);
                    phi_hi = std::max(phi_hi, phi);
                }
            }
        }
    }
    dphi = phi_hi - phi_lo;
    height = z_hi - z_lo;
}

/// Retries `screw` with finer angular steps, polyhedral `drive`, or `through_contact` on failure.
BRep screw_fallback_recovery(
    const ScrewStepRunner& runner,
    int steps,
    bool nonplanar,
    double tolerance
) {
    int last_tried = steps;
    for (double div : {std::numbers::pi / 2.0, std::numbers::pi / 3.0, std::numbers::pi / 4.0}) {
        const int fine_steps =
            std::max(2, static_cast<int>(std::ceil(runner.total / div - 1e-9)));
        if (fine_steps > last_tried) {
            last_tried = fine_steps;
            try {
                return runner.run_steps(fine_steps);
            } catch (const std::exception&) {
            }
        }
    }
    bool all_planes = true;
    for (const BRepFace& bf : runner.solid.m_faces) {
        if (runner.solid.m_surfaces[bf.surface_index].kind() != Surface::Kind::Plane)
            all_planes = false;
    }
    if (all_planes) {
        try {
            return drive(
                runner.solid,
                ScrewDriveMotion{runner.origin, runner.w, runner.c},
                0.0,
                runner.total,
                tolerance
            );
        } catch (const std::exception&) {
        }
    }
    return contour_detail::through_contact(
        runner.solid,
        runner.velocity,
        ScrewMultiSpanSweep{
            runner.origin,
            runner.w,
            runner.c,
            runner.total,
            runner.tol,
            runner.r_max,
            nonplanar,
            true,
        },
        0.0,
        runner.tol,
        false,
        true
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Target-surface probing and trimming helpers (`extrude_to`, `revolve_to`)
// ═══════════════════════════════════════════════════════════════════════════

/// Intersection parameter `t` along a probe curve and `(u, v)` coordinates on a target surface.
struct ProbeHit {
    double t = 0.0; // Probe curve parameter
    double u = 0.0; // Target surface `u` parameter
    double v = 0.0; // Target surface `v` parameter
};

/// Orders two `ProbeHit` records by ascending probe parameter `t`.
bool less_probe_hit(const ProbeHit& a, const ProbeHit& b) {
    return a.t < b.t;
}

/// Validates a candidate curve-surface hit against domain, non-tangency, and face trim `reg`.
void try_accept_probe_hit(
    const Curve& probe,
    const Surface& s,
    const bop::Region& reg,
    double t_min,
    double t_max,
    double tolerance,
    double t,
    const Point& p,
    double u,
    double v,
    bool tangent,
    std::vector<ProbeHit>& out
) {
    if (tangent || t <= t_min || t >= t_max)
        return;
    const Vector tan = probe.tangent_at(t);
    const Vector n = s.normal_at(u, v);
    if (tan.magnitude() <= 1e-12 || n.magnitude() <= 1e-12
        || std::abs(tan.normalized().dot(n.normalized())) <= 1e-3)
        return;
    if (s.point_at(u, v).distance(p) > 10.0 * tolerance || reg.state(Point(u, v, 0.0)) < 0)
        return;
    out.push_back({t, u, v});
}

/// Collects sorted transversal hits of `probe` with trimmed face `(s, reg)` in `(t_min, t_max)`.
std::vector<ProbeHit> surface_hits(
    const Curve& probe,
    const Surface& s,
    const bop::Region& reg,
    double t_min,
    double t_max,
    double tolerance
) {
    std::vector<ProbeHit> out;
    const intersection_analytic::Result exact =
        intersection_analytic::curve_surface(probe, s, tolerance);
    if (exact.done && !exact.coincident) {
        for (const intersection_analytic::Hit& hit : exact.points) {
            double t = hit.t;
            if (probe.kind() == Curve::Kind::Circle && t < 0.0)
                t += 2.0 * std::numbers::pi;
            try_accept_probe_hit(
                probe,
                s,
                reg,
                t_min,
                t_max,
                tolerance,
                t,
                hit.point,
                hit.uv_a.first,
                hit.uv_a.second,
                hit.tangent,
                out
            );
        }
    } else if (!exact.coincident) {
        const curve_surface_intersection::Result found =
            curve_surface_intersection::intersect(probe.nurbs(), s.nurbs(), tolerance);
        for (const curve_surface_intersection::Hit& hit : found.points) {
            const double t = bop::true_parameter(probe, hit.t);
            const std::pair<double, double> uv = s.closest_parameters(hit.point);
            try_accept_probe_hit(
                probe,
                s,
                reg,
                t_min,
                t_max,
                tolerance,
                t,
                hit.point,
                uv.first,
                uv.second,
                hit.tangent,
                out
            );
        }
    }
    std::sort(out.begin(), out.end(), less_probe_hit);
    return out;
}

/// Samples vertices, edge quartiles, and mesh triangle centroids across `profile`.
std::vector<Point> sheet_samples(const BRep& profile) {
    std::vector<Point> samples;
    for (const BRepVertex& v : profile.m_vertices)
        samples.push_back(v.point);
    for (int e = 0; e < profile.edge_count(); ++e) {
        if (!profile.m_edges[e].degenerated) {
            const Curve c = profile.edge_curve(e);
            const std::pair<double, double> dom = c.domain();
            for (double f : {0.25, 0.5, 0.75})
                samples.push_back(c.point_at(dom.first + (dom.second - dom.first) * f));
        }
    }
    for (const Mesh& mesh : profile.face_meshes()) {
        const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
            mesh.to_vertices_and_faces();
        for (const std::vector<size_t>& t : vf.second) {
            if (t.size() >= 3)
                samples.push_back(
                    vf.first[t[0]]
                    + ((vf.first[t[1]] - vf.first[t[0]]) + (vf.first[t[2]] - vf.first[t[0]]))
                        * (1.0 / 3.0)
                );
        }
    }
    return samples;
}

/// Builds a rotation transform mapping `+Z` onto `dir.normalized()`.
Xform orient_z_to_dir(const Vector& dir) {
    const Vector d = dir.normalized();
    if (d[2] > 1.0 - 1e-15)
        return Xform::identity();
    if (d[2] < -1.0 + 1e-15)
        return Xform::rotation_x(std::numbers::pi);
    return Xform::rotation(Vector(-d[1], d[0], 0.0), std::atan2(std::hypot(d[0], d[1]), d[2]));
}

/// Returns a copy of `b` transformed in place by `xf`.
BRep moved_solid(BRep b, const Xform& xf) {
    b.transform(xf);
    return b;
}

/// Trims `body` against a NURBS patch extruded along `push * depth` around `hits`.
BRep trim_against_nurbs_patch(
    const BRep& body,
    const Surface& s,
    const std::vector<ProbeHit>& hits,
    const Vector& push,
    double depth,
    double tolerance
) {
    const NurbsSurface patch = s.nurbs();
    double ulo = 1e300;
    double uhi = -1e300;
    double vlo = 1e300;
    double vhi = -1e300;
    for (const ProbeHit& h : hits) {
        ulo = std::min(ulo, h.u);
        uhi = std::max(uhi, h.u);
        vlo = std::min(vlo, h.v);
        vhi = std::max(vhi, h.v);
    }
    const std::pair<double, double> dom_u = patch.domain(0);
    const std::pair<double, double> dom_v = patch.domain(1);
    const double pu = 0.1 * (dom_u.second - dom_u.first);
    const double pv = 0.1 * (dom_v.second - dom_v.first);
    ulo = std::max(dom_u.first, ulo - pu);
    uhi = std::min(dom_u.second, uhi + pu);
    vlo = std::max(dom_v.first, vlo - pv);
    vhi = std::min(dom_v.second, vhi + pv);
    BRep sheet;
    if (uhi > ulo && vhi > vlo)
        sheet = brep_sew::face(
            patch,
            {ulo, uhi},
            {vlo, vhi},
            tolerance
        );
    else
        sheet = brep_sew::face(patch, tolerance);
    const BRep stopper = extrude(sheet, push * depth, tolerance);
    return combined(
        body,
        stopper,
        bop::Operation::Difference,
        "The swept feature could not be trimmed to the target face"
    );
}

/// Trims `body` against an analytic cylinder or cone target surface `s` keeping the side of `seed`.
BRep trim_against_cylinder_or_cone(
    const BRep& body,
    const Surface& s,
    const Point& seed,
    double span
) {
    const Vector ax = s.z().normalized();
    const double L = 4.0 * span;
    if (s.kind() == Surface::Kind::Cylinder) {
        const Point base = s.origin() + ax * ((seed - s.origin()).dot(ax) - 0.5 * L);
        const BRep cyl = moved_solid(
            BRep::create_cylinder(s.radius(), L),
            Xform::translation(base[0], base[1], base[2]) * orient_z_to_dir(ax)
        );
        const double r = (seed - (s.origin() + ax * (seed - s.origin()).dot(ax))).magnitude();
        bop::Operation op = bop::Operation::Difference;
        if (r < s.radius())
            op = bop::Operation::Intersection;
        return combined(
            body,
            cyl,
            op,
            "The swept feature could not be trimmed to the target cylinder"
        );
    }
    const double t = std::tan(s.minor());
    const Point apex = s.origin() - ax * (s.radius() / t);
    double dir_sign = -1.0;
    if ((s.origin() - apex).dot(ax) >= 0.0)
        dir_sign = 1.0;
    const BRep cone = moved_solid(
        BRep::create_cone(L * std::abs(t), L),
        Xform::translation(apex[0], apex[1], apex[2]) * orient_z_to_dir(ax * dir_sign)
    );
    const Vector d = seed - apex;
    const double axial = d.dot(ax * dir_sign);
    const double radial = (d - ax * d.dot(ax)).magnitude();
    bop::Operation op = bop::Operation::Difference;
    if (axial > 0.0 && radial < axial * std::abs(t))
        op = bop::Operation::Intersection;
    return combined(
        body,
        cone,
        op,
        "The swept feature could not be trimmed to the target cone"
    );
}

/// Trims `body` against analytic or NURBS target surface `s` keeping the side containing `seed`.
BRep trim_against_surface(
    const BRep& body,
    const Surface& s,
    const Point& seed,
    const std::vector<ProbeHit>& hits,
    const Vector& push,
    double depth,
    double span,
    double tolerance
) {
    if (s.kind() == Surface::Kind::Plane) {
        Vector n = s.z().normalized();
        if ((seed - s.origin()).dot(n) > 0.0)
            n = n * -1.0;
        const Vector x = perp_unit_vector(n);
        const Vector y = n.cross(x);
        const Point o = s.origin();
        const double L = 4.0 * span;
        const std::vector<Point> poly{
            o - x * L - y * L,
            o + x * L - y * L,
            o + x * L + y * L,
            o - x * L + y * L,
        };
        const BRep stopper = extrude(face(polygon(poly), {}, tolerance), n * L, tolerance);
        return combined(
            body,
            stopper,
            bop::Operation::Difference,
            "The swept feature could not be cut by the target plane"
        );
    }
    if (s.kind() == Surface::Kind::Sphere) {
        const Point c = s.origin();
        const BRep ball =
            moved_solid(BRep::create_sphere(s.radius()), Xform::translation(c[0], c[1], c[2]));
        bop::Operation op = bop::Operation::Difference;
        if (seed.distance(c) < s.radius())
            op = bop::Operation::Intersection;
        return combined(
            body,
            ball,
            op,
            "The swept feature could not be trimmed to the target sphere"
        );
    }
    if (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone)
        return trim_against_cylinder_or_cone(
            body,
            s,
            seed,
            span
        );
    return trim_against_nurbs_patch(
        body,
        s,
        hits,
        push,
        depth,
        tolerance
    );
}

/// Computes `2 * bbox_diag + 1` over `samples` and `target` and builds candidate face `regions`.
double prepare_target_candidates(
    const std::vector<Point>& samples,
    const BRep& target,
    int target_face,
    double tolerance,
    std::vector<int>& candidates,
    std::vector<bop::Region>& regions
) {
    Point lo(1e300, 1e300, 1e300);
    Point hi(-1e300, -1e300, -1e300);
    for (const Point& p : samples) {
        for (int a = 0; a < 3; ++a) {
            lo[a] = std::min(lo[a], p[a]);
            hi[a] = std::max(hi[a], p[a]);
        }
    }
    for (const BRepVertex& v : target.m_vertices) {
        for (int a = 0; a < 3; ++a) {
            lo[a] = std::min(lo[a], v.point[a]);
            hi[a] = std::max(hi[a], v.point[a]);
        }
    }
    if (target_face >= 0) {
        candidates.push_back(target_face);
    } else {
        for (int f = 0; f < target.face_count(); ++f)
            candidates.push_back(f);
    }
    regions.resize(target.face_count());
    for (int f : candidates)
        regions[f] = bop::face_region(target, f, std::max(tolerance, target.m_faces[f].tolerance));
    return 2.0 * lo.distance(hi) + 1.0;
}

/// Builds the full-turn circular probe arc of `p` around `(origin, w)` when off-axis.
bool make_revolve_probe_arc(
    const Point& p,
    const Point& origin,
    const Vector& w,
    double tolerance,
    Curve& out,
    double& r
) {
    const Point base = origin + w * (p - origin).dot(w);
    const Vector rx = p - base;
    r = rx.magnitude();
    if (r <= 10.0 * tolerance)
        return false;
    const Vector e1 = rx * (1.0 / r);
    const Vector e2 = w.cross(e1);
    out = Curve::circle(
        base,
        e1,
        e2,
        r,
        0.0,
        2.0 * std::numbers::pi
    );
    return true;
}

/// Selects the nearest target face and collects all linear extrusion probe hits onto it.
int select_and_probe_extrude_target(
    const std::vector<Point>& samples,
    const Vector& d,
    const BRep& target,
    int target_face,
    double reach,
    double tolerance,
    const std::vector<int>& candidates,
    const std::vector<bop::Region>& regions,
    double& t_lo,
    double& t_hi,
    Point& seed,
    std::vector<ProbeHit>& all_hits
) {
    int chosen = target_face;
    double best_t = 1e300;
    if (chosen < 0) {
        for (int f : candidates) {
            const Surface& sf = target.m_surfaces[target.m_faces[f].surface_index];
            for (const Point& p : samples) {
                const std::vector<ProbeHit> hits = surface_hits(
                    Curve::line(p, p + d * reach),
                    sf,
                    regions[f],
                    10.0 * tolerance,
                    reach,
                    tolerance
                );
                if (!hits.empty() && hits.front().t < best_t) {
                    best_t = hits.front().t;
                    chosen = f;
                }
            }
        }
    }
    require(chosen >= 0, "The extrusion meets no face of the target");

    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    t_lo = 1e300;
    t_hi = 0.0;
    seed = samples.front();
    for (const Point& p : samples) {
        const std::vector<ProbeHit> hits = surface_hits(
            Curve::line(p, p + d * reach),
            s,
            regions[chosen],
            10.0 * tolerance,
            reach,
            tolerance
        );
        if (!hits.empty()) {
            if (hits.front().t < t_lo) {
                t_lo = hits.front().t;
                seed = p;
            }
            t_hi = std::max(t_hi, hits.front().t);
            all_hits.push_back(hits.front());
        }
    }
    return chosen;
}

/// Selects the nearest target face and collects all circular revolution probe hits onto it.
int select_and_probe_revolve_target(
    const std::vector<Point>& samples,
    const Point& origin,
    const Vector& w,
    const BRep& target,
    int target_face,
    double tolerance,
    const std::vector<int>& candidates,
    const std::vector<bop::Region>& regions,
    double& theta_lo,
    double& theta_hi,
    Point& seed,
    std::vector<ProbeHit>& all_hits
) {
    const double two_pi = 2.0 * std::numbers::pi;
    int chosen = target_face;
    double best_theta = 1e300;
    if (chosen < 0) {
        for (int f : candidates) {
            const Surface& sf = target.m_surfaces[target.m_faces[f].surface_index];
            for (const Point& p : samples) {
                Curve c;
                double r = 0.0;
                if (!make_revolve_probe_arc(
                        p,
                        origin,
                        w,
                        tolerance,
                        c,
                        r))
                    continue;
                const double eps = 10.0 * tolerance / r;
                const std::vector<ProbeHit> hits = surface_hits(
                    c,
                    sf,
                    regions[f],
                    eps,
                    two_pi - eps,
                    tolerance
                );
                if (!hits.empty() && hits.front().t < best_theta) {
                    best_theta = hits.front().t;
                    chosen = f;
                }
            }
        }
    }
    require(chosen >= 0, "The revolution meets no face of the target");

    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    theta_lo = 1e300;
    theta_hi = 0.0;
    seed = samples.front();
    for (const Point& p : samples) {
        Curve c;
        double r = 0.0;
        if (!make_revolve_probe_arc(
                p,
                origin,
                w,
                tolerance,
                c,
                r))
            continue;
        const double eps = 10.0 * tolerance / r;
        const std::vector<ProbeHit> hits = surface_hits(
            c,
            s,
            regions[chosen],
            eps,
            two_pi - eps,
            tolerance
        );
        if (!hits.empty()) {
            if (hits.front().t < theta_lo) {
                theta_lo = hits.front().t;
                seed = p;
            }
            theta_hi = std::max(theta_hi, hits.front().t);
            all_hits.push_back(hits.front());
        }
    }
    return chosen;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public solid and target sweep entry points
// ═══════════════════════════════════════════════════════════════════════════

/// Sweeps `solid` along straight translation vector `direction`.
BRep slide(const BRep& solid, const Vector& direction, double tolerance) {
    require(direction.magnitude() > tolerance, "A slide needs a direction with a length");
    const Vector d = direction.normalized();
    BRep special;
    if (try_slide_oblique_torus(
            solid,
            direction,
            d,
            tolerance,
            special))
        return special;
    if (try_slide_planar_nurbs_solid(
            solid,
            direction,
            d,
            tolerance,
            special))
        return special;
    return through(
        solid,
        SlideVelocity{d},
        SlideContactFinder{d, tolerance},
        SlideSheetExtruder{direction, tolerance},
        0.0,
        false,
        direction.magnitude()
    );
}

/// Tries the three closed-form special-case `turn` fast paths before general `through` assembly.
bool try_turn_fast_paths(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double angle,
    double full_step,
    double tolerance,
    BRep& out_solid
) {
    if (try_whole_turn_polyhedron_with_axis(
            solid,
            origin,
            w,
            angle,
            tolerance,
            out_solid))
        return true;
    if (try_whole_turn_offset_torus(
            solid,
            origin,
            w,
            full_step,
            tolerance,
            out_solid))
        return true;
    return try_half_turn_transverse_cylinder(
        solid,
        origin,
        w,
        full_step,
        tolerance,
        out_solid
    );
}

/// Sweeps `solid` by rotation around `(origin, axis)` through `angle` (`|angle| <= 2 pi`).
BRep turn(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance
) {
    require(
        axis.magnitude() > 0.0 && std::abs(angle) > 1e-12
            && std::abs(angle) <= 2.0 * std::numbers::pi + 1e-12,
        "A turn needs an axis and an angle of at most a whole turn"
    );
    double w_sign = 1.0;
    if (angle < 0.0)
        w_sign = -1.0;
    const Vector w = axis.normalized() * w_sign;
    const double full_step = std::abs(angle);
    BRep special;
    if (try_turn_fast_paths(
            solid,
            origin,
            w,
            angle,
            full_step,
            tolerance,
            special))
        return special;

    const int spans = static_cast<int>(std::ceil(full_step / std::numbers::pi - 1e-9));
    const double step = full_step / spans;
    if (try_coaxial_slant_cone_turn(
            solid,
            origin,
            w,
            spans,
            step,
            tolerance,
            special))
        return special;

    const std::function<BRep(const BRep&)> whole_turn = maybe_build_whole_turn_revolver(
        solid,
        origin,
        w,
        full_step,
        tolerance
    );
    return through(
        solid,
        TurnVelocity{origin, w},
        TurnContactFinder{&solid, origin, w, tolerance},
        TurnSheetRevolver{origin, w, spans, step, tolerance},
        0.0,
        false,
        step,
        TurnWholeFallback{&solid, origin, w, full_step, tolerance, spans},
        false,
        whole_turn
    );
}

/// Tests whether any face of `solid` leads `velocity` in part along a non-planar screw contact.
bool has_nonplanar_screw_contact(
    const BRep& solid,
    const std::vector<Mesh>& solid_meshes,
    const ScrewVelocity& velocity,
    const ScrewContactFinder& screw_contact
) {
    for (int f = 0; f < solid.face_count(); ++f) {
        const std::pair<double, double> lm = lead(
            solid,
            f,
            solid_meshes[f],
            velocity
        );
        std::vector<Cut> tmp;
        const Surface& sf = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (lm.first < -1e-6 && lm.second > 1e-6 && !screw_contact(sf, tmp))
            return true;
    }
    return false;
}

/// Executes `runner.run_steps(steps)` with polyhedral contact-free fallback recovery on failure.
BRep execute_screw_step_runner(
    const ScrewStepRunner& runner,
    int steps,
    bool has_rev,
    bool nonplanar,
    double tolerance
) {
    try {
        return runner.run_steps(steps);
    } catch (const std::exception&) {
        if (!has_rev && !nonplanar)
            return screw_fallback_recovery(
                runner,
                steps,
                nonplanar,
                tolerance
            );
        throw;
    }
}

/// Sweeps a clear non-overlapping multi-turn revolution solid in one `through_contact` pass.
BRep screw_clear_revolution_solid(
    const BRep& solid,
    const ScrewVelocity& velocity,
    const Point& origin,
    const Vector& w,
    double c,
    double total,
    double tol,
    double r_max
) {
    BRep sewn = contour_detail::through_contact(
        solid,
        velocity,
        ScrewMultiSpanSweep{origin, w, c, total, tol, r_max, true, true},
        0.0,
        tol,
        false,
        true,
        nullptr,
        total > std::numbers::pi + 1e-9
    );
    brep_make::checked(sewn, "The screwed solid");
    return sewn;
}

/// Cylindrical bounds and working tolerance of a solid relative to a helical screw axis.
struct ScrewSolidBounds {
    double tol = 0.0;    // Working tolerance scaled by bounding box size
    double r_min = 0.0;  // Minimum radial distance from axis
    double r_max = 0.0;  // Maximum radial distance from axis
    double dphi = 0.0;   // Azimuthal angular span around axis
    double height = 0.0; // Axial extent along axis
};

/// Chooses the helical step count for `screw_general_solid` and reports single-pass eligibility.
int choose_screw_step_count(
    const ScrewSolidBounds& b,
    bool refined_spans,
    bool nonplanar,
    bool clear_turns,
    double total,
    double pitch,
    bool& out_single_pass
) {
    const double two_pi = 2.0 * std::numbers::pi;
    out_single_pass = (refined_spans || nonplanar)
        && total <= 4.0 * std::numbers::pi + 1e-9 && b.r_min > 10.0 * b.tol
        && b.dphi < 2.0 * std::numbers::pi / 3.0
        && std::abs(pitch) * (1.0 - b.dphi / two_pi) > b.height + 10.0 * b.tol;
    if (out_single_pass)
        return 1;
    double max_unit_step = 2.0 * std::numbers::pi / 3.0;
    if (clear_turns)
        max_unit_step = std::numbers::pi;
    return std::max(1, static_cast<int>(std::ceil(total / max_unit_step - 1e-9)));
}

/// Computes `ScrewSolidBounds` for `solid` relative to `(origin, w)`.
ScrewSolidBounds measure_screw_bounds(
    const BRep& solid,
    const std::vector<Mesh>& solid_meshes,
    const Point& origin,
    const Vector& w,
    double tolerance
) {
    ScrewSolidBounds b;
    analyze_screw_solid_bounds(
        solid,
        solid_meshes,
        origin,
        w,
        tolerance,
        b.tol,
        b.r_min,
        b.r_max,
        b.dphi,
        b.height
    );
    return b;
}

/// Sweeps a general non-sphere `solid` helically around `(origin, w)` with reduced pitch `c`.
BRep screw_general_solid(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double pitch,
    double total,
    double c,
    double tolerance
) {
    const double two_pi = 2.0 * std::numbers::pi;
    const std::vector<Mesh> solid_meshes = solid.face_meshes();
    const ScrewSolidBounds b = measure_screw_bounds(
        solid,
        solid_meshes,
        origin,
        w,
        tolerance
    );
    const ScrewVelocity velocity{origin, w, c};
    const ScrewContactFinder screw_contact{origin, w, c};
    const bool refined_spans =
        std::pow(23040.0 * tolerance / std::max(b.r_max, 1.0), 1.0 / 6.0) < std::numbers::pi / 16.0;
    const bool has_rev = solid_has_revolution_face(solid);
    const bool nonplanar = has_nonplanar_screw_contact(
        solid,
        solid_meshes,
        velocity,
        screw_contact
    );
    const bool clear_turns = b.r_min > 10.0 * b.tol && b.dphi < 1.5 * std::numbers::pi
        && std::abs(pitch) * (1.0 - b.dphi / two_pi) > b.height + 10.0 * b.tol;
    if (has_rev && nonplanar && clear_turns && total <= 8.0 * std::numbers::pi + 1e-9)
        return screw_clear_revolution_solid(
            solid,
            velocity,
            origin,
            w,
            c,
            total,
            b.tol,
            b.r_max
        );

    bool single_pass = false;
    const int steps = choose_screw_step_count(
        b,
        refined_spans,
        nonplanar,
        clear_turns,
        total,
        pitch,
        single_pass
    );
    const ScrewStepRunner runner{
        solid, origin, w, c, total, b.tol, b.r_max,
        refined_spans, single_pass, velocity, screw_contact,
    };
    return execute_screw_step_runner(
        runner,
        steps,
        has_rev,
        nonplanar,
        tolerance
    );
}

/// Sweeps `solid` helically around `(origin, axis)` with axial `pitch` per turn and total `angle`.
BRep screw(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double tolerance
) {
    const double two_pi = 2.0 * std::numbers::pi;
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(
        axis.magnitude() > 0.0 && std::abs(angle) > 1e-12,
        "A screw needs an axis and an angle"
    );
    if (std::abs(pitch) <= 1e-12) {
        double clamped = angle;
        if (std::abs(angle) >= two_pi) {
            clamped = -two_pi;
            if (angle > 0.0)
                clamped = two_pi;
        }
        return turn(
            solid,
            origin,
            axis,
            clamped,
            tolerance
        );
    }
    if (solid.face_count() == 1
        && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Sphere)
        return screw_sphere_solid(
            solid,
            origin,
            axis,
            pitch,
            angle,
            tolerance
        );

    double w_sign = 1.0;
    if (angle < 0.0)
        w_sign = -1.0;
    return screw_general_solid(
        solid,
        origin,
        axis.normalized() * w_sign,
        pitch,
        std::abs(angle),
        pitch / two_pi,
        tolerance
    );
}

/// Validates single-face profile and target arguments for `extrude_to` / `revolve_to`.
void validate_sweep_to_inputs(
    const BRep& profile,
    const BRep& target,
    int target_face,
    std::string_view profile_err,
    bool motion_ok,
    std::string_view motion_err
) {
    require(profile.face_count() == 1 && profile.solid_count() == 0, std::string(profile_err));
    require(motion_ok && target.face_count() > 0, std::string(motion_err));
    require(
        target_face < 0 || (target_face >= 0 && target_face < target.face_count()),
        "Target face index is out of range"
    );
}

/// Extrudes planar single-face `profile` along `direction` up to `target` (or `target_face`).
BRep extrude_to(
    const BRep& profile,
    const Vector& direction,
    const BRep& target,
    int target_face,
    double tolerance
) {
    validate_sweep_to_inputs(
        profile,
        target,
        target_face,
        "extrude_to takes a profile of one planar face",
        direction.magnitude() > tolerance,
        "extrude_to needs a direction and a target"
    );
    const Vector d = direction.normalized();
    const std::vector<Point> samples = sheet_samples(profile);
    require(!samples.empty(), "The profile has no samples");
    std::vector<int> candidates;
    std::vector<bop::Region> regions;
    const double reach = prepare_target_candidates(
        samples,
        target,
        target_face,
        tolerance,
        candidates,
        regions
    );
    double t_lo = 1e300;
    double t_hi = 0.0;
    Point seed = samples.front();
    std::vector<ProbeHit> all_hits;
    const int chosen = select_and_probe_extrude_target(
        samples,
        d,
        target,
        target_face,
        reach,
        tolerance,
        candidates,
        regions,
        t_lo,
        t_hi,
        seed,
        all_hits
    );
    require(!all_hits.empty() && t_hi > tolerance, "The profile misses the target face");
    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    if (s.kind() == Surface::Kind::Plane && s.z().cross(d).magnitude() < 1e-9)
        return extrude(profile, d * t_lo, tolerance);

    const double pad = std::max(0.1 * (t_hi - t_lo + 1.0), 100.0 * tolerance);
    const BRep body = extrude(profile, d * (t_hi + pad), tolerance);
    return trim_against_surface(
        body,
        s,
        seed,
        all_hits,
        d,
        2.0 * pad + (t_hi - t_lo),
        reach,
        tolerance
    );
}

/// Completes `revolve_to` with a direct axial-plane revolve or padded revolve trimmed to `s`.
BRep finish_revolve_to_trim(
    const BRep& profile,
    const Point& origin,
    const Vector& w,
    const Surface& s,
    double theta_lo,
    double theta_hi,
    const Point& seed,
    const std::vector<ProbeHit>& all_hits,
    double span,
    double tolerance
) {
    if (s.kind() == Surface::Kind::Plane && std::abs(s.z().dot(w)) < 1e-9
        && std::abs((s.origin() - origin).dot(s.z())) <= 10.0 * tolerance
        && theta_hi - theta_lo <= 1e-6)
        return revolve(
            profile,
            origin,
            w,
            theta_lo,
            tolerance
        );

    const double pad = std::min(0.1, 0.2 * (theta_hi - theta_lo) + 0.02);
    const BRep body = revolve(
        profile,
        origin,
        w,
        std::min(2.0 * std::numbers::pi, theta_hi + pad),
        tolerance
    );
    return trim_against_surface(
        body,
        s,
        seed,
        all_hits,
        w.cross(seed - origin).normalized(),
        span,
        span,
        tolerance
    );
}

/// Revolves planar single-face `profile` around `(origin, axis)` up to `target` (or `target_face`).
BRep revolve_to(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    const BRep& target,
    int target_face,
    double tolerance
) {
    validate_sweep_to_inputs(
        profile,
        target,
        target_face,
        "revolve_to takes a profile of one planar face",
        axis.magnitude() > 0.0,
        "revolve_to needs an axis and a target"
    );
    const Vector w = axis.normalized();
    const std::vector<Point> samples = sheet_samples(profile);
    std::vector<int> candidates;
    std::vector<bop::Region> regions;
    const double span = prepare_target_candidates(
        samples,
        target,
        target_face,
        tolerance,
        candidates,
        regions
    );
    double theta_lo = 1e300;
    double theta_hi = 0.0;
    Point seed = samples.front();
    std::vector<ProbeHit> all_hits;
    const int chosen = select_and_probe_revolve_target(
        samples,
        origin,
        w,
        target,
        target_face,
        tolerance,
        candidates,
        regions,
        theta_lo,
        theta_hi,
        seed,
        all_hits
    );
    require(!all_hits.empty() && theta_hi > 0.0, "The profile misses the target face");
    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    return finish_revolve_to_trim(
        profile,
        origin,
        w,
        s,
        theta_lo,
        theta_hi,
        seed,
        all_hits,
        span,
        tolerance
    );
}

}
