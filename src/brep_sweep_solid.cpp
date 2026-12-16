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
#include <stdexcept>

namespace laika_cpp::brep_sweep {

BRep revolve_turn(const BRep& profile, const Point& origin, const Vector& axis, double angle, double tolerance);

namespace {

constexpr double HALF_TURN = 3.14159265358979323846;

void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

BRep combined(const BRep& a, const BRep& b, bop::Operation operation, const char* what, double fuzzy = 0.0) {
    bop::Report report;
    BRep result = bop::apply(a, b, operation, fuzzy, &report);
    require(report.failure.empty(), std::string(what) + ": " + report.failure);
    return result;
}

struct Cut {
    Point origin;
    Vector normal;
    double radius = 0.0;
};

/// The outward normal's part along the velocity at points spread over a face: the least and the most, each as the cosine of the angle between them.
std::pair<double, double> lead(const BRep& b, int f, const Mesh& mesh, const std::function<Vector(const Point&)>& velocity) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const double out = b.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
    const auto [u0, u1] = s.domain(0);
    const auto [v0, v1] = s.domain(1);
    double pu = s.period(0), pv = s.period(1);
    if (pu == 0.0 && s.kind() == Surface::Kind::Nurbs && s.point_at(u0, 0.5 * (v0 + v1)).distance(s.point_at(u1, 0.5 * (v0 + v1))) <= 1e-7)
        pu = u1 - u0;
    if (pv == 0.0 && s.kind() == Surface::Kind::Nurbs && s.point_at(0.5 * (u0 + u1), v0).distance(s.point_at(0.5 * (u0 + u1), v1)) <= 1e-7)
        pv = v1 - v0;
    const bool quadric_pole = s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Cone;
    const Point pole_v0 = s.point_at(u0, v0), pole_v1 = s.point_at(u0, v1);
    const bool v0_pole = s.kind() == Surface::Kind::Nurbs && pole_v0.distance(s.point_at(0.5 * (u0 + u1), v0)) <= 1e-7;
    const bool v1_pole = s.kind() == Surface::Kind::Nurbs && pole_v1.distance(s.point_at(0.5 * (u0 + u1), v1)) <= 1e-7;
    const auto [points, triangles] = mesh.to_vertices_and_faces();
    double least = 1.0, most = -1.0;
    const auto sample = [&](double u, double v) {
        const Vector vel = velocity(s.point_at(u, v));
        if (vel.magnitude() < 1e-12)
            return;
        const double d = s.normal_at(u, v).dot(vel) * out / vel.magnitude();
        least = std::min(least, d);
        most = std::max(most, d);
    };
    for (const auto& t : triangles) {
        if (t.empty())
            continue;
        std::vector<std::pair<double, double>> uvs(t.size());
        std::vector<bool> polar(t.size(), false);
        int ref = -1;
        for (size_t k = 0; k < t.size(); ++k) {
            uvs[k] = s.closest_parameters(points[t[k]]);
            if (quadric_pole) {
                const Vector d = points[t[k]] - s.origin();
                polar[k] = (d - s.z() * d.dot(s.z())).magnitude() <= 1e-7;
            } else {
                polar[k] = (v0_pole && points[t[k]].distance(pole_v0) <= 1e-6) || (v1_pole && points[t[k]].distance(pole_v1) <= 1e-6);
            }
            if (!polar[k] && ref < 0)
                ref = int(k);
        }
        if (ref >= 0) {
            for (size_t k = 0; k < t.size(); ++k) {
                if (polar[k])
                    uvs[k].first = uvs[ref].first;
                else if (pu > 0.0)
                    uvs[k].first = uvs[ref].first + std::remainder(uvs[k].first - uvs[ref].first, pu);
                if (pv > 0.0)
                    uvs[k].second = uvs[ref].second + std::remainder(uvs[k].second - uvs[ref].second, pv);
            }
        }
        double um = 0.0, vm = 0.0;
        for (const auto& [u, v] : uvs)
            um += u / t.size(), vm += v / t.size();
        sample(um, vm);
        for (const auto& [u, v] : uvs)
            sample(0.05 * um + 0.95 * u, 0.05 * vm + 0.95 * v);
    }
    return {least, most};
}

/// Everything a solid passes through under a slide or a turn: the solid with what each face that leads the motion sweeps. `contact` gives the planes a face that leads in part is cut along, `sweep` the solid a face that leads all over sweeps, `whole` the sweep where a contact has no planes (one span along the contact where not given).
BRep through(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<bool(const Surface&, std::vector<Cut>&)>& contact,
             const std::function<std::vector<BRep>(const BRep&)>& sweep, double fuzzy = 0.0, bool split_pieces = false, double extent = 0.0,
             const std::function<BRep()>& whole = {}, bool for_screw = false, const std::function<BRep(const BRep&)>& whole_turn_sweep = nullptr) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    constexpr double edge = 1e-6;
    std::vector<Mesh> meshes = solid.face_meshes();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    for (const Mesh& mesh : meshes)
        for (const Point& p : mesh.to_vertices_and_faces().first)
            for (int i = 0; i < 3; ++i)
                low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
    const double size = low.distance(high);
    // The planes along which faces that lead in part are cut.
    std::vector<Cut> cuts;
    for (int f = 0; f < solid.face_count(); ++f) {
        const auto [least, most] = lead(solid, f, meshes[f], velocity);
        if (least >= -edge || most <= edge)
            continue;
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        std::vector<Cut> found;
        if (!contact(s, found)) {
            const bool has_rev = std::any_of(solid.m_faces.begin(), solid.m_faces.end(), [&](const BRepFace& bf) {
                return solid.m_surfaces[bf.surface_index].kind() == Surface::Kind::Revolution;
            });
            if (!has_rev && (whole || extent > 0.0)) {
                try {
                    return whole ? whole() : through_contact(solid, velocity, [&](const BRep& sheet, double) {
                        const std::vector<BRep> swept = sweep(sheet);
                        require(swept.size() == 1, "A sheet of leading faces sweeps more than one span");
                        return swept[0];
                    }, extent);
                } catch (const std::exception& e) {
                    const std::string msg = e.what();
                    if (for_screw && (msg.find("sinks into the solid") != std::string::npos || msg.find("sweep a place twice") != std::string::npos))
                        throw;
                    if (!whole && msg.find("sweep a place twice") != std::string::npos)
                        throw;
                }
            }
            return contour_detail::through_contact(solid, velocity, sweep, fuzzy, 1e-7, false, for_screw, whole_turn_sweep);
        }
        require(!found.empty(), "A face of the solid leads its motion in part, along a contact that is no plane");
        if (s.kind() == Surface::Kind::Torus && s.radius() > 0.0
            && std::none_of(found.begin(), found.end(), [&](const Cut& c) { return c.radius > 0.0 || c.normal.cross(s.z()).magnitude() < 1e-9; })) {
            bool inner = false, outer = false;
            for (const Point& p : meshes[f].to_vertices_and_faces().first) {
                const double r = ((p - s.origin()) - s.z() * (p - s.origin()).dot(s.z())).magnitude();
                inner = inner || r < s.radius() - 1e-4 * s.minor();
                outer = outer || r > s.radius() + 1e-4 * s.minor();
            }
            if (inner && outer)
                found.push_back({s.origin(), s.z(), s.radius()});
        }
        for (Cut cut : found) {
            require(cut.normal.magnitude() > 1e-12, "A face of the solid leads its motion in part, along a contact that is no plane");
            cut.normal = cut.normal.normalized();
            const auto same_cut = [&](const Cut& c) {
                if ((c.radius > 0.0) != (cut.radius > 0.0) || c.normal.cross(cut.normal).magnitude() >= 1e-9)
                    return false;
                if (cut.radius == 0.0)
                    return std::abs((c.origin - cut.origin).dot(cut.normal)) < 1e-9 * size;
                return std::abs(c.radius - cut.radius) < 1e-9 * size
                    && ((c.origin - cut.origin) - cut.normal * (c.origin - cut.origin).dot(cut.normal)).magnitude() < 1e-9 * size;
            };
            if (std::none_of(cuts.begin(), cuts.end(), same_cut))
                cuts.push_back(cut);
        }
    }
    std::vector<BRep> pieces{solid};
    for (const Cut& cut : cuts) {
        const Vector z = cut.normal, x = (std::abs(z[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(z).normalized(), y = z.cross(x);
        const Point middle = low + (high - low) * 0.5;
        const double r = 2.0 * size;
        BRep half;
        if (cut.radius > 0.0) {
            const Point o = cut.origin + z * (middle - cut.origin).dot(z);
            half = extrude(face({Curve::circle(o - z * r, x, y, cut.radius)}), z * (2.0 * r));
        } else {
            const Point o = middle - z * (middle - cut.origin).dot(z);
            half = extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r})), z * r);
        }
        std::vector<BRep> next;
        for (const BRep& piece : pieces)
            for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Difference}) {
                BRep part = combined(piece, half, operation, "A solid could not be cut along the contact of its motion", fuzzy);
                if (part.face_count() > 0)
                    next.push_back(std::move(part));
            }
        pieces = std::move(next);
    }
    const auto on_cut = [&](const Surface& s) {
        return std::any_of(cuts.begin(), cuts.end(), [&](const Cut& c) {
            if (c.radius == 0.0)
                return s.kind() == Surface::Kind::Plane && c.normal.cross(s.z()).magnitude() < 1e-9 && std::abs((s.origin() - c.origin).dot(c.normal)) < 1e-9 * size;
            return s.kind() == Surface::Kind::Cylinder && std::abs(s.radius() - c.radius) < 1e-7 * (1.0 + size) && c.normal.cross(s.z()).magnitude() < 1e-9
                && ((s.origin() - c.origin) - c.normal * (s.origin() - c.origin).dot(c.normal)).magnitude() < 1e-7 * (1.0 + size);
        });
    };
    bool shared = false;
    for (const BRepFace& f : solid.m_faces)
        shared = shared || on_cut(solid.m_surfaces[f.surface_index]);
    const auto sew_span_chain = [](const std::vector<BRep>& spans, int nf, double sew_tol) -> BRep {
        if (spans.size() == 1)
            return spans.front();
        std::vector<std::vector<int>> kept(spans.size());
        std::vector<std::pair<const BRep*, std::vector<int>>> items;
        for (size_t k = 0; k < spans.size(); ++k) {
            for (int f = 0; f < spans[k].face_count(); ++f)
                if (f >= 2 * nf || (k == 0 && (f % 2 == 0)) || (k + 1 == spans.size() && (f % 2 == 1)))
                    kept[k].push_back(f);
            items.push_back({&spans[k], std::move(kept[k])});
        }
        return contour_detail::sew_sheets_outward(std::move(items), sew_tol);
    };
    const auto assemble = [&](bool per_piece) {
        BRep result = per_piece ? BRep() : solid;
        bool has_result = !per_piece;
        for (const BRep& piece : pieces) {
            BRep part = per_piece ? piece : BRep();
            BRep& target = per_piece ? part : result;
            const std::vector<Mesh> pmeshes = piece.face_meshes();
            std::vector<int> leading;
            bool skipped_leading_cut = false;
            for (int f = 0; f < piece.face_count(); ++f) {
                const auto [points, triangles] = pmeshes[f].to_vertices_and_faces();
                if (triangles.empty())
                    continue;
                // A face a cut made lies on the cut's surface, inside the solid; where the solid has a face of its own on that surface, just outside the face's middle tells the two apart.
                const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
                if (on_cut(s)) {
                    const auto& t = triangles[triangles.size() / 2];
                    const Point p = points[t[0]] + ((points[t[1]] - points[t[0]]) + (points[t[2]] - points[t[0]])) * (1.0 / 3.0);
                    const std::pair<double, double> uv = s.closest_parameters(p);
                    const Vector n = s.normal_at(uv.first, uv.second) * (piece.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
                    if (!shared || bop::winding(solid.mesh(), s.point_at(uv.first, uv.second) + n * (1e-3 * size)) > 0.5) {
                        if (lead(piece, f, pmeshes[f], velocity).second > edge)
                            skipped_leading_cut = true;
                        continue;
                    }
                }
                const auto [least, most] = lead(piece, f, pmeshes[f], velocity);
                if (most <= edge)
                    continue;
                require(least >= -edge, "A face of the solid still leads its motion in part after it is cut along its contact");
                if (least <= edge && most < 1e-3)
                    continue;
                leading.push_back(f);
            }
            std::vector<std::vector<int>> by_edge(piece.edge_count());
            for (int f : leading)
                for (const BRepRef& wr : piece.m_faces[f].wires)
                    for (const BRepRef& er : piece.m_wires[wr.index].edges)
                        if (!piece.m_edges[er.index].degenerated)
                            by_edge[er.index].push_back(f);
            std::vector<bool> taken(piece.face_count(), false);
            for (int start_f : leading) {
                if (taken[start_f])
                    continue;
                std::vector<int> comp{start_f};
                taken[start_f] = true;
                for (size_t q = 0; q < comp.size(); ++q)
                    for (const BRepRef& wr : piece.m_faces[comp[q]].wires)
                        for (const BRepRef& er : piece.m_wires[wr.index].edges)
                            if (!piece.m_edges[er.index].degenerated)
                                for (int nb : by_edge[er.index])
                                    if (!taken[nb]) {
                                        taken[nb] = true;
                                        comp.push_back(nb);
                                    }
                std::vector<int> euses(piece.edge_count(), 0), vdeg(piece.vertex_count(), 0);
                for (int f : comp)
                    for (const BRepRef& wr : piece.m_faces[f].wires)
                        for (const BRepRef& er : piece.m_wires[wr.index].edges)
                            if (!piece.m_edges[er.index].degenerated)
                                ++euses[er.index];
                for (int e = 0; e < piece.edge_count(); ++e)
                    if (euses[e] == 1 && piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
                        ++vdeg[piece.m_edges[e].start_vertex];
                        ++vdeg[piece.m_edges[e].end_vertex];
                    }
                if (std::all_of(vdeg.begin(), vdeg.end(), [](int d) { return d == 0 || d == 2; })) {
                    const std::vector<BRep> spans = sweep(brep_sew::faces(piece, comp));
                    const int nf_comp = static_cast<int>(comp.size());
                    if (per_piece && for_screw && !skipped_leading_cut && comp.size() == leading.size()
                        && static_cast<int>(comp.size()) < piece.face_count() && !spans.empty()
                        && std::all_of(spans.begin(), spans.end(), [&](const BRep& b_sp) { return b_sp.face_count() > 2 * nf_comp; })) {
                        try {
                            std::vector<bool> in_comp(piece.face_count(), false);
                            for (int f : comp)
                                in_comp[f] = true;
                            std::vector<int> trailing;
                            for (int f = 0; f < piece.face_count(); ++f)
                                if (!in_comp[f])
                                    trailing.push_back(f);
                            double sew_tol = 1e-7;
                            for (const BRepEdge& ed : piece.m_edges)
                                sew_tol = std::max(sew_tol, ed.tolerance);
                            std::vector<std::pair<const BRep*, std::vector<int>>> items{{&piece, std::move(trailing)}};
                            std::vector<std::vector<int>> kept(spans.size());
                            for (size_t k = 0; k < spans.size(); ++k) {
                                for (int f = 0; f < spans[k].face_count(); ++f)
                                    if (f >= 2 * nf_comp || (k + 1 == spans.size() && (f % 2 == 1)))
                                        kept[k].push_back(f);
                                items.push_back({&spans[k], std::move(kept[k])});
                            }
                            part = contour_detail::sew_sheets_outward(std::move(items), sew_tol);
                            continue;
                        } catch (const std::exception&) {
                        }
                    }
                    if (for_screw && spans.size() > 1) {
                        double sew_tol = 1e-7;
                        for (const BRepEdge& ed : spans[0].m_edges)
                            sew_tol = std::max(sew_tol, ed.tolerance);
                        target = combined(target, sew_span_chain(spans, nf_comp, sew_tol), bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
                    } else {
                        for (const BRep& swept : spans)
                            target = combined(target, swept, bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
                    }
                } else {
                    for (int f : comp) {
                        const std::vector<BRep> spans = sweep(brep_sew::faces(piece, {f}));
                        if (for_screw && spans.size() > 1) {
                            double sew_tol = 1e-7;
                            for (const BRepEdge& ed : spans[0].m_edges)
                                sew_tol = std::max(sew_tol, ed.tolerance);
                            target = combined(target, sew_span_chain(spans, 1, sew_tol), bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
                        } else {
                            for (const BRep& swept : spans)
                                target = combined(target, swept, bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
                        }
                    }
                }
            }
            if (per_piece) {
                result = has_result ? combined(result, part, bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy) : std::move(part);
                has_result = true;
            }
        }
        brep_make::checked(result, "The swept solid");
        return result;
    };
    if (!split_pieces) {
        try {
            return assemble(false);
        } catch (const std::runtime_error&) {
            if (!cuts.empty())
                return assemble(true);
            throw;
        }
    }
    return assemble(true);
}

}

BRep slide(const BRep& solid, const Vector& direction, double tolerance) {
    require(direction.magnitude() > tolerance, "A slide needs a direction with a length");
    const Vector d = direction.normalized();
    if (solid.is_solid() && solid.face_count() == 1 && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Torus) {
        const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
        const double R = s.radius(), r = s.minor();
        std::vector<int> ecount(solid.edge_count(), 0);
        for (const BRepRef& wr : solid.m_faces[0].wires)
            for (const BRepRef& er : solid.m_wires[wr.index].edges)
                if (!solid.m_edges[er.index].degenerated)
                    ++ecount[er.index];
        const bool untrimmed = std::all_of(ecount.begin(), ecount.end(), [](int c) { return c == 0 || c == 2; });
        Vector ax = s.z().normalized();
        if (ax.dot(d) < 0.0)
            ax = ax * -1.0;
        const double L = direction.magnitude();
        const double cb = ax.dot(d);
        if (untrimmed && R > r + 10.0 * tolerance && cb > 1e-6 && cb < 1.0 - 1e-6 && R * cb * cb < r - 1e-5 * r && R * cb > r + 10.0 * tolerance) {
            const double sb = std::sqrt(1.0 - cb * cb), a_ell = R * cb;
            const Vector e1 = (ax * cb - d) * (1.0 / sb), e2 = ax.cross(e1);
            const Point c0 = s.origin(), cL = c0 + direction;
            const double denom_cusp = std::pow(r * a_ell * R, 2.0 / 3.0);
            const double c2_cusp = std::clamp((denom_cusp - a_ell * a_ell) / (R * R - a_ell * a_ell), 0.0, 1.0);
            const double u_cusp = std::acos(std::sqrt(c2_cusp));
            const double den_cross = r / a_ell;
            const double c2_cross = std::clamp((den_cross * den_cross - cb * cb) / (sb * sb), 0.0, 1.0);
            const double u_cross = std::acos(std::sqrt(c2_cross));
            const double s_cross = 2.0 * R * sb * std::cos(u_cross);
            if (u_cross > 1e-4 && u_cusp > u_cross + 1e-4 && L > s_cross + 10.0 * tolerance) {
                constexpr BRepOrientation F = BRepOrientation::Forward, Rev = BRepOrientation::Reversed;
                const auto torus_pt = [&](const Point& orig, double u, double v) {
                    const double rho = R + r * std::cos(v);
                    return orig + (e1 * std::cos(u) + e2 * std::sin(u)) * rho + ax * (r * std::sin(v));
                };
                const auto v_out_at = [&](double u) {
                    const double den = std::hypot(std::cos(u), cb * std::sin(u));
                    return std::atan2(sb * std::cos(u) / den, cb / den);
                };
                const auto v_in0_at = [&](double u) {
                    const double den = std::hypot(std::cos(u), cb * std::sin(u));
                    double v = std::atan2(-sb * std::cos(u) / den, -cb / den);
                    if (v > 0.0)
                        v -= 2.0 * HALF_TURN;
                    return v;
                };
                const auto v_inL_at = [&](double u) { return v_in0_at(u) + 2.0 * HALF_TURN; };
                const auto sinc_fn = [](double x) {
                    return std::abs(x) < 1e-3 ? 1.0 - x * x / 6.0 + x * x * x * x / 120.0 : std::sin(x) / x;
                };

                struct Sample7 {
                    Point p3;
                    Point uv_a;
                    Point uv_b;
                };
                struct Jet7 {
                    double t = 0.0;
                    Sample7 v;
                    Vector dp3, duv_a, duv_b;
                    Vector ddp3, dduv_a, dduv_b;
                };
                const auto eval_jet = [](const std::function<Sample7(double)>& fn, double t, double h) {
                    const Sample7 fm2 = fn(t - 2.0 * h), fm1 = fn(t - h), f0 = fn(t), fp1 = fn(t + h), fp2 = fn(t + 2.0 * h);
                    const auto d1 = [&](const Point& m2, const Point& m1, const Point& p1, const Point& p2) {
                        return ((p1 - m1) * 8.0 - (p2 - m2)) * (1.0 / (12.0 * h));
                    };
                    const auto d2 = [&](const Point& m2, const Point& m1, const Point& z0, const Point& p1, const Point& p2) {
                        return ((p1 - z0) * 16.0 + (m1 - z0) * 16.0 - (p2 - z0) - (m2 - z0)) * (1.0 / (12.0 * h * h));
                    };
                    return Jet7{t, f0,
                                d1(fm2.p3, fm1.p3, fp1.p3, fp2.p3), d1(fm2.uv_a, fm1.uv_a, fp1.uv_a, fp2.uv_a), d1(fm2.uv_b, fm1.uv_b, fp1.uv_b, fp2.uv_b),
                                d2(fm2.p3, fm1.p3, f0.p3, fp1.p3, fp2.p3), d2(fm2.uv_a, fm1.uv_a, f0.uv_a, fp1.uv_a, fp2.uv_a), d2(fm2.uv_b, fm1.uv_b, f0.uv_b, fp1.uv_b, fp2.uv_b)};
                };
                const double fit_tol = std::min(1.5e-8 * (R + r), 0.1 * tolerance);
                const auto build_spans = [&](const std::function<Sample7(double)>& fn, double ta, double tb, int init_segs,
                                             std::vector<nurbs_hermite::QuinticSpan>& ws,
                                             std::vector<nurbs_hermite::QuinticSpan>& psa,
                                             std::vector<nurbs_hermite::QuinticSpan>& psb) {
                    constexpr double h_fd = 2e-5;
                    std::vector<Jet7> jets{eval_jet(fn, ta, h_fd)};
                    const auto subdiv = [&](auto& self, const Jet7& ja, const Jet7& jb, int depth) -> void {
                        bool ok = depth >= 6;
                        if (!ok) {
                            const NurbsCurve wc = nurbs_hermite::quintic({{ja.t, jb.t, ja.v.p3, jb.v.p3, ja.dp3, jb.dp3, ja.ddp3, jb.ddp3}});
                            const NurbsCurve pca = nurbs_hermite::quintic({{ja.t, jb.t, ja.v.uv_a, jb.v.uv_a, ja.duv_a, jb.duv_a, ja.dduv_a, jb.dduv_a}});
                            const NurbsCurve pcb = nurbs_hermite::quintic({{ja.t, jb.t, ja.v.uv_b, jb.v.uv_b, ja.duv_b, jb.duv_b, ja.dduv_b, jb.dduv_b}});
                            ok = wc.is_valid() && pca.is_valid() && pcb.is_valid();
                            for (double f : {0.25, 0.5, 0.75}) {
                                if (!ok)
                                    break;
                                const double tm = ja.t + (jb.t - ja.t) * f;
                                const Sample7 ex = fn(tm);
                                if (wc.point_at(tm).distance(ex.p3) > fit_tol
                                    || pca.point_at(tm).distance(ex.uv_a) * (R + r) > fit_tol
                                    || pcb.point_at(tm).distance(ex.uv_b) * (R + r) > fit_tol)
                                    ok = false;
                            }
                        }
                        if (ok) {
                            jets.push_back(jb);
                        } else {
                            const Jet7 jm = eval_jet(fn, 0.5 * (ja.t + jb.t), h_fd);
                            self(self, ja, jm, depth + 1);
                            self(self, jm, jb, depth + 1);
                        }
                    };
                    Jet7 prev = jets.front();
                    for (int k = 1; k <= init_segs; ++k) {
                        const Jet7 next = eval_jet(fn, ta + (tb - ta) * k / init_segs, h_fd);
                        subdiv(subdiv, prev, next, 0);
                        prev = next;
                    }
                    for (size_t i = 0; i + 1 < jets.size(); ++i) {
                        const Jet7 &a = jets[i], &b = jets[i + 1];
                        ws.push_back({a.t, b.t, a.v.p3, b.v.p3, a.dp3, b.dp3, a.ddp3, b.ddp3});
                        psa.push_back({a.t, b.t, a.v.uv_a, b.v.uv_a, a.duv_a, b.duv_a, a.dduv_a, b.dduv_a});
                        psb.push_back({a.t, b.t, a.v.uv_b, b.v.uv_b, a.duv_b, b.duv_b, a.dduv_b, b.dduv_b});
                    }
                };
                const auto shift_spans = [&](std::vector<nurbs_hermite::QuinticSpan> sp) {
                    for (auto& q : sp) {
                        q.start = q.start + direction;
                        q.end = q.end + direction;
                    }
                    return sp;
                };
                const auto ruled_surface = [&](const NurbsCurve& uc) {
                    NurbsSurface surf;
                    surf.create_raw(3, uc.is_rational(), uc.order(), 2, uc.cv_count(), 2);
                    for (int k = 0; k < uc.nurbsknot_count(); ++k)
                        surf.set_nurbsknot(0, k, uc.nurbsknot(k));
                    surf.set_nurbsknot(1, 0, 0.0);
                    surf.set_nurbsknot(1, 1, L);
                    for (int i = 0; i < uc.cv_count(); ++i) {
                        const Point q0 = uc.get_cv(i), q1 = q0 + direction;
                        const double wi = uc.weight(i);
                        surf.set_cv_4d(i, 0, q0[0] * wi, q0[1] * wi, q0[2] * wi, wi);
                        surf.set_cv_4d(i, 1, q1[0] * wi, q1[1] * wi, q1[2] * wi, wi);
                    }
                    return Surface(surf);
                };

                BRep b;
                const int s_t0_p = b.add_surface(Surface::torus(c0, ax, e1, R, r));
                const int s_t0_n = b.add_surface(Surface::torus(c0, ax, e1, R, r));
                const int s_tL_p = b.add_surface(Surface::torus(cL, ax, e1, R, r));
                const int s_tL_n = b.add_surface(Surface::torus(cL, ax, e1, R, r));

                const auto fn_out = [&](double u) -> Sample7 {
                    const double vo = v_out_at(u);
                    return {torus_pt(c0, u, vo), Point(u, vo, 0.0), Point(u, vo, 0.0)};
                };
                const auto fn_in = [&](double u) -> Sample7 {
                    const double v0 = v_in0_at(u), vL = v0 + 2.0 * HALF_TURN;
                    return {torus_pt(c0, u, v0), Point(u, v0, 0.0), Point(u, vL, 0.0)};
                };
                const double tau_max = std::sqrt(u_cusp - u_cross);
                const auto fn_pierce0 = [&](double sign_y) {
                    return [&, sign_y](double tau) -> Sample7 {
                        const double t2 = tau * tau, u1 = u_cross + t2;
                        const double den = std::hypot(std::cos(u1), cb * std::sin(u1));
                        const double rho0 = R - r * cb / den;
                        const double X0 = rho0 * std::cos(u1), Y0 = sign_y * rho0 * std::sin(u1), Z0 = -r * sb * std::cos(u1) / den;
                        const double rf = R * cb * sb * tau * std::sqrt(std::max(0.0, std::sin(u1 + u_cross) * sinc_fn(t2) / (den * (den_cross + den))));
                        const double sv = 2.0 * R * sb * std::cos(u1) - 2.0 * rf;
                        const double X = X0 - sv * sb, Y = Y0, Z = Z0 + sv * cb;
                        const double u2 = std::atan2(Y, X);
                        double v2 = std::atan2(Z, std::hypot(X, Y) - R);
                        if (v2 > 0.0)
                            v2 -= 2.0 * HALF_TURN;
                        return {c0 + e1 * X + e2 * Y + ax * Z, Point(u2, v2, 0.0), Point(sign_y * u1, sv, 0.0)};
                    };
                };
                const auto fn_pierceL = [&](double sign_y) {
                    return [&, sign_y](double tau) -> Sample7 {
                        const double t2 = tau * tau, u1 = u_cross + t2;
                        const double u_back = sign_y > 0.0 ? (HALF_TURN - u1) : (-HALF_TURN + u1);
                        const double den = std::hypot(std::cos(u1), cb * std::sin(u1));
                        const double rf = R * cb * sb * tau * std::sqrt(std::max(0.0, std::sin(u1 + u_cross) * sinc_fn(t2) / (den * (den_cross + den))));
                        const double s_front = 2.0 * R * sb * std::cos(u1) - 2.0 * rf;
                        const double s_back = L - s_front;
                        const Point p_start = torus_pt(c0, u_back, v_in0_at(u_back));
                        const Point q = p_start + d * s_back;
                        const Vector rel = q - cL;
                        const double X = rel.dot(e1), Y = rel.dot(e2), Z = rel.dot(ax);
                        const double u2 = std::atan2(Y, X);
                        double v2 = std::atan2(Z, std::hypot(X, Y) - R);
                        if (v2 < 0.0)
                            v2 += 2.0 * HALF_TURN;
                        return {q, Point(u2, v2, 0.0), Point(u_back, s_back, 0.0)};
                    };
                };

                // Fit outer contact curves (+Y: [0, pi], -Y: [-pi, 0])
                std::vector<nurbs_hermite::QuinticSpan> ws_out_p, ps_out0_p, ps_outL_p;
                std::vector<nurbs_hermite::QuinticSpan> ws_out_n, ps_out0_n, ps_outL_n;
                build_spans(fn_out, 0.0, HALF_TURN, 8, ws_out_p, ps_out0_p, ps_outL_p);
                build_spans(fn_out, -HALF_TURN, 0.0, 8, ws_out_n, ps_out0_n, ps_outL_n);
                const NurbsCurve nc_out0_p = nurbs_hermite::quintic(ws_out_p), nc_outL_p = nurbs_hermite::quintic(shift_spans(ws_out_p));
                const NurbsCurve nc_out0_n = nurbs_hermite::quintic(ws_out_n), nc_outL_n = nurbs_hermite::quintic(shift_spans(ws_out_n));
                const Curve2d pc_out0_p(nurbs_hermite::quintic(ps_out0_p)), pc_outL_p(nurbs_hermite::quintic(ps_outL_p));
                const Curve2d pc_out0_n(nurbs_hermite::quintic(ps_out0_n)), pc_outL_n(nurbs_hermite::quintic(ps_outL_n));

                // Fit inner contact curves with exact knot at +-u_cross and +-pi -+ u_cross
                std::vector<nurbs_hermite::QuinticSpan> ws_fp1, ps_fp1_0, ps_fp1_L, ws_fp2, ps_fp2_0, ps_fp2_L;
                build_spans(fn_in, 0.0, u_cross, 4, ws_fp1, ps_fp1_0, ps_fp1_L);
                build_spans(fn_in, u_cross, u_cusp, 4, ws_fp2, ps_fp2_0, ps_fp2_L);
                auto ws_fp = ws_fp1;
                ws_fp.insert(ws_fp.end(), ws_fp2.begin(), ws_fp2.end());
                auto ps_fp_0 = ps_fp1_0;
                ps_fp_0.insert(ps_fp_0.end(), ps_fp2_0.begin(), ps_fp2_0.end());

                std::vector<nurbs_hermite::QuinticSpan> ws_fn1, ps_fn1_0, ps_fn1_L, ws_fn2, ps_fn2_0, ps_fn2_L;
                build_spans(fn_in, -u_cusp, -u_cross, 4, ws_fn1, ps_fn1_0, ps_fn1_L);
                build_spans(fn_in, -u_cross, 0.0, 4, ws_fn2, ps_fn2_0, ps_fn2_L);
                auto ws_fn = ws_fn1;
                ws_fn.insert(ws_fn.end(), ws_fn2.begin(), ws_fn2.end());
                auto ps_fn_0 = ps_fn1_0;
                ps_fn_0.insert(ps_fn_0.end(), ps_fn2_0.begin(), ps_fn2_0.end());

                std::vector<nurbs_hermite::QuinticSpan> ws_bp1, ps_bp1_0, ps_bp1_L, ws_bp2, ps_bp2_0, ps_bp2_L;
                build_spans(fn_in, HALF_TURN - u_cusp, HALF_TURN - u_cross, 4, ws_bp1, ps_bp1_0, ps_bp1_L);
                build_spans(fn_in, HALF_TURN - u_cross, HALF_TURN, 4, ws_bp2, ps_bp2_0, ps_bp2_L);
                auto ws_bp = ws_bp1;
                ws_bp.insert(ws_bp.end(), ws_bp2.begin(), ws_bp2.end());
                auto ps_bp_L = ps_bp1_L;
                ps_bp_L.insert(ps_bp_L.end(), ps_bp2_L.begin(), ps_bp2_L.end());

                std::vector<nurbs_hermite::QuinticSpan> ws_bn1, ps_bn1_0, ps_bn1_L, ws_bn2, ps_bn2_0, ps_bn2_L;
                build_spans(fn_in, -HALF_TURN, -HALF_TURN + u_cross, 4, ws_bn1, ps_bn1_0, ps_bn1_L);
                build_spans(fn_in, -HALF_TURN + u_cross, -HALF_TURN + u_cusp, 4, ws_bn2, ps_bn2_0, ps_bn2_L);
                auto ws_bn = ws_bn1;
                ws_bn.insert(ws_bn.end(), ws_bn2.begin(), ws_bn2.end());
                auto ps_bn_L = ps_bn1_L;
                ps_bn_L.insert(ps_bn_L.end(), ps_bn2_L.begin(), ps_bn2_L.end());

                const NurbsCurve nc_in0_fp = nurbs_hermite::quintic(ws_fp), nc_inL_fp = nurbs_hermite::quintic(shift_spans(ws_fp1));
                const NurbsCurve nc_in0_fn = nurbs_hermite::quintic(ws_fn), nc_inL_fn = nurbs_hermite::quintic(shift_spans(ws_fn2));
                const NurbsCurve nc_in_bp_base = nurbs_hermite::quintic(ws_bp);
                const NurbsCurve nc_inL_bp = nurbs_hermite::quintic(shift_spans(ws_bp)), nc_in0_bp = nurbs_hermite::quintic(ws_bp2);
                const NurbsCurve nc_in_bn_base = nurbs_hermite::quintic(ws_bn);
                const NurbsCurve nc_inL_bn = nurbs_hermite::quintic(shift_spans(ws_bn)), nc_in0_bn = nurbs_hermite::quintic(ws_bn1);

                const Curve2d pc_in0_fp_t0(nurbs_hermite::quintic(ps_fp_0)), pc_inL_fp_tL(nurbs_hermite::quintic(ps_fp1_L));
                const Curve2d pc_in0_fn_t0(nurbs_hermite::quintic(ps_fn_0)), pc_inL_fn_tL(nurbs_hermite::quintic(ps_fn2_L));
                const Curve2d pc_in0_bp_t0(nurbs_hermite::quintic(ps_bp2_0)), pc_inL_bp_tL(nurbs_hermite::quintic(ps_bp_L));
                const Curve2d pc_in0_bn_t0(nurbs_hermite::quintic(ps_bn1_0)), pc_inL_bn_tL(nurbs_hermite::quintic(ps_bn_L));

                // Fit 4 piercing curves
                std::vector<nurbs_hermite::QuinticSpan> ws_prc0_p, ps_prc0_p_t0, ps_prc0_p_w;
                std::vector<nurbs_hermite::QuinticSpan> ws_prc0_n, ps_prc0_n_t0, ps_prc0_n_w;
                std::vector<nurbs_hermite::QuinticSpan> ws_prcL_p, ps_prcL_p_tL, ps_prcL_p_w;
                std::vector<nurbs_hermite::QuinticSpan> ws_prcL_n, ps_prcL_n_tL, ps_prcL_n_w;
                build_spans(fn_pierce0(+1.0), 0.0, tau_max, 8, ws_prc0_p, ps_prc0_p_t0, ps_prc0_p_w);
                build_spans(fn_pierce0(-1.0), 0.0, tau_max, 8, ws_prc0_n, ps_prc0_n_t0, ps_prc0_n_w);
                build_spans(fn_pierceL(+1.0), 0.0, tau_max, 8, ws_prcL_p, ps_prcL_p_tL, ps_prcL_p_w);
                build_spans(fn_pierceL(-1.0), 0.0, tau_max, 8, ws_prcL_n, ps_prcL_n_tL, ps_prcL_n_w);

                const Curve2d pc_prc0_p_t0(nurbs_hermite::quintic(ps_prc0_p_t0)), pc_prc0_p_w(nurbs_hermite::quintic(ps_prc0_p_w));
                const Curve2d pc_prc0_n_t0(nurbs_hermite::quintic(ps_prc0_n_t0)), pc_prc0_n_w(nurbs_hermite::quintic(ps_prc0_n_w));
                const Curve2d pc_prcL_p_tL(nurbs_hermite::quintic(ps_prcL_p_tL)), pc_prcL_p_w(nurbs_hermite::quintic(ps_prcL_p_w));
                const Curve2d pc_prcL_n_tL(nurbs_hermite::quintic(ps_prcL_n_tL)), pc_prcL_n_w(nurbs_hermite::quintic(ps_prcL_n_w));

                // 6 ruled wall surfaces
                const int s_wout_p = b.add_surface(ruled_surface(nc_out0_p));
                const int s_wout_n = b.add_surface(ruled_surface(nc_out0_n));
                const int s_wfp = b.add_surface(ruled_surface(nc_in0_fp));
                const int s_wfn = b.add_surface(ruled_surface(nc_in0_fn));
                const int s_wbp = b.add_surface(ruled_surface(nc_in_bp_base));
                const int s_wbn = b.add_surface(ruled_surface(nc_in_bn_base));

                // 16 vertices
                const double vo_0 = v_out_at(0.0), vo_pi = v_out_at(HALF_TURN);
                const double vi0_0 = v_in0_at(0.0), vi0_pi = v_in0_at(HALF_TURN);
                const double viL_0 = v_inL_at(0.0), viL_pi = v_inL_at(HALF_TURN);
                const double vi0_cusp = v_in0_at(u_cusp), vi0_bcross = v_in0_at(HALF_TURN - u_cross);
                const double viL_fcross = v_inL_at(u_cross), viL_bcusp = v_inL_at(HALF_TURN - u_cusp);

                const Point p_out0_0 = torus_pt(c0, 0.0, vo_0), p_outL_0 = p_out0_0 + direction;
                const Point p_in0_0 = torus_pt(c0, 0.0, vi0_0), p_inL_0 = p_in0_0 + direction;
                const Point p_out0_pi = torus_pt(c0, HALF_TURN, vo_pi), p_outL_pi = p_out0_pi + direction;
                const Point p_in0_pi = torus_pt(c0, HALF_TURN, vi0_pi), p_inL_pi = p_in0_pi + direction;

                const Point p_cusp0_p = torus_pt(c0, u_cusp, vi0_cusp);
                const Point p_cross0_p = torus_pt(c0, HALF_TURN - u_cross, vi0_bcross);
                const Point p_crossL_p = torus_pt(cL, u_cross, viL_fcross);
                const Point p_cuspL_p = torus_pt(cL, HALF_TURN - u_cusp, viL_bcusp);

                const Point p_cusp0_n = torus_pt(c0, -u_cusp, vi0_cusp);
                const Point p_cross0_n = torus_pt(c0, -HALF_TURN + u_cross, vi0_bcross);
                const Point p_crossL_n = torus_pt(cL, -u_cross, viL_fcross);
                const Point p_cuspL_n = torus_pt(cL, -HALF_TURN + u_cusp, viL_bcusp);

                const int v_out0_0 = b.add_vertex(p_out0_0, tolerance), v_outL_0 = b.add_vertex(p_outL_0, tolerance);
                const int v_in0_0 = b.add_vertex(p_in0_0, tolerance), v_inL_0 = b.add_vertex(p_inL_0, tolerance);
                const int v_out0_pi = b.add_vertex(p_out0_pi, tolerance), v_outL_pi = b.add_vertex(p_outL_pi, tolerance);
                const int v_in0_pi = b.add_vertex(p_in0_pi, tolerance), v_inL_pi = b.add_vertex(p_inL_pi, tolerance);
                const int v_cusp0_p = b.add_vertex(p_cusp0_p, tolerance), v_cross0_p = b.add_vertex(p_cross0_p, tolerance);
                const int v_crossL_p = b.add_vertex(p_crossL_p, tolerance), v_cuspL_p = b.add_vertex(p_cuspL_p, tolerance);
                const int v_cusp0_n = b.add_vertex(p_cusp0_n, tolerance), v_cross0_n = b.add_vertex(p_cross0_n, tolerance);
                const int v_crossL_n = b.add_vertex(p_crossL_n, tolerance), v_cuspL_n = b.add_vertex(p_cuspL_n, tolerance);

                const auto add_ec = [&](const Curve& c, int va, int vb) {
                    return b.add_edge(b.add_curve_3d(c), va, vb, tolerance);
                };

                // 4 meridian circular arcs
                const int e_t0_u0 = add_ec(Curve::circle(c0 + e1 * R, e1, ax, r, vi0_0, vo_0), v_in0_0, v_out0_0);
                const int e_t0_upi = add_ec(Curve::circle(c0 - e1 * R, e1 * -1.0, ax, r, vi0_pi, vo_pi), v_in0_pi, v_out0_pi);
                const int e_tL_u0 = add_ec(Curve::circle(cL + e1 * R, e1, ax, r, vo_0, viL_0), v_outL_0, v_inL_0);
                const int e_tL_upi = add_ec(Curve::circle(cL - e1 * R, e1 * -1.0, ax, r, vo_pi, viL_pi), v_outL_pi, v_inL_pi);

                // 6 straight ruling edges
                const int e_rout_0 = add_ec(Curve::line(p_out0_0, p_outL_0), v_out0_0, v_outL_0);
                const int e_rout_pi = add_ec(Curve::line(p_out0_pi, p_outL_pi), v_out0_pi, v_outL_pi);
                const int e_rin_0 = add_ec(Curve::line(p_in0_0, p_inL_0), v_in0_0, v_inL_0);
                const int e_rin_pi = add_ec(Curve::line(p_in0_pi, p_inL_pi), v_in0_pi, v_inL_pi);
                const int e_cr_p = add_ec(Curve::line(p_cross0_p, p_crossL_p), v_cross0_p, v_crossL_p);
                const int e_cr_n = add_ec(Curve::line(p_cross0_n, p_crossL_n), v_cross0_n, v_crossL_n);

                // 4 outer contact edges
                const int e_out0_p = add_ec(Curve(nc_out0_p), v_out0_0, v_out0_pi);
                const int e_out0_n = add_ec(Curve(nc_out0_n), v_out0_pi, v_out0_0);
                const int e_outL_p = add_ec(Curve(nc_outL_p), v_outL_0, v_outL_pi);
                const int e_outL_n = add_ec(Curve(nc_outL_n), v_outL_pi, v_outL_0);

                // 6 T0 inner & piercing edges
                const int e_in0_fp = add_ec(Curve(nc_in0_fp), v_in0_0, v_cusp0_p);
                const int e_prc0_p = add_ec(Curve(nurbs_hermite::quintic(ws_prc0_p)), v_cross0_p, v_cusp0_p);
                const int e_in0_bp = add_ec(Curve(nc_in0_bp), v_cross0_p, v_in0_pi);
                const int e_in0_fn = add_ec(Curve(nc_in0_fn), v_cusp0_n, v_in0_0);
                const int e_prc0_n = add_ec(Curve(nurbs_hermite::quintic(ws_prc0_n)), v_cross0_n, v_cusp0_n);
                const int e_in0_bn = add_ec(Curve(nc_in0_bn), v_in0_pi, v_cross0_n);

                // 6 TL inner & piercing edges
                const int e_inL_fp = add_ec(Curve(nc_inL_fp), v_inL_0, v_crossL_p);
                const int e_prcL_p = add_ec(Curve(nurbs_hermite::quintic(ws_prcL_p)), v_crossL_p, v_cuspL_p);
                const int e_inL_bp = add_ec(Curve(nc_inL_bp), v_cuspL_p, v_inL_pi);
                const int e_inL_fn = add_ec(Curve(nc_inL_fn), v_crossL_n, v_inL_0);
                const int e_prcL_n = add_ec(Curve(nurbs_hermite::quintic(ws_prcL_n)), v_crossL_n, v_cuspL_n);
                const int e_inL_bn = add_ec(Curve(nc_inL_bn), v_inL_pi, v_cuspL_n);

                struct LocalUse {
                    int edge = -1;
                    BRepOrientation orientation = F;
                    Point uv_start, uv_end;
                    const Curve2d* given = nullptr;
                };
                const auto make_face_local = [&](int surface, const std::vector<LocalUse>& loop) -> BRepRef {
                    const Surface srf = b.m_surfaces[surface];
                    std::vector<Curve2d> pcs;
                    pcs.reserve(loop.size());
                    std::vector<Point> poly;
                    poly.reserve(loop.size() * 16);
                    std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
                    for (const LocalUse& u : loop) {
                        Curve2d pc = u.given ? *u.given
                            : (srf.kind() == Surface::Kind::Nurbs
                                ? Curve2d(NurbsCurve::create(false, 1, {u.uv_start, u.uv_end}))
                                : Curve2d::line(u.uv_start[0], u.uv_start[1], u.uv_end[0], u.uv_end[1]));
                        const auto [p0, p1] = pc.domain();
                        const bool fwd = u.orientation == F;
                        for (int k = 0; k < 16; ++k)
                            poly.push_back(pc.point_at(fwd ? p0 + (p1 - p0) * k / 16.0 : p1 - (p1 - p0) * k / 16.0));
                        const AABB ext = pc.aabb();
                        box = {std::min(box[0], ext.cx - ext.hx), std::max(box[1], ext.cx + ext.hx),
                               std::min(box[2], ext.cy - ext.hy), std::max(box[3], ext.cy + ext.hy)};
                        pcs.push_back(std::move(pc));
                    }
                    double area2d = 0.0;
                    for (size_t i = 0; i < poly.size(); ++i) {
                        const Point &p = poly[i], &q = poly[(i + 1) % poly.size()];
                        area2d += 0.5 * (p[0] * q[1] - q[0] * p[1]);
                    }
                    const bool rev = area2d < 0.0;
                    std::vector<BRepRef> refs;
                    refs.reserve(loop.size());
                    for (size_t k = 0; k < loop.size(); ++k) {
                        const BRepOrientation o = rev ? brep_reverse(loop[k].orientation) : loop[k].orientation;
                        b.add_pcurve(loop[k].edge, surface, b.add_curve_2d(pcs[k]));
                        refs.push_back({loop[k].edge, o});
                    }
                    if (rev)
                        std::reverse(refs.begin(), refs.end());
                    if (srf.kind() != Surface::Kind::Nurbs && srf.kind() != Surface::Kind::Revolution && srf.kind() != Surface::Kind::Extrusion) {
                        b.m_surfaces[surface].set_domain(0, box[0], box[1]);
                        b.m_surfaces[surface].set_domain(1, box[2], box[3]);
                    }
                    return {b.add_face(surface, {{b.add_wire(refs), F}}), rev ? Rev : F};
                };

                std::vector<BRepRef> faces;
                faces.reserve(10);

                // 1. T0_pos (u in [0, pi])
                faces.push_back(make_face_local(s_t0_p, {
                    {e_in0_fp, F, Point(0.0, vi0_0, 0.0), Point(u_cusp, vi0_cusp, 0.0), &pc_in0_fp_t0},
                    {e_prc0_p, Rev, Point(HALF_TURN - u_cross, vi0_bcross, 0.0), Point(u_cusp, vi0_cusp, 0.0), &pc_prc0_p_t0},
                    {e_in0_bp, F, Point(HALF_TURN - u_cross, vi0_bcross, 0.0), Point(HALF_TURN, vi0_pi, 0.0), &pc_in0_bp_t0},
                    {e_t0_upi, F, Point(HALF_TURN, vi0_pi, 0.0), Point(HALF_TURN, vo_pi, 0.0)},
                    {e_out0_p, Rev, Point(0.0, vo_0, 0.0), Point(HALF_TURN, vo_pi, 0.0), &pc_out0_p},
                    {e_t0_u0, Rev, Point(0.0, vi0_0, 0.0), Point(0.0, vo_0, 0.0)},
                }));

                // 2. T0_neg (u in [-pi, 0])
                faces.push_back(make_face_local(s_t0_n, {
                    {e_in0_bn, F, Point(-HALF_TURN, vi0_pi, 0.0), Point(-HALF_TURN + u_cross, vi0_bcross, 0.0), &pc_in0_bn_t0},
                    {e_prc0_n, F, Point(-HALF_TURN + u_cross, vi0_bcross, 0.0), Point(-u_cusp, vi0_cusp, 0.0), &pc_prc0_n_t0},
                    {e_in0_fn, F, Point(-u_cusp, vi0_cusp, 0.0), Point(0.0, vi0_0, 0.0), &pc_in0_fn_t0},
                    {e_t0_u0, F, Point(0.0, vi0_0, 0.0), Point(0.0, vo_0, 0.0)},
                    {e_out0_n, Rev, Point(-HALF_TURN, vo_pi, 0.0), Point(0.0, vo_0, 0.0), &pc_out0_n},
                    {e_t0_upi, Rev, Point(-HALF_TURN, vi0_pi, 0.0), Point(-HALF_TURN, vo_pi, 0.0)},
                }));

                // 3. TL_pos (u in [0, pi])
                faces.push_back(make_face_local(s_tL_p, {
                    {e_outL_p, F, Point(0.0, vo_0, 0.0), Point(HALF_TURN, vo_pi, 0.0), &pc_outL_p},
                    {e_tL_upi, F, Point(HALF_TURN, vo_pi, 0.0), Point(HALF_TURN, viL_pi, 0.0)},
                    {e_inL_bp, Rev, Point(HALF_TURN - u_cusp, viL_bcusp, 0.0), Point(HALF_TURN, viL_pi, 0.0), &pc_inL_bp_tL},
                    {e_prcL_p, Rev, Point(u_cross, viL_fcross, 0.0), Point(HALF_TURN - u_cusp, viL_bcusp, 0.0), &pc_prcL_p_tL},
                    {e_inL_fp, Rev, Point(0.0, viL_0, 0.0), Point(u_cross, viL_fcross, 0.0), &pc_inL_fp_tL},
                    {e_tL_u0, Rev, Point(0.0, vo_0, 0.0), Point(0.0, viL_0, 0.0)},
                }));

                // 4. TL_neg (u in [-pi, 0])
                faces.push_back(make_face_local(s_tL_n, {
                    {e_outL_n, F, Point(-HALF_TURN, vo_pi, 0.0), Point(0.0, vo_0, 0.0), &pc_outL_n},
                    {e_tL_u0, F, Point(0.0, vo_0, 0.0), Point(0.0, viL_0, 0.0)},
                    {e_inL_fn, Rev, Point(-u_cross, viL_fcross, 0.0), Point(0.0, viL_0, 0.0), &pc_inL_fn_tL},
                    {e_prcL_n, F, Point(-u_cross, viL_fcross, 0.0), Point(-HALF_TURN + u_cusp, viL_bcusp, 0.0), &pc_prcL_n_tL},
                    {e_inL_bn, Rev, Point(-HALF_TURN, viL_pi, 0.0), Point(-HALF_TURN + u_cusp, viL_bcusp, 0.0), &pc_inL_bn_tL},
                    {e_tL_upi, Rev, Point(-HALF_TURN, vo_pi, 0.0), Point(-HALF_TURN, viL_pi, 0.0)},
                }));

                // 5. W_out_pos (u in [0, pi], s in [0, L])
                faces.push_back(make_face_local(s_wout_p, {
                    {e_out0_p, F, Point(0.0, 0.0, 0.0), Point(HALF_TURN, 0.0, 0.0)},
                    {e_rout_pi, F, Point(HALF_TURN, 0.0, 0.0), Point(HALF_TURN, L, 0.0)},
                    {e_outL_p, Rev, Point(0.0, L, 0.0), Point(HALF_TURN, L, 0.0)},
                    {e_rout_0, Rev, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
                }));

                // 6. W_out_neg (u in [-pi, 0], s in [0, L])
                faces.push_back(make_face_local(s_wout_n, {
                    {e_out0_n, F, Point(-HALF_TURN, 0.0, 0.0), Point(0.0, 0.0, 0.0)},
                    {e_rout_0, F, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
                    {e_outL_n, Rev, Point(-HALF_TURN, L, 0.0), Point(0.0, L, 0.0)},
                    {e_rout_pi, Rev, Point(-HALF_TURN, 0.0, 0.0), Point(-HALF_TURN, L, 0.0)},
                }));

                // 7. W_in_front_pos (u in [0, u_cusp], s in [0, L])
                faces.push_back(make_face_local(s_wfp, {
                    {e_in0_fp, Rev, Point(0.0, 0.0, 0.0), Point(u_cusp, 0.0, 0.0)},
                    {e_rin_0, F, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
                    {e_inL_fp, F, Point(0.0, L, 0.0), Point(u_cross, L, 0.0)},
                    {e_cr_p, Rev, Point(u_cross, s_cross, 0.0), Point(u_cross, L, 0.0)},
                    {e_prc0_p, F, Point(u_cross, s_cross, 0.0), Point(u_cusp, 0.0, 0.0), &pc_prc0_p_w},
                }));

                // 8. W_in_front_neg (u in [-u_cusp, 0], s in [0, L])
                faces.push_back(make_face_local(s_wfn, {
                    {e_in0_fn, Rev, Point(-u_cusp, 0.0, 0.0), Point(0.0, 0.0, 0.0)},
                    {e_prc0_n, Rev, Point(-u_cross, s_cross, 0.0), Point(-u_cusp, 0.0, 0.0), &pc_prc0_n_w},
                    {e_cr_n, F, Point(-u_cross, s_cross, 0.0), Point(-u_cross, L, 0.0)},
                    {e_inL_fn, F, Point(-u_cross, L, 0.0), Point(0.0, L, 0.0)},
                    {e_rin_0, Rev, Point(0.0, 0.0, 0.0), Point(0.0, L, 0.0)},
                }));

                // 9. W_in_back_pos (u in [pi - u_cusp, pi], s in [0, L])
                faces.push_back(make_face_local(s_wbp, {
                    {e_in0_bp, Rev, Point(HALF_TURN - u_cross, 0.0, 0.0), Point(HALF_TURN, 0.0, 0.0)},
                    {e_cr_p, F, Point(HALF_TURN - u_cross, 0.0, 0.0), Point(HALF_TURN - u_cross, L - s_cross, 0.0)},
                    {e_prcL_p, F, Point(HALF_TURN - u_cross, L - s_cross, 0.0), Point(HALF_TURN - u_cusp, L, 0.0), &pc_prcL_p_w},
                    {e_inL_bp, F, Point(HALF_TURN - u_cusp, L, 0.0), Point(HALF_TURN, L, 0.0)},
                    {e_rin_pi, Rev, Point(HALF_TURN, 0.0, 0.0), Point(HALF_TURN, L, 0.0)},
                }));

                // 10. W_in_back_neg (u in [-pi, -pi + u_cusp], s in [0, L])
                faces.push_back(make_face_local(s_wbn, {
                    {e_in0_bn, Rev, Point(-HALF_TURN, 0.0, 0.0), Point(-HALF_TURN + u_cross, 0.0, 0.0)},
                    {e_rin_pi, F, Point(-HALF_TURN, 0.0, 0.0), Point(-HALF_TURN, L, 0.0)},
                    {e_inL_bn, F, Point(-HALF_TURN, L, 0.0), Point(-HALF_TURN + u_cusp, L, 0.0)},
                    {e_prcL_n, Rev, Point(-HALF_TURN + u_cross, L - s_cross, 0.0), Point(-HALF_TURN + u_cusp, L, 0.0), &pc_prcL_n_w},
                    {e_cr_n, Rev, Point(-HALF_TURN + u_cross, 0.0, 0.0), Point(-HALF_TURN + u_cross, L - s_cross, 0.0)},
                }));

                brep_make::solid(b, faces, "The swept solid");
                return b;
            }
        }
    }
    if (solid.is_solid() && solid.face_count() == 1 && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Nurbs) {
        const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
        const auto [u0, u1] = s.domain(0);
        const auto [v0, v1] = s.domain(1);
        constexpr int N = 24;
        std::array<std::array<double, N + 1>, N + 1> g{};
        const auto u_at = [&](int i) { return u0 + (u1 - u0) * (i + 0.37) / (N + 1); };
        const auto v_at = [&](int j) { return v0 + (v1 - v0) * (j + 0.5) / (N + 1); };
        for (int i = 0; i <= N; ++i)
            for (int j = 0; j <= N; ++j)
                g[i][j] = s.normal_at(u_at(i), v_at(j)).dot(d);
        std::vector<Point> pts;
        const auto bisect = [&](double ua, double va, double ga, double ub, double vb) {
            for (int k = 0; k < 40; ++k) {
                const double um = 0.5 * (ua + ub), vm = 0.5 * (va + vb);
                if ((s.normal_at(um, vm).dot(d) > 0.0) == (ga > 0.0))
                    ua = um, va = vm;
                else
                    ub = um, vb = vm;
            }
            pts.push_back(s.point_at(0.5 * (ua + ub), 0.5 * (va + vb)));
        };
        for (int i = 0; i <= N; ++i)
            for (int j = 0; j <= N; ++j) {
                if (i < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i + 1][j]) > 1e-6 && (g[i][j] > 0.0) != (g[i + 1][j] > 0.0))
                    bisect(u_at(i), v_at(j), g[i][j], u_at(i + 1), v_at(j));
                if (j < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i][j + 1]) > 1e-6 && (g[i][j] > 0.0) != (g[i][j + 1] > 0.0))
                    bisect(u_at(i), v_at(j), g[i][j], u_at(i), v_at(j + 1));
            }
        if (pts.size() >= 4) {
            Point centre(0, 0, 0);
            for (const Point& p : pts)
                centre = centre + (p - Point(0, 0, 0)) * (1.0 / pts.size());
            Point p1 = centre;
            for (const Point& p : pts)
                if (p.distance(centre) > p1.distance(centre))
                    p1 = p;
            Vector pn(0, 0, 0);
            for (const Point& p : pts)
                if ((p - centre).cross(p1 - centre).magnitude() > pn.magnitude())
                    pn = (p - centre).cross(p1 - centre);
            if (pn.magnitude() > 1e-9) {
                pn = pn.normalized();
                if (pn.dot(d) < 0.0)
                    pn = pn * -1.0;
                bool coplanar = true;
                for (const Point& p : pts)
                    coplanar = coplanar && std::abs((p - centre).dot(pn)) <= 10.0 * tolerance;
                if (coplanar) {
                    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
                    for (const Point& p : solid.mesh().to_vertices_and_faces().first)
                        for (int k = 0; k < 3; ++k)
                            lo[k] = std::min(lo[k], p[k]), hi[k] = std::max(hi[k], p[k]);
                    const double r = 2.0 * lo.distance(hi);
                    const Vector x = (std::abs(pn[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(pn).normalized(), y = pn.cross(x);
                    const Point mid = lo + (hi - lo) * 0.5, o = mid - pn * (mid - centre).dot(pn);
                    const BRep half = extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r})), pn * r);
                    const BRep front = combined(solid, half, bop::Operation::Intersection, "A solid could not be cut along the contact of its motion");
                    const BRep back = combined(solid, half, bop::Operation::Difference, "A solid could not be cut along the contact of its motion");
                    int cf = -1;
                    std::vector<int> nf, nb;
                    for (int f = 0; f < front.face_count(); ++f)
                        if (front.m_surfaces[front.m_faces[f].surface_index].kind() == Surface::Kind::Plane)
                            cf = f;
                        else
                            nf.push_back(f);
                    for (int f = 0; f < back.face_count(); ++f)
                        if (back.m_surfaces[back.m_faces[f].surface_index].kind() != Surface::Kind::Plane)
                            nb.push_back(f);
                    if (cf >= 0 && !nf.empty() && !nb.empty()) {
                        try {
                            const BRep prism = extrude(brep_sew::faces(front, {cf}), direction, tolerance);
                            std::vector<int> walls;
                            for (int f = 2; f < prism.face_count(); ++f)
                                walls.push_back(f);
                            BRep front_end = brep_sew::faces(front, nf);
                            front_end.transform(Xform::translation(direction[0], direction[1], direction[2]));
                            BRep sewn = brep_sew::solid({brep_sew::faces(back, nb), brep_sew::faces(prism, walls), front_end}, tolerance);
                            brep_make::checked(sewn, "The swept solid");
                            return sewn;
                        } catch (const std::runtime_error&) {
                        }
                    }
                }
            }
        }
    }
    return through(
        solid, [&](const Point&) { return d; },
        [&](const Surface& s, std::vector<Cut>& out) {
            // A sphere, cylinder or cone touches the slide along a plane: through the centre, the axis, the apex.
            const Vector across = d - s.z() * d.dot(s.z());
            if (s.kind() == Surface::Kind::Sphere)
                out = {{s.origin(), d}};
            else if (s.kind() == Surface::Kind::Cylinder)
                out = {{s.origin(), across}};
            else if (s.kind() == Surface::Kind::Cone)
                out = {{s.origin() - s.z() * (s.radius() / std::tan(s.minor())), across - s.z() * (std::tan(s.minor()) * std::tan(s.minor()) * d.dot(s.z()))}};
            else if (s.kind() == Surface::Kind::Torus && std::abs(d.dot(s.z())) < 1e-9)
                out = {{s.origin(), d}};
            else if (s.kind() == Surface::Kind::Torus && across.magnitude() < 1e-9)
                out = {{s.origin(), s.z()}};
            else if (s.kind() == Surface::Kind::Nurbs) {
                const auto [u0, u1] = s.domain(0);
                const auto [v0, v1] = s.domain(1);
                constexpr int N = 24;
                std::array<std::array<double, N + 1>, N + 1> g{};
                const auto u_at = [&](int i) { return u0 + (u1 - u0) * (i + 0.37) / (N + 1); };
                const auto v_at = [&](int j) { return v0 + (v1 - v0) * (j + 0.5) / (N + 1); };
                for (int i = 0; i <= N; ++i)
                    for (int j = 0; j <= N; ++j)
                        g[i][j] = s.normal_at(u_at(i), v_at(j)).dot(d);
                std::vector<Point> pts;
                const auto bisect = [&](double ua, double va, double ga, double ub, double vb) {
                    for (int k = 0; k < 40; ++k) {
                        const double um = 0.5 * (ua + ub), vm = 0.5 * (va + vb);
                        if ((s.normal_at(um, vm).dot(d) > 0.0) == (ga > 0.0))
                            ua = um, va = vm;
                        else
                            ub = um, vb = vm;
                    }
                    pts.push_back(s.point_at(0.5 * (ua + ub), 0.5 * (va + vb)));
                };
                for (int i = 0; i <= N; ++i)
                    for (int j = 0; j <= N; ++j) {
                        if (i < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i + 1][j]) > 1e-6 && (g[i][j] > 0.0) != (g[i + 1][j] > 0.0))
                            bisect(u_at(i), v_at(j), g[i][j], u_at(i + 1), v_at(j));
                        if (j < N && std::abs(g[i][j]) > 1e-6 && std::abs(g[i][j + 1]) > 1e-6 && (g[i][j] > 0.0) != (g[i][j + 1] > 0.0))
                            bisect(u_at(i), v_at(j), g[i][j], u_at(i), v_at(j + 1));
                    }
                if (pts.size() < 4)
                    return false;
                Point centre(0, 0, 0);
                for (const Point& p : pts)
                    centre = centre + (p - Point(0, 0, 0)) * (1.0 / pts.size());
                Point p1 = centre;
                for (const Point& p : pts)
                    if (p.distance(centre) > p1.distance(centre))
                        p1 = p;
                Vector pn(0, 0, 0);
                for (const Point& p : pts)
                    if ((p - centre).cross(p1 - centre).magnitude() > pn.magnitude())
                        pn = (p - centre).cross(p1 - centre);
                if (pn.magnitude() <= 1e-9)
                    return false;
                pn = pn.normalized();
                for (const Point& p : pts)
                    if (std::abs((p - centre).dot(pn)) > 10.0 * tolerance)
                        return false;
                out = {{centre, pn}};
            }
            else
                return false;
            return true;
        },
        [&](const BRep& sheet) { return std::vector<BRep>{extrude(sheet, direction, tolerance)}; }, 0.0, false, direction.magnitude());
}

BRep turn(const BRep& solid, const Point& origin, const Vector& axis, double angle, double tolerance) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 && std::abs(angle) <= 2.0 * HALF_TURN + 1e-12, "A turn needs an axis and an angle of at most a whole turn");
    const Vector w = axis.normalized() * (angle < 0.0 ? -1.0 : 1.0);
    if (std::abs(angle) >= 2.0 * HALF_TURN - 1e-9 && solid.is_solid()
        && std::all_of(solid.m_faces.begin(), solid.m_faces.end(), [&](const BRepFace& f) { return solid.m_surfaces[f.surface_index].kind() == Surface::Kind::Plane; })) {
        double z_lo = 1e300, z_hi = -1e300;
        for (const BRepVertex& v : solid.m_vertices) {
            const double z = (v.point - origin).dot(w);
            z_lo = std::min(z_lo, z), z_hi = std::max(z_hi, z);
        }
        bool axis_in = z_hi > z_lo + tolerance;
        const Mesh smesh = solid.mesh();
        for (int k = 0; k < 16 && axis_in; ++k)
            axis_in = bop::winding(smesh, origin + w * (z_lo + (z_hi - z_lo) * (k + 0.5) / 16.0)) > 0.5;
        if (axis_in) {
            struct Seg {
                double za, zb;
                Vector ra, dr;
                double r2(double z) const {
                    const Vector r = ra + dr * ((z - za) / (zb - za));
                    return r.dot(r);
                }
            };
            std::vector<Seg> segs;
            std::vector<double> cuts{z_lo, z_hi};
            for (const BRepEdge& e : solid.m_edges) {
                if (e.degenerated || e.curve_3d_index < 0 || solid.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line) {
                    axis_in = false;
                    break;
                }
                Point pa = solid.m_vertices[e.start_vertex].point, pb = solid.m_vertices[e.end_vertex].point;
                double za = (pa - origin).dot(w), zb = (pb - origin).dot(w);
                if (za > zb)
                    std::swap(pa, pb), std::swap(za, zb);
                cuts.push_back(za), cuts.push_back(zb);
                if (zb - za > tolerance) {
                    const Vector ra = (pa - origin) - w * za, rb = (pb - origin) - w * zb;
                    segs.push_back({za, zb, ra, rb - ra});
                }
            }
            if (axis_in && !segs.empty()) {
                for (size_t i = 0; i < segs.size(); ++i)
                    for (size_t j = i + 1; j < segs.size(); ++j) {
                        const double lo = std::max(segs[i].za, segs[j].za), hi = std::min(segs[i].zb, segs[j].zb);
                        if (hi - lo <= 10.0 * tolerance)
                            continue;
                        const auto diff = [&](double z) { return segs[i].r2(z) - segs[j].r2(z); };
                        double prev_z = lo, prev_d = diff(lo);
                        for (int s = 1; s <= 16; ++s) {
                            const double z = lo + (hi - lo) * s / 16.0, d = diff(z);
                            if ((prev_d > 0.0 && d < 0.0) || (prev_d < 0.0 && d > 0.0)) {
                                double a = prev_z, b = z;
                                for (int it = 0; it < 50; ++it) {
                                    const double m = 0.5 * (a + b);
                                    if ((diff(m) > 0.0) == (prev_d > 0.0))
                                        a = m;
                                    else
                                        b = m;
                                }
                                cuts.push_back(0.5 * (a + b));
                            }
                            prev_z = z, prev_d = d;
                        }
                    }
                std::sort(cuts.begin(), cuts.end());
                std::vector<double> zs{cuts.front()};
                for (double z : cuts)
                    if (z - zs.back() > 10.0 * tolerance)
                        zs.push_back(z);
                struct Span { size_t idx; double z0, z1; };
                std::vector<Span> spans_m;
                for (size_t k = 0; k + 1 < zs.size(); ++k) {
                    const double z0 = zs[k], z1 = zs[k + 1], zm = 0.5 * (z0 + z1);
                    size_t best = segs.size();
                    double best_r2 = -1.0;
                    for (size_t i = 0; i < segs.size(); ++i)
                        if (segs[i].za <= zm + tolerance && segs[i].zb >= zm - tolerance && segs[i].r2(zm) > best_r2)
                            best_r2 = segs[i].r2(zm), best = i;
                    if (best == segs.size()) {
                        axis_in = false;
                        break;
                    }
                    if (!spans_m.empty()) {
                        const Seg& prev = segs[spans_m.back().idx];
                        if (prev.zb >= z1 - tolerance && std::abs(prev.r2(zm) - best_r2) <= 1e-12 * (1.0 + best_r2)
                            && std::abs(prev.r2(z1) - segs[best].r2(z1)) <= 1e-12 * (1.0 + best_r2)) {
                            spans_m.back().z1 = z1;
                            continue;
                        }
                    }
                    spans_m.push_back({best, z0, z1});
                }
                if (axis_in && !spans_m.empty()) {
                    const Vector u = (std::abs(w[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(w).normalized();
                    const auto mp = [&](double r, double z) { return origin + u * r + w * z; };
                    std::vector<Curve> outline;
                    const double r_first = std::sqrt(std::max(0.0, segs[spans_m.front().idx].r2(spans_m.front().z0)));
                    const double r_last = std::sqrt(std::max(0.0, segs[spans_m.back().idx].r2(spans_m.back().z1)));
                    if (r_first > tolerance)
                        outline.push_back(Curve::line(mp(0.0, spans_m.front().z0), mp(r_first, spans_m.front().z0)));
                    for (const Span& sp : spans_m) {
                        const Seg& sg = segs[sp.idx];
                        const double dz = sg.zb - sg.za, t0 = (sp.z0 - sg.za) / dz, t1 = (sp.z1 - sg.za) / dz;
                        const double r0 = std::sqrt(std::max(0.0, sg.r2(sp.z0))), r1 = std::sqrt(std::max(0.0, sg.r2(sp.z1)));
                        const double dr_len = sg.dr.magnitude();
                        if (dr_len <= 1e-12 * dz || sg.ra.cross(sg.dr).magnitude() <= 1e-9 * dz * (sg.ra.magnitude() + dr_len)) {
                            outline.push_back(Curve::line(mp(r0, sp.z0), mp(r1, sp.z1)));
                        } else {
                            const double tw = -sg.ra.dot(sg.dr) / (dr_len * dr_len);
                            const double zw = sg.za + tw * dz, ah = (sg.ra + sg.dr * tw).magnitude(), bh = dz * ah / dr_len;
                            outline.push_back(Curve::hyperbola(origin + w * zw, u, w, ah, bh, std::asinh((t0 - tw) * dr_len / ah), std::asinh((t1 - tw) * dr_len / ah)));
                        }
                    }
                    if (r_last > tolerance)
                        outline.push_back(Curve::line(mp(r_last, spans_m.back().z1), mp(0.0, spans_m.back().z1)));
                    outline.push_back(Curve::line(mp(0.0, spans_m.back().z1), mp(0.0, spans_m.front().z0)));
                    return revolve(face(outline, {}, tolerance), origin, w, 2.0 * HALF_TURN, tolerance);
                }
            }
        }
    }
    // At most half a turn at a time: each span starts in what the one before it swept.
    const double full_step = std::abs(angle);
    if (solid.is_solid()) {
        if (full_step >= 2.0 * HALF_TURN - 1e-9 && solid.face_count() == 1
            && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Torus) {
            const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
            const Vector off = (s.origin() - origin) - w * (s.origin() - origin).dot(w);
            const double d_off = off.magnitude(), R = s.radius(), r = s.minor();
            std::vector<int> ecount(solid.edge_count(), 0);
            for (const BRepRef& wr : solid.m_faces[0].wires)
                for (const BRepRef& er : solid.m_wires[wr.index].edges)
                    if (!solid.m_edges[er.index].degenerated)
                        ++ecount[er.index];
            const bool untrimmed = std::all_of(ecount.begin(), ecount.end(), [](int c) { return c == 0 || c == 2; });
            if (untrimmed && s.z().cross(w).magnitude() < 1e-9 && d_off > R + r + 10.0 * tolerance) {
                try {
                    const Vector er = off * (1.0 / d_off);
                    const Point cz = origin + w * (s.origin() - origin).dot(w);
                    const auto pt = [&](double rho, double hz) { return cz + er * rho + w * hz; };
                    const std::vector<Curve> stadium{
                        Curve::line(pt(d_off - R, -r), pt(d_off + R, -r)),
                        arc(pt(d_off + R, -r), pt(d_off + R + r, 0.0), pt(d_off + R, r)),
                        Curve::line(pt(d_off + R, r), pt(d_off - R, r)),
                        arc(pt(d_off - R, r), pt(d_off - R - r, 0.0), pt(d_off - R, -r))};
                    BRep rev = revolve(face(stadium, {}, tolerance), origin, w, 2.0 * HALF_TURN, tolerance);
                    if (rev.is_solid())
                        return rev;
                } catch (const std::exception&) {
                }
            }
        }
        if (solid.face_count() == 3 && full_step <= HALF_TURN + 1e-9) {
            int cyl_f = -1;
            std::vector<int> pl_f;
            for (int f = 0; f < 3; ++f) {
                const Surface::Kind sk = solid.m_surfaces[solid.m_faces[f].surface_index].kind();
                if (sk == Surface::Kind::Cylinder)
                    cyl_f = f;
                else if (sk == Surface::Kind::Plane)
                    pl_f.push_back(f);
            }
            if (cyl_f >= 0 && pl_f.size() == 2) {
                const Surface& sc = solid.m_surfaces[solid.m_faces[cyl_f].surface_index];
                Vector et = sc.z().normalized();
                if (std::abs(et.dot(w)) < 1e-9
                    && solid.m_surfaces[solid.m_faces[pl_f[0]].surface_index].z().cross(et).magnitude() < 1e-9
                    && solid.m_surfaces[solid.m_faces[pl_f[1]].surface_index].z().cross(et).magnitude() < 1e-9) {
                    Vector er = et.cross(w).normalized();
                    double d_r = (sc.origin() - origin).dot(er);
                    if (d_r < 0.0)
                        et = et * -1.0, er = er * -1.0, d_r = -d_r;
                    double y0 = (solid.m_surfaces[solid.m_faces[pl_f[0]].surface_index].origin() - origin).dot(et);
                    double y1 = (solid.m_surfaces[solid.m_faces[pl_f[1]].surface_index].origin() - origin).dot(et);
                    if (y0 > y1)
                        std::swap(y0, y1);
                    if (d_r >= sc.radius() - 10.0 * tolerance && y0 >= -10.0 * tolerance && y1 > y0 + 10.0 * tolerance) {
                        try {
                            const double r_box = 4.0 * (d_r + sc.radius() + std::abs(y1) + 1.0);
                            const Point o_cut = origin + w * (sc.origin() - origin).dot(w) + er * d_r;
                            const BRep half_x = extrude(face(polygon({o_cut - et * r_box - w * r_box, o_cut + et * r_box - w * r_box,
                                                                      o_cut + et * r_box + w * r_box, o_cut - et * r_box + w * r_box}), {}, tolerance), er * r_box, tolerance);
                            const BRep h_out = combined(solid, half_x, bop::Operation::Intersection, "A solid could not be cut along the contact of its motion");
                            const BRep h_in = combined(solid, half_x, bop::Operation::Difference, "A solid could not be cut along the contact of its motion");
                            const auto on_xcut = [&](const Surface& s) {
                                return s.kind() == Surface::Kind::Plane && s.z().cross(er).magnitude() < 1e-9 && std::abs((s.origin() - o_cut).dot(er)) < 1e-6 * r_box;
                            };
                            std::vector<int> keep_out, keep_in;
                            double sew_tol = std::max(tolerance, 1e-7);
                            for (int pass = 0; pass < 2; ++pass) {
                                const BRep& hp = pass == 0 ? h_out : h_in;
                                std::vector<int>& keep = pass == 0 ? keep_out : keep_in;
                                for (int f = 0; f < hp.face_count(); ++f) {
                                    sew_tol = std::max(sew_tol, hp.m_faces[f].tolerance);
                                    if (!on_xcut(hp.m_surfaces[hp.m_faces[f].surface_index]))
                                        keep.push_back(f);
                                }
                                for (const BRepEdge& e : hp.m_edges)
                                    sew_tol = std::max(sew_tol, e.tolerance);
                            }
                            BRep whole = contour_detail::sew_sheets_outward({{&h_out, std::move(keep_out)}, {&h_in, std::move(keep_in)}}, sew_tol);
                            const int orig_ne = whole.edge_count();
                            for (int ei = 0; ei < orig_ne; ++ei) {
                                const BRepEdge e = whole.m_edges[ei];
                                if (e.degenerated || e.curve_3d_index < 0 || whole.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Circle)
                                    continue;
                                const Curve& c = whole.m_curves_3d[e.curve_3d_index];
                                const auto [t0, t1] = whole.edge_range(ei);
                                const double zw = c.z().dot(w);
                                const Point ph = std::abs(zw) > 1e-9 ? origin + w * ((c.origin() - origin).dot(c.z()) / zw) : origin + w * (c.origin() - origin).dot(w);
                                if (std::abs(ph.distance(c.origin()) - c.radius()) > 10.0 * sew_tol)
                                    continue;
                                const double thit = c.closest_parameter(ph);
                                if (!(thit > t0 + 10.0 * sew_tol && thit < t1 - 10.0 * sew_tol))
                                    continue;
                                const Point phit = c.point_at(thit), paxis = origin + w * (phit - origin).dot(w);
                                if (phit.distance(paxis) > 10.0 * sew_tol)
                                    continue;
                                const double frac = (thit - t0) / (t1 - t0);
                                const int vm = whole.add_vertex(paxis, std::max(e.tolerance, sew_tol));
                                const int e2 = whole.add_edge(e.curve_3d_index, vm, e.end_vertex, e.tolerance, {thit, t1});
                                whole.m_edges[ei].end_vertex = vm;
                                whole.m_edges[ei].range = {t0, thit};
                                whole.m_edges[ei].pcurves.clear();
                                for (const BRepCurveOnSurface& pc : e.pcurves) {
                                    const auto [p_lo, p_hi] = pc.range[0] < pc.range[1] ? std::pair{pc.range[0], pc.range[1]} : whole.m_curves_2d[pc.curve_2d_index].domain();
                                    const double pm = p_lo + frac * (p_hi - p_lo);
                                    std::array<double, 2> r2a = {0.0, 0.0}, r2b = {0.0, 0.0};
                                    if (pc.curve_2d_index_2 >= 0) {
                                        const auto [q_lo, q_hi] = pc.range_2[0] < pc.range_2[1] ? std::pair{pc.range_2[0], pc.range_2[1]} : whole.m_curves_2d[pc.curve_2d_index_2].domain();
                                        const double qm = q_lo + frac * (q_hi - q_lo);
                                        r2a = {q_lo, qm}, r2b = {qm, q_hi};
                                    }
                                    whole.add_pcurve(ei, pc.surface_index, pc.curve_2d_index, pc.curve_2d_index_2, {p_lo, pm}, r2a);
                                    whole.add_pcurve(e2, pc.surface_index, pc.curve_2d_index, pc.curve_2d_index_2, {pm, p_hi}, r2b);
                                }
                                for (BRepWire& wire : whole.m_wires) {
                                    std::vector<BRepRef> next;
                                    for (const BRepRef& ref : wire.edges) {
                                        if (ref.index != ei)
                                            next.push_back(ref);
                                        else if (ref.orientation == BRepOrientation::Forward)
                                            next.push_back({ei, BRepOrientation::Forward}), next.push_back({e2, BRepOrientation::Forward});
                                        else
                                            next.push_back({e2, ref.orientation}), next.push_back({ei, ref.orientation});
                                    }
                                    wire.edges = std::move(next);
                                }
                            }
                            const std::vector<Mesh> wmeshes = whole.face_meshes();
                            std::vector<int> t_ids, l_ids;
                            for (int f = 0; f < whole.face_count(); ++f) {
                                if (lead(whole, f, wmeshes[f], [&](const Point& p) { return w.cross(p - origin); }).second > 1e-6)
                                    l_ids.push_back(f);
                                else
                                    t_ids.push_back(f);
                            }
                            if (!t_ids.empty() && !l_ids.empty()) {
                                const BRep rev_l = revolve_turn(brep_sew::faces(whole, l_ids), origin, w, full_step, tolerance);
                                std::vector<int> keep_rev;
                                for (int f = 0; f < int(l_ids.size()); ++f)
                                    keep_rev.push_back(2 * f + 1);
                                for (int f = 2 * int(l_ids.size()); f < rev_l.face_count(); ++f)
                                    keep_rev.push_back(f);
                                BRep sewn = contour_detail::sew_sheets_outward({{&whole, std::move(t_ids)}, {&rev_l, std::move(keep_rev)}}, sew_tol);
                                brep_make::checked(sewn, "The swept solid");
                                return sewn;
                            }
                        } catch (const std::exception&) {
                        }
                    }
                }
            }
        }
    }
    const int spans = int(std::ceil(full_step / HALF_TURN - 1e-9));
    const double step = full_step / spans;
    std::function<BRep(const BRep&)> whole_turn_sweep = nullptr;
    if (full_step >= 2.0 * HALF_TURN - 1e-9 && solid.is_solid()) {
        double r_min = 1e300, phi_lo = 0.0, phi_hi = 0.0;
        Vector u0(0, 0, 0);
        for (const BRepVertex& v : solid.m_vertices) {
            const Vector rad = (v.point - origin) - w * (v.point - origin).dot(w);
            if (rad.magnitude() > u0.magnitude())
                u0 = rad;
        }
        if (u0.normalize_self()) {
            const Vector v0 = w.cross(u0);
            for (const Point& p : solid.mesh().to_vertices_and_faces().first) {
                const Vector rad = (p - origin) - w * (p - origin).dot(w);
                r_min = std::min(r_min, rad.magnitude());
                if (rad.magnitude() > tolerance) {
                    const double phi = std::atan2(rad.dot(v0), rad.dot(u0));
                    phi_lo = std::min(phi_lo, phi), phi_hi = std::max(phi_hi, phi);
                }
            }
            if (r_min > 10.0 * tolerance && (phi_hi - phi_lo) < 2.0 * HALF_TURN - 1e-3)
                whole_turn_sweep = [&](const BRep& sheet) { return revolve_turn(sheet, origin, w, 2.0 * HALF_TURN, tolerance); };
        }
    }
    {
        bool has_slant_cone = false, coaxial = solid.is_solid();
        Vector a_rev(0, 0, 0);
        Point p_rev(0, 0, 0);
        for (const BRepFace& fc : solid.m_faces) {
            const Surface& s = solid.m_surfaces[fc.surface_index];
            if (s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Torus) {
                const Vector sz = s.z().normalized();
                if (a_rev.magnitude() == 0.0)
                    a_rev = sz, p_rev = s.origin();
                else if (a_rev.cross(sz).magnitude() > 1e-9 || ((s.origin() - p_rev) - a_rev * (s.origin() - p_rev).dot(a_rev)).magnitude() > 10.0 * tolerance)
                    coaxial = false;
                if (s.kind() == Surface::Kind::Cone)
                    has_slant_cone = true;
            }
        }
        const Vector xw = a_rev.cross(w);
        if (coaxial && has_slant_cone && xw.magnitude() >= 1e-9 && std::abs(a_rev.dot(w)) >= 1e-9
            && std::abs((p_rev - origin).dot(xw.normalized())) <= 10.0 * tolerance) {
            for (const BRepFace& fc : solid.m_faces) {
                const Surface& s = solid.m_surfaces[fc.surface_index];
                if (s.kind() == Surface::Kind::Plane && s.z().cross(a_rev).magnitude() > 1e-9)
                    coaxial = false;
                else if (s.kind() == Surface::Kind::Sphere && ((s.origin() - p_rev) - a_rev * (s.origin() - p_rev).dot(a_rev)).magnitude() > 10.0 * tolerance)
                    coaxial = false;
                else if (s.kind() != Surface::Kind::Plane && s.kind() != Surface::Kind::Sphere && s.kind() != Surface::Kind::Cone
                         && s.kind() != Surface::Kind::Cylinder && s.kind() != Surface::Kind::Torus)
                    coaxial = false;
            }
        } else {
            coaxial = false;
        }
        if (coaxial) {
            Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
            for (const BRepVertex& v : solid.m_vertices)
                for (int i = 0; i < 3; ++i)
                    lo[i] = std::min(lo[i], v.point[i]), hi[i] = std::max(hi[i], v.point[i]);
            const double size = lo.distance(hi), tol = std::max(tolerance, 1e-9 * size);
            const Point mid = lo + (hi - lo) * 0.5;
            const Vector d = p_rev - origin;
            const double aw = a_rev.dot(w);
            const Point m = origin + w * ((d.dot(w) - aw * d.dot(a_rev)) / (1.0 - aw * aw));
            const auto half_box = [&](const Point& o_pt, const Vector& n_raw) {
                const Vector z = n_raw.normalized();
                const Vector x = (std::abs(z[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(z).normalized(), y = z.cross(x);
                const Point o = mid - z * (mid - o_pt).dot(z);
                const double r = 2.0 * size;
                return extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r}), {}, tol), z * r, tol);
            };
            const auto turn_at = [&](const BRep& b_in, double ang) {
                BRep cp = b_in;
                cp.transform(Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, ang) * Xform::translation(-origin[0], -origin[1], -origin[2])));
                return cp;
            };
            const Vector n_mer = xw.normalized(), n_ax = w.cross(n_mer).normalized();
            const BRep h_mer = half_box(m, n_mer), h_ax = half_box(m, n_ax);
            const BRep h_neg = combined(solid, h_mer, bop::Operation::Difference, "A solid could not be cut along the contact of its motion");
            const BRep h_pos = combined(solid, h_mer, bop::Operation::Intersection, "A solid could not be cut along the contact of its motion");
            BRep res = solid;
            for (int k = 1; k <= spans; ++k)
                res = combined(res, turn_at(solid, k * step), bop::Operation::Union, "What a face sweeps could not be united with the solid");
            for (bop::Operation op_ax : {bop::Operation::Intersection, bop::Operation::Difference}) {
                const BRep q = combined(h_neg, h_ax, op_ax, "A solid could not be cut along the contact of its motion");
                for (int f = 0; f < q.face_count(); ++f) {
                    const Surface& s = q.m_surfaces[q.m_faces[f].surface_index];
                    if (s.kind() == Surface::Kind::Plane && s.z().cross(n_mer).magnitude() < 1e-9 && std::abs((s.origin() - m).dot(n_mer)) < 1e-7 * (1.0 + size)) {
                        const BRep sh = brep_sew::faces(q, {f});
                        for (int k = 0; k < spans; ++k)
                            res = combined(res, revolve_turn(turn_at(sh, k * step), origin, w, step, tol), bop::Operation::Union, "What a face sweeps could not be united with the solid");
                    }
                }
            }
            for (const BRep& hb : {h_neg, h_pos}) {
                for (int f = 0; f < hb.face_count(); ++f) {
                    const Surface& s = hb.m_surfaces[hb.m_faces[f].surface_index];
                    if (s.kind() == Surface::Kind::Cone)
                        continue;
                    if (s.kind() == Surface::Kind::Plane && s.z().cross(n_mer).magnitude() < 1e-9 && std::abs((s.origin() - m).dot(n_mer)) < 1e-7 * (1.0 + size))
                        continue;
                    const BRep sh = brep_sew::faces(hb, {f});
                    for (int k = 0; k < spans; ++k)
                        res = combined(res, revolve_turn(turn_at(sh, k * step), origin, w, step, tol), bop::Operation::Union, "What a face sweeps could not be united with the solid");
                }
            }
            brep_make::checked(res, "The swept solid");
            return res;
        }
    }
    return through(
        solid, [&](const Point& p) { return w.cross(p - origin); },
        [&](const Surface& s, std::vector<Cut>& out) {
            const Vector a = s.z().normalized(), xw = a.cross(w);
            if (s.kind() == Surface::Kind::Plane) {
                out = {{origin, xw}};
            } else if (s.kind() == Surface::Kind::Sphere || ((s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Torus) && xw.magnitude() < 1e-9)) {
                const Vector off = (s.origin() - origin) - w * (s.origin() - origin).dot(w);
                out = {{s.origin(), w.cross(off)}};
                double span_r = s.radius() + (s.kind() == Surface::Kind::Torus ? s.minor() : 0.0);
                if (s.kind() == Surface::Kind::Cone) {
                    double max_z = 0.0;
                    for (const BRepVertex& v : solid.m_vertices)
                        max_z = std::max(max_z, std::abs((v.point - s.origin()).dot(a)));
                    span_r += max_z * std::abs(std::tan(s.minor()));
                }
                if (off.magnitude() > 1e-12 && off.magnitude() < span_r - tolerance)
                    out.push_back({origin, off});
            } else if ((s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone) && std::abs((s.origin() - origin).dot(xw.normalized())) < tolerance) {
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
                double lo_a = 1e300, hi_a = -1e300;
                for (const BRepVertex& v : solid.m_vertices) {
                    const double q = (v.point - origin).dot(a);
                    lo_a = std::min(lo_a, q), hi_a = std::max(hi_a, q);
                }
                if (lo_a < -tolerance && hi_a > tolerance)
                    out.push_back({origin, a});
                if (rad.magnitude() <= s.radius() + tolerance)
                    out.push_back({c0, w});
            } else {
                return false;
            }
            return std::all_of(out.begin(), out.end(), [](const Cut& c) { return c.normal.magnitude() > 1e-12; });
        },
        [&](const BRep& raw_sheet) {
            BRep sheet = raw_sheet;
            const int orig_ne = sheet.edge_count();
            for (int ei = 0; ei < orig_ne; ++ei) {
                const BRepEdge e = sheet.m_edges[ei];
                if (e.degenerated || e.curve_3d_index < 0)
                    continue;
                const Curve& c = sheet.m_curves_3d[e.curve_3d_index];
                if (c.kind() != Curve::Kind::Line)
                    continue;
                const auto [t0, t1] = sheet.edge_range(ei);
                const Vector dir = c.x(), xw = dir.cross(w);
                if (xw.magnitude() <= 1e-9)
                    continue;
                const Point p0 = c.point_at(t0);
                if (std::abs((p0 - origin).dot(xw.normalized())) > tolerance)
                    continue;
                const Vector d = p0 - origin;
                const double aw = dir.dot(w), thit = t0 + (aw * d.dot(w) - d.dot(dir)) / (1.0 - aw * aw);
                if (!(thit > t0 + 10.0 * tolerance && thit < t1 - 10.0 * tolerance))
                    continue;
                const Point phit = c.point_at(thit), paxis = origin + w * (phit - origin).dot(w);
                if (phit.distance(paxis) > tolerance)
                    continue;
                const double frac = (thit - t0) / (t1 - t0), vtol = std::max(e.tolerance, tolerance);
                const int vm = sheet.add_vertex(paxis, vtol);
                const int e2 = sheet.add_edge(e.curve_3d_index, vm, e.end_vertex, e.tolerance, {thit, t1});
                sheet.m_edges[ei].end_vertex = vm;
                sheet.m_edges[ei].range = {t0, thit};
                sheet.m_edges[ei].pcurves.clear();
                for (const BRepCurveOnSurface& pc : e.pcurves) {
                    const auto [p_lo, p_hi] = pc.range[0] < pc.range[1] ? std::pair{pc.range[0], pc.range[1]} : sheet.m_curves_2d[pc.curve_2d_index].domain();
                    const double pm = p_lo + frac * (p_hi - p_lo);
                    std::array<double, 2> r2a = {0.0, 0.0}, r2b = {0.0, 0.0};
                    if (pc.curve_2d_index_2 >= 0) {
                        const auto [q_lo, q_hi] = pc.range_2[0] < pc.range_2[1] ? std::pair{pc.range_2[0], pc.range_2[1]} : sheet.m_curves_2d[pc.curve_2d_index_2].domain();
                        const double qm = q_lo + frac * (q_hi - q_lo);
                        r2a = {q_lo, qm}, r2b = {qm, q_hi};
                    }
                    sheet.add_pcurve(ei, pc.surface_index, pc.curve_2d_index, pc.curve_2d_index_2, {p_lo, pm}, r2a);
                    sheet.add_pcurve(e2, pc.surface_index, pc.curve_2d_index, pc.curve_2d_index_2, {pm, p_hi}, r2b);
                }
                for (BRepWire& wire : sheet.m_wires) {
                    std::vector<BRepRef> next;
                    for (const BRepRef& ref : wire.edges) {
                        if (ref.index != ei)
                            next.push_back(ref);
                        else if (ref.orientation == BRepOrientation::Forward)
                            next.push_back({ei, BRepOrientation::Forward}), next.push_back({e2, BRepOrientation::Forward});
                        else
                            next.push_back({e2, ref.orientation}), next.push_back({ei, ref.orientation});
                    }
                    wire.edges = std::move(next);
                }
            }
            std::vector<BRep> swept;
            for (int k = 0; k < spans; ++k) {
                BRep start = sheet;
                start.transform(Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, k * step) * Xform::translation(-origin[0], -origin[1], -origin[2])));
                swept.push_back(revolve_turn(start, origin, w, step, tolerance));
            }
            return swept;
        }, 0.0, false, step,
        // Along a contact that has no planes the whole turn is one shell: spans united would meet tangent to one another along the contact.
        [&] { return through_contact(solid, [&](const Point& p) { return w.cross(p - origin); }, [&](const BRep& sheet, double part) { return revolve(sheet, origin, w, part, tolerance); }, std::abs(angle), tolerance, spans); },
        false, whole_turn_sweep);
}

namespace {

Xform screw_xform(const Point& origin, const Vector& w, double c, double angle) {
    return Xform::translation(w[0] * c * angle, w[1] * c * angle, w[2] * c * angle)
        * (Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, angle) * Xform::translation(-origin[0], -origin[1], -origin[2])));
}

BRep screw_sheet(const BRep& sheet, const Point& origin, const Vector& w, double c, double amount, double tolerance, bool refine_spans = false, double r_ref = 0.0) {
    constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    const int nv = sheet.vertex_count(), ne = sheet.edge_count(), nf = sheet.face_count();
    require(nf > 0 && sheet.solid_count() == 0, "The profile is no sheet");
    std::vector<BRepOrientation> turned(nf, F);
    for (const BRepShell& shell : sheet.m_shells)
        for (const BRepRef& r : shell.faces)
            turned[r.index] = r.orientation;
    const auto velocity = [&](const Point& p) { return w.cross(p - origin) + w * c; };

    std::vector<int> uses(ne, 0);
    double least = 0.0, most = 0.0;
    for (int f = 0; f < nf; ++f) {
        const BRepFace& fc = sheet.m_faces[f];
        const Surface& s = sheet.m_surfaces[fc.surface_index];
        for (const BRepRef& wr : fc.wires)
            for (const BRepRef& r : sheet.m_wires[wr.index].edges) {
                const BRepEdge& e = sheet.m_edges[r.index];
                if (e.degenerated)
                    continue;
                ++uses[r.index];
                for (const BRepCurveOnSurface& use : e.pcurves) {
                    if (use.surface_index != fc.surface_index)
                        continue;
                    const Curve2d pc = sheet.pcurve(use);
                    const auto [p0, p1] = pc.domain();
                    for (double t : {0.2, 0.5, 0.8}) {
                        const Point uv = pc.point_at(p0 + (p1 - p0) * t);
                        const double d = s.normal_at(uv[0], uv[1]).dot(velocity(s.point_at(uv[0], uv[1]))) * (turned[f] == F ? 1.0 : -1.0);
                        least = std::min(least, d);
                        most = std::max(most, d);
                    }
                }
            }
    }
    if (most <= tolerance && least >= -tolerance) {
        const std::vector<Mesh> meshes = sheet.face_meshes();
        for (int f = 0; f < nf; ++f) {
            const Surface& s = sheet.m_surfaces[sheet.m_faces[f].surface_index];
            const auto [points, triangles] = meshes[f].to_vertices_and_faces();
            for (const auto& t : triangles) {
                const std::pair<double, double> uv = s.closest_parameters(points[t[0]] + ((points[t[1]] - points[t[0]]) + (points[t[2]] - points[t[0]])) * (1.0 / 3.0));
                const double d = s.normal_at(uv.first, uv.second).dot(velocity(s.point_at(uv.first, uv.second))) * (turned[f] == F ? 1.0 : -1.0);
                least = std::min(least, d);
                most = std::max(most, d);
            }
        }
    }
    const double slack = std::max(tolerance, 1e-4 * (most - least));
    require(most > tolerance || least < -tolerance, "The profile lies along its own screw motion");
    require(!(most > slack && least < -slack), "The profile's faces look both ways along the screw motion");
    const bool ahead = most > -least;

    double r_max = std::max(1.0, r_ref);
    for (const BRepVertex& v : sheet.m_vertices)
        r_max = std::max(r_max, ((v.point - origin) - w * (v.point - origin).dot(w)).magnitude());
    const double h_max = refine_spans ? std::min(HALF_TURN / 7.0, std::pow(46080.0 * (0.5 * tolerance) / r_max, 1.0 / 6.0)) : HALF_TURN / 12.0;
    const int m = std::max(3, int(std::ceil(amount / h_max - 1e-9)));
    const double h = amount / m;
    std::vector<nurbs_hermite::QuinticSpan> trig_spans(m);
    Point kp;
    Vector dp, ddp;
    double kt = 0.0;
    for (int k = 0; k <= m; ++k) {
        const double nt = k * h, cs = std::cos(nt), sn = std::sin(nt);
        const Point np(cs, sn, c * nt);
        const Vector ndp(-sn, cs, c), nddp(-cs, -sn, 0.0);
        if (k > 0)
            trig_spans[k - 1] = {kt, nt, kp, np, dp, ndp, ddp, nddp};
        kt = nt, kp = np, dp = ndp, ddp = nddp;
    }
    const NurbsCurve trig = nurbs_hermite::quintic(trig_spans);

    BRep b;
    b.name = "screw";
    const Xform end = screw_xform(origin, w, c, amount);
    std::array<std::vector<int>, 2> vertices{std::vector<int>(nv, -1), std::vector<int>(nv, -1)}, edges{std::vector<int>(ne, -1), std::vector<int>(ne, -1)};
    std::vector<int> rails(nv, -1);
    const auto vertex = [&](int i, int last) {
        if (vertices[last][i] < 0) {
            const BRepVertex& v = sheet.m_vertices[i];
            vertices[last][i] = b.add_vertex(last ? end.transform_point(v.point) : v.point, std::max(v.tolerance, tolerance));
        }
        return vertices[last][i];
    };
    const auto edge = [&](int i, int last) {
        if (edges[last][i] < 0) {
            const BRepEdge& e = sheet.m_edges[i];
            int curve = -1;
            if (!e.degenerated) {
                Curve crv = sheet.m_curves_3d[e.curve_3d_index];
                if (last)
                    crv.transform(end);
                curve = b.add_curve_3d(crv);
            }
            edges[last][i] = b.add_edge(curve, vertex(e.start_vertex, last), vertex(e.end_vertex, last), std::max(e.tolerance, tolerance), e.range);
        }
        return edges[last][i];
    };
    const auto rail = [&](int i) {
        if (rails[i] >= 0)
            return rails[i];
        const Point p = sheet.m_vertices[i].point, base = origin + w * (p - origin).dot(w);
        const Vector rx = p - base, ry = w.cross(rx);
        NurbsCurve rc = trig;
        for (int j = 0; j < trig.cv_count(); ++j) {
            const Point g = trig.get_cv(j);
            rc.set_cv(j, j == 0 ? p : (j + 1 == trig.cv_count() ? end.transform_point(p) : base + rx * g[0] + ry * g[1] + w * g[2]));
        }
        return rails[i] = b.add_edge(b.add_curve_3d(Curve(rc)), vertex(i, 0), vertex(i, 1), tolerance);
    };
    const auto cap = [&](int f, int last) {
        const BRepFace& fc = sheet.m_faces[f];
        Surface s = sheet.m_surfaces[fc.surface_index];
        if (last)
            s.transform(end);
        const int si = b.add_surface(s);
        std::vector<BRepRef> wires;
        for (const BRepRef& wr : fc.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : sheet.m_wires[wr.index].edges) {
                const int made = edge(r.index, last);
                for (const BRepCurveOnSurface& pc : sheet.m_edges[r.index].pcurves)
                    if (pc.surface_index == fc.surface_index)
                        b.add_pcurve(made, si, b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index]), pc.curve_2d_index_2 < 0 ? -1 : b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index_2]), pc.range, pc.range_2);
                refs.push_back({made, r.orientation});
            }
            wires.push_back({b.add_wire(refs), wr.orientation});
        }
        return b.add_face(si, wires, std::max(fc.tolerance, tolerance));
    };

    std::vector<BRepRef> faces;
    for (int f = 0; f < nf; ++f) {
        faces.push_back({cap(f, 0), ahead ? brep_reverse(turned[f]) : turned[f]});
        faces.push_back({cap(f, 1), ahead ? turned[f] : brep_reverse(turned[f])});
    }
    for (int f = 0; f < nf; ++f)
        for (const BRepRef& wr : sheet.m_faces[f].wires)
            for (const BRepRef& r : sheet.wire_edges(wr)) {
                if (sheet.m_edges[r.index].degenerated || uses[r.index] != 1)
                    continue;
                const BRepOrientation o = (brep_compose(turned[f], r.orientation) == F) == ahead ? F : R;
                const BRepEdge& e = sheet.m_edges[r.index];
                const int a = o == F ? e.start_vertex : e.end_vertex, cv = o == F ? e.end_vertex : e.start_vertex;
                const Curve curve = sheet.edge_curve(r.index);
                NurbsCurve uc = curve.nurbs();
                if (!uc.is_clamped())
                    uc.clamp_end(2);
                const auto [u0, u1] = uc.domain();
                bool on_axis = true;
                for (int i = 0; i < uc.cv_count(); ++i)
                    on_axis = on_axis && (uc.get_cv(i) - (origin + w * (uc.get_cv(i) - origin).dot(w))).magnitude() <= tolerance;
                require(!on_axis, "An edge of a leading face lies along the screw axis");

                NurbsSurface surf;
                surf.create_raw(3, uc.is_rational(), uc.order(), trig.order(), uc.cv_count(), trig.cv_count());
                for (int k = 0; k < uc.nurbsknot_count(); ++k)
                    surf.set_nurbsknot(0, k, uc.nurbsknot(k));
                for (int k = 0; k < trig.nurbsknot_count(); ++k)
                    surf.set_nurbsknot(1, k, trig.nurbsknot(k));
                for (int i = 0; i < uc.cv_count(); ++i) {
                    const Point pi = uc.get_cv(i), base = origin + w * (pi - origin).dot(w);
                    const Vector rx = pi - base, ry = w.cross(rx);
                    const double wi = uc.weight(i);
                    for (int j = 0; j < trig.cv_count(); ++j) {
                        const Point g = trig.get_cv(j);
                        const Point q = j == 0 ? pi : (j + 1 == trig.cv_count() ? end.transform_point(pi) : base + rx * g[0] + ry * g[1] + w * g[2]);
                        surf.set_cv_4d(i, j, q[0] * wi, q[1] * wi, q[2] * wi, wi);
                    }
                }
                const int si = b.add_surface(Surface(surf));
                const double ua = o == F ? u0 : u1, uc_end = o == F ? u1 : u0;
                const Point a0(ua, 0.0, 0.0), c0(uc_end, 0.0, 0.0), c1(uc_end, amount, 0.0), a1(ua, amount, 0.0);
                const bool affine = curve.kind() == Curve::Kind::Line || curve.kind() == Curve::Kind::Nurbs;
                const int ra = rail(a), rc = rail(cv);
                const std::vector<brep_make::Use> loop{
                    {edge(r.index, 0), o, a0, c0, affine},
                    {rc, F, c0, c1, true},
                    {edge(r.index, 1), brep_reverse(o), c1, a1, affine},
                    {ra, R, a1, a0, true}};
                faces.push_back(brep_make::face(b, si, {loop}, tolerance));
            }
    brep_make::solid(b, faces, "The screwed profile");
    return b;
}

struct ProbeHit {
    double t;
    double u, v;
};

std::vector<ProbeHit> surface_hits(const Curve& probe, const Surface& s, const bop::Region& reg, double t_min, double t_max, double tolerance) {
    std::vector<ProbeHit> out;
    const auto accept = [&](double t, const Point& p, double u, double v, bool tangent) {
        if (tangent || t <= t_min || t >= t_max)
            return;
        const Vector tan = probe.tangent_at(t), n = s.normal_at(u, v);
        if (tan.magnitude() <= 1e-12 || n.magnitude() <= 1e-12 || std::abs(tan.normalized().dot(n.normalized())) <= 1e-3)
            return;
        if (s.point_at(u, v).distance(p) > 10.0 * tolerance || reg.state(Point(u, v, 0.0)) < 0)
            return;
        out.push_back({t, u, v});
    };
    const intersection_analytic::Result exact = intersection_analytic::curve_surface(probe, s, tolerance);
    if (exact.done && !exact.coincident) {
        for (const intersection_analytic::Hit& hit : exact.points) {
            double t = hit.t;
            if (probe.kind() == Curve::Kind::Circle && t < 0.0)
                t += 2.0 * HALF_TURN;
            accept(t, hit.point, hit.uv_a.first, hit.uv_a.second, hit.tangent);
        }
    } else if (!exact.coincident) {
        const curve_surface_intersection::Result found = curve_surface_intersection::intersect(probe.nurbs(), s.nurbs(), tolerance);
        for (const curve_surface_intersection::Hit& hit : found.points) {
            const double t = bop::true_parameter(probe, hit.t);
            const auto [u, v] = s.closest_parameters(hit.point);
            accept(t, hit.point, u, v, hit.tangent);
        }
    }
    std::sort(out.begin(), out.end(), [](const ProbeHit& a, const ProbeHit& b) { return a.t < b.t; });
    return out;
}

std::vector<Point> sheet_samples(const BRep& profile) {
    std::vector<Point> samples;
    for (const BRepVertex& v : profile.m_vertices)
        samples.push_back(v.point);
    for (int e = 0; e < profile.edge_count(); ++e)
        if (!profile.m_edges[e].degenerated) {
            const Curve c = profile.edge_curve(e);
            const auto [t0, t1] = c.domain();
            for (double f : {0.25, 0.5, 0.75})
                samples.push_back(c.point_at(t0 + (t1 - t0) * f));
        }
    for (const Mesh& mesh : profile.face_meshes()) {
        const auto [pts, tris] = mesh.to_vertices_and_faces();
        for (const auto& t : tris)
            if (t.size() >= 3)
                samples.push_back(pts[t[0]] + ((pts[t[1]] - pts[t[0]]) + (pts[t[2]] - pts[t[0]])) * (1.0 / 3.0));
    }
    return samples;
}

BRep trim_against_surface(const BRep& body, const Surface& s, const Point& seed, const std::vector<ProbeHit>& hits, const Vector& push, double depth, double span, double tolerance) {
    const auto orient = [](const Vector& dir) {
        const Vector d = dir.normalized();
        if (d[2] > 1.0 - 1e-15)
            return Xform::identity();
        if (d[2] < -1.0 + 1e-15)
            return Xform::rotation_x(HALF_TURN);
        return Xform::rotation(Vector(-d[1], d[0], 0.0), std::atan2(std::hypot(d[0], d[1]), d[2]));
    };
    const auto moved_solid = [](BRep b, const Xform& xf) {
        b.transform(xf);
        return b;
    };
    if (s.kind() == Surface::Kind::Plane) {
        Vector n = s.z().normalized();
        if ((seed - s.origin()).dot(n) > 0.0)
            n = n * -1.0;
        const Vector x = (std::abs(n[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(n).normalized(), y = n.cross(x);
        const Point o = s.origin();
        const double L = 4.0 * span;
        const BRep stopper = extrude(face(polygon({o - x * L - y * L, o + x * L - y * L, o + x * L + y * L, o - x * L + y * L}), {}, tolerance), n * L, tolerance);
        return combined(body, stopper, bop::Operation::Difference, "The swept feature could not be cut by the target plane");
    }
    if (s.kind() == Surface::Kind::Sphere) {
        BRep ball = moved_solid(BRep::create_sphere(s.radius()), Xform::translation(s.origin()[0], s.origin()[1], s.origin()[2]));
        const bool inside = seed.distance(s.origin()) < s.radius();
        return combined(body, ball, inside ? bop::Operation::Intersection : bop::Operation::Difference, "The swept feature could not be trimmed to the target sphere");
    }
    if (s.kind() == Surface::Kind::Cylinder) {
        const Vector ax = s.z().normalized();
        const double L = 4.0 * span;
        const Point base = s.origin() + ax * ((seed - s.origin()).dot(ax) - 0.5 * L);
        BRep cyl = moved_solid(BRep::create_cylinder(s.radius(), L), Xform::translation(base[0], base[1], base[2]) * orient(ax));
        const double r = (seed - (s.origin() + ax * (seed - s.origin()).dot(ax))).magnitude();
        return combined(body, cyl, r < s.radius() ? bop::Operation::Intersection : bop::Operation::Difference, "The swept feature could not be trimmed to the target cylinder");
    }
    if (s.kind() == Surface::Kind::Cone) {
        const Vector ax = s.z().normalized();
        const double t = std::tan(s.minor()), L = 4.0 * span;
        const Point apex = s.origin() - ax * (s.radius() / t);
        const double dir_sign = (s.origin() - apex).dot(ax) >= 0.0 ? 1.0 : -1.0;
        BRep cone = moved_solid(BRep::create_cone(L * std::abs(t), L), Xform::translation(apex[0], apex[1], apex[2]) * orient(ax * dir_sign));
        const Vector d = seed - apex;
        const double axial = d.dot(ax * dir_sign), radial = (d - ax * d.dot(ax)).magnitude();
        const bool inside = axial > 0.0 && radial < axial * std::abs(t);
        return combined(body, cone, inside ? bop::Operation::Intersection : bop::Operation::Difference, "The swept feature could not be trimmed to the target cone");
    }
    NurbsSurface patch = s.nurbs();
    double ulo = 1e300, uhi = -1e300, vlo = 1e300, vhi = -1e300;
    for (const ProbeHit& h : hits) {
        ulo = std::min(ulo, h.u), uhi = std::max(uhi, h.u);
        vlo = std::min(vlo, h.v), vhi = std::max(vhi, h.v);
    }
    const auto [du0, du1] = patch.domain(0);
    const auto [dv0, dv1] = patch.domain(1);
    const double pu = 0.1 * (du1 - du0), pv = 0.1 * (dv1 - dv0);
    ulo = std::max(du0, ulo - pu), uhi = std::min(du1, uhi + pu);
    vlo = std::max(dv0, vlo - pv), vhi = std::min(dv1, vhi + pv);
    BRep sheet = (uhi > ulo && vhi > vlo) ? brep_sew::face(patch, {ulo, uhi}, {vlo, vhi}, tolerance) : brep_sew::face(patch, tolerance);
    const BRep stopper = extrude(sheet, push * depth, tolerance);
    return combined(body, stopper, bop::Operation::Difference, "The swept feature could not be trimmed to the target face");
}

}

BRep screw(const BRep& solid, const Point& origin, const Vector& axis, double pitch, double angle, double tolerance) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12, "A screw needs an axis and an angle");
    if (std::abs(pitch) <= 1e-12) {
        const double clamped = std::abs(angle) >= 2.0 * HALF_TURN ? (angle > 0.0 ? 2.0 * HALF_TURN : -2.0 * HALF_TURN) : angle;
        return turn(solid, origin, axis, clamped, tolerance);
    }
    if (solid.face_count() == 1 && solid.m_surfaces[solid.m_faces[0].surface_index].kind() == Surface::Kind::Sphere) {
        const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
        const Point c = s.origin();
        const double r = s.radius();
        const Vector w = axis.normalized(), off = (c - origin) - w * (c - origin).dot(w);
        const double R = off.magnitude(), lead = std::abs(pitch) / (2.0 * HALF_TURN);
        if (R <= tolerance)
            return slide(solid, w * (pitch * angle / (2.0 * HALF_TURN)), tolerance);
        const double kappa = R / (R * R + lead * lead);
        if (kappa * r < 1.0 - 1e-4 && (std::abs(angle) <= 2.0 * HALF_TURN || std::abs(pitch) > 2.0 * r + tolerance)) {
            const Curve path = spiral(origin, axis, pitch, angle, c);
            const Vector tan = path.tangent_at(path.domain().first).normalized();
            const Vector e1 = (off - tan * off.dot(tan)).normalized(), e2 = tan.cross(e1).normalized();
            return along(face({Curve::circle(c, e1, e2, r)}, {}, tolerance), {path}, tolerance, true);
        }
        const Vector ws = w * (angle < 0.0 ? -1.0 : 1.0);
        const double total_s = std::abs(angle), cs = pitch / (2.0 * HALF_TURN);
        const double tol_s = std::max(tolerance, 1e-9 * 2.0 * (R + r));
        const Vector vc = ws.cross(c - origin) + ws * cs, tan = vc.normalized();
        const double L = vc.magnitude();
        const Vector e1 = off * (1.0 / R), e2 = tan.cross(e1).normalized();
        BRep section;
        if (kappa * r < 1.0 - 1e-3) {
            section = face({Curve::circle(c, e1, e2, r)}, {}, tol_s);
        } else {
            const double cos_fold = -(L * L) / (R * r);
            const double cos_clip = std::max(-0.999, std::min(0.5 * cos_fold, cos_fold + 0.004));
            const double phi_clip = std::acos(cos_clip);
            const Point p_lo = c + e1 * (r * std::cos(-phi_clip)) + e2 * (r * std::sin(-phi_clip));
            const Point p_hi = c + e1 * (r * std::cos(phi_clip)) + e2 * (r * std::sin(phi_clip));
            section = face({arc(p_lo, c + e1 * r, p_hi), Curve::line(p_hi, p_lo)}, {}, tol_s);
        }
        const bool refine = std::pow(23040.0 * tolerance / std::max(R + r, 1.0), 1.0 / 6.0) < HALF_TURN / 16.0;
        const int steps_s = std::max(1, int(std::ceil(total_s / (HALF_TURN / 3.0) - 1e-9)));
        const double step_s = total_s / steps_s;
        BRep end_ball = solid;
        end_ball.transform(screw_xform(origin, ws, cs, step_s));
        BRep unit_s = screw_sheet(section, origin, ws, cs, step_s, tol_s, refine);
        unit_s = combined(unit_s, solid, bop::Operation::Union, "What the screwed ball sweeps could not be united");
        unit_s = combined(unit_s, end_ball, bop::Operation::Union, "What the screwed ball sweeps could not be united");
        BRep acc_s, block_s = unit_s;
        double span_s = step_s, placed_s = 0.0;
        for (int rem = steps_s; rem > 0; rem >>= 1) {
            if (rem & 1) {
                BRep piece = block_s;
                if (placed_s > 0.0)
                    piece.transform(screw_xform(origin, ws, cs, placed_s));
                acc_s = placed_s == 0.0 ? std::move(piece) : combined(acc_s, piece, bop::Operation::Union, "What the screwed ball sweeps could not be united");
                placed_s += span_s;
            }
            if (rem > 1) {
                BRep shifted = block_s;
                shifted.transform(screw_xform(origin, ws, cs, span_s));
                block_s = combined(block_s, shifted, bop::Operation::Union, "What the screwed ball sweeps could not be united");
                span_s *= 2.0;
            }
        }
        brep_make::checked(acc_s, "The screwed ball");
        return acc_s;
    }

    const Vector w = axis.normalized() * (angle < 0.0 ? -1.0 : 1.0);
    const double total = std::abs(angle), c = pitch / (2.0 * HALF_TURN);
    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    double r_max = 0.0, r_min = 1e300, z_lo = 1e300, z_hi = -1e300;
    Vector u0(0, 0, 0);
    for (const BRepVertex& v : solid.m_vertices) {
        for (int a = 0; a < 3; ++a)
            lo[a] = std::min(lo[a], v.point[a]), hi[a] = std::max(hi[a], v.point[a]);
        const double z = (v.point - origin).dot(w);
        const Vector rad = (v.point - origin) - w * z;
        z_lo = std::min(z_lo, z), z_hi = std::max(z_hi, z);
        r_max = std::max(r_max, rad.magnitude());
        if (rad.magnitude() > u0.magnitude())
            u0 = rad;
    }
    const double tol = std::max(tolerance, 1e-9 * std::max(lo.distance(hi), 2.0 * r_max));
    const auto velocity = [&](const Point& p) { return w.cross(p - origin) + w * c; };
    const auto screw_contact = [&](const Surface& s, std::vector<Cut>& out) {
        Cut cut;
        if (s.kind() == Surface::Kind::Plane) {
            const Vector n = s.z().cross(w);
            if (n.magnitude() <= 1e-12)
                return false;
            cut = {origin - n * (c * s.z().dot(w) / n.dot(n)), n};
        } else if (s.kind() == Surface::Kind::Sphere)
            cut = {s.origin(), velocity(s.origin())};
        else if (s.kind() == Surface::Kind::Cylinder && s.z().cross(w).magnitude() < 1e-9)
            cut = {s.origin(), w.cross(s.origin() - origin)};
        else if (s.kind() == Surface::Kind::Cone && s.z().cross(w).magnitude() < 1e-9) {
            const double t = std::tan(s.minor());
            const Point apex = s.origin() - s.z() * (s.radius() / t);
            cut = {apex, w.cross(apex - origin) - s.z() * (s.z().dot(w) * c * t * t)};
        } else
            return false;
        if (cut.normal.magnitude() <= 1e-12)
            return false;
        out = {cut};
        return true;
    };
    const bool refined_spans = std::pow(23040.0 * tolerance / std::max(r_max, 1.0), 1.0 / 6.0) < HALF_TURN / 16.0;
    const bool has_rev = std::any_of(solid.m_faces.begin(), solid.m_faces.end(), [&](const BRepFace& bf) {
        return solid.m_surfaces[bf.surface_index].kind() == Surface::Kind::Revolution;
    });
    const std::vector<Mesh> solid_meshes = solid.face_meshes();
    bool nonplanar = false;
    for (int f = 0; f < solid.face_count() && !nonplanar; ++f) {
        const auto [least, most] = lead(solid, f, solid_meshes[f], velocity);
        std::vector<Cut> tmp;
        nonplanar = least < -1e-6 && most > 1e-6 && !screw_contact(solid.m_surfaces[solid.m_faces[f].surface_index], tmp);
    }
    double phi_lo = 0.0, phi_hi = 0.0;
    if (u0.normalize_self()) {
        const Vector v0 = w.cross(u0);
        for (const Mesh& mesh : solid_meshes)
            for (const Point& p : mesh.to_vertices_and_faces().first) {
                const double z = (p - origin).dot(w);
                const Vector rad = (p - origin) - w * z;
                z_lo = std::min(z_lo, z), z_hi = std::max(z_hi, z);
                r_min = std::min(r_min, rad.magnitude());
                if (rad.magnitude() > tol) {
                    const double phi = std::atan2(rad.dot(v0), rad.dot(u0));
                    phi_lo = std::min(phi_lo, phi), phi_hi = std::max(phi_hi, phi);
                }
            }
    }
    const double dphi = phi_hi - phi_lo, height = z_hi - z_lo;
    const bool clear_turns = r_min > 10.0 * tol && dphi < 1.5 * HALF_TURN
        && std::abs(pitch) * (1.0 - dphi / (2.0 * HALF_TURN)) > height + 10.0 * tol;
    const auto make_screw_spans = [&](const BRep& sheet, double span_angle, bool use_refined) {
        const double max_sub = nonplanar ? 0.75 * HALF_TURN : 1.5 * HALF_TURN;
        const int n_sub = (use_refined || span_angle > max_sub) ? std::max(1, int(std::ceil(span_angle / max_sub - 1e-9))) : 1;
        const double sub = span_angle / n_sub;
        std::vector<BRep> spans;
        spans.reserve(n_sub);
        for (int k = 0; k < n_sub; ++k) {
            BRep start = sheet;
            if (k > 0)
                start.transform(screw_xform(origin, w, c, k * sub));
            spans.push_back(screw_sheet(start, origin, w, c, sub, tol, use_refined, r_max));
        }
        return spans;
    };
    if (has_rev && nonplanar && clear_turns && total <= 8.0 * HALF_TURN + 1e-9) {
        BRep sewn = contour_detail::through_contact(
            solid, velocity,
            [&](const BRep& sheet) { return make_screw_spans(sheet, total, true); },
            0.0, tol, false, true, nullptr, total > HALF_TURN + 1e-9);
        brep_make::checked(sewn, "The screwed solid");
        return sewn;
    }
    const bool single_pass = (refined_spans || nonplanar) && total <= 4.0 * HALF_TURN + 1e-9 && r_min > 10.0 * tol && dphi < 2.0 * HALF_TURN / 3.0
        && std::abs(pitch) * (1.0 - dphi / (2.0 * HALF_TURN)) > height + 10.0 * tol;
    const double max_unit_step = clear_turns ? HALF_TURN : (2.0 * HALF_TURN / 3.0);
    const int steps = single_pass ? 1 : std::max(1, int(std::ceil(total / max_unit_step - 1e-9)));
    const double fuzzy = 0.0;
    const auto run_steps = [&](int n_steps) {
        const double step = total / n_steps;
        bool whole = false;
        const BRep unit_span = through(
            solid, velocity, screw_contact,
            [&](const BRep& sheet) { return std::vector<BRep>{screw_sheet(sheet, origin, w, c, step, tol, refined_spans || single_pass, r_max)}; },
            fuzzy, single_pass, step,
            [&] {
                BRep out = through_contact(solid, velocity, [&](const BRep& sheet, double part) {
                    return screw_sheet(sheet, origin, w, c, part, std::max(tol, 2e-8 * r_max), refined_spans, r_max);
                }, total, 1e-7, std::max(1, int(std::ceil(total / (2.0 * HALF_TURN) - 1e-9))));
                whole = true;
                return out;
            },
            true);
        if (whole)
            return unit_span;

        BRep acc, block = unit_span;
        double block_span = step, placed = 0.0;
        for (int rem = n_steps; rem > 0; rem >>= 1) {
            if (rem & 1) {
                BRep piece = block;
                if (placed > 0.0)
                    piece.transform(screw_xform(origin, w, c, placed));
                acc = placed == 0.0 ? std::move(piece) : combined(acc, piece, bop::Operation::Union, "What the screw sweeps could not be united", fuzzy);
                placed += block_span;
            }
            if (rem > 1) {
                BRep shifted = block;
                shifted.transform(screw_xform(origin, w, c, block_span));
                block = combined(block, shifted, bop::Operation::Union, "What the screw sweeps could not be united", fuzzy);
                block_span *= 2.0;
            }
        }
        brep_make::checked(acc, "The screwed solid");
        return acc;
    };
    try {
        return run_steps(steps);
    } catch (const std::exception&) {
        if (!has_rev && !nonplanar) {
            int last_tried = steps;
            for (double div : {HALF_TURN / 2.0, HALF_TURN / 3.0, HALF_TURN / 4.0}) {
                const int fine_steps = std::max(2, int(std::ceil(total / div - 1e-9)));
                if (fine_steps > last_tried) {
                    last_tried = fine_steps;
                    try {
                        return run_steps(fine_steps);
                    } catch (const std::exception&) {
                    }
                }
            }
            if (std::all_of(solid.m_faces.begin(), solid.m_faces.end(), [&](const BRepFace& bf) {
                    return solid.m_surfaces[bf.surface_index].kind() == Surface::Kind::Plane;
                })) {
                try {
                    return drive(solid, [&](double t) { return screw_xform(origin, w, c, t); }, 0.0, total, tolerance);
                } catch (const std::exception&) {
                }
            }
            return contour_detail::through_contact(
                solid, velocity,
                [&](const BRep& sheet) { return make_screw_spans(sheet, total, true); },
                0.0, tol, false, true);
        }
        throw;
    }
}

BRep extrude_to(const BRep& profile, const Vector& direction, const BRep& target, int target_face, double tolerance) {
    require(profile.face_count() == 1 && profile.solid_count() == 0, "extrude_to takes a profile of one planar face");
    require(direction.magnitude() > tolerance && target.face_count() > 0, "extrude_to needs a direction and a target");
    require(target_face < 0 || (target_face >= 0 && target_face < target.face_count()), "Target face index is out of range");
    const Vector d = direction.normalized();
    const std::vector<Point> samples = sheet_samples(profile);
    require(!samples.empty(), "The profile has no samples");

    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const Point& p : samples)
        for (int a = 0; a < 3; ++a)
            lo[a] = std::min(lo[a], p[a]), hi[a] = std::max(hi[a], p[a]);
    for (const BRepVertex& v : target.m_vertices)
        for (int a = 0; a < 3; ++a)
            lo[a] = std::min(lo[a], v.point[a]), hi[a] = std::max(hi[a], v.point[a]);
    const double reach = 2.0 * lo.distance(hi) + 1.0;

    std::vector<int> candidates;
    if (target_face >= 0)
        candidates.push_back(target_face);
    else
        for (int f = 0; f < target.face_count(); ++f)
            candidates.push_back(f);

    std::vector<bop::Region> regions(target.face_count());
    for (int f : candidates)
        regions[f] = bop::face_region(target, f, std::max(tolerance, target.m_faces[f].tolerance));

    int chosen = target_face;
    double best_t = 1e300;
    if (chosen < 0) {
        for (int f : candidates) {
            const Surface& s = target.m_surfaces[target.m_faces[f].surface_index];
            for (const Point& p : samples) {
                const std::vector<ProbeHit> hits = surface_hits(Curve::line(p, p + d * reach), s, regions[f], 10.0 * tolerance, reach, tolerance);
                if (!hits.empty() && hits.front().t < best_t) {
                    best_t = hits.front().t;
                    chosen = f;
                }
            }
        }
    }
    require(chosen >= 0, "The extrusion meets no face of the target");

    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    double t_lo = 1e300, t_hi = 0.0;
    std::vector<ProbeHit> all_hits;
    Point seed = samples.front();
    for (const Point& p : samples) {
        const std::vector<ProbeHit> hits = surface_hits(Curve::line(p, p + d * reach), s, regions[chosen], 10.0 * tolerance, reach, tolerance);
        if (!hits.empty()) {
            if (hits.front().t < t_lo)
                t_lo = hits.front().t, seed = p;
            t_hi = std::max(t_hi, hits.front().t);
            all_hits.push_back(hits.front());
        }
    }
    require(!all_hits.empty() && t_hi > tolerance, "The profile misses the target face");

    if (s.kind() == Surface::Kind::Plane && s.z().cross(d).magnitude() < 1e-9)
        return extrude(profile, d * t_lo, tolerance);

    const double pad = std::max(0.1 * (t_hi - t_lo + 1.0), 100.0 * tolerance);
    const BRep body = extrude(profile, d * (t_hi + pad), tolerance);
    return trim_against_surface(body, s, seed, all_hits, d, 2.0 * pad + (t_hi - t_lo), reach, tolerance);
}

BRep revolve_to(const BRep& profile, const Point& origin, const Vector& axis, const BRep& target, int target_face, double tolerance) {
    require(profile.face_count() == 1 && profile.solid_count() == 0, "revolve_to takes a profile of one planar face");
    require(axis.magnitude() > 0.0 && target.face_count() > 0, "revolve_to needs an axis and a target");
    require(target_face < 0 || (target_face >= 0 && target_face < target.face_count()), "Target face index is out of range");
    const Vector w = axis.normalized();
    const std::vector<Point> samples = sheet_samples(profile);

    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const Point& p : samples)
        for (int a = 0; a < 3; ++a)
            lo[a] = std::min(lo[a], p[a]), hi[a] = std::max(hi[a], p[a]);
    for (const BRepVertex& v : target.m_vertices)
        for (int a = 0; a < 3; ++a)
            lo[a] = std::min(lo[a], v.point[a]), hi[a] = std::max(hi[a], v.point[a]);
    const double span = 2.0 * lo.distance(hi) + 1.0;

    std::vector<int> candidates;
    if (target_face >= 0)
        candidates.push_back(target_face);
    else
        for (int f = 0; f < target.face_count(); ++f)
            candidates.push_back(f);

    std::vector<bop::Region> regions(target.face_count());
    for (int f : candidates)
        regions[f] = bop::face_region(target, f, std::max(tolerance, target.m_faces[f].tolerance));

    const auto arc_for = [&](const Point& p, Curve& out, double& r) {
        const Point base = origin + w * (p - origin).dot(w);
        const Vector rx = p - base;
        r = rx.magnitude();
        if (r <= 10.0 * tolerance)
            return false;
        const Vector e1 = rx * (1.0 / r), e2 = w.cross(e1);
        out = Curve::circle(base, e1, e2, r, 0.0, 2.0 * HALF_TURN);
        return true;
    };

    int chosen = target_face;
    double best_theta = 1e300;
    if (chosen < 0) {
        for (int f : candidates) {
            const Surface& s = target.m_surfaces[target.m_faces[f].surface_index];
            for (const Point& p : samples) {
                Curve c;
                double r = 0.0;
                if (!arc_for(p, c, r))
                    continue;
                const double eps = 10.0 * tolerance / r;
                const std::vector<ProbeHit> hits = surface_hits(c, s, regions[f], eps, 2.0 * HALF_TURN - eps, tolerance);
                if (!hits.empty() && hits.front().t < best_theta) {
                    best_theta = hits.front().t;
                    chosen = f;
                }
            }
        }
    }
    require(chosen >= 0, "The revolution meets no face of the target");

    const Surface& s = target.m_surfaces[target.m_faces[chosen].surface_index];
    double theta_lo = 1e300, theta_hi = 0.0;
    std::vector<ProbeHit> all_hits;
    Point seed = samples.front();
    for (const Point& p : samples) {
        Curve c;
        double r = 0.0;
        if (!arc_for(p, c, r))
            continue;
        const double eps = 10.0 * tolerance / r;
        const std::vector<ProbeHit> hits = surface_hits(c, s, regions[chosen], eps, 2.0 * HALF_TURN - eps, tolerance);
        if (!hits.empty()) {
            if (hits.front().t < theta_lo)
                theta_lo = hits.front().t, seed = p;
            theta_hi = std::max(theta_hi, hits.front().t);
            all_hits.push_back(hits.front());
        }
    }
    require(!all_hits.empty() && theta_hi > 0.0, "The profile misses the target face");

    if (s.kind() == Surface::Kind::Plane && std::abs(s.z().dot(w)) < 1e-9 && std::abs((s.origin() - origin).dot(s.z())) <= 10.0 * tolerance && theta_hi - theta_lo <= 1e-6)
        return revolve(profile, origin, w, theta_lo, tolerance);

    const double pad = std::min(0.1, 0.2 * (theta_hi - theta_lo) + 0.02);
    const BRep body = revolve(profile, origin, w, std::min(2.0 * HALF_TURN, theta_hi + pad), tolerance);
    const Vector push = w.cross(seed - origin).normalized();
    return trim_against_surface(body, s, seed, all_hits, push, span, span, tolerance);
}

}
