#include "bop.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "curve_surface_intersection.h"
#include "intersection_analytic.h"
#include "nurbs_hermite.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace laika_cpp::brep_sweep {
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
};

/// The outward normal's part along the velocity at points spread over a face: the least and the most, each as the cosine of the angle between them.
std::pair<double, double> lead(const BRep& b, int f, const Mesh& mesh, const std::function<Vector(const Point&)>& velocity) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const double out = b.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0;
    const auto [points, triangles] = mesh.to_vertices_and_faces();
    double least = 1.0, most = -1.0;
    for (const auto& t : triangles) {
        Point p(0, 0, 0);
        for (size_t i : t)
            p = p + (points[i] - Point(0, 0, 0)) * (1.0 / t.size());
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector v = velocity(s.point_at(uv.first, uv.second));
        if (v.magnitude() < 1e-12)
            continue;
        const double d = s.normal_at(uv.first, uv.second).dot(v) * out / v.magnitude();
        least = std::min(least, d);
        most = std::max(most, d);
    }
    return {least, most};
}

/// Everything a solid passes through under a slide or a turn: the solid with what each face that leads the motion sweeps. `contact` gives the planes a face that leads in part is cut along, `sweep` the solid a face that leads all over sweeps.
BRep through(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<bool(const Surface&, std::vector<Cut>&)>& contact,
             const std::function<std::vector<BRep>(const BRep&)>& sweep, double fuzzy = 0.0, bool split_pieces = false) {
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
        std::vector<Cut> found;
        require(contact(solid.m_surfaces[solid.m_faces[f].surface_index], found) && !found.empty(), "A face of the solid leads its motion in part, along a contact that is no plane");
        for (Cut cut : found) {
            require(cut.normal.magnitude() > 1e-12, "A face of the solid leads its motion in part, along a contact that is no plane");
            cut.normal = cut.normal.normalized();
            if (std::none_of(cuts.begin(), cuts.end(), [&](const Cut& c) { return c.normal.cross(cut.normal).magnitude() < 1e-9 && std::abs((c.origin - cut.origin).dot(cut.normal)) < 1e-9 * size; }))
                cuts.push_back(cut);
        }
    }
    std::vector<BRep> pieces{solid};
    for (const Cut& cut : cuts) {
        // A box on the plane, to the side its normal points to, wider than the solid.
        const Vector z = cut.normal, x = (std::abs(z[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(z).normalized(), y = z.cross(x);
        const Point middle = low + (high - low) * 0.5, o = middle - z * (middle - cut.origin).dot(z);
        const double r = 2.0 * size;
        const BRep half = extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r})), z * r);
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
        return s.kind() == Surface::Kind::Plane && std::any_of(cuts.begin(), cuts.end(), [&](const Cut& c) { return c.normal.cross(s.z()).magnitude() < 1e-9 && std::abs((s.origin() - c.origin).dot(c.normal)) < 1e-9 * size; });
    };
    bool shared = false;
    for (const BRepFace& f : solid.m_faces)
        shared = shared || on_cut(solid.m_surfaces[f.surface_index]);
    const auto assemble = [&](bool per_piece) {
        BRep result = per_piece ? BRep() : solid;
        bool has_result = !per_piece;
        for (const BRep& piece : pieces) {
            BRep part = per_piece ? piece : BRep();
            BRep& target = per_piece ? part : result;
            const std::vector<Mesh> pmeshes = piece.face_meshes();
            std::vector<int> leading;
            for (int f = 0; f < piece.face_count(); ++f) {
                const auto [points, triangles] = pmeshes[f].to_vertices_and_faces();
                if (triangles.empty())
                    continue;
                // A face a cut made lies on the cut's plane, inside the solid; where the solid has a face of its own on that plane, just outside the face's middle tells the two apart.
                const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
                if (on_cut(s)) {
                    const auto& t = triangles[triangles.size() / 2];
                    const Point p = points[t[0]] + ((points[t[1]] - points[t[0]]) + (points[t[2]] - points[t[0]])) * (1.0 / 3.0);
                    const Vector n = s.z() * (piece.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
                    if (!shared || bop::winding(solid.mesh(), p + n * (1e-3 * size)) > 0.5)
                        continue;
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
                    for (const BRep& swept : sweep(brep_sew::faces(piece, comp)))
                        target = combined(target, swept, bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
                } else {
                    for (int f : comp)
                        for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                            target = combined(target, swept, bop::Operation::Union, "What a face sweeps could not be united with the solid", fuzzy);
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
            else
                return false;
            return true;
        },
        [&](const BRep& sheet) { return std::vector<BRep>{extrude(sheet, direction, tolerance)}; });
}

BRep turn(const BRep& solid, const Point& origin, const Vector& axis, double angle, double tolerance) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 && std::abs(angle) <= 2.0 * HALF_TURN + 1e-12, "A turn needs an axis and an angle of at most a whole turn");
    const Vector w = axis.normalized() * (angle < 0.0 ? -1.0 : 1.0);
    // At most half a turn at a time: each span starts in what the one before it swept.
    const int spans = int(std::ceil(std::abs(angle) / HALF_TURN - 1e-9));
    const double step = std::abs(angle) / spans;
    return through(
        solid, [&](const Point& p) { return w.cross(p - origin); },
        [&](const Surface& s, std::vector<Cut>& out) {
            // A plane touches the turn along the plane through the axis that holds its normal; a sphere, and a cylinder along the axis, along the plane through its centre square to the centre's way (and across the axis when enclosing it).
            if (s.kind() == Surface::Kind::Plane) {
                out = {{origin, s.z().cross(w)}};
            } else if (s.kind() == Surface::Kind::Sphere || (s.kind() == Surface::Kind::Cylinder && s.z().cross(w).magnitude() < 1e-9)) {
                const Vector off = (s.origin() - origin) - w * (s.origin() - origin).dot(w);
                out = {{s.origin(), w.cross(off)}};
                if (off.magnitude() > 1e-12 && off.magnitude() < s.radius() - tolerance)
                    out.push_back({origin, off});
            } else if (s.kind() == Surface::Kind::Cylinder && std::abs((s.origin() - origin).dot(s.z().cross(w).normalized())) < tolerance) {
                // A cylinder whose axis meets the turn's: along the plane of the two axes.
                out = {{s.origin(), s.z().cross(w)}};
            } else {
                return false;
            }
            return std::all_of(out.begin(), out.end(), [](const Cut& c) { return c.normal.magnitude() > 1e-12; });
        },
        [&](const BRep& sheet) {
            std::vector<BRep> swept;
            for (int k = 0; k < spans; ++k) {
                BRep start = sheet;
                start.transform(Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, k * step) * Xform::translation(-origin[0], -origin[1], -origin[2])));
                swept.push_back(revolve(start, origin, w, step, tolerance));
            }
            return swept;
        });
}

namespace {

Xform screw_xform(const Point& origin, const Vector& w, double c, double angle) {
    return Xform::translation(w[0] * c * angle, w[1] * c * angle, w[2] * c * angle)
        * (Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, angle) * Xform::translation(-origin[0], -origin[1], -origin[2])));
}

BRep screw_sheet(const BRep& sheet, const Point& origin, const Vector& w, double c, double amount, double tolerance, bool refine_spans = false) {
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

    double r_max = 1.0;
    for (const BRepVertex& v : sheet.m_vertices)
        r_max = std::max(r_max, ((v.point - origin) - w * (v.point - origin).dot(w)).magnitude());
    const double h_max = refine_spans ? std::min(HALF_TURN / 16.0, std::pow(2000.0 * tolerance / r_max, 1.0 / 6.0)) : HALF_TURN / 16.0;
    const int m = std::max(4, int(std::ceil(amount / h_max - 1e-9)));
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
            rc.set_cv(j, j == 0 ? p : base + rx * g[0] + ry * g[1] + w * g[2]);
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
                        const Point q = j == 0 ? pi : base + rx * g[0] + ry * g[1] + w * g[2];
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
        require(kappa * r < 1.0 - 1e-4, "A ball screwed along a helix tighter than itself folds");
        require(std::abs(angle) <= 2.0 * HALF_TURN || std::abs(pitch) > 2.0 * r + tolerance, "Adjacent turns of the screwed ball overlap");
        const Curve path = spiral(origin, axis, pitch, angle, c);
        const Vector tan = path.tangent_at(path.domain().first).normalized();
        const Vector e1 = (off - tan * off.dot(tan)).normalized(), e2 = tan.cross(e1).normalized();
        return along(face({Curve::circle(c, e1, e2, r)}, {}, tolerance), {path}, tolerance, true);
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
    const bool refined_spans = std::pow(23040.0 * tolerance / std::max(r_max, 1.0), 1.0 / 6.0) < HALF_TURN / 16.0;
    double phi_lo = 0.0, phi_hi = 0.0;
    if (refined_spans && u0.normalize_self()) {
        const Vector v0 = w.cross(u0);
        for (const Mesh& mesh : solid.face_meshes())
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
    const bool single_pass = refined_spans && total <= 4.0 * HALF_TURN + 1e-9 && r_min > 10.0 * tol && dphi < 2.0 * HALF_TURN / 3.0
        && std::abs(pitch) * (1.0 - dphi / (2.0 * HALF_TURN)) > height + 10.0 * tol;
    const int steps = single_pass ? 1 : std::max(1, int(std::ceil(total / (2.0 * HALF_TURN / 3.0) - 1e-9)));
    const double fuzzy = 0.0;
    const double step = total / steps;
    const auto velocity = [&](const Point& p) { return w.cross(p - origin) + w * c; };
    const BRep unit_span = through(
        solid, velocity,
        [&](const Surface& s, std::vector<Cut>& out) {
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
        },
        [&](const BRep& sheet) { return std::vector<BRep>{screw_sheet(sheet, origin, w, c, step, tol, refined_spans)}; },
        fuzzy, single_pass);

    BRep acc, block = unit_span;
    double block_span = step, placed = 0.0;
    for (int rem = steps; rem > 0; rem >>= 1) {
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
