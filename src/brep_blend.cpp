#include "brep_blend.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "primitives.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>

namespace laika_cpp::brep_blend {
namespace {

using brep_classify::State;
using brep_edge_frame::require;
using brep_edge_frame::Spine;
using brep_edge_frame::Station;

constexpr double TURN = 2.0 * 3.14159265358979323846;

/// The polygon in the half plane of an axis through `origin`, on the side `radial` points to.
std::vector<Point> clipped(const std::vector<Point>& polygon, const Point& origin, const Vector& axis, const Vector& radial) {
    std::vector<Point> out;
    const auto rho = [&](const Point& p) { return (p - origin).dot(radial); };
    const auto on_axis = [&](const Point& p) { return origin + axis * (p - origin).dot(axis); };
    for (size_t i = 0; i < polygon.size(); ++i) {
        const Point &a = polygon[i], &b = polygon[(i + 1) % polygon.size()];
        const double ra = rho(a), rb = rho(b);
        if (ra > 1e-12)
            out.push_back(a);
        else if (ra > -1e-12)
            out.push_back(on_axis(a));
        if ((ra > 1e-12 && rb < -1e-12) || (ra < -1e-12 && rb > 1e-12))
            out.push_back(on_axis(a + (b - a) * (ra / (ra - rb))));
    }
    return out;
}

/// Whether a point lies on an edge of the face other than this one: there the face ends.
bool on_rim(const BRep& b, int face, int except, const Point& x, double tolerance) {
    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& e : b.m_wires[w.index].edges) {
            if (e.index == except || b.m_edges[e.index].curve_3d_index < 0)
                continue;
            const Curve c = b.edge_curve(e.index);
            const auto [t0, t1] = c.domain();
            if (c.point_at(std::clamp(c.closest_parameter(x), t0, t1)).distance(x) < tolerance)
                return true;
        }
    return false;
}

/// The conic from a through the control point w of a weight to b: a circle's arc as a circle.
Curve conic(const Point& a, const Point& w, double weight, const Point& b) {
    const Point m = a + (b - a) * 0.5;
    const double sagitta = weight / (1.0 + weight);
    if (std::abs(a.distance(w) - b.distance(w)) < 1e-8 * a.distance(b) && weight < 1.0 && std::abs(weight - a.distance(m) / a.distance(w)) < 1e-8)
        return brep_sweep::arc(a, m + (w - m) * sagitta, b);
    NurbsCurve c(3, true, 3, 3);
    for (int i = 0; i < 4; ++i)
        c.set_nurbsknot(i, i < 2 ? 0.0 : 1.0);
    c.set_cv(0, a), c.set_cv_4d(1, w[0] * weight, w[1] * weight, w[2] * weight, weight), c.set_cv(2, b);
    return Curve(c);
}

/// The outline of a wedge's section (on the first face, on the second, the apex, a conic's control point, its weight): the blend's section from p to q, then round by the apex.
std::vector<Curve> outline(const std::vector<Point>& x) {
    if (x[4][0] <= 0.0)
        return brep_sweep::polygon({x[0], x[1], x[2]});
    return {conic(x[0], x[3], x[4][0], x[1]), Curve::line(x[1], x[2]), Curve::line(x[2], x[0])};
}

}

Tool wedge(const BRep& b, const Spine& s, int edge, const std::function<Cross(double)>& cross, double tolerance, const brep_classify::Solid* classified) {
    BRep local_nurbs;
    std::unique_ptr<brep_classify::Solid> local_solid;
    if (!classified) {
        const BRep& cls_b = b.is_nurbs() ? b : (local_nurbs = b.as_nurbs(false));
        local_solid = std::make_unique<brep_classify::Solid>(cls_b, false);
        classified = local_solid.get();
    }
    const auto [t0, t1] = s.curve.domain();
    const double tm = 0.5 * (t0 + t1);
    const Station mid = brep_edge_frame::station(s, tm);
    const double bend = mid.g[1].dot(mid.n[0]);
    require(std::abs(bend) > 1e-9, "The faces of a blended edge are tangent along it");
    Tool tool{{}, bend < 0.0, {cross(t0), cross(t1)}};
    const State harmless = tool.convex ? State::Outside : State::Inside;
    const Cross m = cross(tm);
    const double weight = m.weight;
    const double cls_tol = std::max({tolerance, b.m_edges[edge].tolerance, b.m_vertices[b.m_edges[edge].start_vertex].tolerance, b.m_vertices[b.m_edges[edge].end_vertex].tolerance});
    require(m.p.distance(m.q) > tolerance, "A blend needs a width on either face");
    require(brep_classify::point(*classified, m.p, cls_tol) == State::Boundary && brep_classify::point(*classified, m.q, cls_tol) == State::Boundary, "A blend runs off a face of its edge");
    // Past its two faces a straight section runs on where that changes nothing, so that it crosses them rather than ends on them.
    std::array<double, 2> past{0.0, 0.0};
    if (weight <= 0.0)
        for (int i = 0; i < 2; ++i)
            if (brep_classify::point(*classified, (i ? m.q : m.p) + ((i ? m.q : m.p) - (i ? m.p : m.q)) * 0.125, cls_tol) == harmless)
                past[i] = 0.125;
    const auto inside = [&](const std::array<Point, 3>& tri, const Point& x) {
        double least = 1e300, most = -1e300;
        for (int i = 0; i < 3; ++i) {
            const double side = (tri[(i + 1) % 3] - tri[i]).cross(x - tri[i]).dot(mid.t);
            least = std::min(least, side), most = std::max(most, side);
        }
        return least > 0.0 || most < 0.0;
    };
    // The wedge's third corner, beyond the edge: in the plane of a conic section, which the edge's point need not lie in.
    const auto apex = [](const Cross& x, double k) {
        const Point middle = x.p + (x.q - x.p) * 0.5, &from = x.weight > 0.0 ? x.w : x.e;
        return from + (from - middle) * k;
    };
    double beyond = 0.0;
    for (double k : {1.0, 2.0, 4.0, 0.5, 0.25, 0.15, 0.1, 0.05}) {
        bool ok = brep_classify::point(*classified, apex(m, k), cls_tol) == harmless;
        const std::array<Point, 3> tri{m.p + (m.p - m.q) * 0.25, m.q + (m.q - m.p) * 0.25, apex(m, k)};
        for (int i = 0; i < 2 && ok; ++i)
            for (double f : {0.25, 0.5, 0.75})
                ok = ok && inside(tri, brep_edge_frame::reach(s.surface[i], mid, i, f * m.e.distance(i ? m.q : m.p)));
        if (ok) {
            beyond = k;
            break;
        }
    }
    require(beyond > 0.0, "A blend finds no room beside its edge for the wedge it bounds");
    // The wedge's section: on the first face, on the second, the apex, a conic's control point and its weight.
    const auto profile = [&](double t) {
        const Cross x = cross(t);
        return std::vector<Point>{x.p + (x.p - x.q) * past[0], x.q + (x.q - x.p) * past[1], apex(x, beyond), x.w, Point(x.weight, 0, 0)};
    };
    // Past an end the wedge runs on where that changes nothing: off the solid where it cuts, into it where it fills.
    const bool closed = b.m_edges[edge].start_vertex == b.m_edges[edge].end_vertex;
    double ta = t0, tb = t1;
    if (!closed && s.curve.kind() != Curve::Kind::Nurbs)
        for (int end = 0; end < 2; ++end) {
            const Cross& x = tool.ends[end];
            const Vector d = s.curve.evaluate(end ? t1 : t0, 1)[1] * (end ? 1.0 : -1.0);
            const double reach = std::max(x.e.distance(x.p), x.e.distance(x.q));
            if (reach > tolerance && brep_classify::point(*classified, x.p + (x.q - x.p) * 0.5 + d.normalized() * (0.01 * reach), tolerance) == harmless)
                (end ? tb : ta) += (end ? 1.0 : -1.0) * reach / d.magnitude();
        }
    if (!closed)
        for (int end = 0; end < 2; ++end) {
            const Cross& x = tool.ends[end];
            if ((end ? tb != t1 : ta != t0) || x.p.distance(x.q) <= tolerance)
                continue;
            tool.open[end] = !on_rim(b, s.face[0], edge, x.p, tolerance) || !on_rim(b, s.face[1], edge, x.q, tolerance);
        }
    const Curve circ = s.curve.kind() == Curve::Kind::Nurbs ? Curve::recognized(s.curve.nurbs(), 1e-8) : s.curve;
    if (circ.kind() == Curve::Kind::Circle) {
        if (s.curve.kind() == Curve::Kind::Circle)
            tb = std::min(tb, ta + TURN - 1e-3);
        const Point o = circ.origin();
        Vector z = circ.z().normalized();
        const Point pa = s.curve.point_at(ta);
        const Vector da = s.curve.evaluate(ta, 1)[1];
        if ((pa - o).cross(da).dot(z) < 0.0)
            z = z * -1.0;
        const auto polar = [&](const Point& p) { return std::array<double, 2>{((p - o) - z * (p - o).dot(z)).magnitude(), (p - o).dot(z)}; };
        bool turned = true;
        const std::vector<Point> first = profile(ta);
        for (double t : {0.5 * (ta + tb), tb}) {
            const std::vector<Point> other = profile(t);
            for (size_t i = 0; i < first.size(); ++i)
                turned = turned && (i == 4 ? std::abs(first[i][0] - other[i][0]) : std::hypot(polar(first[i])[0] - polar(other[i])[0], polar(first[i])[1] - polar(other[i])[1])) < 1e-7 * (1.0 + circ.radius());
        }
        if (turned) {
            const Vector radial = ((pa - o) - z * (pa - o).dot(z)).normalized();
            const Vector tang = z.cross(radial);
            double sweep_ang = TURN;
            if (!closed) {
                const auto ang_of = [&](double t) {
                    const Vector r = s.curve.point_at(t) - o;
                    double a = std::atan2(r.dot(tang), r.dot(radial));
                    if (a < -1e-12)
                        a += TURN;
                    return std::max(0.0, a);
                };
                const double am = ang_of(0.5 * (ta + tb));
                double ab = ang_of(tb);
                if (ab + 1e-9 < am)
                    ab += TURN;
                sweep_ang = std::min(ab, TURN - 1e-3);
            }
            if (sweep_ang > 1e-6) {
                const std::vector<Curve> section = weight <= 0.0 ? brep_sweep::polygon(clipped({first[0], first[1], first[2]}, o, z, radial)) : outline(first);
                tool.solid = brep_sweep::revolve(brep_sweep::face(section, {}, tolerance), o, z, closed ? TURN : sweep_ang, tolerance);
                tool.turned = true;
                return tool;
            }
        }
    }
    const std::vector<Point> a = profile(ta), h = profile(0.5 * (ta + tb)), q = profile(0.25 * ta + 0.75 * tb), e = profile(tb);
    bool straight = !closed, same = !closed && s.curve.kind() == Curve::Kind::Line;
    for (size_t i = 0; i < a.size(); ++i) {
        straight = straight && (a[i] + (e[i] - a[i]) * 0.5).distance(h[i]) < 1e-8 * (1.0 + a[i].distance(e[i])) && (a[i] + (e[i] - a[i]) * 0.75).distance(q[i]) < 1e-8 * (1.0 + a[i].distance(e[i]));
        same = same && (i == 4 ? a[i].distance(e[i]) : ((e[i] - a[i]) - (e[0] - a[0])).magnitude()) < 1e-8 * (1.0 + a[0].distance(e[0]));
    }
    straight = straight && std::abs(a[4][0] - e[4][0]) < 1e-8;
    if (straight && same) {
        tool.solid = brep_sweep::extrude(brep_sweep::face(outline(a), {}, tolerance), e[0] - a[0], tolerance);
        return tool;
    }
    if (straight && weight <= 0.0) {
        tool.solid = brep_sweep::skin({Curve::line(a[0], e[0]), Curve::line(a[1], e[1]), Curve::line(a[2], e[2])}, tolerance);
        return tool;
    }
    // Rails through the section's points, piece by piece between the edge curve's knots: straight where they run straight. A rail is once less smooth than the edge curve, so it runs on across a knot that leaves it two derivatives.
    std::vector<double> breaks{ta, 0.5 * (ta + tb), tb};
    if (straight)
        breaks = {ta, tb};
    else if (s.curve.kind() == Curve::Kind::Nurbs) {
        const NurbsCurve& spine = s.curve.nurbs();
        std::vector<double> knots{ta};
        for (double knot : spine.get_span_vector())
            if (knot > knots.back() + 1e-9 * (tb - ta) && knot < tb - 1e-9 * (tb - ta) && std::count(spine.m_nurbsknot.begin(), spine.m_nurbsknot.end(), knot) > spine.degree() - 3)
                knots.push_back(knot);
        knots.push_back(tb);
        if (knots.size() > 2)
            breaks = knots;
    }
    std::vector<BRep> sheets;
    for (size_t piece = 0; piece + 1 < breaks.size(); ++piece) {
        const double u0 = breaks[piece], u1 = breaks[piece + 1];
        std::array<NurbsCurve, 5> rails; // the control point's as it is weighted, and the weight
        const auto weighted = [&](double t) {
            std::vector<Point> x = profile(t);
            if (weight > 0.0)
                x[3] = Point(x[3][0] * x[4][0], x[3][1] * x[4][0], x[3][2] * x[4][0]);
            return x;
        };
        std::array<Vector, 5> d0{}, d1{};
        if (!straight) {
            const double du = 1e-3 * (u1 - u0);
            std::array<std::vector<Point>, 5> s0, s1;
            for (int m = 0; m < 5; ++m) {
                s0[m] = weighted(u0 + m * du);
                s1[m] = weighted(u1 - m * du);
            }
            for (int i = 0; i < 5; ++i) {
                d0[i] = (Vector(s0[0][i][0], s0[0][i][1], s0[0][i][2]) * -25.0 + Vector(s0[1][i][0], s0[1][i][1], s0[1][i][2]) * 48.0
                    + Vector(s0[2][i][0], s0[2][i][1], s0[2][i][2]) * -36.0 + Vector(s0[3][i][0], s0[3][i][1], s0[3][i][2]) * 16.0
                    + Vector(s0[4][i][0], s0[4][i][1], s0[4][i][2]) * -3.0) * (1.0 / (12.0 * du));
                d1[i] = (Vector(s1[0][i][0], s1[0][i][1], s1[0][i][2]) * 25.0 + Vector(s1[1][i][0], s1[1][i][1], s1[1][i][2]) * -48.0
                    + Vector(s1[2][i][0], s1[2][i][1], s1[2][i][2]) * 36.0 + Vector(s1[3][i][0], s1[3][i][1], s1[3][i][2]) * -16.0
                    + Vector(s1[4][i][0], s1[4][i][1], s1[4][i][2]) * 3.0) * (1.0 / (12.0 * du));
            }
        }
        std::vector<std::vector<Point>> cached;
        double prev_off = 1e300;
        for (int n = straight ? 1 : 8;; n *= 2) {
            require(n <= 2048, "A blend's surface is not met within the tolerance");
            if (cached.empty()) {
                cached.resize(n + 1);
                for (int k = 0; k <= n; ++k)
                    cached[k] = weighted(u0 + (u1 - u0) * k / n);
            }
            std::array<std::vector<Point>, 5> points;
            std::vector<double> parameters(n + 1);
            for (int i = 0; i < 5; ++i)
                points[i].resize(n + 1);
            for (int k = 0; k <= n; ++k) {
                parameters[k] = u0 + (u1 - u0) * k / n;
                for (int i = 0; i < 5; ++i)
                    points[i][k] = cached[k][i];
            }
            for (int i = 0; i < 5; ++i)
                rails[i] = straight ? NurbsCurve::create(false, 1, points[i])
                    : NurbsCurve::create_interpolated_with_end_derivatives(points[i], parameters, d0[i], d1[i]);
            if (straight)
                break;
            double off = 0.0;
            const int step = std::max(1, n / 16);
            std::vector<std::pair<int, std::vector<Point>>> probes;
            for (int k = 0; k < n; k += step)
                probes.push_back({k, weighted(u0 + (u1 - u0) * (k + 0.5) / n)});
            for (int i = 4; i >= 0; --i) {
                const double rail_tol = i == 2 ? tolerance : 0.01 * tolerance;
                auto eval_err = [&](const NurbsCurve& crv) {
                    double mx = 0.0;
                    for (const auto& [k, x] : probes) {
                        const double uu = u0 + (u1 - u0) * (k + 0.5) / n;
                        if (i == 3 && weight > 0.0) {
                            const Point p3 = crv.point_at(uu);
                            const double om = std::max(1e-12, rails[4].point_at(uu)[0]), xom = std::max(1e-12, x[4][0]);
                            mx = std::max(mx, Point(p3[0] / om, p3[1] / om, p3[2] / om).distance(Point(x[3][0] / xom, x[3][1] / xom, x[3][2] / xom)));
                        } else {
                            mx = std::max(mx, crv.point_at(uu).distance(x[i]));
                        }
                    }
                    return mx;
                };
                double err = eval_err(rails[i]);
                if (err >= rail_tol || !rails[i].is_valid()) {
                    NurbsCurve alt = NurbsCurve::create_interpolated(points[i], parameters);
                    if (alt.is_valid()) {
                        const double alt_err = eval_err(alt);
                        if (!rails[i].is_valid() || alt_err < err) {
                            rails[i] = std::move(alt);
                            err = alt_err;
                        }
                    }
                }
                if (i != 2 || err >= tolerance)
                    off = std::max(off, i == 2 ? err * 0.01 : err);
            }
            const double accept = (n >= 512 ? 25.0 : n >= 256 ? 2.5 : n >= 128 ? 0.25 : 0.01) * tolerance;
            if (off < accept || (n >= 32 && off < 10.0 * tolerance && off > 0.5 * prev_off))
                break;
            prev_off = off;
            std::vector<std::vector<Point>> next(2 * n + 1);
            for (int k = 0; k <= n; ++k)
                next[2 * k] = std::move(cached[k]);
            for (auto& [k, x] : probes)
                next[2 * k + 1] = std::move(x);
            for (int k = 0; k < n; ++k)
                if (next[2 * k + 1].empty())
                    next[2 * k + 1] = weighted(u0 + (u1 - u0) * (k + 0.5) / n);
            cached = std::move(next);
        }
        // The section taken the way round that makes its faces look out of the wedge: sewn from a face that looks out, the solid is the right way out at once.
        const double um = 0.5 * (u0 + u1);
        const Point p = rails[0].point_at(um), q = rails[1].point_at(um);
        if ((rails[0].evaluate(um, 1)[1] + rails[1].evaluate(um, 1)[1] + rails[2].evaluate(um, 1)[1]).dot((q - p).cross(rails[2].point_at(um) - q)) > 0.0)
            std::swap(rails[0], rails[1]);
        if (weight <= 0.0)
            sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[0], rails[1]), tolerance));
        else {
            // The conic of every section at once: the rails of its three control points, the middle one weighted.
            NurbsSurface conics(3, true, rails[0].order(), 3, rails[0].cv_count(), 3);
            for (int i = 0; i < conics.nurbsknot_count(0); ++i)
                conics.set_nurbsknot(0, i, rails[0].nurbsknot(i));
            for (int j = 0; j < 4; ++j)
                conics.set_nurbsknot(1, j, j < 2 ? 0.0 : 1.0);
            for (int i = 0; i < rails[0].cv_count(); ++i) {
                const Point w = rails[3].get_cv(i);
                const double omega = rails[4].get_cv(i)[0];
                require(omega > 0.0, "A blend's sections do not run into one surface");
                conics.set_cv(i, 0, rails[0].get_cv(i)), conics.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega)), conics.set_cv(i, 2, rails[1].get_cv(i));
                conics.set_weight(i, 1, omega);
            }
            sheets.push_back(brep_sew::face(conics, tolerance));
        }
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[1], rails[2]), tolerance));
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[2], rails[0]), tolerance));
    }
    if (!closed)
        for (const std::vector<Point>& end : {a, e})
            if (end[0].distance(end[1]) > tolerance)
                sheets.push_back(brep_sweep::face(outline(end), {}, tolerance));
    tool.solid = brep_sew::solid(sheets, tolerance);
    return tool;
}

BRep applied(const BRep& solid, const std::vector<Tool>& tools, const std::vector<std::pair<BRep, bool>>& closing, const std::string& what, double tolerance) {
    // A turned wedge goes first among those that all cut or all join: its cones then cross the solid's own faces, not the blends beside it.
    std::vector<size_t> order(tools.size());
    std::iota(order.begin(), order.end(), size_t{0});
    for (size_t first = 0, last = 0; first < tools.size(); first = last) {
        while (last < tools.size() && tools[last].convex == tools[first].convex)
            ++last;
        std::stable_partition(order.begin() + first, order.begin() + last, [&](size_t i) { return tools[i].turned; });
    }
    std::vector<std::pair<BRep, bool>> steps;
    for (size_t i : order) {
        steps.push_back({tools[i].solid, tools[i].convex});
        for (int end = 0; end < 2; ++end) {
            bool met = !tools[i].open[end];
            const Cross& x = tools[i].ends[end];
            for (size_t j = 0; j < tools.size() && !met; ++j)
                for (const Cross& y : tools[j].ends)
                    met = met || (j != i && x.w.distance(y.w) < tolerance && ((x.p.distance(y.p) < tolerance && x.q.distance(y.q) < tolerance) || (x.p.distance(y.q) < tolerance && x.q.distance(y.p) < tolerance)));
            require(met, what + ": a blend ends where its faces go on, and no other takes it on with the same section");
        }
    }
    steps.insert(steps.end(), closing.begin(), closing.end());
    const auto vol_of = [](const BRep& s) {
        const double v = brep_check::solid_volume(s);
        return std::isfinite(v) ? v : s.volume_exact(1e-4);
    };
    const auto solid_box = [](const BRep& b) {
        std::array<double, 6> box{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
        const auto add = [&](const Point& p) {
            for (int d = 0; d < 3; ++d) {
                box[d] = std::min(box[d], p[d]);
                box[3 + d] = std::max(box[3 + d], p[d]);
            }
        };
        for (const BRepVertex& v : b.m_vertices)
            add(v.point);
        for (const Surface& sf : b.m_surfaces) {
            const NurbsSurface ns = sf.nurbs();
            for (int i = 0; i < ns.cv_count(0); ++i)
                for (int j = 0; j < ns.cv_count(1); ++j)
                    add(ns.get_cv(i, j));
        }
        return box;
    };
    const auto boxes_overlap = [](const std::array<double, 6>& a, const std::array<double, 6>& b, double pad) {
        for (int d = 0; d < 3; ++d)
            if (a[d] - pad > b[3 + d] || b[d] - pad > a[3 + d])
                return false;
        return true;
    };
    const auto append_disjoint = [](BRep& dst, const BRep& src) {
        const int s_off = static_cast<int>(dst.m_surfaces.size());
        const int c3_off = static_cast<int>(dst.m_curves_3d.size());
        const int c2_off = static_cast<int>(dst.m_curves_2d.size());
        const int v_off = static_cast<int>(dst.m_vertices.size());
        const int e_off = static_cast<int>(dst.m_edges.size());
        const int w_off = static_cast<int>(dst.m_wires.size());
        const int f_off = static_cast<int>(dst.m_faces.size());
        const int sh_off = static_cast<int>(dst.m_shells.size());
        dst.m_surfaces.insert(dst.m_surfaces.end(), src.m_surfaces.begin(), src.m_surfaces.end());
        dst.m_curves_3d.insert(dst.m_curves_3d.end(), src.m_curves_3d.begin(), src.m_curves_3d.end());
        dst.m_curves_2d.insert(dst.m_curves_2d.end(), src.m_curves_2d.begin(), src.m_curves_2d.end());
        dst.m_vertices.insert(dst.m_vertices.end(), src.m_vertices.begin(), src.m_vertices.end());
        for (BRepEdge e : src.m_edges) {
            if (e.curve_3d_index >= 0)
                e.curve_3d_index += c3_off;
            e.start_vertex += v_off;
            e.end_vertex += v_off;
            for (BRepCurveOnSurface& pc : e.pcurves) {
                pc.surface_index += s_off;
                if (pc.curve_2d_index >= 0)
                    pc.curve_2d_index += c2_off;
                if (pc.curve_2d_index_2 >= 0)
                    pc.curve_2d_index_2 += c2_off;
            }
            dst.m_edges.push_back(std::move(e));
        }
        for (BRepWire w : src.m_wires) {
            for (BRepRef& r : w.edges)
                r.index += e_off;
            dst.m_wires.push_back(std::move(w));
        }
        for (BRepFace f : src.m_faces) {
            f.surface_index += s_off;
            for (BRepRef& r : f.wires)
                r.index += w_off;
            dst.m_faces.push_back(std::move(f));
        }
        for (BRepShell sh : src.m_shells) {
            for (BRepRef& r : sh.faces)
                r.index += f_off;
            dst.m_shells.push_back(std::move(sh));
        }
        for (BRepSolid sol : src.m_solids) {
            for (BRepRef& r : sol.shells)
                r.index += sh_off;
            dst.m_solids.push_back(std::move(sol));
        }
    };
    BRep result = solid;
    double volume = vol_of(solid);
    const auto apply_one = [&](const BRep& tool, bool cut) {
        bop::Report report;
        result = bop::apply(result, tool, cut ? bop::Operation::Difference : bop::Operation::Union, 0.0, &report);
        require(report.failure.empty(), what + ": a wedge is not " + (cut ? "cut: " : "joined: ") + report.failure);
        const double after = vol_of(result);
        require(cut ? after < volume : after > volume, what + ": a wedge changes nothing");
        volume = after;
    };
    for (size_t s0 = 0; s0 < steps.size();) {
        const bool cut = steps[s0].second;
        size_t s1 = s0 + 1;
        while (s1 < steps.size() && steps[s1].second == cut)
            ++s1;
        if (s1 - s0 >= 2) {
            std::vector<std::array<double, 6>> boxes(s1 - s0);
            for (size_t i = s0; i < s1; ++i)
                boxes[i - s0] = solid_box(steps[i].first);
            std::vector<std::vector<size_t>> groups;
            for (size_t i = s0; i < s1; ++i) {
                bool placed = false;
                for (auto& g : groups) {
                    bool clash = false;
                    for (size_t m_i : g)
                        if (boxes_overlap(boxes[i - s0], boxes[m_i - s0], std::max(1e-3, 100.0 * tolerance))) {
                            clash = true;
                            break;
                        }
                    if (!clash) {
                        g.push_back(i);
                        placed = true;
                        break;
                    }
                }
                if (!placed)
                    groups.push_back({i});
            }
            if (groups.size() < s1 - s0) {
                for (const auto& g : groups) {
                    if (g.size() == 1) {
                        apply_one(steps[g[0]].first, cut);
                        continue;
                    }
                    BRep packed = steps[g[0]].first;
                    for (size_t gi = 1; gi < g.size(); ++gi)
                        append_disjoint(packed, steps[g[gi]].first);
                    bop::Report report;
                    BRep cand = bop::apply(result, packed, cut ? bop::Operation::Difference : bop::Operation::Union, 0.0, &report);
                    const double after = report.failure.empty() ? vol_of(cand) : volume;
                    if (report.failure.empty() && (cut ? after < volume : after > volume)) {
                        result = std::move(cand);
                        volume = after;
                    } else {
                        for (size_t gi : g)
                            apply_one(steps[gi].first, cut);
                    }
                }
                s0 = s1;
                continue;
            }
        }
        for (size_t i = s0; i < s1; ++i)
            apply_one(steps[i].first, cut);
        s0 = s1;
    }
    brep_make::checked(result, what);
    return result;
}

}
