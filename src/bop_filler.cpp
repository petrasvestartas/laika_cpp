#include "bop_filler_internal.h"
#include "intersection_analytic.h"
#include <iterator>
#include <numbers>

namespace laika_cpp::bop::detail {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Boxes
// ═══════════════════════════════════════════════════════════════════════════
/// Return the first and last polynomial span of a knot vector that a range runs over.
std::array<int, 2> spans_over(
    const std::vector<double>& knots,
    int order,
    int count,
    double a,
    double b
) {

    const int spans = count - order;
    std::array<int, 2> found{spans, spans};

    for (int m = 0; m < spans; ++m)
        if (knots[m + order - 1] > a) {
            found[0] = m;
            break;
        }

    found[1] = found[0];

    for (int m = spans; m >= found[0]; --m)
        if (knots[m + order - 2] < b) {
            found[1] = m;
            break;
        }

    return found;
}

/// Return the box of an arc of a circle or an ellipse.
Box conic_box(
    const Curve& c,
    double lo,
    double hi,
    double grow
) {

    Box box;
    box.add(c.point_at(lo), grow);
    box.add(c.point_at(hi), grow);
    const double a = c.radius();
    double b = a;

    if (c.kind() == Curve::Kind::Ellipse)
        b = c.minor();

    const Vector cx = c.x();
    const Vector cy = c.y();

    for (int k = 0; k < 3; ++k) {
        const double ax = a * cx[k];
        const double by = b * cy[k];

        if (std::hypot(ax, by) <= 1e-15)
            continue;

        const double th = std::atan2(by, ax);

        for (double cand : {th, th + Tolerance::PI}) {
            const double s = lo +
                std::fmod(std::fmod(cand - lo, Tolerance::TWO_PI) + Tolerance::TWO_PI,
                    Tolerance::TWO_PI);

            if (s <= hi)
                box.add(c.point_at(s), grow);
        }
    }

    return box;
}

/// Find the box of a curve's control points over a range, false for a weight not positive.
bool span_box(
    const NurbsCurve& c,
    double lo,
    double hi,
    double grow,
    Box& box
) {

    const std::pair<double, double> domain = c.domain();
    const int order = c.order();
    const int count = c.cv_count();

    if (count < order || order < 2)
        return false;

    const double a = std::max(domain.first, lo);
    const double b = std::min(domain.second, hi);
    std::array<int, 2> spans{0, count - order};

    if (b > a)
        spans = spans_over(
            c.m_nurbsknot,
            order,
            count,
            a,
            b
        );

    for (int i = spans[0]; i <= spans[1] + order - 1; ++i) {
        if (!(c.weight(i) > 0.0))
            return false;

        box.add(c.get_cv(i), grow);
    }

    return true;
}

/// Find a freeform surface's range over a face's box, a little wider, false where it is whole.
bool cut_range(
    const NurbsSurface& s,
    const Region& region,
    int d,
    std::array<double, 2>& range
) {

    const std::pair<double, double> domain = s.domain(d);
    const double lo = domain.first;
    const double hi = domain.second;
    const double pad = 0.02 * (region.hi[d] - region.lo[d]) + 1e-9 * (hi - lo);
    const double a = std::max(lo, region.lo[d] - pad);
    const double b = std::min(hi, region.hi[d] + pad);

    if (region.loops.empty() || region.lo[d] < lo - pad || region.hi[d] > hi + pad)
        return false;

    if (b - a >= (1 - 1e-9) * (hi - lo) || b <= a)
        return false;

    range = {a, b};

    return true;
}

/// Return an elementary surface's range over a face's box, a little wider, at most a turn.
std::array<double, 2> elementary_range(const Surface& s, const Region& region, int d) {

    const double pad = 0.02 * (region.hi[d] - region.lo[d]);
    const double period = s.period(d);
    double a = region.lo[d] - pad;
    double b = region.hi[d] + pad;

    if (period > 0.0 && b - a >= period) {
        a = region.lo[d];
        b = a + period;
    }

    if (s.kind() == Surface::Kind::Sphere && d == 1) {
        a = std::max(a, -Tolerance::HALF_PI);
        b = std::min(b, Tolerance::HALF_PI);
    }

    return {a, b};
}

/// Find the box of a freeform face from its control points, false where a weight is not positive.
bool nurbs_face_box(
    const Surface& form,
    const Region& region,
    double grow,
    Box& out
) {

    if (form.kind() != Surface::Kind::Nurbs)
        return false;

    const NurbsSurface& s = form.nurbs();

    if (!s.is_valid())
        return false;

    std::array<int, 2> first{0, 0};
    std::array<int, 2> last{s.cv_count(0) - 1, s.cv_count(1) - 1};

    for (int d = 0; d < 2; ++d) {
        std::array<double, 2> range;

        if (!cut_range(
            s,
            region,
            d,
            range
        ))
            continue;

        const std::array<int, 2> spans = spans_over(
            s.m_nurbsknot[d],
            s.order(d),
            s.cv_count(d),
            range[0],
            range[1]
        );
        first[d] = spans[0];
        last[d] = spans[1] + s.order(d) - 1;
    }

    Box box;

    for (int i = first[0]; i <= last[0]; ++i)
        for (int j = first[1]; j <= last[1]; ++j) {
            if (!(s.weight(i, j) > 0.0))
                return false;

            box.add(s.get_cv(i, j), grow);
        }

    out = box;

    return true;
}

/// Find the box of a face on an elementary surface, false where it has no bounds.
bool analytic_face_box(
    const Surface& s,
    const Region& r,
    double grow,
    Box& out
) {

    if (r.loops.empty())
        return false;

    const std::array<double, 2> u = elementary_range(s, r, 0);
    const std::array<double, 2> v = elementary_range(s, r, 1);

    return analytic_surface_box(
        s,
        {u[0], u[1], v[0], v[1]},
        grow,
        out
    );
}

/// Return the length of a box's diagonal.
double diagonal(const Box& box) {

    const Point low(box.lo[0], box.lo[1], box.lo[2]);

    return low.distance(Point(box.hi[0], box.hi[1], box.hi[2]));
}

// ═══════════════════════════════════════════════════════════════════════════
// Reading an operand
// ═══════════════════════════════════════════════════════════════════════════
/// Return the faces of a solid's shells in order, each once.
std::vector<int> active_faces(const BRep& brep) {

    std::vector<int> result;

    for (const BRepSolid& solid : brep.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces)
                result.push_back(face.index);

    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    return result;
}

/// Reads one operand into the data structure.
struct OperandReader {
    Filler& filler; // Filler to read into.
    DS& ds; // Its data structure.
    int o; // Which operand this is.
    const BRep& brep; // The operand.
    std::vector<bool> used_e{}; // Edges that bound a face.
    std::vector<bool> used_v{}; // Vertices of those edges.

    /// Add the vertices.
    void add_vertices() {

        ds.vertex_offset[o] = static_cast<int>(ds.vertices.size());

        for (int i = 0; i < brep.vertex_count(); ++i) {
            const BRepVertex& v = brep.m_vertices[i];
            const double held = std::max(v.tolerance, confusion);
            ds.vertices.push_back({v.point, held, o, i, -1, 0.0, false});
        }
    }

    /// Give an edge its range and, where the file trims it, its piece of the curve.
    void read_range(int i, Edge& edge) const {

        const BRepEdge& e = brep.m_edges[i];
        std::pair<double, double> range;

        if (e.degenerated)
            range = brep.pcurve_range(e.pcurves.at(0));
        else
            range = brep.edge_range(i);

        edge.t0 = range.first;
        edge.t1 = range.second;

        if (e.degenerated || !(e.range[0] < e.range[1]))
            return;

        if (brep.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Nurbs)
            edge.piece = std::make_shared<const Curve>(Curve(brep.edge_nurbs(i)));
        else
            edge.piece = std::make_shared<const Curve>(brep.edge_curve(i));
    }

    /// Add the edges.
    void add_edges() {

        ds.edge_offset[o] = static_cast<int>(ds.edges.size());
        const int offset = ds.vertex_offset[o];

        for (int i = 0; i < brep.edge_count(); ++i) {
            const BRepEdge& e = brep.m_edges[i];
            Edge edge;
            edge.operand = o;
            edge.local = i;
            edge.tolerance = std::max(e.tolerance, confusion);
            edge.degenerated = e.degenerated;
            read_range(i, edge);
            edge.paves = {{offset + e.start_vertex, edge.t0}, {offset + e.end_vertex, edge.t1}};
            ds.edges.push_back(std::move(edge));
        }
    }

    /// Add the faces.
    void add_faces() {

        ds.face_offset[o] = static_cast<int>(ds.faces.size());

        for (int i = 0; i < brep.face_count(); ++i) {
            Face& face = ds.faces.emplace_back();
            face.operand = o;
            face.local = i;
            face.tolerance = std::max(brep.m_faces[i].tolerance, confusion);
        }
    }

    /// Give a face its edges, which grow to cover how far they run off it.
    void bound_face(int f, Face& face) {
        for (const BRepRef& wire : brep.m_faces[f].wires)
            for (const BRepRef& use : brep.wire_edges(wire)) {
                const int e = ds.edge_offset[o] + use.index;

                if (!holds_index(face.edges, e))
                    face.edges.push_back(e);
                else if (!holds_index(face.seams, e))
                    face.seams.push_back(e);

                double& tolerance = ds.edges[e].tolerance;
                tolerance = std::max({tolerance, face.tolerance, Filler::deviation(brep, use, f)});
                used_e[use.index] = true;
            }
    }

    /// Give the used faces their bounds and boxes.
    void read_faces() {

        used_e.assign(brep.edge_count(), false);
        filler.act_f[o] = active_faces(brep);

        for (int f : filler.act_f[o]) {
            Face& face = ds.faces[ds.face_offset[o] + f];
            bound_face(f, face);
            face.region = face_region(brep, f, face.tolerance);
            double grow = face.tolerance;

            for (int e : face.edges)
                grow = std::max(grow, ds.edges[e].tolerance);

            const Surface& surface = ds.surface_of(face);

            if (analytic_face_box(
                surface,
                face.region,
                grow,
                face.box
            ) ||
                nurbs_face_box(
                    surface,
                    face.region,
                    grow,
                    face.box
                ))
                continue;

            face.patch = patch(surface, face.region);
            face.box = surface_box(face.patch, grow);
        }
    }

    /// Give the used edges their boxes and list them and their vertices.
    void read_edges() {

        used_v.assign(brep.vertex_count(), false);

        for (int i = 0; i < brep.edge_count(); ++i) {
            if (!used_e[i])
                continue;

            const int e = ds.edge_offset[o] + i;
            filler.act_e[o].push_back(e);
            Edge& edge = ds.edges[e];

            for (const Pave& p : edge.paves) {
                Vertex& vertex = ds.vertices[p.vertex];
                used_v[vertex.local] = true;
                vertex.tolerance = std::max(vertex.tolerance, edge.tolerance);
            }

            if (!edge.degenerated)
                edge.box = curve_box(
                    ds.curve_of(edge),
                    edge.t0,
                    edge.t1,
                    edge.tolerance
                );
        }

        for (int i = 0; i < brep.vertex_count(); ++i)
            if (used_v[i])
                filler.act_v[o].push_back(ds.vertex_offset[o] + i);
    }

    /// Build the box trees over the used edges and faces.
    void build_trees() {

        std::vector<FlatBvh::Item> edges;
        edges.reserve(filler.act_e[o].size());

        for (int e : filler.act_e[o])
            if (!ds.edges[e].degenerated)
                edges.push_back({ds.edges[e].box.lo, ds.edges[e].box.hi, e});

        filler.e_bvh[o].build(std::move(edges));
        std::vector<FlatBvh::Item> faces;
        faces.reserve(filler.act_f[o].size());

        for (int f : filler.act_f[o]) {
            const Face& face = ds.faces[ds.face_offset[o] + f];
            faces.push_back({face.box.lo, face.box.hi, f});
        }

        filler.f_bvh[o].build(std::move(faces));
    }
};

}

Box curve_box(const NurbsCurve& c, double grow) {

    Box box;

    for (int i = 0; i < c.cv_count(); ++i)
        box.add(c.get_cv(i), grow);

    return box;
}

Box curve_box(
    const Curve& c,
    double t0,
    double t1,
    double grow
) {

    const double lo = std::min(t0, t1);
    const double hi = std::max(t0, t1);
    const Curve::Kind kind = c.kind();
    Box box;

    if (kind == Curve::Kind::Line) {
        box.add(c.point_at(lo), grow);
        box.add(c.point_at(hi), grow);

        return box;
    }

    if (kind == Curve::Kind::Circle || kind == Curve::Kind::Ellipse)
        return conic_box(
            c,
            lo,
            hi,
            grow
        );

    if (kind == Curve::Kind::Nurbs) {
        if (span_box(
            c.nurbs(),
            lo,
            hi,
            grow,
            box
        ))
            return box;

        return curve_box(c.nurbs(), grow);
    }

    Curve piece = c;

    if (hi > lo && piece.set_domain(lo, hi))
        return curve_box(piece.nurbs(), grow);

    return curve_box(c.nurbs(), grow);
}

Box surface_box(const NurbsSurface& s, double grow) {

    Box box;

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            box.add(s.get_cv(i, j), grow);

    return box;
}

NurbsSurface patch(const Surface& form, const Region& region) {

    if (form.kind() != Surface::Kind::Nurbs) {
        Surface cut = form;

        for (int d = 0; d < 2 && !region.loops.empty(); ++d) {
            const std::array<double, 2> range = elementary_range(form, region, d);
            cut.set_domain(d, range[0], range[1]);
        }

        return cut.nurbs().bare();
    }

    const NurbsSurface& s = form.nurbs();
    NurbsSurface result = s.bare();

    for (int d = 0; d < 2; ++d) {
        std::array<double, 2> range;

        if (!cut_range(
            s,
            region,
            d,
            range
        ))
            continue;

        NurbsSurface cut;

        if (result.trimmed_bare(d, {range[0], range[1]}, cut))
            result = std::move(cut);
    }

    return result;
}

bool holds_index(const std::vector<int>& list, int index) {
    return std::find(list.begin(), list.end(), index) != list.end();
}

bool earlier(const Pave& a, const Pave& b) {
    return a.t < b.t;
}

Groups::Groups(size_t count) : parent(count) {
    std::iota(parent.begin(), parent.end(), 0);
}

int Groups::root(int v) {

    while (parent[v] != v) {
        parent[v] = parent[parent[v]];
        v = parent[v];
    }

    return v;
}

void Groups::join(int v, int onto) {

    const int target = root(onto);
    parent[root(v)] = target;
}

// ═══════════════════════════════════════════════════════════════════════════
// Tolerances
// ═══════════════════════════════════════════════════════════════════════════
std::vector<double> Filler::snapshot_tolerances() const {

    std::vector<double> out(ds.vertices.size());

    for (size_t i = 0; i < ds.vertices.size(); ++i)
        out[i] = ds.vertices[i].tolerance;

    return out;
}

double Filler::held_tol(const std::vector<double>& held, int v, double fallback) const {

    const int rv = ds.real(v);

    if (static_cast<size_t>(rv) < held.size())
        return held[rv];

    return fallback;
}

double Filler::held_tol(const std::map<int, double>& before, int v) const {

    const auto it = before.find(ds.real(v));

    if (it != before.end())
        return it->second;

    return tol(v);
}

bool Filler::extent_matches(
    const Extent& r,
    int rv,
    int ia,
    int ib,
    int mode
) const {

    if (ds.real(r.vertex) != rv || (mode != 0 && r.kind != mode))
        return false;

    const std::vector<int>& on_a = ds.faces[ia].edges;
    const std::vector<int>& on_b = ds.faces[ib].edges;

    if (r.kind > 1)
        return (r.s2 == ia && holds_index(on_b, r.s1)) || (r.s2 == ib && holds_index(on_a, r.s1));

    if (holds_index(on_a, r.s1) && holds_index(on_b, r.s2))
        return true;

    return holds_index(on_b, r.s1) && holds_index(on_a, r.s2);
}

bool Filler::avoids_extension(int rv, bool grown_only) const {

    for (const std::pair<int, bool>& avoided : avoid_extension)
        if (ds.real(avoided.first) == rv && (!grown_only || avoided.second))
            return true;

    return false;
}

bool Filler::extent_covers(
    int v,
    int ia,
    int ib,
    int mode,
    const Point& q,
    double ctol,
    double current_tol
) const {

    const int rv = ds.real(v);
    const Point& centre = at(rv);
    const double base_tol = held_tol(ff_held, rv, current_tol);
    const double d = centre.distance(q);

    if (d <= 2.0 * (current_tol + ctol + ds.fuzzy))
        return true;

    if (mode != 0 && avoids_extension(rv, false))
        return false;

    for (const Extent& r : extents) {
        if (!extent_matches(
            r,
            rv,
            ia,
            ib,
            mode
        ))
            continue;

        double reach = r.reach;

        if (!r.ends.empty()) {
            const Vector to = q - centre;
            const bool second = to.dot(r.ends[1] - centre) > to.dot(r.ends[0] - centre);
            reach = centre.distance(r.ends[second]);
        }

        if (d <= 2.0 * (std::max(base_tol, reach) + ctol + ds.fuzzy) &&
            beside_part(
                r,
                ia,
                ib,
                q,
                base_tol + ctol + ds.fuzzy
            ))
            return true;
    }

    return false;
}

Vector Filler::normal_near(int face, const Point& q) const {

    const Surface& surface = ds.surface_of(ds.faces[face]);
    const std::pair<double, double> uv = surface.closest_parameters(q);

    return surface.normal_at(uv.first, uv.second).normalized();
}

bool Filler::beside_part(
    const Extent& r,
    int ia,
    int ib,
    const Point& q,
    double held
) const {

    constexpr double shallow = 0.01; // Least sine of the angle at which faces plainly cross.
    double aside = nearest(ds.edges[r.s1], q).distance(q);

    if (r.kind == 1)
        aside = std::min(aside, nearest(ds.edges[r.s2], q).distance(q));

    if (aside <= std::max(2.0 * held, 0.25 * r.reach))
        return true;

    const Vector turn = normal_near(ia, q).cross(normal_near(ib, q));

    return turn.magnitude() >= shallow;
}

double Filler::extended_reach(
    int v,
    int ia,
    int ib,
    int mode
) const {

    const int rv = ds.real(v);

    if (mode != 0 && avoids_extension(rv, mode == 3))
        return 0.0;

    double out = 0.0;

    for (const Extent& r : extents)
        if (extent_matches(
            r,
            rv,
            ia,
            ib,
            mode
        ))
            out = std::max(out, r.reach);

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Forms
// ═══════════════════════════════════════════════════════════════════════════
const Curve& Filler::form(int e) {

    const Curve& c = ds.curve_of(ds.edges[e]);

    if (c.kind() != Curve::Kind::Nurbs)
        return c;

    const auto found = edge_forms.find(e);

    if (found != edge_forms.end())
        return found->second;

    edge_forms[e] = Curve::recognized(c.nurbs());

    return edge_forms[e];
}

const Surface& Filler::form(const Face& f, int id) {

    const Surface& surface = ds.surface_of(f);

    if (surface.kind() != Surface::Kind::Nurbs)
        return surface;

    const auto found = face_forms.find(id);

    if (found != face_forms.end())
        return found->second;

    const NurbsSurface& s = surface.nurbs();
    face_forms[id] = Surface::recognized(s, 1e-10 * diagonal(surface_box(s, 0.0)));

    return face_forms[id];
}

Point Filler::nearest(const Edge& e, const Point& p) const {

    const Curve& c = ds.curve_of(e);

    return c.point_at(parameter(
        c,
        p,
        e.t0,
        e.t1
    ));
}

namespace {

/// Return the shares of a range where a curve is likeliest to stray from what it was fitted to.
std::vector<double> stray_places(const Curve& c, double t0, double t1) {

    std::vector<double> places;

    for (int i = 1; i < 8; ++i)
        places.push_back(i / 8.0);

    if (c.kind() != Curve::Kind::Nurbs || !(t1 > t0))
        return places;

    const int count = c.nurbs().degree() + 1;
    double from = t0;

    for (double knot : c.nurbs().get_span_vector()) {
        const double to = std::min(knot, t1);

        if (!(to > from))
            continue;

        for (int k = 0; k < count; ++k) {
            const double turn = std::cos(std::numbers::pi * (k + 0.5) / count);
            const double t = 0.5 * (from + to) - 0.5 * (to - from) * turn;
            places.push_back((t - t0) / (t1 - t0));
        }

        from = to;
    }

    return places;
}

}

double Filler::deviation(const BRep& brep, const BRepRef& use, int face) {

    const BRepEdge& e = brep.m_edges[use.index];

    if (e.degenerated || e.curve_3d_index < 0)
        return 0.0;

    const int surface = brep.m_faces[face].surface_index;
    const BRepCurveOnSurface* pc = brep.find_pcurve(use.index, surface);

    if (!pc || pc->curve_2d_index < 0)
        return 0.0;

    const Curve& c = brep.m_curves_3d[e.curve_3d_index];
    const Curve2d& p = brep.m_curves_2d[pc->index_for(use.orientation)];
    const Surface& s = brep.m_surfaces[surface];
    const std::pair<double, double> c_range = brep.edge_range(use.index);
    const double c0 = c_range.first;
    const double c1 = c_range.second;
    const std::pair<double, double> p_range = brep.pcurve_range(
        *pc,
        pc->use_second(use.orientation)
    );
    const double p0 = p_range.first;
    const double p1 = p_range.second;

    if (c.kind() == Curve::Kind::Line && p.kind() == Curve::Kind::Line &&
        s.kind() == Surface::Kind::Plane) {
        const Point q = c.point_at(0.5 * (c0 + c1));
        const Point uv = p.point_at(0.5 * (p0 + p1));
        const double d = s.point_at(uv[0], uv[1]).distance(q);

        if (d > confusion)
            return std::min(d, s.distance(q));

        return d;
    }

    double worst = 0.0;

    for (double f : stray_places(c, c0, c1)) {
        const Point q = c.point_at(c0 + f * (c1 - c0));
        const Point uv = p.point_at(p0 + f * (p1 - p0));
        double d = s.point_at(uv[0], uv[1]).distance(q);

        if (d > std::max(worst, confusion))
            d = std::min(d, s.closest_point(q).distance(q));

        worst = std::max(worst, d);
    }

    return worst;
}

// ═══════════════════════════════════════════════════════════════════════════
// Vertices and paves
// ═══════════════════════════════════════════════════════════════════════════
void Filler::init(const BRep& a, const BRep& b) {

    ds.operands = {&a, &b};

    for (int o = 0; o < 2; ++o) {
        OperandReader reader{*this, ds, o, ds.brep(o)};
        reader.add_vertices();
        reader.add_edges();
        reader.add_faces();
        reader.read_faces();
        reader.read_edges();
        reader.build_trees();
    }
}

std::vector<int> Filler::real_vertices(int o) const {

    std::vector<int> result;

    for (int v : act_v[o])
        result.push_back(ds.real(v));

    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    return result;
}

bool Filler::has_pave(int e, int v) const {

    for (const Pave& p : ds.edges[e].paves)
        if (ds.real(p.vertex) == ds.real(v))
            return true;

    return false;
}

void Filler::add_pave(int e, int v, double t) {

    Edge& edge = ds.edges[e];

    if (!has_pave(e, v))
        edge.paves.push_back({v, std::clamp(t, edge.t0, edge.t1)});
}

void Filler::grow(int v, double tolerance) {

    Vertex& vertex = ds.vertices[ds.real(v)];
    vertex.tolerance = std::max(vertex.tolerance, tolerance);
}

int Filler::find_vertex(
    const std::vector<int>& candidates,
    const Point& p,
    double tolerance
) const {

    int best = -1;
    double closest = 1e300;

    for (int v : candidates) {
        const double d = at(v).distance(p);

        if (d <= tol(v) + tolerance + ds.fuzzy && d < closest) {
            closest = d;
            best = ds.real(v);
        }
    }

    return best;
}

int Filler::index_of(const Face& f) const {
    return static_cast<int>(&f - ds.faces.data());
}

std::vector<int> Filler::face_vertices(const Face& f) const {
    return ds.face_vertices(index_of(f));
}

std::vector<int> Filler::edge_vertices(int e) const {

    std::vector<int> result;

    for (const Pave& p : ds.edges[e].paves)
        result.push_back(ds.real(p.vertex));

    return result;
}

std::vector<int> Filler::pair_vertices(int ea, int eb) const {

    std::vector<int> result = edge_vertices(ea);
    const std::vector<int> more = edge_vertices(eb);
    result.insert(result.end(), more.begin(), more.end());

    return result;
}

double Filler::probe(const Curve& c, const Edge& edge, double tolerance) {

    const Point start = c.point_at(edge.t0);
    const double length = start.distance(c.point_at(edge.t1)) +
        start.distance(c.point_at(0.5 * (edge.t0 + edge.t1)));

    return (edge.t1 - edge.t0) * std::max(1e-2, 4.0 * tolerance / std::max(length, 1e-300));
}

double Filler::extent(const Curve& c, const Edge& edge) {

    const Point mid = c.point_at(0.5 * (edge.t0 + edge.t1));

    return c.point_at(edge.t0).distance(mid) + mid.distance(c.point_at(edge.t1));
}

double Filler::beside(const Edge& edge) {
    return diagonal(edge.box) / 200000.0;
}

std::vector<double> Filler::spans(const Curve& c, const Edge& edge) {

    std::vector<double> stops{edge.t0};

    if (c.kind() == Curve::Kind::Nurbs)
        for (double t : c.nurbs().get_span_vector())
            if (t > edge.t0 && t < edge.t1)
                stops.push_back(t);

    stops.push_back(edge.t1);

    return stops;
}

bool Filler::parted(const std::vector<double>& knots, double a, double b) {

    for (double k : knots) {
        const double near = std::min(std::abs(k - a), std::abs(k - b));

        if (std::min(a, b) < k && k < std::max(a, b) &&
            near > 1e-6 * (knots.back() - knots.front()))
            return true;
    }

    return false;
}

double Filler::off_face(
    int e,
    const Surface& s,
    const Point& q,
    double tolerance
) const {

    const double d = s.closest_point(q).distance(q);

    if (!(d > tolerance && d <= 100.0 * tolerance))
        return d;

    double own = 0.0;

    for (const Face& g : ds.faces)
        if (holds_index(g.edges, e))
            own = std::max(own, ds.surface_of(g).closest_point(q).distance(q));

    return d - own;
}

std::vector<double> Filler::places_within(const Curve& c, const std::array<double, 2>& part) {

    std::vector<double> places;

    if (c.kind() == Curve::Kind::Nurbs) {
        const std::vector<double> knots = c.nurbs().get_span_vector();

        for (size_t k = 0; k + 1 < knots.size(); ++k)
            for (double t : {knots[k], 0.5 * (knots[k] + knots[k + 1])})
                if (t > part[0] && t < part[1])
                    places.push_back(t);
    }

    places.push_back(part[1]);

    return places;
}

double Filler::reach_of(const Curve& c, double t, const std::array<double, 2>& part) {

    const Point p = c.point_at(t);

    return std::max(p.distance(c.point_at(part[0])), p.distance(c.point_at(part[1])));
}

FlatBvh Filler::vertex_tree(const std::vector<int>& vertices) const {

    std::vector<FlatBvh::Item> items;
    items.reserve(vertices.size());

    for (int v : vertices) {
        Box box;
        box.add(at(v), tol(v));
        items.push_back({box.lo, box.hi, v});
    }

    FlatBvh tree;
    tree.build(std::move(items));

    return tree;
}

void Filler::merge_groups(
    const std::vector<int>& first,
    const std::vector<int>& second,
    Groups& joined
) {

    std::map<int, std::vector<int>> groups;

    for (const std::vector<int>* list : {&first, &second})
        for (int v : *list)
            groups[joined.root(v)].push_back(v);

    for (const std::pair<const int, std::vector<int>>& entry : groups)
        if (entry.second.size() > 1)
            ds.merge(entry.second);
}

namespace {

/// A test that lets any two vertices be one.
struct Any {

    /// Return true for every pair.
    bool operator()(int, int) const {
        return true;
    }
};

}

void Filler::perform_vv() {
    fuse(
        act_v[0],
        act_v[1],
        ds.fuzzy,
        Any{}
    );
}

void Filler::perform_ve() {

    std::vector<int> hits;

    for (int o = 0; o < 2; ++o)
        for (int v : real_vertices(o)) {
            Box box;
            box.add(at(v), tol(v));
            hits.clear();
            e_bvh[1 - o].query_box(
                box.lo,
                box.hi,
                ds.fuzzy,
                Collect{hits}
            );
            std::sort(hits.begin(), hits.end());

            for (int e : hits) {
                const Edge& edge = ds.edges[e];
                Box ball;
                ball.add(at(v), tol(v));

                if (edge.degenerated || !ball.overlaps(edge.box, ds.fuzzy) || has_pave(e, v))
                    continue;

                const Curve& c = ds.curve_of(edge);
                const double t = parameter(
                    c,
                    at(v),
                    edge.t0,
                    edge.t1
                );
                const double d = c.point_at(t).distance(at(v));

                if (d > tol(v) + edge.tolerance + ds.fuzzy)
                    continue;

                grow(v, d + edge.tolerance);
                add_pave(e, v, t);
            }
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// Common parts of edges
// ═══════════════════════════════════════════════════════════════════════════
std::vector<Pave> Filler::ordered(const Edge& e) {

    std::vector<Pave> paves(e.paves.begin() + 2, e.paves.end());
    std::sort(paves.begin(), paves.end(), earlier);
    paves.insert(paves.begin(), e.paves[0]);
    paves.push_back(e.paves[1]);

    return paves;
}

bool Filler::mostly_on(const PaveBlock& a, const PaveBlock& b, double tolerance) const {

    int count = 0;
    double worst = 0.0;

    for (int i = 0; i < 24 && worst <= 100.0 * tolerance; ++i) {
        const double off = ds.off_block(b, ds.block_point(a, i / 23.0));

        if (off < tolerance)
            ++count;

        worst = std::max(worst, off);
    }

    return count > 12 && worst <= 100.0 * tolerance;
}

bool Filler::held(int e, int g, double t) const {

    const auto found = lying.find({e, g});

    if (found == lying.end())
        return false;

    for (const std::array<double, 2>& part : found->second)
        if (t > part[0] && t < part[1])
            return true;

    return false;
}

std::vector<std::array<double, 2>> Filler::merged(std::vector<std::array<double, 2>> parts) {

    std::sort(parts.begin(), parts.end());
    std::vector<std::array<double, 2>> result;

    for (const std::array<double, 2>& part : parts)
        if (!result.empty() && part[0] <= result.back()[1])
            result.back()[1] = std::max(result.back()[1], part[1]);
        else
            result.push_back(part);

    return result;
}

bool Filler::line_on_line(int ea, int eb, double tolerance) {

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];
    const Curve& ca = ds.curve_of(a);
    const Point middle = ds.curve_of(b).point_at(0.5 * (b.t0 + b.t1));
    const Point p1 = ca.point_at(a.t0);
    const Point p2 = ca.point_at(a.t1);
    const Vector along = form(eb).x().normalized();

    return (p1 - middle).cross(along).magnitude() <= tolerance &&
        (p2 - middle).cross(along).magnitude() <= tolerance;
}

bool Filler::line_part(
    int ea,
    int eb,
    double tolerance,
    std::array<double, 2>& part
) {

    if (!line_on_line(ea, eb, tolerance))
        return false;

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];
    const Curve& ca = ds.curve_of(a);
    const Curve& cb = ds.curve_of(b);
    const Point p1 = ca.point_at(a.t0);
    const Point p2 = ca.point_at(a.t1);
    const Point origin = cb.point_at(b.t0);
    const Vector va = p2 - p1;
    const Vector db = cb.point_at(b.t1) - origin;
    const double la = va.magnitude();
    const double lb = db.magnitude();

    if (!(la > 0.0 && lb > 0.0))
        return false;

    const Vector ub = db * (1.0 / lb);
    double s1 = (p1 - origin).dot(ub);
    double s2 = (p2 - origin).dot(ub);
    const bool reversed = s1 > s2;

    if (reversed)
        std::swap(s1, s2);

    if (s2 < 0.0 || s1 > lb)
        return false;

    const double c1 = std::max(0.0, s1);
    const double c2 = std::min(lb, s2);
    double f1 = (c1 - s1) / la;
    double f2 = (c2 - s1) / la;

    if (reversed) {
        f1 = (s2 - c2) / la;
        f2 = (s2 - c1) / la;
    }

    part[0] = a.t0 + std::clamp(f1, 0.0, 1.0) * (a.t1 - a.t0);
    part[1] = a.t0 + std::clamp(f2, 0.0, 1.0) * (a.t1 - a.t0);

    return part[1] - part[0] > 2.0 * probe(ca, a, tolerance);
}

namespace {

/// Distance of a point off an edge.
struct OffEdge {
    const Filler& filler; // Filler that holds the edge.
    const Edge& edge; // The edge.

    /// Return the distance of a point.
    double operator()(const Point& q) const {
        return filler.nearest(edge, q).distance(q);
    }
};

/// Samples of an edge that tell where it runs along another rather than across it.
struct AlongEdge {
    const Curve& ca; // Curve of the edge.
    const Edge& a; // The edge.
    const Curve& cb; // Curve of the other edge.
    const Edge& b; // The other edge.
    double tolerance; // Distance the two may lie apart.
    std::array<int, 9> known{
        -1,
        -1,
        -1,
        -1,
        -1,
        -1,
        -1,
        -1,
        -1
    }; // Answer for each eighth, -1 where not asked yet.

    /// Return the parameter at an eighth of the edge.
    double at(int i) const {
        return a.t0 + (a.t1 - a.t0) * i / 8;
    }

    /// Return whether the edge runs along the other at an eighth.
    bool runs_along(int i) const {

        const Point q = ca.point_at(at(i));
        const double tb = parameter(
            cb,
            q,
            b.t0,
            b.t1
        );
        Vector da = ca.tangent_at(at(i));
        Vector db = cb.tangent_at(tb);
        da.normalize_self();
        db.normalize_self();

        return cb.point_at(tb).distance(q) <= tolerance && da.cross(db).magnitude() <= 0.05;
    }

    /// Return the same, worked out once.
    bool within(int i) {

        if (known[i] < 0)
            known[i] = runs_along(i);

        return known[i] > 0;
    }

    /// Return the middle of three eighths in a row that run along the other edge, -1 for none.
    int find() {

        for (int i : {4, 2, 6}) {
            if (!within(i))
                continue;

            for (int j = std::max(i - 1, 1); j <= std::min(i + 1, 7); ++j)
                if (within(j - 1) && within(j) && within(j + 1))
                    return j;
        }

        return -1;
    }
};

}

bool Filler::coincident_part(
    int ea,
    int eb,
    double tolerance,
    std::array<double, 2>& part
) {

    if (form(ea).kind() == Curve::Kind::Line && form(eb).kind() == Curve::Kind::Line)
        return line_part(
            ea,
            eb,
            tolerance,
            part
        );

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];
    const Curve& ca = ds.curve_of(a);
    AlongEdge samples{ca, a, ds.curve_of(b), b, tolerance};
    const int middle = samples.find();

    if (middle < 0)
        return false;

    part = common_part(
        ca,
        a,
        samples.at(middle),
        tolerance,
        OffEdge{*this, b}
    );

    return part[1] - part[0] > 2.0 * probe(ca, a, tolerance);
}

namespace {

/// The next end of either edge past an end of their common part.
struct NextEnd {
    double t; // Parameter on the first edge.
    int vertex; // Vertex that stands there.
    int edge; // Edge the vertex does not end.
};

/// Return the next end of either edge past one end of a part of the first.
NextEnd next_end(
    const Filler& filler,
    int ex,
    int ey,
    int side,
    const std::array<double, 2>& part
) {

    const Edge& x = filler.ds.edges[ex];
    const Edge& y = filler.ds.edges[ey];
    const Curve& c = filler.ds.curve_of(x);
    double to;

    if (side)
        to = x.t1;
    else
        to = x.t0;

    NextEnd next{to, x.paves[side].vertex, ey};

    for (int w : {y.paves[0].vertex, y.paves[1].vertex}) {
        const double t = parameter(
            c,
            filler.at(w),
            x.t0,
            x.t1
        );
        bool sooner = t < part[0] && t > to;

        if (side)
            sooner = t > part[1] && t < to;

        if (sooner) {
            to = t;
            next = {t, w, ex};
        }
    }

    return next;
}

}

bool Filler::carry_end(
    int ex,
    int ey,
    double tolerance,
    int side,
    std::array<double, 2>& part
) {

    const Edge& x = ds.edges[ex];
    const Edge& y = ds.edges[ey];
    const Curve& c = ds.curve_of(x);
    const NextEnd next = next_end(
        *this,
        ex,
        ey,
        side,
        part
    );
    const double to = next.t;
    const int v = next.vertex;
    const int onto = next.edge;
    const Edge& other = ds.edges[onto];
    const double apart = std::min(
        at(v).distance(at(other.paves[0].vertex)),
        at(v).distance(at(other.paves[1].vertex))
    );

    if (!has_pave(onto, v) && !(apart > 2.0 * tolerance))
        return false;

    for (int k = 1; k <= 24; ++k) {
        const Point p = c.point_at(part[side] + (to - part[side]) * k / 24);

        if (!(nearest(y, p).distance(p) <= 1.2 * tolerance))
            return false;
    }

    part[side] = to;
    const Curve& carrier = ds.curve_of(other);
    const double t = parameter(
        carrier,
        at(v),
        other.t0,
        other.t1
    );

    if (!has_pave(onto, v))
        grow(v, carrier.point_at(t).distance(at(v)) + other.tolerance);

    add_pave(onto, v, t);

    return ds.real(y.paves[0].vertex) == ds.real(y.paves[1].vertex);
}

void Filler::carry_on(
    int ex,
    int ey,
    double tolerance,
    std::array<double, 2>& part
) {

    const std::array<double, 2> ends{ds.edges[ex].t0, ds.edges[ex].t1};

    for (int side = 0; side < 2; ++side) {
        bool on = true;

        while (on && part[side] != ends[side])
            on = carry_end(
                ex,
                ey,
                tolerance,
                side,
                part
            );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Edges against edges
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return the middle of two points.
Point halfway(const Point& a, const Point& b) {
    return Point((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2);
}

/// Return the parameter where a gap is least in a range, found by thirds.
template <class Gap>
double least_place(
    const Gap& gap,
    double lo,
    double hi,
    int rounds
) {

    for (int k = 0; k < rounds; ++k) {
        const double m1 = lo + (hi - lo) / 3;
        const double m2 = hi - (hi - lo) / 3;

        if (gap(m1) < gap(m2))
            hi = m2;
        else
            lo = m1;
    }

    return 0.5 * (lo + hi);
}

/// Distance of an edge at a parameter off another edge.
struct EdgeGap {
    const Curve& curve; // Curve of the first edge.
    const OffEdge& off; // Distance off the other.

    /// Return the distance at a parameter.
    double operator()(double t) const {
        return off(curve.point_at(t));
    }
};

/// A test whether a pave lies in a stretch that two edges share.
struct InStretch {
    const Filler& filler; // Filler that holds the paves.
    const Curve& curve; // Curve of the first edge.
    const std::array<double, 2>& part; // Range of the stretch on it.
    double tolerance; // Distance the edges may lie apart.

    /// Return whether a pave lies in the stretch or by one of its ends.
    bool operator()(const Pave& pave) const {

        if (pave.t >= part[0] && pave.t <= part[1])
            return true;

        const Point& p = filler.at(pave.vertex);
        const double off = std::min(
            p.distance(curve.point_at(part[0])),
            p.distance(curve.point_at(part[1]))
        );

        return off <= filler.tol(pave.vertex) + tolerance;
    }
};

/// Two edges, one of each operand, that may meet.
struct EdgePair {
    Filler& filler; // Filler to put the paves in.
    DS& ds; // Its data structure.
    int ea; // First edge.
    int eb; // Second edge.
    const Edge& a; // The first edge itself.
    const Edge& b; // The second edge itself.
    double tolerance; // Distance the edges may lie apart.
    std::vector<std::array<double, 2>>
        on{}; // Blocks of the first that lie on blocks of the second.
    std::vector<std::array<double, 2>>
        shared{}; // Ranges of the first that the crossings found common.
    curve_intersection::Result r{}; // Where the edges cross.
    bool need_tolerant = false; // Whether they may come close without crossing.
    int cut = -1; // Edge a common part was found on, 0 or 1, -1 for none.
    std::array<double, 2> part{}; // That part.
    double step = 0.0; // Step past its ends the crossings are looked for from.

    /// Record the blocks between the same two vertices that lie on one another.
    void match_blocks() {

        const std::vector<Pave> pa = Filler::ordered(a);
        const std::vector<Pave> pb = Filler::ordered(b);

        for (size_t i = 1; i < pa.size(); ++i)
            for (size_t j = 1; j < pb.size(); ++j) {
                const PaveBlock first{ea, -1, pa[i - 1], pa[i]};
                const PaveBlock second{eb, -1, pb[j - 1], pb[j]};

                if (filler.key(first) != filler.key(second) ||
                    !filler.mostly_on(first, second, tolerance))
                    continue;

                on.push_back({pa[i - 1].t, pa[i].t});
                filler.lying[{ea, eb}].push_back(on.back());
                filler.lying[{eb, ea}].push_back({pb[j - 1].t, pb[j].t});
            }
    }

    /// Return whether the blocks on one another are all of an edge.
    bool one_edge() const {
        return !on.empty() && (on.size() + 1 >= a.paves.size() || on.size() + 1 >= b.paves.size());
    }

    /// Add the crossings and overlaps of two curves.
    void cross(const Curve& pa, const Curve& pb) {

        const curve_intersection::Result found = curve_intersection::intersect(
            pa.nurbs(),
            pb.nurbs(),
            tolerance
        );

        for (const curve_intersection::Hit& hit : found.points) {
            const double ta = true_parameter(pa, hit.a);
            const double tb = true_parameter(pb, hit.b);
            r.points.push_back({hit.point, ta, tb, hit.tangent});
        }

        for (const curve_intersection::Overlap& overlap : found.overlaps)
            shared.push_back({true_parameter(pa, overlap.a0), true_parameter(pa, overlap.a1)});

        if (!found.complete) {
            r.complete = false;
            r.failure = found.failure;
        }
    }

    /// Return whether the edges run so close beside each other that no search ends.
    bool hopeless() const {

        const double near = Filler::beside(a);

        for (int d = 0; d < 3; ++d) {
            const double inside = std::min(a.box.lo[d] - b.box.lo[d], b.box.hi[d] - a.box.hi[d]);

            if (!(inside > -50000.0 * near))
                return false;
        }

        for (double k : {0.5, 0.3, 0.7, 0.1, 0.9}) {
            const Point p = ds.curve_of(a).point_at(a.t0 + k * (a.t1 - a.t0));

            if (!(filler.nearest(b, p).distance(p) <= near))
                return false;
        }

        return true;
    }

    /// Return the edge the common part was found on.
    const Edge& lying_edge() const {

        if (cut == 1)
            return b;

        return a;
    }

    /// Return the other edge.
    const Edge& other_edge() const {

        if (cut == 1)
            return a;

        return b;
    }

    /// Return the samples of a range, and some beyond it, where the first edge is off the second.
    std::vector<char> samples_off(
        double lo,
        double hi,
        int n,
        int reach
    ) const {

        const Curve& c = ds.curve_of(a);
        std::vector<char> off(n + 2 * reach + 1);

        for (int k = 0; k < static_cast<int>(off.size()); ++k) {
            const double t = lo + (hi - lo) * (k - reach) / n;
            const bool inside = t > a.t0 && t < a.t1;
            off[k] = !inside || OffEdge{filler, b}(c.point_at(t)) > tolerance;
        }

        return off;
    }

    /// Return the runs of a range near which some sample is off the other edge.
    std::vector<std::array<double, 2>> runs_off(double lo, double hi) const {

        constexpr int reach = 10;
        const int n = static_cast<int>(std::ceil((hi - lo) / (0.125 * step)));
        const bool short_step = step * Filler::extent(ds.curve_of(a), a) <
            30.0 * tolerance * (a.t1 - a.t0);

        if (cut || n > 4096 || n < 4 * reach || short_step)
            return {{lo, hi}};

        std::vector<std::array<double, 2>> runs;
        const std::vector<char> off = samples_off(
            lo,
            hi,
            n,
            reach
        );

        for (int k = 0; k <= n; ++k) {
            const std::vector<char>::const_iterator end = off.begin() + k + 2 * reach + 1;

            if (std::find(off.begin() + k, end, 1) == end)
                continue;

            const double t0 = lo + (hi - lo) * std::max(k - 1, 0) / n;
            const double t1 = lo + (hi - lo) * std::min(k + 1, n) / n;

            if (!runs.empty() && t0 <= runs.back()[1])
                runs.back()[1] = t1;
            else
                runs.push_back({t0, t1});
        }

        return runs;
    }

    /// Look for crossings in a range of the edge outside the common part.
    void cross_outside(double lo, double hi) {
        for (const std::array<double, 2>& run : runs_off(lo, hi)) {
            Curve piece = ds.curve_of(lying_edge());

            if (!piece.set_domain(run[0], run[1]))
                continue;

            if (cut)
                cross(ds.curve_of(a), piece);
            else
                cross(piece, ds.curve_of(b));
        }
    }

    /// Return whether both edges have a pave at the end of a common part already.
    bool has_end(int ey, const Point& p) const {

        for (const Pave& pave : lying_edge().paves)
            if (filler.has_pave(ey, pave.vertex) &&
                filler.at(pave.vertex).distance(p) <= filler.tol(pave.vertex) + 2.0 * tolerance)
                return true;

        return false;
    }

    /// Put a vertex on both edges where their common part ends and return its other parameter.
    double end_part(int side) {

        const Edge& x = lying_edge();
        const Edge& y = other_edge();
        int ex;

        if (cut)
            ex = eb;
        else
            ex = ea;

        int ey;

        if (cut)
            ey = ea;
        else
            ey = eb;

        const double tx = part[side];
        const Point px = ds.curve_of(x).point_at(tx);
        const double ty = parameter(
            ds.curve_of(y),
            px,
            y.t0,
            y.t1
        );
        bool within;

        if (side)
            within = tx < x.t1;
        else
            within = tx > x.t0;

        const Point py = ds.curve_of(y).point_at(ty);
        const double d = px.distance(py);

        if (!within || d > tolerance)
            return ty;

        const Point p((px[0] + py[0]) * 0.5, (px[1] + py[1]) * 0.5, (px[2] + py[2]) * 0.5);

        if (has_end(ey, p))
            return ty;

        const double own = std::max(a.tolerance, b.tolerance);
        int v = filler.find_vertex(filler.pair_vertices(ex, ey), p, own + tolerance);

        if (v < 0)
            v = ds.add_vertex(p, own + 0.5 * d);

        filler.add_pave(ex, v, tx);
        filler.add_pave(ey, v, ty);

        return ty;
    }

    /// Record the common part on both edges, in two ranges where it runs over a closed edge's seam.
    void record_part() {

        const Edge& y = other_edge();
        std::pair<int, int> forth(ea, eb);

        if (cut)
            forth = {eb, ea};

        const std::pair<int, int> back(forth.second, forth.first);
        std::array<double, 2> other{};

        for (int side = 0; side < 2; ++side)
            other[side] = end_part(side);

        if (other[0] > other[1])
            std::swap(other[0], other[1]);

        filler.lying[forth].push_back(part);
        const Point middle = ds.curve_of(lying_edge()).point_at(0.5 * (part[0] + part[1]));
        const double mid = parameter(
            ds.curve_of(y),
            middle,
            y.t0,
            y.t1
        );
        const bool closed = ds.real(y.paves[0].vertex) == ds.real(y.paves[1].vertex);

        if (closed && (mid <= other[0] || mid >= other[1])) {
            filler.lying[back].push_back({y.t0, other[0]});
            filler.lying[back].push_back({other[1], y.t1});
        } else if (other[1] > other[0]) {
            filler.lying[back].push_back(other);
        }
    }

    /// Look for a common part of the edges and run it on to their ends.
    void find_part() {

        if (!on.empty())
            return;

        if (filler.coincident_part(
            ea,
            eb,
            tolerance,
            part
        ))
            cut = 0;
        else if (
            filler.coincident_part(
                eb,
                ea,
                tolerance,
                part
            )
        )
            cut = 1;

        if (cut == 0)
            filler.carry_on(
                ea,
                eb,
                tolerance,
                part
            );
        else if (cut == 1)
            filler.carry_on(
                eb,
                ea,
                tolerance,
                part
            );
    }

    /// Look for crossings between the blocks that lie on one another.
    void cross_between() {
        for (size_t k = 0; k <= on.size(); ++k) {
            Curve piece = ds.curve_of(a);
            double lo;

            if (k)
                lo = on[k - 1][1];
            else
                lo = a.t0;

            double hi;

            if (k < on.size())
                hi = on[k][0];
            else
                hi = a.t1;

            if (hi > lo && piece.set_domain(lo, hi))
                cross(piece, ds.curve_of(b));
        }
    }

    /// Look for the crossings outside the parts the edges share.
    void search() {

        if (filler.analytic_ee(
            ea,
            eb,
            tolerance,
            r,
            need_tolerant
        ))
            return;

        find_part();

        if (cut >= 0) {
            const Edge& x = lying_edge();
            step = Filler::probe(ds.curve_of(x), x, tolerance);

            if (part[0] > x.t0)
                cross_outside(x.t0, part[0] + step);

            if (part[1] < x.t1)
                cross_outside(part[1] - step, x.t1);

            record_part();
        } else if (!on.empty()) {
            cross_between();
        } else if (hopeless()) {
            r.complete = false;
            r.failure = "edges run beside each other";
        } else {
            cross(ds.curve_of(a), ds.curve_of(b));
        }
    }

    /// Put vertices where the edges cross and where they come close.
    void put_vertices() {

        const bool searched = r.complete;
        std::vector<Filler::Stretch> stretches;

        if (!searched &&
            filler.follow(
                a,
                b,
                tolerance,
                stretches
            )) {
            r.complete = true;
            r.points.clear();
        }

        if (!r.complete)
            ds.log.push_back("EE incomplete: " + r.failure);

        for (const curve_intersection::Hit& hit : r.points)
            filler.ee_point(
                ea,
                eb,
                hit.a,
                hit.b
            );

        for (const Filler::Stretch& x : stretches)
            put_stretch(x);

        for (const std::array<double, 2>& range : Filler::merged(shared))
            if (range[0] > a.t0 || range[1] < a.t1)
                filler.tolerant_ee(
                    ea,
                    eb,
                    tolerance,
                    &range
                );

        if (!searched || need_tolerant || tolerance > 1e-6)
            filler.tolerant_ee(ea, eb, tolerance);
    }

    /// Put one vertex for a stretch the edges share that is not all of the first.
    void put_stretch(const Filler::Stretch& x) {

        if (!r.complete || !(x.part[0] > a.t0 || x.part[1] < a.t1))
            return;

        if (filler.held(ea, eb, x.a) || filler.held(eb, ea, x.b))
            return;

        const Curve& c = ds.curve_of(a);
        filler.ee_vertex(
            ea,
            eb,
            x.a,
            x.b,
            Filler::reach_of(c, x.a, x.part),
            InStretch{filler, c, x.part, tolerance}
        );
    }

    /// Find where the edges meet and put vertices there.
    void meet() {

        match_blocks();

        if (one_edge())
            return;

        try {
            search();
        } catch (const std::exception& error) {
            ds.log.push_back(std::string("EE ") + error.what());

            return;
        }

        put_vertices();
    }
};

}

template <class Holds>
void Filler::ee_vertex(
    int ea,
    int eb,
    double ta,
    double tb,
    double reach,
    const Holds& holds
) {

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];

    for (const Pave& pave : a.paves)
        if (has_pave(eb, pave.vertex) && holds(pave))
            return;

    const Point pa = ds.curve_of(a).point_at(ta);
    const Point pb = ds.curve_of(b).point_at(tb);
    const Point p = halfway(pa, pb);
    const double own = std::max(a.tolerance, b.tolerance);
    int v = find_vertex(pair_vertices(ea, eb), p, own);

    if (v < 0)
        v = ds.add_vertex(p, own + 0.5 * pa.distance(pb));

    add_pave(ea, v, ta);
    add_pave(eb, v, tb);
    Vertex& made = ds.vertices[ds.real(v)];

    if (made.operand < 0) {
        made.reach = std::max(made.reach, reach);
        extents.push_back({ea, eb, v, reach, 1});
    }
}

void Filler::perform_ee() {

    std::vector<int> hits;

    for (int ea : act_e[0]) {
        const Edge& a = ds.edges[ea];

        if (a.degenerated)
            continue;

        hits.clear();
        e_bvh[1].query_box(
            a.box.lo,
            a.box.hi,
            ds.fuzzy,
            Collect{hits}
        );
        std::sort(hits.begin(), hits.end());

        for (int eb : hits) {
            const Edge& b = ds.edges[eb];

            if (b.degenerated || !a.box.overlaps(b.box, ds.fuzzy))
                continue;

            EdgePair pair{*this, ds, ea, eb, a, b, a.tolerance + b.tolerance + ds.fuzzy};
            pair.meet();
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Edges beside each other
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// A place on an edge and the way from the edge beside it.
struct Place {
    Point p{}; // Point of the edge.
    double t = 0.0; // Its parameter.
    double s = 0.0; // Parameter of the other edge nearest to it.
    Vector off{}; // Way from there to the point.
};

/// Return how near to nothing the way between two ways passes.
double passes(const Vector& u, const Vector& v) {

    const Vector d = v - u;

    return (u + d * std::clamp(-u.dot(d) / std::max(d.dot(d), 1e-300), 0.0, 1.0)).magnitude();
}

/// Follows an edge beside another.
struct EdgeFollower {
    const Curve& ca; // Curve of the edge.
    const Curve& cb; // Curve of the other edge.
    const Edge& b; // The other edge.
    double tolerance; // Distance the two may lie apart.
    std::vector<double> knots; // Knots of the other edge.
    int left; // Halvings left.
    std::vector<Place> seen{}; // Places in order along the edge.

    /// Return the place at a parameter.
    Place place(double t) const {

        const Point p = ca.point_at(t);
        const double s = parameter(
            cb,
            p,
            b.t0,
            b.t1
        );

        return {p, t, s, p - cb.point_at(s)};
    }

    /// Return the distance between the edges at a parameter.
    double operator()(double t) const {
        return place(t).off.magnitude();
    }

    /// Return whether the way between two places is still to be halved at the middle one.
    bool unclear(const Place& x, const Place& m, const Place& y) const {

        const double bend = 2.0 * (m.off - (x.off + y.off) * 0.5).magnitude();
        const double run = x.p.distance(y.p);
        const double dx = x.off.magnitude();
        const double dm = m.off.magnitude();
        const double dy = y.off.magnitude();
        const double lo = std::min({dx, dm, dy});
        const double hi = std::max({dx, dm, dy});
        const bool apart = std::min(passes(x.off, m.off), passes(m.off, y.off)) > tolerance + bend;
        const bool together = hi + bend <= tolerance;

        if (!(lo <= tolerance + 2.0 * run) || !(run > 0.5 * tolerance))
            return false;

        return (!apart && !together) || Filler::parted(knots, x.s, y.s);
    }

    /// Add the places between two, halving the way until each part is clear.
    void search(const Place& from, const Place& to) {

        std::vector<std::pair<Place, Place>> open{{from, to}};

        while (!open.empty()) {
            const std::pair<Place, Place> way = open.back();
            open.pop_back();
            const Place m = place(0.5 * (way.first.t + way.second.t));
            --left;

            if (left > 0 && unclear(way.first, m, way.second)) {
                open.push_back({m, way.second});
                open.push_back({way.first, m});
                continue;
            }

            seen.push_back(m);
            seen.push_back(way.second);
        }
    }

    /// Return the runs of places within the tolerance, by the first and the last.
    std::vector<std::array<size_t, 2>> runs() const {

        std::vector<std::array<size_t, 2>> found;

        for (size_t k = 0; k < seen.size(); ++k) {
            if (!(seen[k].off.magnitude() <= tolerance))
                continue;

            const bool goes_on = !found.empty() &&
                (found.back()[1] + 1 == k ||
                seen[found.back()[1]].p.distance(seen[k].p) <= 20.0 * tolerance);

            if (goes_on)
                found.back()[1] = k;
            else
                found.push_back({k, k});
        }

        return found;
    }

    /// Return where the edges come nearest in a run, midway where they meet more than once.
    double nearest_in(const std::array<size_t, 2>& run) const {

        size_t before;

        if (run[0] > 0)
            before = run[0] - 1;
        else
            before = 0;

        const double from = seen[before].t;
        const double to = seen[std::min(run[1] + 1, seen.size() - 1)].t;
        double best = seen[run[0]].t;
        std::vector<double> met;

        for (int i = 0; i < 10; ++i) {
            const double lo = from + (to - from) * i / 10;
            const double hi = from + (to - from) * (i + 1) / 10;
            const double t = least_place(
                *this,
                lo,
                hi,
                40
            );
            const double d = (*this)(t);

            if (d < (*this)(best))
                best = t;

            if (d < 1e-4 * tolerance)
                met.push_back(t);
        }

        if (met.size() > 1)
            return 0.5 * (met.front() + met.back());

        return best;
    }
};

}

bool Filler::follow(
    const Edge& a,
    const Edge& b,
    double tolerance,
    std::vector<Stretch>& stretches
) const {

    const Curve& ca = ds.curve_of(a);
    const Curve& cb = ds.curve_of(b);
    const std::vector<double> stops = spans(ca, a);
    EdgeFollower
        follower{ca, cb, b, tolerance, spans(cb, b), 2000 * static_cast<int>(stops.size())};
    Place last = follower.place(a.t0);
    follower.seen.push_back(last);

    for (size_t k = 0; k + 1 < stops.size(); ++k)
        for (int i = 1; i <= 16; ++i) {
            const Place next = follower.place(stops[k] + (stops[k + 1] - stops[k]) * i / 16);
            follower.search(last, next);
            last = next;
        }

    for (const std::array<size_t, 2>& run : follower.runs()) {
        const double best = follower.nearest_in(run);
        const std::array<double, 2> part{follower.seen[run[0]].t, follower.seen[run[1]].t};
        stretches.push_back({best, follower.place(best).s, part});
    }

    return follower.left > 0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Closed forms of edges
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return whether a kind of curve is a circle or an ellipse.
bool is_conic(Curve::Kind k) {
    return k == Curve::Kind::Circle || k == Curve::Kind::Ellipse;
}

/// The crossings of two edges on elementary curves.
struct ConicCrossing {
    const DS& ds; // Data structure of the edges.
    const Edge& x; // First edge.
    const Edge& y; // Second edge.
    double tolerance; // Distance the edges may lie apart.
    curve_intersection::Result& r; // Crossings found.
    bool& need_tolerant; // Whether the edges may come close without crossing.

    /// Add a point where both edges hold it.
    void emit(const Point& p) {

        const Curve& cx = ds.curve_of(x);
        const Curve& cy = ds.curve_of(y);
        const double ta = parameter(
            cx,
            p,
            x.t0,
            x.t1
        );
        const double tb = parameter(
            cy,
            p,
            y.t0,
            y.t1
        );

        if (cx.point_at(ta).distance(p) <= tolerance && cy.point_at(tb).distance(p) <= tolerance)
            r.points.push_back({p, ta, tb, false});
    }

    /// Cross two lines.
    void lines(const Curve& a, const Curve& b) {

        const Vector da = a.x();
        const Vector db = b.x();
        const Vector w = a.origin() - b.origin();
        const double ab = da.dot(db);
        const double denom = 1.0 - ab * ab;

        if (denom <= 1e-12)
            return;

        const double sa = (ab * w.dot(db) - w.dot(da)) / denom;
        const double sb = (w.dot(db) - ab * w.dot(da)) / denom;
        const Point pa = a.origin() + da * sa;
        const Point pb = b.origin() + db * sb;
        const double gap = pa.distance(pb);

        if (gap > 100.0 * tolerance)
            return;

        if (gap > tolerance)
            need_tolerant = true;
        else
            emit(pa + (pb - pa) * 0.5);
    }

    /// Cross a line and a circle or an ellipse.
    void line_conic(const Curve& line, const Curve& conic) {

        const double wide = 100.0 * tolerance;
        const double major = conic.radius();
        double minor = major;

        if (conic.kind() == Curve::Kind::Ellipse)
            minor = conic.minor();

        const Vector d = line.x();
        const Vector v = line.origin() - conic.origin();
        const Vector ux = conic.x();
        const Vector uy = conic.y();
        const Vector normal = conic.z();
        const double dx = d.dot(ux) / major;
        const double dy = d.dot(uy) / minor;
        const double vx = v.dot(ux) / major;
        const double vy = v.dot(uy) / minor;
        const double aq = dx * dx + dy * dy;
        const double bq = vx * dx + vy * dy;
        const double cq = vx * vx + vy * vy - 1.0;
        const double sw = wide / std::max(std::min(major, minor), 1e-30);

        if (aq <= 1e-12) {
            if (!(cq > 2.0 * sw + sw * sw || cq < -2.0 * sw + sw * sw))
                need_tolerant = true;

            return;
        }

        const double disc = bq * bq - aq * cq;

        if (disc < -aq * (2.0 * sw + sw * sw))
            return;

        if (disc <= aq * sw * sw) {
            need_tolerant = true;

            return;
        }

        const double root = std::sqrt(disc);

        for (double s : {(-bq - root) / aq, (-bq + root) / aq}) {
            const Point p = line.origin() + d * s;
            const double h = std::abs((p - conic.origin()).dot(normal));

            if (h <= tolerance)
                emit(p);
            else if (h <= wide)
                need_tolerant = true;
        }
    }

    /// Cross two circles in one plane whose centres lie apart along a direction.
    void circles(
        const Curve& a,
        double rb,
        Vector along,
        double d
    ) {

        const Vector na = a.z();
        const Point oa = a.origin();
        const double ra = a.radius();
        along.normalize_self();
        const Vector across = na.cross(along);
        const double k = ((ra - rb) * (ra + rb) + d * d) / (2.0 * d);
        const double h = std::sqrt(std::max((ra - k) * (ra + k), 0.0));

        for (double sign : {-1.0, 1.0}) {
            std::array<double, 3> p;

            for (int i = 0; i < 3; ++i)
                p[i] = oa[i] + along[i] * k + across[i] * sign * h;

            emit(Point(p[0], p[1], p[2]));
        }
    }

    /// Cross two circles or ellipses whose planes cross.
    void conics(const Curve& a, const Curve& b) {

        const Vector na = a.z();
        const Vector between = b.origin() - a.origin();
        const double wide = 100.0 * tolerance;
        const double height = between.dot(na);
        double minor = b.radius();

        if (b.kind() == Curve::Kind::Ellipse)
            minor = b.minor();

        const double along_x = b.radius() * b.x().dot(na);
        const double along_y = minor * b.y().dot(na);
        const double swing = std::hypot(along_x, along_y);

        if (std::abs(height) > swing + wide)
            return;

        if (std::abs(height) > swing - wide) {
            need_tolerant = true;

            return;
        }

        for (double sign : {-1.0, 1.0}) {
            const Point p = b.point_at(
                std::atan2(along_y, along_x) + sign * std::acos(-height / swing)
            );
            const double gap = a.point_at(parameter(
                a,
                p,
                0.0,
                Tolerance::TWO_PI
            ))
                .distance(p);

            if (gap <= tolerance)
                emit(p);
            else if (gap <= wide)
                need_tolerant = true;
        }
    }
};

}

bool Filler::analytic_ee(
    int ea,
    int eb,
    double tolerance,
    curve_intersection::Result& r,
    bool& need_tolerant
) {

    need_tolerant = false;
    const Curve& a = form(ea);
    const Curve& b = form(eb);
    ConicCrossing crossing{ds, ds.edges[ea], ds.edges[eb], tolerance, r, need_tolerant};
    const bool line_a = a.kind() == Curve::Kind::Line;
    const bool line_b = b.kind() == Curve::Kind::Line;
    const bool conic_a = is_conic(a.kind());
    const bool conic_b = is_conic(b.kind());

    if (line_a && line_b) {
        if (line_on_line(ea, eb, tolerance) || line_on_line(eb, ea, tolerance))
            return false;

        crossing.lines(a, b);

        return true;
    }

    if (line_a && conic_b) {
        crossing.line_conic(a, b);

        return true;
    }

    if (conic_a && line_b) {
        crossing.line_conic(b, a);

        return true;
    }

    if (conic_a && conic_b && a.z().cross(b.z()).magnitude() > 1e-3) {
        crossing.conics(a, b);

        return true;
    }

    return circles(
        ea,
        eb,
        tolerance,
        r,
        need_tolerant
    );
}

namespace {

/// Return whether either edge has a part in common with the other.
bool share_part(
    Filler& filler,
    int ea,
    int eb,
    double tolerance
) {

    std::array<double, 2> part;

    return filler.coincident_part(
        ea,
        eb,
        tolerance,
        part
    ) ||
        filler.coincident_part(
            eb,
            ea,
            tolerance,
            part
        );
}

}

bool Filler::circles(
    int ea,
    int eb,
    double tolerance,
    curve_intersection::Result& r,
    bool& need_tolerant
) {

    const Curve& a = form(ea);
    const Curve& b = form(eb);

    if (a.kind() != Curve::Kind::Circle || b.kind() != Curve::Kind::Circle)
        return false;

    const Vector na = a.z();
    const Vector nb = b.z();
    const Point oa = a.origin();
    const Point ob = b.origin();
    const Vector between(ob[0] - oa[0], ob[1] - oa[1], ob[2] - oa[2]);
    const double wide = 100.0 * tolerance;
    const double height = between.dot(na);
    const double ra = a.radius();
    const double rb = b.radius();

    if (na.cross(nb).magnitude() > 1e-9)
        return false;

    if (std::abs(height) > tolerance)
        return true;

    const Vector along = between - na * height;
    const double d = along.magnitude();
    const double sum = ra + rb;
    const double difference = std::abs(ra - rb);

    if (d <= tolerance && difference <= tolerance)
        return d + difference <= tolerance ||
            !share_part(
                *this,
                ea,
                eb,
                tolerance
            );

    if (!(d < sum && d > difference)) {
        if (std::abs(d - sum) <= wide || std::abs(d - difference) <= wide)
            need_tolerant = true;

        return true;
    }

    if (d <= wide && difference <= wide)
        need_tolerant = true;

    ConicCrossing{ds, ds.edges[ea], ds.edges[eb], tolerance, r, need_tolerant}.circles(
        a,
        rb,
        along,
        d
    );

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Vertices of edge crossings
// ═══════════════════════════════════════════════════════════════════════════
int Filler::curve_type_rank(Curve::Kind k) {

    if (k == Curve::Kind::Line)
        return 0;

    if (k == Curve::Kind::Parabola || k == Curve::Kind::Hyperbola)
        return 1;

    if (is_conic(k))
        return 2;

    return 3;
}

double Filler::curve_deflection(const Curve& c, double t0, double t1) {

    double sum = 0.0;
    Vector prev = c.tangent_at(t0);

    for (int i = 1; i <= 10; ++i) {
        const Vector cur = c.tangent_at(t0 + (t1 - t0) * i / 10);
        const double m1 = prev.magnitude();
        const double m2 = cur.magnitude();

        if (m1 > 1e-15 && m2 > 1e-15)
            sum += std::acos(std::clamp(prev.dot(cur) / (m1 * m2), -1.0, 1.0));

        prev = cur;
    }

    return sum;
}

namespace {

/// Return whether a point lies in a box grown by a tolerance.
bool in_box(const Box& box, const Point& q, double tolerance) {

    for (int d = 0; d < 3; ++d)
        if (!(q[d] >= box.lo[d] - tolerance && q[d] <= box.hi[d] + tolerance))
            return false;

    return true;
}

/// Return whether a box is no wider than a size.
bool is_thin(const Box& box, double size) {

    for (int d = 0; d < 3; ++d)
        if (!(box.hi[d] - box.lo[d] <= size))
            return false;

    return true;
}

/// The common part of a crossing on one of its edges.
struct CrossingSide {
    const Curve& c; // Curve of the edge.
    const Edge& e; // The edge.
    double centre; // Parameter of the crossing.
    double tolerance; // Tolerance of the edge.
    std::array<double, 2> range{}; // Range of the common part.
    Box box{}; // Box of the edge over it.

    /// Start with a range that runs well past the common part.
    void bracket(const Point& p, double reach, double total) {

        const double far = 4.0 * reach + 2.0 * total;
        const double first = (e.t1 - e.t0) *
            std::min(8.0 * total / std::max(Filler::extent(c, e), 1e-300), 0.25);

        for (int side = 0; side < 2; ++side) {
            double end;

            if (side)
                end = e.t1;
            else
                end = e.t0;

            double step;

            if (side)
                step = first;
            else
                step = -first;

            while (std::abs(step) < std::abs(end - centre) &&
                c.point_at(centre + step).distance(p) <= far)
                step *= 2.0;

            range[side] = centre + step;

            if (std::abs(step) >= std::abs(end - centre))
                range[side] = end;
        }
    }

    /// Fit the box to the range.
    void fit_box() {

        const double lo = range[0];
        const double hi = range[1];
        box = Box();

        if (c.kind() == Curve::Kind::Line) {
            box.add(c.point_at(lo), tolerance);
            box.add(c.point_at(hi), tolerance);

            return;
        }

        std::array<Point, 17> pts;

        for (int i = 0; i <= 16; ++i)
            pts[i] = c.point_at(lo + (hi - lo) * i / 16);

        double sag = 0.0;

        for (int k = 0; k < 8; ++k) {
            const Point& a = pts[2 * k];
            const Point& b = pts[2 * k + 2];
            const Point middle(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]));
            sag = std::max(sag, pts[2 * k + 1].distance(middle));
        }

        for (const Point& q : pts)
            box.add(q, tolerance + 1.5 * sag);
    }

    /// Return the parameter from an end towards the crossing where the edge enters a box.
    double enter(const Box& other, double out) const {

        double in = centre;

        if (in_box(other, c.point_at(out), tolerance))
            return out;

        for (int i = 1; i <= 8; ++i) {
            const double t = out + (in - out) * i / 8;

            if (in_box(other, c.point_at(t), tolerance)) {
                in = t;
                break;
            }

            out = t;
        }

        for (int k = 0; k < 28; ++k) {
            const double mid = 0.5 * (out + in);

            if (in_box(other, c.point_at(mid), tolerance))
                in = mid;
            else
                out = mid;
        }

        return in;
    }

    /// Shrink the range to where the edge is in a box.
    void shrink(const Box& other) {

        const double first = enter(other, range[0]);
        const double last = enter(other, range[1]);
        range = {first, last};
    }

    /// Return whether the range shrank by little since an earlier one.
    bool settled(const std::array<double, 2>& before) const {

        const double small = (before[1] - before[0]) / 250.0;

        return range[0] - before[0] < small && before[1] - range[1] < small;
    }

    /// Return how far the range runs from the crossing, no farther than the edge.
    double reach(const Point& p) const {

        const double far = std::max(
            p.distance(c.point_at(range[0])),
            p.distance(c.point_at(range[1]))
        );

        return std::min(far, Filler::extent(c, e));
    }
};

/// Shrink the ranges of two edges in turn, each to the box of the other.
void shrink_ranges(CrossingSide& one, CrossingSide& two, double total) {

    one.fit_box();
    two.fit_box();

    for (int it = 0; it < 16 && one.box.overlaps(two.box); ++it) {
        const std::array<double, 2> before_one = one.range;
        const std::array<double, 2> before_two = two.range;
        two.shrink(one.box);

        if (is_thin(one.box, total))
            break;

        two.fit_box();

        if (!one.box.overlaps(two.box))
            break;

        one.shrink(two.box);

        if (is_thin(two.box, total))
            break;

        if (one.settled(before_one) && two.settled(before_two))
            break;

        one.fit_box();
    }
}

/// Return the sine of the angle two curves cross at.
double crossing_sine(
    const Curve& ca,
    double ta,
    const Curve& cb,
    double tb
) {

    Vector da = ca.tangent_at(ta);
    Vector db = cb.tangent_at(tb);
    da.normalize_self();
    db.normalize_self();

    return da.cross(db).magnitude();
}

/// Return the parameter in a common part where an edge comes nearest to another.
double nearest_in_part(const EdgeGap& gap, const std::array<double, 2>& part) {

    int best = 0;
    double least = 1e300;

    for (int i = 0; i <= 8; ++i) {
        const double g = gap(part[0] + (part[1] - part[0]) * i / 8);

        if (g < least) {
            least = g;
            best = i;
        }
    }

    const double lo = part[0] + (part[1] - part[0]) * std::max(0, best - 1) / 8;
    const double hi = part[0] + (part[1] - part[0]) * std::min(8, best + 1) / 8;

    return least_place(
        gap,
        lo,
        hi,
        60
    );
}

/// A test whether a pave of both edges holds the place where they cross.
struct AtCrossing {
    const Filler& filler; // Filler that holds the paves.
    int ea; // First edge.
    int eb; // Second edge.
    const Point& p; // Point of the crossing.
    double reach; // Distance the common part runs from it.
    double apart; // Distance from which an earlier crossing is another, negative for none.

    /// Return whether the pave's vertex holds the crossing.
    bool operator()(const Pave& pave) const {

        const double d = filler.at(pave.vertex).distance(p);

        if (!(d <= filler.tol(pave.vertex) + reach))
            return false;

        return !(apart >= 0.0 && d > apart && filler.crossed_at(ea, eb, pave.vertex));
    }
};

/// Return whether one gap is smaller than another.
bool nearer(const std::array<double, 2>& x, const std::array<double, 2>& y) {
    return x[0] < y[0];
}

}

double Filler::ee_box_reach(
    const Edge& a,
    const Curve& ca,
    double ta,
    const Edge& b,
    const Curve& cb,
    double tb,
    const Point& p0,
    double reach0
) const {

    if (ca.kind() == Curve::Kind::Line && cb.kind() == Curve::Kind::Line)
        return reach0;

    int r1 = curve_type_rank(ca.kind());
    const int r2 = curve_type_rank(cb.kind());

    if (r1 == r2 && r1 != 0) {
        const double d2 = curve_deflection(cb, b.t0, b.t1);
        double d1 = 1.0;

        if (d2 > confusion)
            d1 = curve_deflection(ca, a.t0, a.t1);

        if (d1 < d2)
            --r1;
    }

    CrossingSide on_a{ca, a, ta, a.tolerance + 0.5 * ds.fuzzy};
    CrossingSide on_b{cb, b, tb, b.tolerance + 0.5 * ds.fuzzy};
    const bool swap = r1 < r2;
    const double total = on_a.tolerance + on_b.tolerance;
    on_a.bracket(p0, reach0, total);
    on_b.bracket(p0, reach0, total);

    if (swap)
        shrink_ranges(on_b, on_a, total);
    else
        shrink_ranges(on_a, on_b, total);

    return std::max(on_a.reach(p0), on_b.reach(p0));
}

bool Filler::crossed_at(int ea, int eb, int v) const {

    for (const Extent& r : extents)
        if (r.kind == 1 && r.s1 == ea && r.s2 == eb && ds.real(r.vertex) == ds.real(v))
            return true;

    return false;
}

bool Filler::skew_lines(int ea, int eb, double tolerance) {

    if (form(ea).kind() != Curve::Kind::Line || form(eb).kind() != Curve::Kind::Line)
        return false;

    return !line_on_line(ea, eb, tolerance) && !line_on_line(eb, ea, tolerance);
}

namespace {

/// A crossing of two edges being brought to its place.
struct EdgeCrossing {
    const Filler& filler; // Filler that holds the edges.
    const Edge& a; // First edge.
    const Edge& b; // Second edge.
    const Curve& ca; // Curve of the first edge.
    const Curve& cb; // Curve of the second edge.
    double tolerance; // Distance the edges may lie apart.
    double ta; // Parameter on the first edge.
    double tb; // Parameter on the second edge.
    double sine = 0.0; // Sine of the angle between the edges.
    double reach = 0.0; // Distance the common part runs from the crossing.

    /// Return how far apart the edges are at the crossing.
    double gap() const {
        return ca.point_at(ta).distance(cb.point_at(tb));
    }

    /// Set the angle and the reach that follows from it.
    void measure() {

        sine = crossing_sine(
            ca,
            ta,
            cb,
            tb
        );
        reach = std::min(tolerance / std::max(sine, 0.05), Filler::extent(ca, a));
    }

    /// Return whether the edges stay together well past the crossing both ways.
    bool runs_on() const {

        const OffEdge off_b{filler, b};
        const EdgeGap off{ca, off_b};
        double past = 0.0;

        if (sine > 0.05)
            past = 1.5 * reach * (a.t1 - a.t0) / Filler::extent(ca, a);

        const double step = std::max(Filler::probe(ca, a, tolerance), past);

        return ta - step > a.t0 && ta + step < a.t1 && off(ta - step) <= tolerance &&
            off(ta + step) <= tolerance;
    }

    /// Move a crossing that is off or shallow to where the edges are nearest and measure its part.
    void settle() {

        const OffEdge off_b{filler, b};
        const EdgeGap gap_at{ca, off_b};
        const bool off = gap_at(ta) > 1e-2 * tolerance;

        if (sine > 0.05 && !off)
            return;

        const std::array<double, 2> part = Filler::common_part(
            ca,
            a,
            ta,
            tolerance,
            off_b
        );

        if (off) {
            ta = nearest_in_part(gap_at, part);
            tb = parameter(
                cb,
                ca.point_at(ta),
                b.t0,
                b.t1
            );
            measure();
        }

        if (sine > 0.05)
            return;

        const std::array<double, 2> other = Filler::common_part(
            cb,
            b,
            tb,
            tolerance,
            OffEdge{filler, a}
        );
        reach = std::max(Filler::reach_of(ca, ta, part), Filler::reach_of(cb, tb, other));
    }
};

}

void Filler::ee_point(
    int ea,
    int eb,
    double ta,
    double tb
) {

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];
    EdgeCrossing x{
        *this,
        a,
        b,
        ds.curve_of(a),
        ds.curve_of(b),
        a.tolerance + b.tolerance + ds.fuzzy,
        ta,
        tb
    };

    if (x.gap() > x.tolerance || held(ea, eb, ta) || held(eb, ea, tb))
        return;

    x.measure();
    const bool skew = skew_lines(ea, eb, x.tolerance);

    if (!skew && x.runs_on())
        return;

    if (!skew)
        x.settle();

    const Point p = halfway(x.ca.point_at(x.ta), x.cb.point_at(x.tb));

    if (!skew && x.sine > 0.05)
        x.reach = ee_box_reach(
            a,
            x.ca,
            x.ta,
            b,
            x.cb,
            x.tb,
            p,
            x.reach
        );

    double apart = -1.0;

    if (x.sine > 0.05)
        apart = 2.0 * x.tolerance;

    ee_vertex(
        ea,
        eb,
        x.ta,
        x.tb,
        x.reach,
        AtCrossing{*this, ea, eb, p, x.reach, apart}
    );
}

namespace {

/// Return the number of steps that show how an edge comes near another.
int sample_count(const Curve& c) {

    int points = 9;

    if (c.kind() == Curve::Kind::Line)
        points = 2;
    else if (c.kind() == Curve::Kind::Nurbs)
        points = c.nurbs().cv_count();

    return std::clamp(4 * points + 8, 16, 96);
}

/// Return where a distance is least among its neighbours, in a shared part the nearest first.
std::vector<double> close_places(
    const EdgeGap& distance,
    const std::array<double, 2>& range,
    int n,
    double tolerance,
    bool shared
) {

    const double t0 = range[0];
    const double t1 = range[1];
    std::vector<double> d(n + 1);

    for (int i = 0; i <= n; ++i)
        d[i] = distance(t0 + (t1 - t0) * i / n);

    std::vector<std::array<double, 2>> found;

    for (int i = 0; i <= n; ++i) {
        const bool minimum = (i == 0 || d[i] <= d[i - 1]) && (i == n || d[i] <= d[i + 1]);
        bool skipped = (i > 0 && d[i - 1] <= tolerance) || (i < n && d[i + 1] <= tolerance);

        if (shared)
            skipped = i == 0 || i == n;

        if (!minimum || skipped)
            continue;

        const double lo = t0 + (t1 - t0) * std::max(i - 1, 0) / n;
        const double hi = t0 + (t1 - t0) * std::min(i + 1, n) / n;
        const double t = least_place(
            distance,
            lo,
            hi,
            60
        );
        double rank = 0.0;

        if (shared)
            rank = distance(t);

        found.push_back({rank, t});
    }

    std::stable_sort(found.begin(), found.end(), nearer);
    std::vector<double> places;

    for (const std::array<double, 2>& place : found)
        places.push_back(place[1]);

    return places;
}

}

void Filler::tolerant_ee(
    int ea,
    int eb,
    double tolerance,
    const std::array<double, 2>* shared
) {

    const Edge& a = ds.edges[ea];
    const Edge& b = ds.edges[eb];
    const Curve& ca = ds.curve_of(a);
    const Curve& cb = ds.curve_of(b);
    int n = sample_count(ca);
    std::array<double, 2> range{a.t0, a.t1};

    if (shared) {
        n = 32;
        range = *shared;
    }

    const OffEdge off_b{*this, b};
    const EdgeGap distance{ca, off_b};

    for (double ta : close_places(
        distance,
        range,
        n,
        tolerance,
        shared != nullptr
    ))
        if (distance(ta) <= tolerance)
            ee_point(
                ea,
                eb,
                ta,
                parameter(
                    cb,
                    ca.point_at(ta),
                    b.t0,
                    b.t1
                )
            );
}

// ═══════════════════════════════════════════════════════════════════════════
// Blocks
// ═══════════════════════════════════════════════════════════════════════════
std::vector<Pave> Filler::settled_paves(const Edge& edge) {

    const Pave last = edge.paves[1];
    std::vector<Pave> inner(edge.paves.begin() + 2, edge.paves.end());
    std::sort(inner.begin(), inner.end(), earlier);
    std::vector<Pave> paves{edge.paves[0]};

    for (const Pave& p : inner) {
        const int before = paves.back().vertex;

        if (ds.real(p.vertex) == ds.real(before))
            continue;

        if (!edge.degenerated && at(p.vertex).distance(at(before)) <= tol(p.vertex) + tol(before))
            ds.merge({p.vertex, before});
        else
            paves.push_back(p);
    }

    while (paves.size() > 1) {
        const int before = paves.back().vertex;
        const bool same = ds.real(before) == ds.real(last.vertex);

        if (!same && !(at(before).distance(at(last.vertex)) <= tol(before) + tol(last.vertex)))
            break;

        if (!same)
            ds.merge({before, last.vertex});

        paves.pop_back();
    }

    paves.push_back(last);

    return paves;
}

void Filler::make_blocks() {

    for (int o = 0; o < 2; ++o)
        for (int e : act_e[o]) {
            Edge& edge = ds.edges[e];

            for (Pave& p : edge.paves)
                p.vertex = ds.real(p.vertex);

            edge.paves = settled_paves(edge);
            edge.blocks.clear();

            for (size_t i = 0; i + 1 < edge.paves.size(); ++i) {
                edge.blocks.push_back(static_cast<int>(ds.blocks.size()));
                ds.blocks.push_back({e, -1, edge.paves[i], edge.paves[i + 1]});
            }
        }

    update_pave_blocks();
}

std::pair<int, int> Filler::key(const PaveBlock& b) const {
    return ds.block_key(b);
}

double Filler::off_block(const PaveBlock& b, const Point& p, double within) const {
    return ds.off_block(b, p, within);
}

bool Filler::on_block(const PaveBlock& b, const Point& p, double tolerance) const {
    return off_block(b, p, tolerance) <= tolerance;
}

bool Filler::face_bounded(const Face& f, int b) const {
    return ds.face_bounded(index_of(f), b);
}

bool Filler::face_has(const Face& f, int b) const {
    return ds.face_has(index_of(f), b);
}

std::vector<int> Filler::face_blocks(const Face& f) const {
    return ds.face_blocks(index_of(f));
}

bool Filler::flat(const Surface& s) {

    if (s.kind() == Surface::Kind::Plane)
        return true;

    return s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 1 && s.nurbs().degree(1) == 1;
}

bool Filler::coincide(const PaveBlock& a, const PaveBlock& b, double tolerance) const {

    if (key(a) != key(b))
        return false;

    for (double s : {0.25, 0.5, 0.75})
        if (!on_block(b, ds.block_point(a, s), tolerance) ||
            !on_block(a, ds.block_point(b, s), tolerance))
            return false;

    return true;
}

void Filler::join(int a, int b) {

    int keep = ds.blocks[a].common;

    if (keep < 0)
        keep = ds.blocks[b].common;

    if (keep < 0) {
        keep = static_cast<int>(ds.commons.size());
        ds.commons.push_back({});
    }

    for (int k : {a, b}) {
        const int c = ds.blocks[k].common;

        if (c == keep)
            continue;

        std::vector<int> moved{k};

        if (c >= 0)
            moved.swap(ds.commons[c].blocks);

        for (int x : moved) {
            ds.blocks[x].common = keep;
            ds.commons[keep].blocks.push_back(x);
        }

        if (c >= 0)
            ds.commons[c].blocks.clear();
    }
}

bool Filler::alike(const PaveBlock& a, const PaveBlock& b, double s) const {

    const Curve& ca = ds.block_curve(a);
    const Curve& cb = ds.block_curve(b);

    if (straight(ca) && straight(cb))
        return true;

    const double t = a.first.t + s * (a.last.t - a.first.t);
    const double lo = std::min(b.first.t, b.last.t);
    const double hi = std::max(b.first.t, b.last.t);
    Vector ta = ca.tangent_at(t);
    Vector tb = cb.tangent_at(parameter(
        cb,
        ca.point_at(t),
        lo,
        hi
    ));
    ta.normalize_self();
    tb.normalize_self();

    return std::abs(ta.dot(tb)) >= 0.9063;
}

double Filler::slack(const PaveBlock& a, const PaveBlock& b) const {

    if (!alike(a, b, 0.0) || !alike(a, b) || !alike(a, b, 1.0))
        return 0.0;

    return 2.0 * std::max(tol(a.first.vertex), tol(a.last.vertex));
}

void Filler::make_commons() {

    std::map<std::pair<int, int>, std::vector<int>> by_key;

    for (int o = 0; o < 2; ++o)
        for (int e : act_e[o])
            for (int b : ds.edges[e].blocks)
                if (!ds.edges[e].degenerated)
                    by_key[key(ds.blocks[b])].push_back(b);

    for (const std::pair<const std::pair<int, int>, std::vector<int>>& entry : by_key) {
        const std::vector<int>& list = entry.second;
        const int first = ds.vertices[entry.first.first].operand;
        const int second = ds.vertices[entry.first.second].operand;

        for (size_t i = 0; i < list.size(); ++i)
            for (size_t j = i + 1; j < list.size(); ++j) {
                const PaveBlock& a = ds.blocks[list[i]];
                const PaveBlock& b = ds.blocks[list[j]];
                const Edge& ea = ds.edges[a.edge];
                const Edge& eb = ds.edges[b.edge];
                const bool own = first == ea.operand && second == ea.operand;

                if (ea.operand == eb.operand && (a.edge == b.edge || own))
                    continue;

                const double tolerance = ea.tolerance + eb.tolerance + ds.fuzzy + slack(a, b);

                if (mostly_on(a, b, tolerance) && mostly_on(b, a, tolerance))
                    join(list[i], list[j]);
            }
    }
}

namespace {

/// Return the tolerance at which a block covers those common with it and the faces they lie in.
double covering_tolerance(
    const DS& ds,
    int block,
    const std::vector<int>& family,
    const std::vector<int>& faces
) {

    const PaveBlock& real = ds.blocks[block];
    double tolerance = ds.block_tolerance(real);

    for (int i = 1; i <= 11; ++i) {
        const Point p = ds.block_point(real, i / 12.0);

        for (int k : family) {
            if (k == block)
                continue;

            const double d = ds.off_block(ds.blocks[k], p);

            if (d < 1e300)
                tolerance = std::max(tolerance, ds.edges[ds.blocks[k].edge].tolerance + d);
        }

        for (int f : faces) {
            const Surface& s = ds.surface_of(ds.faces[f]);
            const std::pair<double, double> uv = s.closest_parameters(p);
            const double u = uv.first;
            const double v = uv.second;
            tolerance = std::max(tolerance, ds.faces[f].tolerance + s.point_at(u, v).distance(p));
        }
    }

    return tolerance;
}

}

void Filler::common_tolerances() {

    std::map<int, std::vector<int>> in;

    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
        for (int b : ds.faces[f].in_blocks)
            in[b].push_back(f);

    for (int r = 0; r < static_cast<int>(ds.blocks.size()); ++r) {
        if (ds.image(r) != r)
            continue;

        const std::vector<int> family = ds.family(r);
        std::vector<int> faces;

        for (int k : family) {
            const auto found = in.find(k);

            if (found != in.end())
                faces.insert(faces.end(), found->second.begin(), found->second.end());
        }

        const PaveBlock& real = ds.blocks[r];

        if ((family.size() < 2 && faces.empty()) || real.edge < 0 ||
            ds.edges[real.edge].degenerated)
            continue;

        const double tolerance = covering_tolerance(
            ds,
            r,
            family,
            faces
        );

        for (int k : family)
            ds.blocks[k].tolerance = tolerance;

        grow(real.first.vertex, tolerance);
        grow(real.last.vertex, tolerance);
    }
}

namespace {

/// Return whether a block lies on another within the tolerance of its edge and the fuzzy value.
bool wholly_on(const DS& ds, const PaveBlock& a, const PaveBlock& b) {

    const double distance = ds.edges[a.edge].tolerance + ds.fuzzy;

    for (int i = 0; i <= 12; ++i)
        if (ds.off_block(b, ds.block_point(a, i / 12.0)) > distance)
            return false;

    return true;
}

/// Take the blocks common with a bound of a face out of those in it and of its sections.
void drop_bounds_within(DS& ds, int real) {
    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f) {
        if (!ds.face_bounded(f, real))
            continue;

        for (std::vector<int>* list : {&ds.faces[f].in_blocks, &ds.faces[f].sc_blocks})
            for (size_t i = list->size(); i-- > 0;) {
                const int b = (*list)[i];

                if (ds.image(b) != real)
                    continue;

                ds.pcurves.erase({b, f});
                list->erase(list->begin() + static_cast<std::ptrdiff_t>(i));
            }
    }
}

}

void Filler::join_cut_blocks() {

    std::map<std::pair<int, int>, std::vector<int>> by_key;

    for (const CutStretch& cut : cut_stretches)
        for (int b : ds.edges[cut.edge].blocks) {
            const PaveBlock& block = ds.blocks[b];
            std::vector<int>& list = by_key[key(block)];

            if (block.first.t >= cut.t0 && block.last.t <= cut.t1 && !holds_index(list, b))
                list.push_back(b);
        }

    for (const std::pair<const std::pair<int, int>, std::vector<int>>& entry : by_key) {
        const std::vector<int>& list = entry.second;

        for (size_t i = 0; i < list.size(); ++i)
            for (size_t j = i + 1; j < list.size(); ++j) {
                const PaveBlock& a = ds.blocks[list[i]];
                const PaveBlock& b = ds.blocks[list[j]];
                const Edge& ea = ds.edges[a.edge];
                const Edge& eb = ds.edges[b.edge];

                if (ea.operand == eb.operand || ds.image(list[i]) == ds.image(list[j]) ||
                    !wholly_on(ds, a, b) || !wholly_on(ds, b, a))
                    continue;

                join(list[i], list[j]);
                const int real = ds.image(list[i]);
                const double cover = covering_tolerance(
                    ds,
                    real,
                    ds.family(real),
                    {}
                );

                for (int k : ds.family(real))
                    ds.blocks[k].tolerance = std::max(ds.blocks[k].tolerance, cover);

                grow(a.first.vertex, cover);
                grow(a.last.vertex, cover);
                drop_bounds_within(ds, real);
            }
    }
}

namespace {

/// Project a split edge block onto a face and store its pcurve.
void put_split_pcurve(DS& ds, int x, int f) {

    const PaveBlock& block = ds.blocks[x];
    ds.pcurves[{x, f}] = owned(project(
        ds.block_curve(block),
        block.first.t,
        block.last.t,
        ds.surface_of(ds.faces[f]),
        ds.poles(block, f)
    ));
}

}

int Filler::split_one(int k, int v) {

    const PaveBlock old = ds.blocks[k];
    Edge& edge = ds.edges[old.edge];
    const Curve& c = ds.block_curve(old);
    const double t = parameter(
        c,
        at(v),
        std::min(old.first.t, old.last.t),
        std::max(old.first.t, old.last.t)
    );
    grow(v, ds.block_tolerance(old) + c.point_at(t).distance(at(v)));
    const int piece = static_cast<int>(ds.blocks.size());
    ds.blocks[k].last = {v, t};
    ds.blocks.push_back({old.edge, -1, {v, t}, old.last, -1, old.tolerance});
    edge.blocks.insert(std::find(edge.blocks.begin(), edge.blocks.end(), k) + 1, piece);
    edge.paves.push_back({v, t});

    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f) {
        Face& face = ds.faces[f];

        if (holds_index(face.sc_blocks, k)) {
            face.sc_blocks.push_back(piece);
            put_split_pcurve(ds, k, f);
            put_split_pcurve(ds, piece, f);
        }

        if (!holds_index(face.in_blocks, k))
            continue;

        if (runs_inside(ds.blocks[k], face)) {
            put_split_pcurve(ds, k, f);
        } else {
            face.in_blocks.erase(
                std::remove(face.in_blocks.begin(), face.in_blocks.end(), k),
                face.in_blocks.end()
            );
            ds.pcurves.erase({k, f});
        }

        if (runs_inside(ds.blocks[piece], face)) {
            face.in_blocks.push_back(piece);
            put_split_pcurve(ds, piece, f);
        }
    }

    return piece;
}

void Filler::split_block(int b, int v) {

    const int start = ds.blocks[b].first.vertex;
    const int common = ds.blocks[b].common;
    std::vector<int> head;
    std::vector<int> tail;

    for (int k : ds.family(b)) {
        const bool forward = ds.blocks[k].first.vertex == start;
        const int piece = split_one(k, v);

        if (forward) {
            head.push_back(k);
            tail.push_back(piece);
        } else {
            head.push_back(piece);
            tail.push_back(k);
        }
    }

    if (common < 0)
        return;

    ds.commons[common].blocks = head;
    ds.commons.push_back({tail});

    for (int k : head)
        ds.blocks[k].common = common;

    for (int k : tail)
        ds.blocks[k].common = static_cast<int>(ds.commons.size()) - 1;
}

namespace {

/// Drop the dead blocks from a list.
void drop_dead(std::vector<int>& list, const std::vector<bool>& dead) {

    size_t kept = 0;

    for (size_t i = 0; i < list.size(); ++i)
        if (!dead[list[i]]) {
            list[kept] = list[i];
            ++kept;
        }

    list.resize(kept);
}

/// Return the pave at an end of a block.
const Pave& pave_at(const PaveBlock& block, bool last) {

    if (last)
        return block.last;

    return block.first;
}

}

void Filler::update_pave_blocks() {

    std::vector<bool> dead(ds.blocks.size(), false);
    bool any = false;

    for (size_t i = 0; i < ds.blocks.size(); ++i) {
        PaveBlock& b = ds.blocks[i];
        const bool regular = b.first.vertex != b.last.vertex && !ds.degenerated(b);
        b.first.vertex = ds.real(b.first.vertex);
        b.last.vertex = ds.real(b.last.vertex);

        if (!regular || b.first.vertex != b.last.vertex || !ds.micro(b))
            continue;

        dead[i] = true;
        any = true;

        if (b.common >= 0)
            for (int k : ds.commons[b.common].blocks)
                dead[k] = true;
    }

    if (!any)
        return;

    for (Edge& e : ds.edges)
        drop_dead(e.blocks, dead);

    for (Face& f : ds.faces) {
        drop_dead(f.in_blocks, dead);
        drop_dead(f.sc_blocks, dead);
    }

    for (CommonBlock& cb : ds.commons) {
        drop_dead(cb.blocks, dead);

        if (cb.blocks.size() == 1) {
            ds.blocks[cb.blocks[0]].common = -1;
            cb.blocks.clear();
        }
    }

    for (auto it = ds.pcurves.begin(); it != ds.pcurves.end();)
        if (dead[it->first.first])
            it = ds.pcurves.erase(it);
        else
            ++it;
}

// ═══════════════════════════════════════════════════════════════════════════
// Degenerated edges
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return the share of a degenerated edge's pcurve where coordinate d of it is x.
double share_at(const Span& own, int d, double x) {

    const double a = own.at(0.0)[d];
    const double z = own.at(1.0)[d];
    const double k = (x - a) / (z - a);

    if (!(k > 0.0 && k < 1.0) || std::abs(own.at(k)[d] - x) <= 1e-12 * std::abs(z - a))
        return k;

    double low = 0.0;
    double high = 1.0;

    for (int i = 0; i < 52; ++i) {
        const double middle = 0.5 * (low + high);

        if ((own.at(middle)[d] < x) == (a < z))
            low = middle;
        else
            high = middle;
    }

    return 0.5 * (low + high);
}

/// Return the parameters in order where blocks of a face arrive at a degenerated edge of it.
std::vector<double> arrivals(const DS& ds, int fid, const Edge& edge) {

    const Face& f = ds.faces[fid];
    const Span own = ds.edge_pcurve(
        edge,
        f.local,
        BRepOrientation::Forward,
        edge.t0,
        edge.t1
    );
    const Point a = own.at(0.0);
    const Point z = own.at(1.0);
    int d;

    if (std::abs(z[0] - a[0]) > std::abs(z[1] - a[1]))
        d = 0;
    else
        d = 1;

    const int v = ds.real(ds.blocks[edge.blocks[0]].first.vertex);
    const double period = f.region.period[d];
    std::vector<double> cuts;

    for (const std::vector<int>* list : {&f.in_blocks, &f.sc_blocks})
        for (int b : *list)
            for (bool last : {false, true}) {
                if (ds.real(pave_at(ds.blocks[b], last).vertex) != v)
                    continue;

                double end;

                if (last)
                    end = 1.0;
                else
                    end = 0.0;

                double x = ds.pcurves.at({b, fid}).at(end)[d];

                if (period > 0.0)
                    x -= std::floor((x - std::min(a[d], z[d])) / period) * period;

                const double k = share_at(own, d, x);

                if (k > 1e-9 && k < 1.0 - 1e-9)
                    cuts.push_back(edge.t0 + k * (edge.t1 - edge.t0));
            }

    std::sort(cuts.begin(), cuts.end());

    return cuts;
}

}

void Filler::process_de() {
    for (int fid = 0; fid < static_cast<int>(ds.faces.size()); ++fid)
        for (int e : ds.faces[fid].edges) {
            Edge& edge = ds.edges[e];

            if (!edge.degenerated || edge.blocks.size() != 1)
                continue;

            const int v = ds.real(ds.blocks[edge.blocks[0]].first.vertex);
            const Pave end = ds.blocks[edge.blocks[0]].last;

            for (double t : arrivals(ds, fid, edge)) {
                PaveBlock& before = ds.blocks[edge.blocks.back()];

                if (t - before.first.t <= 1e-9 * (edge.t1 - edge.t0))
                    continue;

                before.last = {v, t};
                edge.blocks.push_back(static_cast<int>(ds.blocks.size()));
                ds.blocks.push_back({e, -1, {v, t}, end});
            }
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// Ends of blocks
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return the untrimmed curve of a block.
const Curve& whole_curve(const DS& ds, const PaveBlock& b) {

    if (b.edge >= 0)
        return ds.edge_curve(ds.edges[b.edge]);

    return *ds.curves[b.curve].world;
}

/// Moves the ends of one block along its curve to the points of its vertices.
struct BlockEnds {
    DS& ds; // Data structure of the block.
    int index; // Index of the block.
    PaveBlock& b; // The block.
    const Curve& c; // Its whole curve.
    double tf; // Parameter of its first end.
    double tl; // Parameter of its last end.

    /// Return how far the operand itself holds its vertex from this end of an edge, 0 for a cut.
    double stated_gap(const Pave& pave, const Point& end) const {

        if (b.edge < 0)
            return 0.0;

        const Edge& edge = ds.edges[b.edge];
        const BRep& held = ds.brep(edge.operand);
        const BRepEdge& own = held.m_edges[edge.local];
        double gap = 0.0;

        if (pave.t == edge.t0)
            gap = held.m_vertices[own.start_vertex].point.distance(end);

        if (pave.t == edge.t1)
            gap = std::max(gap, held.m_vertices[own.end_vertex].point.distance(end));

        return gap;
    }

    /// Return the parameter nearest a vertex where that is much closer than an end.
    double closer(const Pave& pave) const {

        const std::pair<double, double> domain = c.domain();
        const Point& p = ds.vertices[pave.vertex].point;
        const Point end = c.point_at(std::clamp(pave.t, domain.first, domain.second));
        const double off = end.distance(p);
        double lo = domain.first;
        double hi = domain.second;

        if (b.edge < 0) {
            lo = std::min(b.first.t, b.last.t);
            hi = std::max(b.first.t, b.last.t);
        }

        // An operand may hold a vertex off the end of its edge. Its loops close there as they are,
        // and an end moved alone opens them, so only what the boolean adds to that gap counts.
        if (!(off > stated_gap(pave, end) + 1e-5))
            return pave.t;

        const double t = parameter(
            c,
            p,
            lo,
            hi
        );

        if (c.point_at(t).distance(p) < 0.5 * off)
            return t;

        return pave.t;
    }

    /// Return whether an end leaves the face that its vertex was made on.
    bool leaves(
        const Pave& pave,
        double t,
        const std::array<int, 3>& made,
        double limit
    ) const {

        if (t == pave.t || ds.vertices[pave.vertex].operand >= 0 || ds.real(made[2]) != pave.vertex)
            return false;

        const Surface& s = ds.surface_of(ds.faces[made[1]]);

        return s.distance(c.point_at(pave.t)) <= limit && s.distance(c.point_at(t)) > limit;
    }

    /// Put back the ends that leave a face their edge meets there.
    void keep_on_faces() {

        if (b.edge < 0)
            return;

        for (const std::array<int, 3>& made : ds.ef_vertices) {
            if (made[0] != b.edge)
                continue;

            const double limit = ds.edges[b.edge].tolerance + ds.faces[made[1]].tolerance +
                ds.fuzzy + 1e-6;

            if (leaves(
                b.first,
                tf,
                made,
                limit
            ))
                tf = b.first.t;

            if (leaves(
                b.last,
                tl,
                made,
                limit
            ))
                tl = b.last.t;
        }
    }

    /// Return whether the new ends differ from the old and leave the block its direction.
    bool moves() const {

        if (b.last.t > b.first.t) {
            if (!(tl > tf + 1e-12))
                return false;
        } else if (!(tf > tl + 1e-12)) {
            return false;
        }

        return tf != b.first.t || tl != b.last.t;
    }

    /// Return whether the pcurves on the edge's own faces reach the new ends.
    bool pcurves_reach() const {

        if (b.edge < 0)
            return true;

        const Edge& edge = ds.edges[b.edge];

        for (const Face& f : ds.faces) {
            if (f.operand != edge.operand || !holds_index(f.edges, b.edge))
                continue;

            const Span span = ds.edge_pcurve(
                edge,
                f.local,
                BRepOrientation::Forward,
                tf,
                tl
            );

            if (!span.curve)
                continue;

            const std::pair<double, double> domain = span.curve->domain();

            if (std::min(span.t0, span.t1) < domain.first - 1e-9 ||
                std::max(span.t0, span.t1) > domain.second + 1e-9)
                return false;
        }

        return true;
    }

    /// Return whether the block stays on the faces it has pcurves on.
    bool stays_on_faces() const {

        const double grown = std::max({
            ds.vertices[b.first.vertex].tolerance,
            ds.vertices[b.last.vertex].tolerance,
            ds.block_tolerance(b)
        });
        const double allowed = grown + ds.fuzzy;

        for (const std::pair<const std::pair<int, int>, Span>& entry : ds.pcurves) {
            if (entry.first.first != index)
                continue;

            const Surface& s = ds.surface_of(ds.faces[entry.first.second]);

            for (double t : {tf, tl, 0.5 * (tf + tl)})
                if (s.distance(c.point_at(t)) > allowed)
                    return false;
        }

        return true;
    }

    /// Move the ends and draw the pcurves anew.
    void apply() {

        b.first.t = tf;
        b.last.t = tl;

        for (std::pair<const std::pair<int, int>, Span>& entry : ds.pcurves)
            if (entry.first.first == index)
                entry.second = owned(project(
                    c,
                    tf,
                    tl,
                    ds.surface_of(ds.faces[entry.first.second]),
                    ds.poles(b, entry.first.second)
                ));
    }
};

}

void Filler::refine_block_ranges() {
    for (size_t i = 0; i < ds.blocks.size(); ++i) {
        PaveBlock& b = ds.blocks[i];
        b.first.vertex = ds.real(b.first.vertex);
        b.last.vertex = ds.real(b.last.vertex);

        if (ds.degenerated(b) || b.first.vertex == b.last.vertex)
            continue;

        BlockEnds ends{ds, static_cast<int>(i), b, whole_curve(ds, b), b.first.t, b.last.t};
        ends.tf = ends.closer(b.first);
        ends.tl = ends.closer(b.last);
        ends.keep_on_faces();

        if (ends.moves() && ends.pcurves_reach() && ends.stays_on_faces())
            ends.apply();
    }
}

}

namespace laika_cpp::bop {

DS fill(const BRep& a, const BRep& b, double fuzzy) {

    DS ds;
    ds.fuzzy = fuzzy;
    detail::Filler filler{ds};
    filler.init(a, b);
    filler.perform_vv();
    filler.perform_ve();
    filler.perform_ee();
    filler.perform_vf();
    filler.perform_ef();
    filler.make_blocks();
    filler.make_commons();
    filler.make_in_blocks();
    filler.common_tolerances();
    const std::vector<double> held = filler.snapshot_tolerances();
    filler.ff_held = held;
    filler.perform_ff();
    filler.fuse_section_ends();
    filler.update_pave_blocks();
    filler.post_treat_ff();
    filler.update_pave_blocks();
    filler.force_sections();
    filler.join_cut_blocks();
    filler.put_cut_blocks_in_faces();
    filler.put_se_in_other_faces();
    filler.correct_tolerances(held);
    filler.process_de();
    filler.refine_block_ranges();

    return ds;
}

}
