#include "bop_gaps.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_check.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace laika_cpp::bop {
namespace {

/// A plane face that may be one side of a gap.
struct Wall {
    int face = -1; // Face of the body.
    int solid = -1; // Solid the face bounds.
    Vector outward; // Normal pointing out of the solid.
    std::vector<int> edges; // Edges of all its wires.
    Box box; // Extent of its edges.
};

/// Two edges that run over each other.
struct Weld {
    int kept = -1; // Edge that stays.
    int gone = -1; // Edge replaced by it.
    bool against = false; // Whether the two run opposite ways.
    double apart = 0.0; // Largest distance between the two.
};

// ═══════════════════════════════════════════════════════════════════════════
// Walls back to back
// ═══════════════════════════════════════════════════════════════════════════

/// The solid of every face, or nothing where a face bounds none.
std::vector<int> solids_of_faces(const BRep& body) {

    std::vector<int> result(body.face_count(), -1);

    for (int s = 0; s < body.solid_count(); ++s)
        for (const BRepRef& shell : body.m_solids[s].shells)
            for (const BRepRef& face : body.m_shells[shell.index].faces)
                result[face.index] = s;

    if (std::find(result.begin(), result.end(), -1) != result.end())
        result.clear();

    return result;
}

/// The largest distance between two edges run through together, one of them backwards where told.
double distance_between(const BRep& body, const Weld& weld) {

    const Span kept = edge_span(body, weld.kept);
    Span gone = edge_span(body, weld.gone);
    double result = 0.0;

    if (weld.against)
        gone = gone.reversed();

    for (int k = 0; k <= 4; ++k)
        result = std::max(result, kept.at(k / 4.0).distance(gone.at(k / 4.0)));

    return result;
}

/// Whether the two edges of a weld run over each other, and which way.
bool meets(const BRep& body, Weld& weld) {

    if (weld.kept == weld.gone)
        return true;

    const BRepEdge& kept = body.m_edges[weld.kept];
    const BRepEdge& gone = body.m_edges[weld.gone];
    const double tolerance = 2.0 * std::max({kept.tolerance, gone.tolerance, 1e-7});

    if (kept.curve_3d_index < 0 || gone.curve_3d_index < 0)
        return false;

    for (const bool against : {false, true}) {
        weld.against = against;
        weld.apart = distance_between(body, weld);

        if (weld.apart <= tolerance)
            return true;
    }

    return false;
}

/// The edges of a face, wire by wire.
std::vector<int> edges_of(const BRep& body, int face) {

    std::vector<int> result;

    for (const BRepRef& wire : body.m_faces[face].wires)
        for (const BRepRef& use : body.m_wires[wire.index].edges)
            result.push_back(use.index);

    return result;
}

/// The welds that lay the boundary of one face on that of another, empty where the two differ.
std::vector<Weld> welds_between(const BRep& body, int kept, int gone) {

    std::vector<Weld> result;
    std::vector<int> others = edges_of(body, gone);

    for (const int edge : edges_of(body, kept)) {
        Weld weld;
        size_t k = 0;

        for (; k < others.size(); ++k) {
            weld = Weld{edge, others[k]};

            if (meets(body, weld))
                break;
        }

        if (k == others.size())
            return {};

        others.erase(others.begin() + k);
        result.push_back(weld);
    }

    if (!others.empty())
        result.clear();

    return result;
}

/// Order walls by the lower end of their boxes along x.
bool starts_before(const Wall& a, const Wall& b) {
    return a.box.lo[0] < b.box.lo[0];
}

/// The plane faces of a body in order along x.
std::vector<Wall> walls_of(const BRep& body, const std::vector<int>& solids) {

    std::vector<Wall> result;

    for (int f = 0; f < body.face_count(); ++f) {
        const Surface& surface = body.m_surfaces[body.m_faces[f].surface_index];

        if (surface.kind() != Surface::Kind::Plane)
            continue;

        Wall wall;
        wall.face = f;
        wall.solid = solids[f];
        wall.outward = surface.z();
        wall.edges = edges_of(body, f);

        if (body.face_orientation(f) == BRepOrientation::Reversed)
            wall.outward *= -1.0;

        for (const int edge : wall.edges) {
            if (body.m_edges[edge].curve_3d_index < 0)
                continue;

            const Span span = edge_span(body, edge);

            for (int k = 0; k <= 4; ++k)
                wall.box.add(span.at(k / 4.0));
        }

        result.push_back(wall);
    }

    std::sort(result.begin(), result.end(), starts_before);

    return result;
}

/// Whether two boxes have the same corners.
bool same_extent(const Box& a, const Box& b, double tolerance) {

    for (int axis = 0; axis < 3; ++axis) {
        if (std::abs(a.lo[axis] - b.lo[axis]) > tolerance)
            return false;

        if (std::abs(a.hi[axis] - b.hi[axis]) > tolerance)
            return false;
    }

    return true;
}

/// Whether two walls of one solid face opposite ways and have one extent.
bool may_close(const Wall& a, const Wall& b, double tolerance) {

    if (a.solid != b.solid || a.edges.size() != b.edges.size())
        return false;

    return a.outward.dot(b.outward) < 0.0 && same_extent(a.box, b.box, tolerance);
}

/// The pairs of faces of one solid that have the same boundary and face opposite ways.
std::vector<std::array<int, 2>> walls_back_to_back(const BRep& body) {

    const std::vector<int> solids = solids_of_faces(body);
    std::vector<std::array<int, 2>> result;
    double tolerance = 2e-7;

    if (solids.empty())
        return result;

    for (const BRepEdge& edge : body.m_edges)
        tolerance = std::max(tolerance, 2.0 * edge.tolerance);

    const std::vector<Wall> walls = walls_of(body, solids);

    for (size_t i = 0; i < walls.size(); ++i)
        for (size_t j = i + 1; j < walls.size(); ++j) {
            if (walls[j].box.lo[0] > walls[i].box.lo[0] + tolerance)
                break;

            if (!may_close(walls[i], walls[j], tolerance))
                continue;

            if (!welds_between(body, walls[i].face, walls[j].face).empty())
                result.push_back({walls[i].face, walls[j].face});
        }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Welding
// ═══════════════════════════════════════════════════════════════════════════

/// Put one vertex in the place of another at every edge.
void weld_vertex(BRep& body, int kept, int gone) {

    if (kept == gone)
        return;

    BRepVertex& vertex = body.m_vertices[kept];
    const BRepVertex& other = body.m_vertices[gone];
    const double reach = vertex.point.distance(other.point) + other.tolerance;
    vertex.tolerance = std::max(vertex.tolerance, reach);

    for (BRepEdge& edge : body.m_edges) {
        if (edge.start_vertex == gone)
            edge.start_vertex = kept;

        if (edge.end_vertex == gone)
            edge.end_vertex = kept;
    }
}

/// A pcurve use run through backwards, as a curve of its own.
int turned_pcurve(BRep& body, const BRepCurveOnSurface& use, bool second) {

    const std::pair<double, double> range = body.pcurve_range(use, second);
    int index = use.curve_2d_index;

    if (second)
        index = use.curve_2d_index_2;

    if (index < 0)
        return -1;

    const Curve turned = borrowed(body.m_curves_2d[index], range.second, range.first).copy();

    return body.add_curve_2d(turned);
}

/// Give the edge that stays the pcurves of the one it replaces.
void take_pcurves(BRep& body, const Weld& weld) {

    const std::vector<BRepCurveOnSurface> pcurves = body.m_edges[weld.gone].pcurves;

    for (const BRepCurveOnSurface& use : pcurves) {
        if (body.find_pcurve(weld.kept, use.surface_index))
            continue;

        BRepCurveOnSurface taken = use;

        if (weld.against) {
            taken = BRepCurveOnSurface();
            taken.surface_index = use.surface_index;
            taken.curve_2d_index = turned_pcurve(body, use, use.curve_2d_index_2 >= 0);

            if (use.curve_2d_index_2 >= 0)
                taken.curve_2d_index_2 = turned_pcurve(body, use, false);
        }

        body.m_edges[weld.kept].pcurves.push_back(taken);
    }
}

/// Put one edge in the place of another at every wire.
void weld_edge(BRep& body, const Weld& weld) {

    if (weld.kept == weld.gone)
        return;

    const BRepEdge gone = body.m_edges[weld.gone];
    BRepEdge& kept = body.m_edges[weld.kept];
    std::array<int, 2> ends = {gone.start_vertex, gone.end_vertex};

    if (weld.against)
        std::swap(ends[0], ends[1]);

    kept.tolerance = std::max({kept.tolerance, gone.tolerance, weld.apart});
    weld_vertex(body, kept.start_vertex, ends[0]);
    weld_vertex(body, kept.end_vertex, ends[1]);
    take_pcurves(body, weld);

    for (BRepWire& wire : body.m_wires)
        for (BRepRef& use : wire.edges) {
            if (use.index != weld.gone)
                continue;

            use.index = weld.kept;

            if (weld.against)
                use.orientation = brep_reverse(use.orientation);
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// Slits in wires
// ═══════════════════════════════════════════════════════════════════════════

/// The places in a loop of an edge run out and back along one pcurve, or its size twice.
std::array<size_t, 2> slit_in(const BRep& body, int surface, const std::vector<BRepRef>& loop) {

    const std::vector<BRepRef>::const_iterator end = loop.end();

    for (size_t i = 0; i < loop.size(); ++i) {
        const BRepCurveOnSurface* pcurve = body.find_pcurve(loop[i].index, surface);

        if (!pcurve || pcurve->curve_2d_index_2 >= 0)
            continue;

        const BRepRef back = {loop[i].index, brep_reverse(loop[i].orientation)};
        const std::vector<BRepRef>::const_iterator found = std::find(loop.begin() + i, end, back);

        if (found != end)
            return {i, static_cast<size_t>(found - loop.begin())};
    }

    return {loop.size(), loop.size()};
}

/// The area a loop runs around in the parameters of its face.
double area_of(const BRep& body, int face, const std::vector<BRepRef>& loop) {

    double result = 0.0;

    for (const BRepRef& use : loop) {
        const Span pcurve = pcurve_span(
            body,
            use.index,
            face,
            use.orientation
        );

        if (!pcurve.curve)
            continue;

        for (int k = 0; k < 16; ++k) {
            const Point p = pcurve.at(k / 16.0);
            const Point q = pcurve.at((k + 1) / 16.0);
            result += 0.5 * (p[0] * q[1] - p[1] * q[0]);
        }
    }

    return std::abs(result);
}

/// The loops a wire falls into without its slits, the widest first.
std::vector<std::vector<BRepRef>> loops_without_slits(const BRep& body, int face, int wire) {

    const int surface = body.m_faces[face].surface_index;
    std::vector<std::vector<BRepRef>> open = {body.m_wires[wire].edges};
    std::vector<std::vector<BRepRef>> result;

    while (!open.empty()) {
        const std::vector<BRepRef> loop = open.back();
        const std::array<size_t, 2> slit = slit_in(body, surface, loop);
        open.pop_back();

        if (loop.empty())
            continue;

        if (slit[0] == loop.size()) {
            result.push_back(loop);
            continue;
        }

        const std::vector<BRepRef> inner(loop.begin() + slit[0] + 1, loop.begin() + slit[1]);
        std::vector<BRepRef> outer(loop.begin(), loop.begin() + slit[0]);
        outer.insert(outer.end(), loop.begin() + slit[1] + 1, loop.end());
        open.push_back(inner);
        open.push_back(outer);
    }

    for (size_t k = 1; k < result.size(); ++k)
        if (area_of(body, face, result[k]) > area_of(body, face, result[0]))
            std::swap(result[0], result[k]);

    return result;
}

/// Take the slits out of the wires of a face, each wire becoming the loops it falls into.
void open_slits(BRep& body, int face) {

    std::vector<BRepRef> wires;

    for (const BRepRef& wire : std::vector<BRepRef>(body.m_faces[face].wires))
        for (const std::vector<BRepRef>& loop : loops_without_slits(body, face, wire.index))
            wires.push_back({body.add_wire(loop), wire.orientation});

    body.m_faces[face].wires = wires;
}

/// Whether a body is sound and encloses the volume of another.
bool encloses_the_same(const BRep& body, const BRep& other) {

    double gross = 0.0;
    const double volume = brep_check::solid_volume(other, &gross);
    const double change = std::abs(brep_check::solid_volume(body) - volume);

    return change <= 1e-7 * gross && brep_check::check(body).valid();
}

// ═══════════════════════════════════════════════════════════════════════════
// Patches that stop short of their bounds
// ═══════════════════════════════════════════════════════════════════════════

/// Carries freeform patches on until they hold the edges that bound them.
struct PatchCarrier {

    /// How far past its ends a patch must go.
    struct Lack {
        std::array<std::array<double, 2>, 2> more{}; // Lack at each end, by direction.
        double gap = 0.0; // Greatest distance of an edge from the patch.
    };

    BRep body; // Body worked on.
    double length = 0.0; // Distance an edge may be off its patch.
    bool changed = false; // Whether some patch was carried on.

    /// The edges on every surface.
    std::vector<std::vector<int>> edges_by_surface() const {

        std::vector<std::vector<int>> edges(body.m_surfaces.size());

        for (int e = 0; e < body.edge_count(); ++e)
            for (const BRepCurveOnSurface& pcurve : body.m_edges[e].pcurves)
                edges[pcurve.surface_index].push_back(e);

        return edges;
    }

    /// Whether some edge of a surface is held loosely and none lies on a seam or a pole.
    bool loose(int surface, const std::vector<int>& edges) const {

        bool found = false;

        for (int e : edges) {
            const BRepEdge& edge = body.m_edges[e];
            found = found || edge.tolerance > length;

            if (edge.degenerated || edge.curve_3d_index < 0)
                return false;

            for (const BRepCurveOnSurface& pcurve : edge.pcurves)
                if (pcurve.surface_index == surface && pcurve.curve_2d_index_2 >= 0)
                    return false;
        }

        return found;
    }

    /// Note what a patch lacks to hold a point.
    static void note_lack(const NurbsSurface& patch, const Point& p, Lack& lack) {

        const Surface surface(patch);
        const std::pair<double, double> foot = surface.closest_parameters(p);
        const std::array<double, 2> uv{foot.first, foot.second};
        const std::vector<Vector> jet = patch.evaluate(uv[0], uv[1], 1);
        const std::array<Vector, 2> along{jet[2], jet[1]};
        const Vector off = p - surface.point_at(uv[0], uv[1]);
        lack.gap = std::max(lack.gap, off.magnitude());

        for (int dir : {0, 1}) {
            const std::pair<double, double> domain = patch.domain(dir);
            const double eps = 1e-9 * (domain.second - domain.first);
            const double step = off.dot(along[dir]) / along[dir].dot(along[dir]);
            std::array<double, 2>& more = lack.more[dir];

            if (uv[dir] <= domain.first + eps)
                more[0] = std::max(more[0], -step);

            if (uv[dir] >= domain.second - eps)
                more[1] = std::max(more[1], step);
        }
    }

    /// What a patch lacks to hold its edges.
    Lack lack_of(const NurbsSurface& patch, const std::vector<int>& edges) const {

        constexpr int places = 32;
        Lack lack;

        for (int e : edges) {
            const Span span = edge_span(body, e);

            for (int k = 0; k <= places; ++k)
                note_lack(patch, span.at(static_cast<double>(k) / places), lack);
        }

        return lack;
    }

    /// The control points of a patch as one curve along a direction.
    static NurbsCurve rows_of(const NurbsSurface& patch, int dir) {

        const int size = patch.cv_size();
        const int across = patch.cv_count(1 - dir);
        NurbsCurve rows(
            size * across,
            false,
            patch.order(dir),
            patch.cv_count(dir)
        );
        rows.m_nurbsknot = patch.m_nurbsknot[dir];

        for (int k = 0; k < patch.cv_count(dir); ++k)
            for (int j = 0; j < across; ++j) {
                std::array<int, 2> at{j, j};
                at[dir] = k;
                std::copy_n(patch.cv(at[0], at[1]), size, rows.cv(k) + j * size);
            }

        return rows;
    }

    /// Put the control points of a patch back from one curve along a direction.
    static void put_rows(const NurbsCurve& rows, int dir, NurbsSurface& patch) {

        const int size = patch.cv_size();
        patch.m_nurbsknot[dir] = rows.m_nurbsknot;

        for (int k = 0; k < patch.cv_count(dir); ++k)
            for (int j = 0; j < patch.cv_count(1 - dir); ++j) {
                std::array<int, 2> at{j, j};
                at[dir] = k;
                std::copy_n(rows.cv(k) + j * size, size, patch.cv(at[0], at[1]));
            }
    }

    /// Carry a patch on along a direction by the parameters it lacks, false where it cannot.
    static bool carry_on(NurbsSurface& patch, int dir, const std::array<double, 2>& more) {

        if (more[0] == 0.0 && more[1] == 0.0)
            return true;

        const std::pair<double, double> domain = patch.domain(dir);
        const double longest = domain.second - domain.first;

        if (std::max(more[0], more[1]) > longest || patch.is_closed(dir))
            return false;

        NurbsCurve rows = rows_of(patch, dir);

        if (!rows.extend(domain.first - 1.25 * more[0], domain.second + 1.25 * more[1]))
            return false;

        put_rows(rows, dir, patch);

        return true;
    }

    /// Lay the edges of a surface on it anew and hold them as they run.
    void lay_edges(int surface, const std::vector<int>& edges) {
        for (int e : edges) {
            BRepEdge& edge = body.m_edges[e];
            const std::pair<double, double> range = body.edge_range(e);
            const Curve foot = project(
                body.m_curves_3d[edge.curve_3d_index],
                range.first,
                range.second,
                body.m_surfaces[surface]
            );

            for (BRepCurveOnSurface& pcurve : edge.pcurves)
                if (pcurve.surface_index == surface) {
                    pcurve.curve_2d_index = body.add_curve_2d(Curve2d(foot));
                    pcurve.range = {foot.domain().first, foot.domain().second};
                }

            edge.tolerance = 1e-7;
            body.m_vertices[edge.start_vertex].tolerance = 1e-7;
            body.m_vertices[edge.end_vertex].tolerance = 1e-7;
        }
    }

    /// Carry one patch on to its edges, false where that does not bring it to them.
    bool carry(int surface, const std::vector<int>& edges) {

        NurbsSurface patch = body.m_surfaces[surface].nurbs();
        const Lack before = lack_of(patch, edges);

        if (before.gap <= length)
            return true;

        for (int dir : {0, 1})
            if (!carry_on(patch, dir, before.more[dir]))
                return false;

        const Lack after = lack_of(patch, edges);

        if (!(after.gap <= 1e-3 * before.gap))
            return false;

        body.m_surfaces[surface] = Surface(patch);
        lay_edges(surface, edges);
        changed = true;

        return true;
    }

    /// Carry on every patch that stops short of its edges, false where none does or one cannot.
    bool run() {

        const std::vector<std::vector<int>> edges = edges_by_surface();
        std::vector<int> loosely;

        for (int s = 0; s < static_cast<int>(edges.size()); ++s)
            if (body.m_surfaces[s].kind() == Surface::Kind::Nurbs && loose(s, edges[s]))
                loosely.push_back(s);

        for (int s : loosely)
            if (!carry(s, edges[s]))
                return false;

        return changed;
    }
};

}

std::optional<BRep> with_patches_reaching(const BRep& body, double length) {

    PatchCarrier carrier{body, length};

    if (!carrier.run())
        return std::nullopt;

    return carrier.body;
}

std::optional<BRep> without_gaps(const BRep& body) {

    const std::vector<std::array<int, 2>> pairs = walls_back_to_back(body);

    if (pairs.empty())
        return std::nullopt;

    BRep open = body;
    std::vector<bool> dropped(body.face_count(), false);
    std::vector<BRepRef> faces;

    for (const std::array<int, 2>& pair : pairs) {
        if (dropped[pair[0]] || dropped[pair[1]])
            continue;

        for (const Weld& weld : welds_between(open, pair[0], pair[1]))
            weld_edge(open, weld);

        dropped[pair[0]] = true;
        dropped[pair[1]] = true;
    }

    for (int f = 0; f < body.face_count(); ++f) {
        if (dropped[f])
            continue;

        open_slits(open, f);
        faces.push_back({f, body.face_orientation(f)});
    }

    if (faces.empty())
        return std::nullopt;

    BRep result = subset(open, faces);
    faces = result.m_shells[0].faces;
    result.m_shells.clear();
    result.m_solids.clear();
    build_solids(result, faces);

    if (!encloses_the_same(result, body))
        return std::nullopt;

    return result;
}

double tight_gap(const DS& ds, const Face& fa, const Face& fb) {
    return fa.tolerance + fb.tolerance + std::max(ds.fuzzy, 1e-7) + 1e-6;
}

}
