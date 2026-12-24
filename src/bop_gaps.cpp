#include "bop_gaps.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "brep_check.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <set>
#include <utility>
#include <vector>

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

// ═══════════════════════════════════════════════════════════════════════════
// Crossings of nearly coincident faces
// ═══════════════════════════════════════════════════════════════════════════
namespace {

constexpr double confusion = 1e-7;

/// A place where two faces pass through each other.
struct Place {
    Point p; // The place, on both faces.
    Vector way; // Unit tangent of the crossing there.
    double angle = 0.0; // Sine of the angle between the faces there.
};

/// Where a crossing of two faces may end.
struct Stop {
    int vertex = -1; // Vertex there, -1 where there is none yet.
    int edge = -1; // Edge of a rim it was found on, -1 for none.
    Place place; // The place, moved onto both faces.
};

/// The curve of a crossing and how far it leaves the faces.
struct Course {
    std::shared_ptr<const Curve> world; // Curve in space.
    std::array<std::shared_ptr<const Curve>, 2> pcurves; // Its image on each face.
    std::vector<double> places; // Parameters of the points it passes.
    std::vector<double> offs; // Largest distance from its images between points in a row.
    double off = 1e300; // Largest of those distances.
};

/// Whether a list holds an index.
bool holds(const std::vector<int>& list, int index) {
    return std::find(list.begin(), list.end(), index) != list.end();
}

/// The distance of a point from the way between two others.
double beside(const Point& p, const Point& from, const Point& to) {

    const Vector step = to - from;
    const double length = step.dot(step);

    if (!(length > 0.0))
        return p.distance(from);

    return p.distance(from + step * std::clamp((p - from).dot(step) / length, 0.0, 1.0));
}

/// The vertices on the rim and at the cuts of a face.
std::vector<int> vertices_on(const DS& ds, int face) {

    std::vector<int> result = ds.face_vertices(face);

    for (int b : ds.face_blocks(face)) {
        result.push_back(ds.real(ds.blocks[b].first.vertex));
        result.push_back(ds.real(ds.blocks[b].last.vertex));
    }

    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Splitting shared blocks
// ═══════════════════════════════════════════════════════════════════════════

/// Put the pcurve of a block on a face anew.
void put_pcurve(DS& ds, int b, int face) {

    const PaveBlock& block = ds.blocks[b];
    ds.pcurves[{b, face}] = owned(project(
        ds.block_curve(block),
        block.first.t,
        block.last.t,
        ds.surface_of(ds.faces[face]),
        ds.poles(block, face)
    ));
}

/// Cut one block of an edge at a vertex and return the new second half.
int split_one(DS& ds, int b, int v) {

    const PaveBlock old = ds.blocks[b];
    const Curve& curve = ds.block_curve(old);
    const double t = parameter(
        curve,
        ds.vertices[v].point,
        std::min(old.first.t, old.last.t),
        std::max(old.first.t, old.last.t)
    );
    const int half = static_cast<int>(ds.blocks.size());
    const double off = curve.point_at(t).distance(ds.vertices[v].point);
    ds.vertices[v].tolerance = std::max(ds.vertices[v].tolerance, off + ds.block_tolerance(old));
    ds.blocks[b].last = {v, t};
    ds.blocks.push_back({old.edge, old.curve, {v, t}, old.last, -1, old.tolerance});

    if (old.edge >= 0) {
        Edge& edge = ds.edges[old.edge];
        edge.blocks.insert(std::find(edge.blocks.begin(), edge.blocks.end(), b) + 1, half);
        edge.paves.push_back({v, t});
    }

    for (size_t f = 0; f < ds.faces.size(); ++f)
        for (std::vector<int>* list : {&ds.faces[f].in_blocks, &ds.faces[f].sc_blocks}) {
            if (!holds(*list, b))
                continue;

            list->push_back(half);
            put_pcurve(ds, b, static_cast<int>(f));
            put_pcurve(ds, half, static_cast<int>(f));
        }

    return half;
}

/// Whether two blocks that are one run the same way.
bool same_way(const DS& ds, const PaveBlock& a, const PaveBlock& b) {

    if (a.first.vertex != a.last.vertex)
        return ds.real(a.first.vertex) == ds.real(b.first.vertex);

    const Point p = ds.block_point(a, 0.25);

    return p.distance(ds.block_point(b, 0.25)) <= p.distance(ds.block_point(b, 0.75));
}

/// Cut a block and the blocks that are one with it at a vertex.
void split_shared(DS& ds, int b, int v) {

    const PaveBlock whole = ds.blocks[b];
    std::vector<int> heads;
    std::vector<int> tails;

    for (int k : ds.family(b)) {
        const bool along = same_way(ds, whole, ds.blocks[k]);
        const int half = split_one(ds, k, v);

        if (along) {
            heads.push_back(k);
            tails.push_back(half);
        } else {
            heads.push_back(half);
            tails.push_back(k);
        }
    }

    if (whole.common < 0)
        return;

    ds.commons[whole.common].blocks = heads;
    ds.commons.push_back({tails});

    for (int k : heads)
        ds.blocks[k].common = whole.common;

    for (int k : tails)
        ds.blocks[k].common = static_cast<int>(ds.commons.size()) - 1;
}

/// The faces that hold a block.
std::vector<int> faces_with(const DS& ds, int b) {

    std::vector<int> found;

    for (size_t f = 0; f < ds.faces.size(); ++f)
        if (!ds.faces[f].edges.empty() && ds.face_has(static_cast<int>(f), b))
            found.push_back(static_cast<int>(f));

    return found;
}

/// Whether nothing lies between two points but faces that touch each other.
bool touch_between(
    const DS& ds,
    const std::vector<int>& faces,
    const Point& p,
    const Point& q
) {

    const double held = 2.0 * std::max(ds.fuzzy, confusion);

    for (double s : {0.0, 0.25, 0.5, 0.75, 1.0})
        for (int face : faces)
            if (ds.surface_of(ds.faces[face]).distance(p + (q - p) * s) > held)
                return false;

    return true;
}

/// The point of a block nearest to a point.
Point foot_on(const DS& ds, const PaveBlock& block, const Point& p) {

    const Curve& curve = ds.block_curve(block);

    return curve.point_at(parameter(
        curve,
        p,
        std::min(block.first.t, block.last.t),
        std::max(block.first.t, block.last.t)
    ));
}

/// Whether the place of a block nearest to a point is clear of the ends of the block.
bool within_ends(const DS& ds, const PaveBlock& block, const Point& p) {

    const Point foot = foot_on(ds, block, p);
    const double clear = foot.distance(p) + ds.block_tolerance(block);

    for (int end : {ds.real(block.first.vertex), ds.real(block.last.vertex)}) {
        const Vertex& vertex = ds.vertices[end];

        if (foot.distance(vertex.point) <= vertex.tolerance + clear)
            return false;
    }

    return true;
}

/// How far a block runs off another at most, 1e300 for too far; a cut may where faces touch.
double spread_of(const DS& ds, int a, int b) {

    const PaveBlock& one = ds.blocks[a];
    const PaveBlock& other = ds.blocks[b];
    const Vertex& first = ds.vertices[ds.real(other.first.vertex)];
    const Vertex& last = ds.vertices[ds.real(other.last.vertex)];
    const double held = ds.block_tolerance(one) + ds.block_tolerance(other) +
        std::max(ds.fuzzy, confusion);
    const double wide = 0.02 * ds.block_point(other, 0.0).distance(ds.block_point(other, 0.5));
    const bool cut = one.edge < 0 || other.edge < 0;
    std::vector<int> faces;
    double worst = 0.0;

    for (int k = 0; k <= 8; ++k) {
        const Point p = ds.block_point(one, k / 8.0);

        if (p.distance(first.point) <= first.tolerance || p.distance(last.point) <= last.tolerance)
            continue;

        const Point q = foot_on(ds, other, p);
        worst = std::max(worst, std::min(p.distance(q), held));

        if (p.distance(q) <= held)
            continue;

        if (!cut || p.distance(q) > wide)
            return 1e300;

        if (faces.empty()) {
            faces = faces_with(ds, a);
            const std::vector<int> more = faces_with(ds, b);
            faces.insert(faces.end(), more.begin(), more.end());
        }

        if (!touch_between(
                ds,
                faces,
                p,
                q
            ))
            return 1e300;
    }

    return worst;
}

/// Whether two blocks between the same vertices are as good as one.
bool along(const DS& ds, int a, int b) {

    const PaveBlock& one = ds.blocks[a];
    const PaveBlock& other = ds.blocks[b];

    if (ds.image(a) == ds.image(b) || ds.block_key(one) != ds.block_key(other))
        return false;

    if (ds.degenerated(one) || ds.degenerated(other))
        return false;

    return spread_of(ds, a, b) < 1e300 && spread_of(ds, b, a) < 1e300;
}

/// Let a face hold one of the blocks that are one, none where one bounds it.
void hold_once(DS& ds, int face, const std::vector<int>& blocks) {

    bool held = ds.face_bounded(face, blocks.front());

    for (std::vector<int>* list : {&ds.faces[face].in_blocks, &ds.faces[face].sc_blocks})
        for (int b : blocks) {
            if (!holds(*list, b))
                continue;

            if (held)
                list->erase(std::find(list->begin(), list->end(), b));

            held = true;
        }
}

/// Make two blocks that run along each other and those that are one with either one block.
void join_blocks(DS& ds, int a, int b) {

    const double tolerance = std::max(spread_of(ds, a, b), spread_of(ds, b, a));
    const int common = static_cast<int>(ds.commons.size());
    std::vector<int> all = ds.family(a);
    const std::vector<int> others = ds.family(b);
    all.insert(all.end(), others.begin(), others.end());
    ds.commons.push_back({all});

    for (int k : all) {
        if (ds.blocks[k].common >= 0)
            ds.commons[ds.blocks[k].common].blocks.clear();

        ds.blocks[k].common = common;
        ds.blocks[k].tolerance = std::max(ds.block_tolerance(ds.blocks[k]), tolerance);
    }

    for (size_t f = 0; f < ds.faces.size(); ++f)
        hold_once(ds, static_cast<int>(f), all);
}

// ═══════════════════════════════════════════════════════════════════════════
// Drawing cuts
// ═══════════════════════════════════════════════════════════════════════════

/// Draws the crossings of two faces that run close to each other and lack a cut.
struct CutDrawer {
    DS& ds; // Data structure to draw them in.
    std::array<int, 2> faces; // Face of the first operand and face of the second.
    bool loose = false; // Whether crossings end at the first stop that is as good as on them.
    bool rough = false; // Whether few samples do and the faces may part on the way to a vertex.
    double size = 0.0; // Longest side of the boxes of the faces.
    std::vector<int> shared{}; // Vertices both faces hold.
    std::vector<Stop> stops{}; // Places a crossing may start and end at.

    // ═══════════════════════════════════════════════════════════════════════════
    // Places on both faces
    // ═══════════════════════════════════════════════════════════════════════════

    /// The most the faces lie apart by where they touch.
    double tight() const {
        return tight_gap(ds, ds.faces[faces[0]], ds.faces[faces[1]]);
    }

    /// The surface of one of the faces.
    const Surface& surface(int side) const {
        return ds.surface_of(ds.faces[faces[side]]);
    }

    /// The parameters of one of the surfaces nearest to a point.
    Point foot(int side, const Point& p) const {

        const std::pair<double, double> uv = surface(side).closest_parameters(p);

        return Point(uv.first, uv.second, 0);
    }

    /// How high the second face runs over the first at a point near both.
    double height(const Point& p) const {

        const Point ua = foot(0, p);
        const Point q = surface(0).point_at(ua[0], ua[1]);
        const Point ub = foot(1, q);

        return (surface(1).point_at(ub[0], ub[1]) - q)
            .dot(surface(0).normal_at(ua[0], ua[1]).normalized());
    }

    /// Move a point by no more than a limit to where the faces cross, false where they do not.
    bool settle(const Point& from, double limit, Place& place) const {

        place.p = from;

        for (int k = 0; k < 12; ++k) {
            const Point ua = foot(0, place.p);
            const Point q = surface(0).point_at(ua[0], ua[1]);
            const Point ub = foot(1, q);
            const Vector na = surface(0).normal_at(ua[0], ua[1]).normalized();
            const Vector nb = surface(1).normal_at(ub[0], ub[1]).normalized();
            const Vector rise = nb - na * na.dot(nb);
            const double slope = rise.dot(rise);

            if (!(slope > 1e-22) || q.distance(from) > limit)
                return false;

            const Vector gap = q - surface(1).point_at(ub[0], ub[1]);
            const double high = gap.dot(nb);
            const Vector step = rise * (-high / slope);
            place.way = na.cross(rise).normalized();
            place.angle = std::sqrt(slope);

            if (step.magnitude() <= 1e-3 * confusion || (k > 3 && std::abs(high) <= 1e-13)) {
                place.p = q;

                return std::abs(high) <= confusion && gap.magnitude() <= play(place);
            }

            place.p = q + step;
        }

        return false;
    }

    /// How far along the faces they stay as good as in touch around a place on their crossing.
    double play(const Place& place) const {
        return std::min(confusion / place.angle, 0.01 * size);
    }

    /// Whether a point lies in both faces.
    bool in_faces(const Point& p) const {

        for (int side : {0, 1})
            if (ds.faces[faces[side]].region.state(foot(side, p)) < 0)
                return false;

        return true;
    }

    /// Whether the way between two points leads through the inside of both faces.
    bool across(const Point& p, const Point& q) const {

        const Point middle = p + (q - p) * 0.5;

        for (int side : {0, 1})
            if (ds.faces[faces[side]].region.state(foot(side, middle)) != 1)
                return false;

        return true;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Stops
    // ═══════════════════════════════════════════════════════════════════════════

    /// Whether two stops are one place: as good as one, and not on opposite rims of the faces.
    bool one_place(const Stop& known, const Stop& stop) const {

        if (stop.vertex >= 0 && known.vertex == stop.vertex)
            return true;

        if (known.place.p.distance(stop.place.p) > play(stop.place))
            return false;

        return known.edge == stop.edge || !across(known.place.p, stop.place.p);
    }

    /// Let crossings end at the vertices both faces hold that are as good as on one.
    void add_vertex_stops() {

        for (int v : shared) {
            Stop stop;
            stop.vertex = v;
            const Vertex& vertex = ds.vertices[v];
            const double limit = std::max(vertex.tolerance, 0.01 * size);

            if (!settle(vertex.point, limit, stop.place) || stop.place.angle > 0.1)
                continue;

            const double off = vertex.point.distance(stop.place.p);

            if (off <= vertex.tolerance + play(stop.place))
                stops.push_back(stop);
        }
    }

    /// The place on a block between two where the faces change sides.
    double turnover(const PaveBlock& block, double from, double to) const {

        const bool above = height(ds.block_point(block, from)) > 0.0;

        for (int k = 0; k < 50; ++k) {
            const double middle = 0.5 * (from + to);

            if ((height(ds.block_point(block, middle)) > 0.0) == above)
                from = middle;
            else
                to = middle;
        }

        return 0.5 * (from + to);
    }

    /// Whether both faces hold a vertex and touch there, as good as anywhere near it.
    bool touching(int v, double loose) const {

        const double held = std::min(ds.vertices[v].tolerance + loose, tight());

        return holds(shared, v) && std::abs(height(ds.vertices[v].point)) <= held;
    }

    /// The vertex of either face nearest to a place whose ball reaches as far, -1 for none.
    int vertex_near(const Place& place, double loose) const {

        int found = -1;
        double limit = loose + play(place);

        for (int face : faces)
            for (int v : vertices_on(ds, face)) {
                const Vertex& vertex = ds.vertices[v];
                const double off = vertex.point.distance(place.p) - vertex.tolerance;

                if (off <= limit) {
                    found = v;
                    limit = off;
                }
            }

        return found;
    }

    /// Whether the faces stay in touch along a block from a place on it to one of its ends.
    bool touch_as_far_as(const PaveBlock& block, const Point& p, int end) const {

        const double from = parameter(
            ds.block_curve(block),
            p,
            std::min(block.first.t, block.last.t),
            std::max(block.first.t, block.last.t)
        );
        double to = block.last.t;

        if (ds.real(block.first.vertex) == end)
            to = block.first.t;

        for (int k = 1; k <= 8; ++k)
            if (std::abs(height(ds.block_curve(block).point_at(std::lerp(from, to, k / 8.0)))) >
                2.0 * std::max(ds.fuzzy, confusion))
                return false;

        return true;
    }

    /// The vertex that stands for a place on a block, one of its ends first, -1 for none.
    int vertex_at(const PaveBlock& block, const Place& place) const {

        const double loose = ds.block_tolerance(block) + confusion;

        for (int v : {ds.real(block.first.vertex), ds.real(block.last.vertex)}) {
            const Vertex& vertex = ds.vertices[v];
            const double off = vertex.point.distance(place.p);

            if (off <= vertex.tolerance + loose + play(place))
                return v;

            if (off <= 0.1 * size && touching(v, loose) &&
                (rough || touch_as_far_as(block, place.p, v)))
                return v;
        }

        return vertex_near(place, loose);
    }

    /// The stop at a place of a block, made where there is none, -1 where the faces do not cross.
    int stop_on(const PaveBlock& block, double s) {

        Stop stop;

        if (!settle(ds.block_point(block, s), 0.01 * size, stop.place) || stop.place.angle > 0.1)
            return -1;

        stop.vertex = vertex_at(block, stop.place);
        stop.edge = block.edge;

        for (size_t i = 0; i < stops.size(); ++i) {
            Stop& known = stops[i];

            if (!one_place(known, stop))
                continue;

            if (known.vertex < 0)
                known = stop;
            else if (known.edge < 0)
                known.edge = stop.edge;

            return static_cast<int>(i);
        }

        stops.push_back(stop);

        return static_cast<int>(stops.size()) - 1;
    }

    /// Number of steps along a rim to see its ripples by, four per NURBS control point up to 384.
    int ripple_steps() const {

        int most = 8;

        if (rough)
            return 4 * most;

        for (int side : {0, 1})
            if (surface(side).kind() == Surface::Kind::Nurbs)
                for (int axis : {0, 1})
                    most = std::max(most, surface(side).nurbs().cv_count(axis));

        return std::min(4 * most, 384);
    }

    /// The heights along a block of a rim, 0 where the other face does not reach or both touch.
    std::vector<double> heights(const PaveBlock& block, int other, bool shared) const {

        const int n = ripple_steps();
        std::vector<double> result(n + 1, 0.0);

        for (int i = 0; i <= n; ++i) {
            const Point p = ds.block_point(block, static_cast<double>(i) / n);

            if (!shared && ds.faces[faces[other]].region.state(foot(other, p)) < 0)
                continue;

            const double high = height(p);

            if (std::abs(high) > confusion)
                result[i] = high;
        }

        return result;
    }

    /// Let crossings end where the faces change sides along a block of a rim.
    void add_block_stops(int b, int other) {

        const PaveBlock& block = ds.blocks[b];
        const Box& reach = ds.faces[faces[other]].box;

        if (ds.degenerated(block) || !ds.edges[block.edge].box.overlaps(reach))
            return;

        const std::vector<double> high = heights(block, other, ds.face_has(faces[other], b));
        const double n = static_cast<double>(high.size() - 1);
        int last = 0;

        for (int i = 0; i < static_cast<int>(high.size()); ++i) {
            if (high[i] == 0.0)
                continue;

            if (high[i] * high[last] < 0.0)
                stop_on(block, turnover(block, last / n, i / n));

            last = i;
        }
    }

    /// Whether the faces run nearly along each other at a vertex both hold.
    bool grazing() const {

        for (int v : shared) {
            const Point ua = foot(0, ds.vertices[v].point);
            const Point ub = foot(1, ds.vertices[v].point);
            const Vector na = surface(0).normal_at(ua[0], ua[1]).normalized();
            const Vector nb = surface(1).normal_at(ub[0], ub[1]).normalized();

            if (na.cross(nb).magnitude() < 0.1)
                return true;
        }

        return false;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Following a crossing
    // ═══════════════════════════════════════════════════════════════════════════

    /// Whether a stop is as good as the one a crossing starts at.
    bool as_start(size_t i, int start) const {

        if (start < 0)
            return false;

        const Place& first = stops[start].place;

        return stops[i].place.p.distance(first.p) <= play(first);
    }

    /// Of the stops as good as one, the first on the way.
    int first_of(int stop, const Vector& way) const {

        const Place& place = stops[stop].place;
        const double reach = play(place);
        int first = stop;

        for (size_t i = 0; i < stops.size(); ++i) {
            const Point& p = stops[i].place.p;
            const double before = (stops[first].place.p - p).dot(way);

            if (before > 0.0 && p.distance(place.p) <= reach)
                first = static_cast<int>(i);
        }

        return first;
    }

    /// The first stop ahead beside a step within a limit, not as good as the start, -1 for none.
    int stop_beside(
        int start,
        const Point& from,
        const Point& to,
        double limit
    ) const {

        const Vector way = (to - from).normalized();
        int found = -1;

        for (size_t i = 0; i < stops.size(); ++i) {
            const Point& p = stops[i].place.p;
            const double off = beside(p, from, to);
            const bool ahead = (p - from).dot(way) > confusion;

            if (static_cast<int>(i) == start || !ahead || (loose && as_start(i, start)))
                continue;

            if (off <= limit) {
                found = static_cast<int>(i);
                limit = off;
            }
        }

        if (found < 0)
            return -1;

        const int first = first_of(found, way);
        const bool ahead = (stops[first].place.p - from).dot(way) > confusion;

        if (first == start || !ahead || (loose && as_start(first, start)))
            return found;

        return first;
    }

    /// Take one step that turns little, shortened until it does; false where none is found.
    bool advance(
        const Place& from,
        double sense,
        double& step,
        Place& to
    ) const {

        while (step > confusion) {
            const Point ahead = from.p + from.way * (sense * step);

            if (settle(ahead, 0.25 * step, to) && to.way.dot(from.way) > 0.995)
                return true;

            step *= 0.5;
        }

        return false;
    }

    /// The block of a rim nearest to a point within a limit, -1 for none.
    int rim_at(const Point& p, double limit) const {

        int nearest = -1;

        for (int face : faces)
            for (int e : ds.faces[face].edges)
                for (int b : ds.edges[e].blocks) {
                    const double off = ds.off_block(ds.blocks[b], p, limit);

                    if (off < limit) {
                        nearest = b;
                        limit = off;
                    }
                }

        return nearest;
    }

    /// The stop where a step leaves the faces, made on the edge it crosses, -1 for none.
    int stop_at_rim(int start, const Place& inside, const Place& outside) {

        const int known = stop_beside(
            start,
            inside.p,
            outside.p,
            play(outside)
        );

        if (known >= 0)
            return known;

        Point in = inside.p;
        Point out = outside.p;

        for (int k = 0; k < 40; ++k) {
            const Point middle = in + (out - in) * 0.5;

            if (in_faces(middle))
                in = middle;
            else
                out = middle;
        }

        const int b = rim_at(in, 0.01 * size);

        if (b < 0)
            return -1;

        const PaveBlock& block = ds.blocks[b];
        const double t = parameter(
            ds.block_curve(block),
            in,
            std::min(block.first.t, block.last.t),
            std::max(block.first.t, block.last.t)
        );
        const int stop = stop_on(block, (t - block.first.t) / (block.last.t - block.first.t));

        if (stop == start)
            return -1;

        return stop;
    }

    /// The stop where the faces grow tangent and a crossing meets another, -1 for none.
    int stop_at_tangency(int start, const Place& last) {

        int found = -1;
        double limit = play(last);

        for (int v : shared) {
            const double off = ds.vertices[v].point.distance(last.p);

            if (off <= limit && touching(v, confusion)) {
                found = v;
                limit = off;
            }
        }

        if (found < 0 && last.angle > 0.01 * stops[start].place.angle)
            return -1;

        for (size_t i = 0; i < stops.size(); ++i)
            if (found >= 0 && stops[i].vertex == found && static_cast<int>(i) != start)
                return static_cast<int>(i);

        if (found >= 0 && stops[start].vertex == found)
            return -1;

        const int rim = rim_at(last.p, play(last));
        Stop stop;
        stop.vertex = found;
        stop.place = {last.p, Vector(0.0, 0.0, 0.0), last.angle};

        if (found >= 0)
            stop.place.p = ds.vertices[found].point;
        else if (rim >= 0) {
            stop.place.p = foot_on(ds, ds.blocks[rim], last.p);
            stop.edge = ds.blocks[rim].edge;
        }

        stops.push_back(stop);

        return static_cast<int>(stops.size()) - 1;
    }

    /// The stop where a crossing can go no further, -1 for none.
    int stop_at_last(int start, const Place& last) {

        const int stop = stop_at_rim(start, last, last);

        if (stop >= 0 || !in_faces(last.p))
            return stop;

        return stop_at_tangency(start, last);
    }

    /// How far beside a step a stop may lie to end the crossing.
    double catching(const Place& from, const Place& to) const {

        const double near = 0.1 * from.p.distance(to.p);

        if (loose)
            return std::max(near, play(to));

        return near;
    }

    /// Follow the crossing from one stop to the next, -1 where it leaves the faces at none.
    int follow(
        int start,
        double sense,
        double longest,
        std::vector<Point>& points
    ) {

        const Place first = stops[start].place;
        Place here = first;
        double step = 0.25 * longest;
        int skipped = start;
        points = {here.p};

        for (int k = 0; k < 1000; ++k) {
            const bool leaving = points.size() == 1;
            Place next;

            if (!advance(
                here,
                sense,
                step,
                next
            )) {
                if (leaving)
                    return -1;

                return stop_at_last(start, here);
            }

            const bool inside = in_faces(next.p);
            const bool clear = !loose || here.p.distance(first.p) > 2.0 * play(first);

            if (points.size() > 3 && clear)
                skipped = -1;

            int stop = stop_beside(
                skipped,
                here.p,
                next.p,
                catching(here, next)
            );

            if (stop < 0 && !inside && leaving) {
                step *= 0.25;
                continue;
            }

            if (stop < 0 && !inside)
                stop = stop_at_rim(skipped, here, next);

            if (stop >= 0)
                points.push_back(stops[stop].place.p);

            if (stop >= 0 || !inside)
                return stop;

            points.push_back(next.p);
            here = next;
            step = std::min(1.5 * step, longest);
        }

        return -1;
    }

    /// Where a crossing ends at a stop: its vertex, or the place where one is to be made.
    Point end_at(int stop) const {

        if (stops[stop].vertex < 0)
            return stops[stop].place.p;

        return ds.vertices[stops[stop].vertex].point;
    }

    /// Drop the points crowded together where the steps shrank toward the end of a crossing.
    static void spread(std::vector<Point>& points) {

        for (size_t n = points.size(); n > 3; n = points.size()) {
            const double last = points[n - 1].distance(points[n - 2]);

            if (last >= points[n - 2].distance(points[n - 3]))
                return;

            points.erase(points.end() - 2);
        }
    }

    /// Shift the points smoothly along the first face until they end at the stops.
    void join_ends(int from, int to, std::vector<Point>& points) const {

        const Vector first = end_at(from) - points.front();
        const Vector last = end_at(to) - points.back();
        std::vector<double> run{0.0};

        for (size_t i = 1; i < points.size(); ++i)
            run.push_back(run.back() + points[i].distance(points[i - 1]));

        for (size_t i = 0; i < points.size(); ++i) {
            double s = static_cast<double>(i) / static_cast<double>(points.size() - 1);

            if (run.back() > 0.0)
                s = run[i] / run.back();

            const Point uv = foot(0, points[i] + first * (1.0 - s) + last * s);
            points[i] = surface(0).point_at(uv[0], uv[1]);
        }
    }

    /// Measure how far a course lies off its images between the points it passes.
    void measure(Course& course) const {

        const std::pair<double, double> range = course.world->domain();
        course.offs.assign(course.places.size() - 1, 0.0);
        course.off = 0.0;

        for (int side : {0, 1}) {
            const Span image = ranged(
                course.pcurves[side],
                range,
                range.first,
                range.second
            );

            for (size_t i = 0; i < course.offs.size(); ++i)
                for (double f : {0.125, 0.375, 0.625, 0.875}) {
                    const double t = course.places[i] +
                        f * (course.places[i + 1] - course.places[i]);
                    const Point uv = image.at((t - range.first) / (range.second - range.first));
                    const Point on = surface(side).point_at(uv[0], uv[1]);
                    const double off = on.distance(course.world->point_at(t));

                    if (!(off <= course.offs[i]))
                        course.offs[i] = off;
                }
        }

        for (double off : course.offs)
            if (!(off <= course.off))
                course.off = off;
    }

    /// The pcurve on one of the faces of a curve that passes points at parameters.
    std::shared_ptr<const Curve> imaged(
        int side,
        const std::vector<Point>& points,
        const std::vector<double>& places
    ) const {

        const std::array<double, 2> period = surface_period(surface(side));
        std::vector<Point> feet;

        for (const Point& p : points) {
            Point uv = foot(side, p);

            for (int axis : {0, 1})
                if (!feet.empty() && period[axis] > 0.0)
                    uv[axis] = feet.back()[axis] +
                        std::remainder(uv[axis] - feet.back()[axis], period[axis]);

            feet.push_back(uv);
        }

        return std::make_shared<const Curve>(NurbsCurve::create_interpolated(feet, places));
    }

    /// Fit a course through points on both faces, a line where they lie on one.
    Course fitted(const std::vector<Point>& points) const {

        std::vector<double> places{0.0};
        double bend = 0.0;
        Course course;

        for (size_t i = 1; i < points.size(); ++i) {
            const double length = points[i].distance(points[i - 1]);

            if (!(length > 0.0))
                return course;

            places.push_back(places.back() + length);
            bend = std::max(bend, beside(points[i], points.front(), points.back()));
        }

        if (bend <= 0.01 * confusion)
            course.world = std::make_shared<const Curve>(
                Curve::line(points.front(), points.back())
            );
        else
            course.world = std::make_shared<const Curve>(
                NurbsCurve::create_interpolated(points, places)
            );

        const std::pair<double, double> range = course.world->domain();

        for (int side : {0, 1})
            if (bend <= 0.01 * confusion)
                course.pcurves[side] = std::make_shared<const Curve>(project(
                    *course.world,
                    range.first,
                    range.second,
                    surface(side)
                ));
            else
                course.pcurves[side] = imaged(side, points, places);

        for (double place : places)
            course.places.push_back(
                range.first + place / places.back() * (range.second - range.first)
            );

        measure(course);

        return course;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Putting cuts in
    // ═══════════════════════════════════════════════════════════════════════════

    /// Whether a course goes no farther from the stop it starts at than the faces play there.
    bool collapsed(int from, int to, const Course& course) const {

        const std::pair<double, double> range = course.world->domain();
        double held = 10.0 * confusion;

        if (stops[from].vertex >= 0)
            held += ds.vertices[stops[from].vertex].tolerance;

        if (from == to)
            held = std::max(held, play(stops[from].place));

        for (double s : {0.25, 0.5, 0.75, 1.0}) {
            const Point p = course.world->point_at(range.first + s * (range.second - range.first));

            if (p.distance(end_at(from)) > held)
                return false;
        }

        return true;
    }

    /// Whether a block of both faces already runs along a course between two stops.
    bool drawn(int from, int to, const Course& course) const {

        const std::pair<int, int> ends = std::minmax(stops[from].vertex, stops[to].vertex);
        const std::pair<double, double> range = course.world->domain();
        Point middle = course.world->point_at(0.5 * (range.first + range.second));
        const double length = course.world->point_at(range.first).distance(middle);
        double loosest = 0.0;
        double loose = 0.0;
        Place place;

        if (settle(middle, 0.01 * size, place)) {
            loose = play(place);
            middle = place.p;
        }

        for (int stop : {from, to})
            if (stops[stop].vertex >= 0)
                loosest = std::max(loosest, ds.vertices[stops[stop].vertex].tolerance);

        for (int b : ds.face_blocks(faces[0])) {
            const PaveBlock& block = ds.blocks[b];
            double reach = ds.block_tolerance(block) + tight();
            const bool same = ds.block_key(block) == ends;

            if (!ds.face_has(faces[1], b))
                continue;

            if (block.curve >= 0)
                reach = std::max(reach, loose);

            if (same)
                reach = std::max({reach, 0.1 * length, loosest});

            if (ds.off_block(block, middle, reach) > reach)
                continue;

            if (same || within_ends(ds, block, middle))
                return true;
        }

        return false;
    }

    /// The block of an edge that passes a vertex, however far where sure, -1 for none.
    int block_past(int edge, int v, bool sure) const {

        int found = -1;
        double least = 1e300;
        const Vertex& vertex = ds.vertices[v];

        for (int b : ds.edges[edge].blocks) {
            const PaveBlock& block = ds.blocks[b];
            const double held = vertex.tolerance + ds.block_tolerance(block) + ds.fuzzy;
            const double off = ds.off_block(block, vertex.point);

            if (off < least && (off <= held || sure) && within_ends(ds, block, vertex.point)) {
                found = b;
                least = off;
            }
        }

        return found;
    }

    /// The vertices the blocks of an edge end at.
    std::vector<int> vertices_of(int edge) const {

        std::vector<int> found;

        for (int b : ds.edges[edge].blocks) {
            found.push_back(ds.real(ds.blocks[b].first.vertex));
            found.push_back(ds.real(ds.blocks[b].last.vertex));
        }

        return found;
    }

    /// The vertex an edge has within the tolerances of a vertex, -1 for none.
    int end_near(int edge, int v) const {

        const Vertex& vertex = ds.vertices[v];

        for (int w : vertices_of(edge)) {
            const double apart = ds.vertices[w].point.distance(vertex.point);

            if (apart <= ds.vertices[w].tolerance + vertex.tolerance + ds.fuzzy)
                return w;
        }

        return -1;
    }

    /// Make two vertices one where blocks, stops and faces hold them.
    void join_vertices(int v, int w) {

        ds.merge({v, w});

        for (PaveBlock& block : ds.blocks) {
            block.first.vertex = ds.real(block.first.vertex);
            block.last.vertex = ds.real(block.last.vertex);
        }

        for (Stop& stop : stops)
            if (stop.vertex >= 0)
                stop.vertex = ds.real(stop.vertex);

        for (int& vertex : shared)
            vertex = ds.real(vertex);
    }

    /// The blocks of a face's rim that end at a vertex.
    std::vector<int> rims_at(int face, int v) const {

        std::vector<int> found;

        for (int e : ds.faces[face].edges)
            for (int b : ds.edges[e].blocks) {
                const std::pair<int, int> ends = ds.block_key(ds.blocks[b]);

                if (ends.first == v || ends.second == v)
                    found.push_back(b);
            }

        return found;
    }

    /// Make blocks of both rims one where they leave a vertex along each other to another.
    void join_rims(int v) {

        for (int a : rims_at(faces[0], v))
            for (int b : rims_at(faces[1], v))
                if (along(ds, a, b))
                    join_blocks(ds, a, b);
    }

    /// Cut an edge at a vertex it passes, or make that one with the vertex the edge has there.
    void cut_edge(int edge, int v, bool sure) {

        if (holds(vertices_of(edge), v))
            return;

        const int b = block_past(edge, v, sure);

        if (b >= 0) {
            split_shared(ds, b, v);
            return;
        }

        const int end = end_near(edge, v);

        if (end >= 0)
            join_vertices(v, end);
    }

    /// Cut the rim of a face where it passes a vertex.
    void cut_rim(int face, int v) {

        for (int e : ds.faces[face].edges)
            cut_edge(e, ds.real(v), false);
    }

    /// Whether a cut is the only block of a face that ends at a vertex.
    bool ends_alone(int cut, int face, int v) const {

        for (int b : ds.face_blocks(face)) {
            const std::pair<int, int> ends = ds.block_key(ds.blocks[b]);

            if (b != cut && (ends.first == v || ends.second == v))
                return false;
        }

        return true;
    }

    /// Cut the rims where they pass an end of a cut that nothing else goes on from.
    void cut_rims_at_cuts() {

        const std::vector<int> cuts = ds.faces[faces[0]].sc_blocks;

        for (int b : cuts)
            for (int face : faces)
                for (const Pave& end : {ds.blocks[b].first, ds.blocks[b].last})
                    if (ds.face_has(faces[1], b) && ends_alone(b, face, ds.real(end.vertex)))
                        cut_rim(face, end.vertex);
    }

    /// The vertex of a stop, made where there is none, with the rims that pass it cut there.
    int vertex_of(Stop& stop) {

        if (stop.vertex < 0)
            stop.vertex = ds.add_vertex(stop.place.p, confusion);

        if (stop.edge >= 0)
            cut_edge(stop.edge, stop.vertex, true);

        for (int face : faces)
            cut_rim(face, stop.vertex);

        join_rims(stop.vertex);

        return stop.vertex;
    }

    /// Put a course between two stops on both faces.
    void put(int from, int to, const Course& course) {

        vertex_of(stops[from]);
        const int w = vertex_of(stops[to]);
        const int v = stops[from].vertex;
        const std::pair<double, double> range = course.world->domain();
        const double tolerance = std::max(course.off, confusion);
        const Pave first{v, range.first};
        const Pave last{w, range.second};
        const int b = static_cast<int>(ds.blocks.size());
        ds.blocks.push_back({-1, static_cast<int>(ds.curves.size()), first, last, -1, 0.0});
        ds.curves.push_back({
            faces[0],
            faces[1],
            course.world,
            course.pcurves[0],
            course.pcurves[1],
            tolerance,
            {first, last},
            tolerance
        });

        for (const Pave& pave : {first, last}) {
            Vertex& end = ds.vertices[pave.vertex];
            const double off = end.point.distance(course.world->point_at(pave.t));
            end.tolerance = std::max(end.tolerance, off + tolerance);
        }

        for (int side : {0, 1}) {
            ds.faces[faces[side]].sc_blocks.push_back(b);
            ds.pcurves[{b, faces[side]}] = ranged(
                course.pcurves[side],
                range,
                range.first,
                range.second
            );
        }
    }

    /// How far apart the faces are at the ends of a cut between two stops.
    double apart(int from, int to) const {

        const double first = std::abs(height(end_at(from)));
        const double last = std::abs(height(end_at(to)));

        return std::max(first, last);
    }

    /// Bring a point near a course onto the first face, and where asked onto the crossing.
    bool bring(Point& p, double limit, bool crossing) const {

        const Point uv = foot(0, p);
        Place place;
        p = surface(0).point_at(uv[0], uv[1]);

        if (!crossing || std::abs(height(p)) <= 0.1 * confusion)
            return true;

        const bool found = settle(p, limit, place);
        p = place.p;

        return found;
    }

    /// The points of a course and one more wherever it goes off the faces between two.
    std::vector<Point> finer(
        const std::vector<Point>& points,
        const Course& course,
        bool crossing
    ) const {

        std::vector<Point> result{points.front()};

        for (size_t i = 0; i < course.offs.size(); ++i) {
            const double span = points[i].distance(points[i + 1]);
            const double middle = 0.5 * (course.places[i] + course.places[i + 1]);
            Point p = course.world->point_at(middle);

            if (course.offs[i] > confusion && span > 10.0 * confusion &&
                bring(p, 0.25 * span, crossing) &&
                course.offs[i] > confusion + std::abs(height(p)))
                result.push_back(p);

            result.push_back(points[i + 1]);
        }

        return result;
    }

    /// Refine points, on the crossing where asked, until a course through them keeps to the faces.
    void refine(std::vector<Point>& points, bool crossing) const {

        for (int k = 0; k < 16; ++k) {
            const Course course = fitted(points);
            const std::vector<Point> more = finer(points, course, crossing);

            if (course.offs.empty() || more.size() == points.size() || more.size() > 1000)
                return;

            points = more;
        }
    }

    /// Whether a point lies off one of the surfaces by more than they are apart there.
    bool beyond(const Point& p) const {

        const double apart = std::abs(height(p));

        for (int side : {0, 1}) {
            const Point uv = foot(side, p);

            if (surface(side).point_at(uv[0], uv[1]).distance(p) > apart + confusion)
                return true;
        }

        return false;
    }

    /// Drop the points at the ends of a crossing that lie beyond the end of a surface.
    void trim(std::vector<Point>& points) const {

        while (points.size() > 2 && beyond(points.back()))
            points.pop_back();

        while (points.size() > 2 && beyond(points.front()))
            points.erase(points.begin());
    }

    /// Follow the crossing that leaves a stop one way, finer until points lie between its ends.
    int trace(
        int start,
        double sense,
        std::vector<Point>& points
    ) {

        double longest = 0.2 * size;
        int end = -1;

        for (int k = 0; k < 6; ++k, longest *= 0.5) {
            end = follow(
                start,
                sense,
                longest,
                points
            );

            if (end < 0 || points.size() > 2)
                return end;
        }

        return end;
    }

    /// Whether a crossing between two stops goes nowhere or has a cut already.
    bool known(int from, int to, std::vector<Point> points) const {

        join_ends(from, to, points);
        const Course course = fitted(points);

        return course.offs.empty() || collapsed(from, to, course) || drawn(from, to, course);
    }

    /// Draw the crossing that leaves a stop one way.
    void draw(int start, double sense) {

        std::vector<Point> points;
        const int end = trace(start, sense, points);

        if (end < 0)
            return;

        spread(points);

        if (known(start, end, points))
            return;

        refine(points, true);
        join_ends(start, end, points);
        refine(points, false);
        trim(points);
        const Course course = fitted(points);

        if (course.off <= apart(start, end) + tight())
            put(start, end, course);
    }

    /// Draw every crossing of the faces that has no cut.
    void run() {

        for (int face : faces)
            for (int axis : {0, 1, 2}) {
                const Box& box = ds.faces[face].box;
                size = std::max(size, box.hi[axis] - box.lo[axis]);
            }

        const std::vector<int> others = vertices_on(ds, faces[1]);

        for (int v : vertices_on(ds, faces[0]))
            if (holds(others, v))
                shared.push_back(v);

        if (!grazing())
            return;

        cut_rims_at_cuts();
        add_vertex_stops();

        for (int side : {0, 1})
            for (int e : ds.faces[faces[side]].edges)
                for (int b : std::vector<int>(ds.edges[e].blocks))
                    add_block_stops(b, 1 - side);

        for (size_t i = 0; i < stops.size(); ++i)
            for (double sense : {1.0, -1.0})
                draw(static_cast<int>(i), sense);
    }
};

/// The pairs of a face of each operand that hold a vertex together and are not one surface.
std::vector<std::array<int, 2>> pairs_that_meet(const DS& ds) {

    std::map<int, std::array<std::vector<int>, 2>> at;
    std::set<std::array<int, 2>> pairs;

    for (size_t f = 0; f < ds.faces.size(); ++f)
        if (!ds.faces[f].edges.empty())
            for (int v : vertices_on(ds, static_cast<int>(f)))
                at[v][ds.faces[f].operand].push_back(static_cast<int>(f));

    for (const std::pair<const int, std::array<std::vector<int>, 2>>& vertex : at)
        for (int fa : vertex.second[0])
            for (int fb : vertex.second[1])
                pairs.insert({fa, fb});

    for (const std::array<int, 2>& same : ds.same_domain_pairs())
        pairs.erase({std::min(same[0], same[1]), std::max(same[0], same[1])});

    return {pairs.begin(), pairs.end()};
}

// ═══════════════════════════════════════════════════════════════════════════
// Cuts drawn twice
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a block passes a vertex clear of its ends; a cut may pass it where faces touch.
bool passes(const DS& ds, int b, int v) {

    const PaveBlock& block = ds.blocks[b];
    const Vertex& vertex = ds.vertices[v];
    const double held = vertex.tolerance + ds.block_tolerance(block);
    const std::pair<int, int> ends = ds.block_key(block);

    if (ds.degenerated(block) || ends.first == v || ends.second == v)
        return false;

    const double length = ds.block_point(block, 0.0).distance(ds.block_point(block, 0.5));
    double reach = held;

    if (block.edge < 0)
        reach = std::max(reach, 0.01 * length);

    const double off = ds.off_block(block, vertex.point, reach);

    if (off > reach || !within_ends(ds, block, vertex.point))
        return false;

    return off <= held || touch_between(
        ds,
        faces_with(ds, b),
        vertex.point,
        foot_on(ds, block, vertex.point)
    );
}

/// Cut the blocks of a face at the vertices of the face they pass.
bool cut_passed(DS& ds, int face) {

    const std::vector<int> vertices = vertices_on(ds, face);
    bool cut = false;

    for (int b : ds.face_blocks(face))
        for (int v : vertices)
            if (passes(ds, b, v)) {
                split_shared(ds, b, v);
                cut = true;
            }

    return cut;
}

/// Make the blocks of a face one that run along each other between the same vertices.
bool join_doubled(DS& ds, int face) {

    std::map<std::pair<int, int>, std::vector<int>> between;
    bool joined = false;

    for (int b : ds.face_blocks(face))
        between[ds.block_key(ds.blocks[b])].push_back(b);

    for (const std::pair<const std::pair<int, int>, std::vector<int>>& entry : between)
        for (size_t i = 0; i < entry.second.size(); ++i)
            for (size_t j = i + 1; j < entry.second.size(); ++j)
                if (along(ds, entry.second[i], entry.second[j])) {
                    join_blocks(ds, entry.second[i], entry.second[j]);
                    joined = true;
                }

    return joined;
}

/// Whether other blocks both faces of a cut hold lead along it from one end to the other.
bool led_along(const DS& ds, int cut) {

    const PaveBlock& block = ds.blocks[cut];
    const Section& curve = ds.curves[block.curve];
    std::vector<std::pair<int, int>> links;

    for (int b : ds.face_blocks(curve.face_a))
        if (ds.image(b) != ds.image(cut) && ds.face_has(curve.face_b, b) &&
            !ds.degenerated(ds.blocks[b]) && spread_of(ds, b, cut) < 1e300)
            links.push_back(ds.block_key(ds.blocks[b]));

    std::set<int> reached{ds.real(block.first.vertex)};

    for (size_t round = 0; round < links.size(); ++round)
        for (const std::pair<int, int>& link : links)
            if (reached.count(link.first) || reached.count(link.second))
                reached.insert({link.first, link.second});

    return reached.count(ds.real(block.last.vertex)) > 0;
}

/// Take out the cuts of a face that run along blocks both their faces hold already.
bool drop_doubled(DS& ds, int face) {

    bool dropped = false;

    for (int b : std::vector<int>(ds.faces[face].sc_blocks)) {
        const PaveBlock& block = ds.blocks[b];

        if (block.common >= 0 || block.curve < 0 || block.first.vertex == block.last.vertex)
            continue;

        if (!led_along(ds, b))
            continue;

        for (Face& other : ds.faces)
            other.sc_blocks.erase(
                std::remove(other.sc_blocks.begin(), other.sc_blocks.end(), b),
                other.sc_blocks.end()
            );

        dropped = true;
    }

    return dropped;
}

/// Draw the cuts missing where two faces of the operands pass through each other.
bool draw_cuts(DS& ds, bool loose, bool rough) {

    const size_t before = ds.blocks.size();

    for (const std::array<int, 2>& pair : pairs_that_meet(ds)) {
        CutDrawer drawer{
            ds,
            pair,
            loose,
            rough
        };
        drawer.run();
    }

    return ds.blocks.size() > before;
}

}

bool draw_missing_cuts(DS& ds, bool rough) {
    return draw_cuts(ds, false, rough);
}

bool draw_loose_cuts(DS& ds, bool rough) {
    return draw_cuts(ds, true, rough);
}

bool join_cuts(DS& ds, bool) {

    bool changed = false;

    for (size_t f = 0; f < ds.faces.size(); ++f)
        changed = cut_passed(ds, static_cast<int>(f)) || changed;

    for (size_t f = 0; f < ds.faces.size(); ++f) {
        changed = join_doubled(ds, static_cast<int>(f)) || changed;
        changed = drop_doubled(ds, static_cast<int>(f)) || changed;
    }

    return changed;
}

}
