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
