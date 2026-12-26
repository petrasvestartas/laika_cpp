#include "brep_assemble.h"
#include "brep_acceptance.h"
#include "brep_classify.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include "split.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_assemble {

namespace {

constexpr double EPSILON = std::numeric_limits<double>::epsilon();
constexpr BRepOrientation FORWARD = BRepOrientation::Forward;
constexpr BRepOrientation REVERSED = BRepOrientation::Reversed;

// ═══════════════════════════════════════════════════════════════════════════
// Internal types
// ═══════════════════════════════════════════════════════════════════════════

/// Control-point axis-aligned bounding box of a 3D NURBS curve.
struct Bounds {
    Point lo; // Minimum control-point corner.
    Point hi; // Maximum control-point corner.

    /// Construct control-polygon bounding box of curve.
    explicit Bounds(const NurbsCurve& curve)
        : lo(curve.get_cv(0)),
          hi(lo) {
        for (int i = 1; i < curve.cv_count(); ++i) {
            const xyz p = curve.control(i);
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
    }

    /// Return true when this box overlaps box dilated by tolerance.
    bool overlaps(const Bounds& box, double tolerance) const {
        for (int d = 0; d < 3; ++d) {
            if (hi[d] + tolerance < box.lo[d] || box.hi[d] + tolerance < lo[d])
                return false;
        }

        return true;
    }
};

/// Canonical output edge image covering parameter sub-interval [first, last] of a source edge.
struct Piece {
    int edge; // Canonical output edge index in Assembly::result.
    double first; // Start parameter on the source 3D curve.
    double last; // End parameter on the source 3D curve.
    bool reversed; // True when canonical edge orientation opposes source curve direction.
};

/// Cached same-parameter verification result for one (pcurve, surface) pair on a source edge.
struct ParameterRelation {
    int pcurve; // Source 2D curve index.
    int surface; // Source surface index.
    bool matched; // True when certified same-parameter at assembly tolerance.
};

/// Input BRep edge collected from selected faces together with cut parameters and pieces.
struct Source {
    const BRep* brep; // Owning input BRep pointer.
    int edge; // Edge index inside brep.
    int operand = -1; // Boolean operand identifier.
    int original = -1; // Pre-split operand edge index, or -1.
    int section = -1; // Surface-surface section curve index, or -1.
    bool exact = false; // True when pre-split piece meets non-sibling edges at ends only.
    std::vector<double> cuts{}; // Accumulated split parameter values on the 3D curve.
    std::vector<Piece> pieces{}; // Ordered canonical output edge pieces.
    std::vector<ParameterRelation> parameters{}; // Cached same-parameter relation records.
};

/// Mapping entry from an input BRep surface index to an assembled output surface index.
struct SurfaceMap {
    const BRep* brep; // Owning input BRep pointer.
    int source; // Surface index inside brep.
    int target; // Surface index inside Assembly::result.
};

/// Representative canonical output edge stored for geometric and section-id deduplication.
struct Canonical {
    size_t source; // Representative Source index in Assembly::sources.
    int edge; // Canonical output edge index in Assembly::result.
    double first; // Representative source start parameter.
    double last; // Representative source end parameter.
};

/// Record of the first oriented pcurve attached to an (edge, surface) pair.
struct PcurveUse {
    int edge; // Canonical output edge index.
    int surface; // Assembled output surface index.
    BRepOrientation orientation; // Orientation of the first attached pcurve use.
};

/// Mutable assembly workspace holding the output BRep and deduplication tables.
struct Assembly {
    BRep result; // Output BRep under construction.
    std::vector<Source> sources; // Collected input edges across all selected faces.
    std::vector<SurfaceMap> surfaces; // Deduplicated surface mapping table.
    std::vector<Canonical> canonical; // Canonical output edges for equivalence matching.
    std::vector<PcurveUse> pcurves; // First pcurve attachment orientation per (edge, surface).
    double tolerance; // Requested assembly tolerance.
};

/// Endpoint vertex pair bounding a canonical 3D edge for vertex-cap overlap matching.
struct VertexCaps {
    const BRepVertex* first; // Start vertex of the canonical edge.
    const BRepVertex* last; // End vertex of the canonical edge.
};

/// Certified transverse homogeneous control offsets along an axial seam edge.
struct TransversePrefix {
    std::vector<std::array<double, 3>> controls; // Homogeneous transverse offsets and weight.
};

/// Parametric seam span rectangle on a rectangularly trimmed axial extrusion face.
struct TransverseDomain {
    int angular; // Angular parameter direction (0 or 1).
    bool reverse; // True when seam lies at the upper angular domain boundary.
    std::array<double, 4> rectangle; // First angular span rectangle [u0, u1, v0, v1].
};

// ═══════════════════════════════════════════════════════════════════════════
// Edge synchronization and partitioning
// ═══════════════════════════════════════════════════════════════════════════

/// Throw std::runtime_error prefixed with "BRep assembly: " when condition is false.
void require(bool condition, const std::string& message) {
    if (!condition)
        throw std::runtime_error("BRep assembly: " + message);
}

/// Return true when environment variable name is set and non-empty.
bool env_nonempty(const std::string& name) {
    if (std::getenv(name.c_str()) == nullptr)
        return false;

    return !std::string_view(std::getenv(name.c_str())).empty();
}

/// Return the 3D NURBS curve of a non-degenerated source edge.
const NurbsCurve& world(const Source& source) {
    const BRepEdge& edge = source.brep->m_edges[source.edge];
    return source.brep->m_curves_3d[edge.curve_3d_index].nurbs();
}

/// Return true when source references a degenerated pole edge.
bool degenerated(const Source& source) {
    return source.brep->m_edges[source.edge].degenerated;
}

/// Find index of (brep, edge) in assembly.sources, or return assembly.sources.size().
size_t source_index(const Assembly& assembly, const BRep* brep, int edge) {
    for (size_t i = 0; i < assembly.sources.size(); ++i) {
        if (assembly.sources[i].brep == brep && assembly.sources[i].edge == edge)
            return i;
    }

    return assembly.sources.size();
}

/// Register (face.brep, edge) in assembly.sources if not already present.
void add_source(Assembly& assembly, const FaceUse& face, int edge) {
    if (source_index(assembly, face.brep, edge) != assembly.sources.size())
        return;

    Source source{face.brep, edge};
    source.operand = face.operand;
    if (face.pieces) {
        for (const split::EdgePiece& piece : *face.pieces) {
            if (piece.edge == edge) {
                source.original = piece.source_edge;
                source.section = piece.section;
                source.exact = piece.exact;
                break;
            }
        }
    }

    if (!degenerated(source)) {
        const NurbsCurve& curve = world(source);
        source.cuts = {curve.domain_start(), curve.domain_end()};
    }
    assembly.sources.push_back(std::move(source));
}

/// Validate input FaceUse selections and collect all referenced boundary edges.
void collect(Assembly& assembly, const std::vector<FaceUse>& faces) {
    std::vector<const BRep*> checked;
    for (size_t i = 0; i < faces.size(); ++i) {
        const FaceUse& face = faces[i];
        if (std::find(checked.begin(), checked.end(), face.brep) == checked.end()) {
            require(face.brep && face.brep->is_valid(), "invalid source BRep");
            checked.push_back(face.brep);
        }
        require(face.face >= 0 && face.face < face.brep->face_count(), "invalid selected face");
        for (size_t j = 0; j < i; ++j) {
            require(
                faces[j].brep != face.brep || faces[j].face != face.face,
                "duplicate selected face"
            );
        }

        for (const BRepRef& wire : face.brep->m_faces[face.face].wires) {
            for (const BRepRef& edge : face.brep->wire_edges(wire)) {
                require(
                    edge.orientation == FORWARD || edge.orientation == REVERSED,
                    "non-boundary edge use"
                );
                add_source(assembly, face, edge.index);
            }
        }
    }
}

/// Exchange interior domain endpoints between two exact sources cut from one section curve.
void sync_exact_section_pair(Source& a, Source& b) {
    if (a.section < 0 || a.section != b.section)
        return;

    const std::array<std::pair<Source*, Source*>, 2> pairs = {
        std::pair<Source*, Source*>{&a, &b},
        std::pair<Source*, Source*>{&b, &a},
    };
    for (const std::pair<Source*, Source*>& directed : pairs) {
        Source* from = directed.first;
        Source* to = directed.second;
        const double to_lo = world(*to).domain_start();
        const double to_hi = world(*to).domain_end();
        for (const double t : {world(*from).domain_start(), world(*from).domain_end()}) {
            if (t > to_lo && t < to_hi)
                to->cuts.push_back(t);
        }
    }
}

/// Intersect all candidate source edge pairs and accumulate synchronized split parameters.
void synchronize(Assembly& assembly) {
    size_t work = 0;
    for (size_t i = 0; i < assembly.sources.size(); ++i) {
        Source& a = assembly.sources[i];
        if (degenerated(a))
            continue;

        const Bounds bounds(world(a));
        for (size_t j = i + 1; j < assembly.sources.size(); ++j) {
            ++work;
            require(work < 2000000, "edge interference work limit exceeded");
            Source& b = assembly.sources[j];
            if (degenerated(b))
                continue;
            if (a.exact && b.exact) {
                sync_exact_section_pair(a, b);
                continue;
            }

            const Bounds bounds_b(world(b));
            if (!bounds.overlaps(bounds_b, assembly.tolerance))
                continue;

            const curve_intersection::Result intersections = curve_intersection::intersect(
                world(a),
                world(b),
                assembly.tolerance
            );
            if (!intersections.complete) {
                const std::string detail =
                    intersections.failure + " in source edge pair " + std::to_string(a.edge) +
                    "," + std::to_string(b.edge) + "; operand " + std::to_string(a.operand) +
                    "," + std::to_string(b.operand) + "; hull diameters " +
                    std::to_string(bounds.lo.distance(bounds.hi)) + "," +
                    std::to_string(bounds_b.lo.distance(bounds_b.hi));
                require(false, detail);
            }

            for (const curve_intersection::Hit& point : intersections.points) {
                a.cuts.push_back(point.a);
                b.cuts.push_back(point.b);
            }
            for (const curve_intersection::Overlap& shared : intersections.overlaps) {
                a.cuts.push_back(shared.a0);
                a.cuts.push_back(shared.a1);
                b.cuts.push_back(shared.b0);
                b.cuts.push_back(shared.b1);
            }
        }
    }
}

/// Return true when trimmed sub-curve [a, b] lies inside a ball of radius tolerance at curve(a).
bool within_vertex(
    const NurbsCurve& curve,
    double a,
    double b,
    double tolerance
) {
    NurbsCurve part = curve;
    require(part.trim(a, b), "could not inspect a vertex-sized edge interval");
    const Point center = curve.point_at(a);
    for (int i = 0; i < part.cv_count(); ++i) {
        const Point point = part.get_cv(i);
        const double magnitude =
            std::max({std::abs(point[0]), std::abs(point[1]), std::abs(point[2])});
        if (point.distance(center) + 128.0 * EPSILON * magnitude > tolerance)
            return false;
    }

    return true;
}

/// Sort, deduplicate, and collapse vertex-sized sub-intervals in source.cuts.
std::vector<double> sorted_cuts(const Source& source, double tolerance) {
    std::vector<double> sorted = source.cuts;
    std::sort(sorted.begin(), sorted.end());
    std::vector<double> cuts;
    const NurbsCurve& curve = world(source);
    const double scale = std::max({
        std::abs(curve.domain_start()),
        std::abs(curve.domain_end()),
        curve.domain_end() - curve.domain_start(),
    });
    for (const double t : sorted) {
        if (cuts.empty() || t - cuts.back() > EPSILON * scale * 128.0)
            cuts.push_back(t);
    }

    cuts.front() = curve.domain_start();
    cuts.back() = curve.domain_end();
    std::vector<double> vertices{cuts.front()};
    for (size_t i = 1; i < cuts.size(); ++i) {
        const bool tiny = within_vertex(
            curve,
            vertices.back(),
            cuts[i],
            tolerance * 0.25
        );
        if (tiny) {
            if (i + 1 == cuts.size()) {
                require(vertices.size() > 1, "edge lies entirely inside its vertex tolerance");
                vertices.back() = cuts[i];
            }
        } else {
            vertices.push_back(cuts[i]);
        }
    }

    return vertices;
}

/// Return curve trimmed to non-empty parameter sub-interval [a, b].
NurbsCurve interval(const NurbsCurve& curve, double a, double b) {
    NurbsCurve result = curve;
    require(b > a, "collapsed curve interval");
    if (a > curve.domain_start() || b < curve.domain_end())
        require(result.trim(a, b), "could not trim an edge interval");

    return result;
}

/// Find an assembled vertex within assembly.tolerance of point or allocate a new vertex.
int vertex(Assembly& assembly, const Point& point) {
    for (int i = 0; i < assembly.result.vertex_count(); ++i) {
        if (assembly.result.m_vertices[i].point.distance(point) <= assembly.tolerance)
            return i;
    }

    return assembly.result.add_vertex(point, assembly.tolerance);
}

/// Return true when sources a and b share provenance from the same edge or section curve.
bool same_identity(const Source& a, const Source& b) {
    if (a.brep == b.brep && a.edge == b.edge)
        return true;
    if (a.section >= 0 && a.section == b.section)
        return true;

    return a.operand >= 0 &&
           a.operand == b.operand &&
           a.original >= 0 &&
           a.original == b.original;
}

/// Return true when [a, b] spans the full parameter domain of curve within relative 1e-10.
bool covers(double a, double b, const NurbsCurve& curve) {
    const double span = curve.domain_end() - curve.domain_start();
    return std::abs(a - curve.domain_start()) <= span * 1e-10 &&
           std::abs(b - curve.domain_end()) <= span * 1e-10;
}

/// Return true when curve interval [a, b] stays inside vertex's ball cap.
bool within_vertex_cap(
    const NurbsCurve& curve,
    double a,
    double b,
    const BRepVertex& vtx,
    double tolerance
) {
    if (a == b)
        return true;

    const double radius = std::min(vtx.tolerance, tolerance * 0.25);
    return radius > 0.0 &&
           nurbs_interval::curve_within_ball(
               curve,
               {a, b},
               {vtx.point[0], vtx.point[1], vtx.point[2]},
               radius
           );
}

/// Return true when [first, last] covers curve up to start and end vertex-cap balls.
bool covers_with_vertex_caps(
    double first,
    double last,
    const NurbsCurve& curve,
    const BRepVertex& start,
    const BRepVertex& end,
    double tolerance
) {
    if (first < curve.domain_start() || last > curve.domain_end() || first > last)
        return false;

    const bool cap_start = within_vertex_cap(
        curve,
        curve.domain_start(),
        first,
        start,
        tolerance
    );
    const bool cap_end = within_vertex_cap(
        curve,
        last,
        curve.domain_end(),
        end,
        tolerance
    );
    return cap_start && cap_end;
}

/// Return true when curves a and b represent the same geometric 3D arc within tolerance.
bool equivalent(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance,
    bool& reverse,
    const VertexCaps* caps = nullptr
) {
    const bool along =
        a.point_at_start().distance(b.point_at_start()) <= tolerance &&
        a.point_at_end().distance(b.point_at_end()) <= tolerance;
    const bool against =
        a.point_at_start().distance(b.point_at_end()) <= tolerance &&
        a.point_at_end().distance(b.point_at_start()) <= tolerance;
    if (!along && !against)
        return false;

    const curve_intersection::Result result = curve_intersection::intersect(a, b, tolerance);
    if (!result.complete) {
        const std::string detail =
            result.failure + " while matching representative pieces; domains " +
            std::to_string(a.domain_start()) + "," + std::to_string(a.domain_end()) + " and " +
            std::to_string(b.domain_start()) + "," + std::to_string(b.domain_end()) +
            "; hull diameters " + std::to_string(Bounds(a).lo.distance(Bounds(a).hi)) + "," +
            std::to_string(Bounds(b).lo.distance(Bounds(b).hi));
        require(false, detail);
    }

    for (const curve_intersection::Overlap& shared : result.overlaps) {
        const bool opposite = shared.b1 < shared.b0;
        const double first_b = std::min(shared.b0, shared.b1);
        const double last_b = std::max(shared.b0, shared.b1);
        const bool strict = covers(shared.a0, shared.a1, a) && covers(first_b, last_b, b);
        bool capped = false;
        if (!strict && caps != nullptr) {
            const BRepVertex* cap_a0 = caps->first;
            const BRepVertex* cap_a1 = caps->last;
            if (opposite) {
                cap_a0 = caps->last;
                cap_a1 = caps->first;
            }
            capped =
                covers_with_vertex_caps(
                    shared.a0,
                    shared.a1,
                    a,
                    *cap_a0,
                    *cap_a1,
                    tolerance
                ) &&
                covers_with_vertex_caps(
                    first_b,
                    last_b,
                    b,
                    *caps->first,
                    *caps->last,
                    tolerance
                );
        }

        if (strict || capped) {
            reverse = opposite;
            return true;
        }
    }

    return false;
}

/// Add or match canonical output edge for source piece [a, b].
Piece add_piece(
    Assembly& assembly,
    size_t index,
    double a,
    double b
) {
    const Source& source = assembly.sources[index];
    const NurbsCurve curve = interval(world(source), a, b);
    bool placed = source.exact;
    for (const Canonical& candidate : assembly.canonical) {
        const Source& other = assembly.sources[candidate.source];
        if (!source.exact || !other.exact || source.section < 0 || source.section != other.section)
            continue;
        if (candidate.first == a && candidate.last == b)
            return {candidate.edge, a, b, false};
        placed = placed && !(candidate.first < b && a < candidate.last);
    }

    for (int pass = 0; pass < 2 && !placed; ++pass) {
        for (const Canonical& candidate : assembly.canonical) {
            const bool identity = same_identity(source, assembly.sources[candidate.source]);
            if (identity != (pass == 0))
                continue;

            const BRepEdge& edge = assembly.result.m_edges[candidate.edge];
            const NurbsCurve& stored = assembly.result.m_curves_3d[edge.curve_3d_index].nurbs();
            bool reverse = false;
            const VertexCaps caps{
                &assembly.result.m_vertices[edge.start_vertex],
                &assembly.result.m_vertices[edge.end_vertex],
            };
            const bool is_equiv = equivalent(
                curve,
                stored,
                assembly.tolerance,
                reverse,
                &caps
            );
            if (is_equiv)
                return {candidate.edge, a, b, reverse};
        }
    }

    const int first = vertex(assembly, curve.point_at_start());
    const int last = vertex(assembly, curve.point_at_end());
    const double tolerance =
        std::max(assembly.tolerance, source.brep->m_edges[source.edge].tolerance);
    const int edge = assembly.result.add_edge(
        assembly.result.add_curve_3d(curve),
        first,
        last,
        tolerance
    );
    assembly.canonical.push_back({index, edge, a, b});
    return {edge, a, b, false};
}

/// Partition every collected source edge into canonical deduplicated output edge pieces.
void partition(Assembly& assembly) {
    for (size_t i = 0; i < assembly.sources.size(); ++i) {
        Source& source = assembly.sources[i];
        if (degenerated(source)) {
            const BRepEdge& original = source.brep->m_edges[source.edge];
            const Point point = source.brep->m_vertices[original.start_vertex].point;
            const int v = vertex(assembly, point);
            const int edge = assembly.result.add_edge(
                -1,
                v,
                v,
                assembly.tolerance
            );
            source.pieces.push_back({edge, 0.0, 1.0, false});
            continue;
        }

        const std::vector<double> cuts = sorted_cuts(source, assembly.tolerance);
        for (size_t j = 1; j < cuts.size(); ++j) {
            source.pieces.push_back(add_piece(
                assembly,
                i,
                cuts[j - 1],
                cuts[j]
            ));
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Pcurve trimming and face reconstruction
// ═══════════════════════════════════════════════════════════════════════════

/// Map or copy the supporting surface of face into assembly.result.
int surface_index(Assembly& assembly, const FaceUse& face) {
    const int index = face.brep->m_faces[face.face].surface_index;
    for (const SurfaceMap& surface : assembly.surfaces) {
        if (surface.brep == face.brep && surface.source == index)
            return surface.target;
    }

    const int target = assembly.result.add_surface(face.brep->m_surfaces[index].nurbs());
    assembly.surfaces.push_back({face.brep, index, target});
    return target;
}

/// Evaluate 3D surface point at 2D pcurve parameter t.
Point lifted(const NurbsSurface& surface, const NurbsCurve& curve, double t) {
    const Point uv = curve.point_at(t);
    return surface.point_at(uv[0], uv[1]);
}

/// Project 3D world point onto lifted pcurve by coarse sampling and Gauss-Newton steps.
double pcurve_parameter(
    const NurbsSurface& surface,
    const NurbsCurve& curve,
    const Point& point,
    double guess,
    double tolerance
) {
    double t = guess;
    double gap = lifted(surface, curve, t).distance(point);
    for (int i = 0; i <= 16; ++i) {
        const double sample =
            curve.domain_start() + (curve.domain_end() - curve.domain_start()) * i / 16.0;
        const double distance = lifted(surface, curve, sample).distance(point);
        if (distance < gap) {
            t = sample;
            gap = distance;
        }
    }

    for (int i = 0; i < 48; ++i) {
        const std::vector<Vector> pc = curve.evaluate(t, 1);
        const std::vector<Vector> values = surface.evaluate(pc[0][0], pc[0][1], 1);
        const Vector tangent = values[2] * pc[1][0] + values[1] * pc[1][1];
        const Vector delta = lifted(surface, curve, t) - point;
        const double length2 = tangent.dot(tangent);
        if (length2 == 0.0)
            break;

        const double next = std::clamp(
            t - delta.dot(tangent) / length2,
            curve.domain_start(),
            curve.domain_end()
        );
        if (next == t)
            break;

        t = next;
    }

    require(
        lifted(surface, curve, t).distance(point) <= tolerance,
        "edge and lifted pcurve do not agree"
    );
    return t;
}

/// Return cached same-parameter certificate status for (source, pcurve, surface).
bool source_parameterized(
    Source& source,
    int pcurve,
    int surface,
    double tolerance
) {
    for (const ParameterRelation& relation : source.parameters) {
        if (relation.pcurve == pcurve && relation.surface == surface)
            return relation.matched;
    }

    const curve_surface_intersection::ParameterMatch status =
        curve_surface_intersection::same_parameter(
            world(source),
            source.brep->m_curves_2d[pcurve].nurbs(),
            source.brep->m_surfaces[surface].nurbs(),
            tolerance
        );
    const bool matched = status == curve_surface_intersection::ParameterMatch::Matched;
    source.parameters.push_back({pcurve, surface, matched});
    return matched;
}

/// Map parameter linearly from world_curve domain onto pcurve domain.
double corresponding_parameter(
    const NurbsCurve& world_curve,
    const NurbsCurve& pcurve,
    double parameter
) {
    const double first = world_curve.domain_start();
    const double last = world_curve.domain_end();
    const double start = pcurve.domain_start();
    const double end = pcurve.domain_end();
    if (first == start && last == end)
        return parameter;
    if (parameter == first)
        return start;
    if (parameter == last)
        return end;

    return start + (parameter - first) / (last - first) * (end - start);
}

/// Extract and orient the 2D pcurve fragment on face matching canonical piece.
NurbsCurve piece_pcurve(
    Source& source,
    const FaceUse& face,
    const BRepRef& use,
    const Piece& piece,
    double tolerance
) {
    const int index = source.brep->pcurve_index(source.edge, face.face, use.orientation);
    require(index >= 0, "selected face has no edge pcurve");
    NurbsCurve result = source.brep->m_curves_2d[index].nurbs();
    if (!degenerated(source)) {
        const NurbsCurve& curve = world(source);
        const int surf_idx = source.brep->m_faces[face.face].surface_index;
        const NurbsSurface& surface = source.brep->m_surfaces[surf_idx].nurbs();
        const double lo = result.domain_start();
        const double ga = corresponding_parameter(curve, result, piece.first);
        const double gb = corresponding_parameter(curve, result, piece.last);
        const bool matched = source_parameterized(
            source,
            index,
            surf_idx,
            tolerance
        );

        double a = lo;
        if (piece.first != curve.domain_start()) {
            if (matched)
                a = ga;
            else
                a = pcurve_parameter(
                    surface,
                    result,
                    curve.point_at(piece.first),
                    ga,
                    tolerance
                );
        }

        double b = result.domain_end();
        if (piece.last != curve.domain_end()) {
            if (matched)
                b = gb;
            else
                b = pcurve_parameter(
                    surface,
                    result,
                    curve.point_at(piece.last),
                    gb,
                    tolerance
                );
        }

        require(b > a, "pcurve partition crosses an unresolved parameter seam");
        result = interval(result, a, b);
    }

    if (piece.reversed)
        require(result.reverse(), "could not reverse a shared edge pcurve");

    return result;
}

/// Return true when 2D curves a and b trace the same forward UV path up to machine rounding.
bool same_uv_trace(const NurbsCurve& a, const NurbsCurve& b) {
    const Bounds first(a);
    const Bounds second(b);
    const double scale = std::max({
        first.lo.distance(first.hi),
        second.lo.distance(second.hi),
        std::abs(first.lo[0]),
        std::abs(first.lo[1]),
        std::abs(first.hi[0]),
        std::abs(first.hi[1]),
        std::abs(second.lo[0]),
        std::abs(second.lo[1]),
        std::abs(second.hi[0]),
        std::abs(second.hi[1]),
    });
    bool reverse = false;
    return equivalent(
               a,
               b,
               EPSILON * scale * 512.0,
               reverse
           ) &&
           !reverse;
}

/// Format diagnostic message string for ParameterError exceptions.
std::string parameter_message(
    const std::string& reason,
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {
    std::ostringstream output;
    output.precision(17);
    output << reason << "; tolerance=" << tolerance << "; world=" << curve.cv_count() << " CVs ["
           << curve.domain_start() << ',' << curve.domain_end()
           << "]; pcurve=" << pcurve.cv_count() << " CVs [" << pcurve.domain_start() << ','
           << pcurve.domain_end() << "]; surface=" << surface.cv_count(0) << 'x'
           << surface.cv_count(1) << " CVs";
    return output.str();
}

/// Try doubling tolerance up to 1024x until same_parameter certifies world and pcurve.
bool try_grow_same_parameter_tolerance(
    const NurbsCurve& world_curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double& tolerance
) {
    for (double wider = 2.0 * tolerance; wider <= 1024.0 * tolerance; wider *= 2.0) {
        const curve_surface_intersection::ParameterMatch status =
            curve_surface_intersection::same_parameter(
                world_curve,
                pcurve,
                surface,
                wider
            );
        if (status == curve_surface_intersection::ParameterMatch::Matched) {
            tolerance = wider;
            return true;
        }
    }

    return false;
}

/// Certify or reparameterize pcurve to match world_curve domain and same-parameter law.
NurbsCurve parameterized_pcurve(
    const NurbsCurve& world_curve,
    NurbsCurve pcurve,
    const NurbsSurface& surface,
    double& tolerance
) {
    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            world_curve,
            pcurve,
            surface,
            tolerance
        );
    if (match == curve_surface_intersection::ParameterMatch::Mismatched) {
        const curve_surface_intersection::Result result =
            curve_surface_intersection::intersect(world_curve, surface, tolerance);
        bool repaired = false;
        for (const curve_surface_intersection::Overlap& overlap : result.overlaps) {
            const bool valid_overlap =
                result.complete &&
                covers(overlap.t0, overlap.t1, world_curve) &&
                same_uv_trace(pcurve, overlap.pcurve) &&
                curve_surface_intersection::same_parameter(
                    world_curve,
                    overlap.pcurve,
                    surface,
                    tolerance
                ) == curve_surface_intersection::ParameterMatch::Matched;
            if (valid_overlap) {
                pcurve = overlap.pcurve;
                repaired = true;
                break;
            }
        }

        if (!repaired &&
            !try_grow_same_parameter_tolerance(
                world_curve,
                pcurve,
                surface,
                tolerance
            )) {
            if (!result.complete) {
                throw ParameterError(
                    "pcurve reparameterization is unresolved: " + result.failure,
                    world_curve,
                    pcurve,
                    surface,
                    tolerance,
                    match
                );
            }
            throw ParameterError(
                "edge and pcurve disagree inside their ranges",
                world_curve,
                pcurve,
                surface,
                tolerance,
                match
            );
        }
    } else if (match != curve_surface_intersection::ParameterMatch::Matched &&
               !try_grow_same_parameter_tolerance(
                   world_curve,
                   pcurve,
                   surface,
                   tolerance
               )) {
        throw ParameterError(
            "pcurve same-parameter certification is unresolved",
            world_curve,
            pcurve,
            surface,
            tolerance,
            match
        );
    }

    require(
        pcurve.set_domain(world_curve.domain_start(), world_curve.domain_end()),
        "pcurve same-range conversion failed"
    );
    return pcurve;
}

/// Attach certified 2D pcurve to canonical edge on surface, pairing seam branches by orientation.
void attach_pcurve(
    Assembly& assembly,
    int edge,
    int surface,
    BRepOrientation orientation,
    const NurbsCurve& curve
) {
    BRepEdge& boundary = assembly.result.m_edges[edge];
    NurbsCurve pcurve = curve;
    if (!boundary.degenerated) {
        const double recorded = boundary.tolerance;
        pcurve = parameterized_pcurve(
            assembly.result.m_curves_3d[boundary.curve_3d_index].nurbs(),
            pcurve,
            assembly.result.m_surfaces[surface].nurbs(),
            boundary.tolerance
        );
        for (const int end : {boundary.start_vertex, boundary.end_vertex}) {
            if (boundary.tolerance > recorded) {
                assembly.result.m_vertices[end].tolerance =
                    std::max(assembly.result.m_vertices[end].tolerance, boundary.tolerance);
            }
        }
    }

    for (BRepCurveOnSurface& record : boundary.pcurves) {
        if (record.surface_index != surface)
            continue;

        for (const PcurveUse& first : assembly.pcurves) {
            if (first.edge == edge && first.surface == surface) {
                if (record.curve_2d_index_2 >= 0 || first.orientation == orientation) {
                    int previous = record.curve_2d_index;
                    if (record.curve_2d_index_2 >= 0 && orientation == REVERSED)
                        previous = record.curve_2d_index_2;
                    require(
                        same_uv_trace(assembly.result.m_curves_2d[previous].nurbs(), pcurve),
                        "distinct pcurve branches share one edge orientation"
                    );
                    return;
                }

                const int index = assembly.result.add_curve_2d(pcurve);
                if (orientation == FORWARD) {
                    record.curve_2d_index_2 = record.curve_2d_index;
                    record.curve_2d_index = index;
                } else {
                    record.curve_2d_index_2 = index;
                }
                return;
            }
        }
    }

    assembly.result.add_pcurve(edge, surface, assembly.result.add_curve_2d(pcurve));
    assembly.pcurves.push_back({edge, surface, orientation});
}

/// Append one canonical piece edge reference and its trimmed pcurve to a face wire edge list.
void append_edge(
    Assembly& assembly,
    const FaceUse& face,
    const BRepRef& use,
    const Piece& piece,
    int surface,
    std::vector<BRepRef>& edges
) {
    Source& source = assembly.sources[source_index(assembly, face.brep, use.index)];
    BRepOrientation orientation = use.orientation;
    if (piece.reversed)
        orientation = brep_reverse(use.orientation);

    const NurbsCurve pc = piece_pcurve(
        source,
        face,
        use,
        piece,
        assembly.tolerance
    );
    attach_pcurve(
        assembly,
        piece.edge,
        surface,
        orientation,
        pc
    );
    edges.push_back({piece.edge, orientation});
}

/// Reconstruct one selected input face inside assembly.result using partitioned canonical edges.
void copy_face(Assembly& assembly, const FaceUse& face) {
    const int surface = surface_index(assembly, face);
    std::vector<BRepRef> wires;
    for (const BRepRef& wire : face.brep->m_faces[face.face].wires) {
        std::vector<BRepRef> edges;
        for (const BRepRef& use : face.brep->wire_edges(wire)) {
            const Source& source = assembly.sources[source_index(assembly, face.brep, use.index)];
            if (use.orientation == FORWARD) {
                for (const Piece& piece : source.pieces) {
                    append_edge(
                        assembly,
                        face,
                        use,
                        piece,
                        surface,
                        edges
                    );
                }
            } else {
                for (size_t i = source.pieces.size(); i-- > 0;) {
                    append_edge(
                        assembly,
                        face,
                        use,
                        source.pieces[i],
                        surface,
                        edges
                    );
                }
            }
        }
        wires.push_back({assembly.result.add_wire(edges), FORWARD});
    }

    const BRepFace& original = face.brep->m_faces[face.face];
    const int index = assembly.result.add_face(
        surface,
        wires,
        std::max(assembly.tolerance, original.tolerance)
    );
    assembly.result.m_faces[index].facecolor = original.facecolor;
}

/// Return true when any wire index in wires has fewer than two edge references.
bool any_wire_has_fewer_than_two_edges(const BRep& brep, const std::set<int>& wires) {
    for (int wire : wires) {
        if (brep.m_wires[wire].edges.size() < 2)
            return true;
    }

    return false;
}

/// Remove closed vertex-ball loop edges shared by exactly two opposite-oriented uses.
void drop_point_edges(Assembly& assembly, const std::vector<BRepOrientation>& orientations) {
    BRep& brep = assembly.result;
    for (int edge = brep.edge_count() - 1; edge >= 0; --edge) {
        const BRepEdge& candidate = brep.m_edges[edge];
        if (candidate.degenerated || candidate.start_vertex != candidate.end_vertex)
            continue;

        const NurbsCurve& curve = brep.m_curves_3d[candidate.curve_3d_index].nurbs();
        const bool point_sized = within_vertex(
            curve,
            curve.domain_start(),
            curve.domain_end(),
            assembly.tolerance
        );
        if (!point_sized)
            continue;

        int uses = 0;
        int balance = 0;
        std::set<int> wires;
        for (int face = 0; face < brep.face_count(); ++face) {
            for (const BRepRef& wire : brep.m_faces[face].wires) {
                for (const BRepRef& use : brep.wire_edges(wire)) {
                    if (use.index == edge) {
                        ++uses;
                        if (brep_compose(orientations[face], use.orientation) == FORWARD)
                            balance += 1;
                        else
                            balance -= 1;
                        wires.insert(wire.index);
                    }
                }
            }
        }

        if (uses != 2 || balance != 0 || any_wire_has_fewer_than_two_edges(brep, wires))
            continue;

        for (BRepWire& wire : brep.m_wires) {
            std::vector<BRepRef> kept_edges;
            kept_edges.reserve(wire.edges.size());
            for (BRepRef use : wire.edges) {
                if (use.index == edge)
                    continue;
                if (use.index > edge)
                    --use.index;
                kept_edges.push_back(use);
            }
            wire.edges = std::move(kept_edges);
        }

        brep.m_edges.erase(brep.m_edges.begin() + edge);
        for (Source& source : assembly.sources) {
            for (Piece& piece : source.pieces) {
                if (piece.edge > edge)
                    --piece.edge;
            }
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Angular face pairing and shell construction
// ═══════════════════════════════════════════════════════════════════════════

/// Collect and balance-check all oriented face uses per non-degenerated edge.
std::vector<std::vector<BRepRef>> edge_uses(
    const BRep& brep,
    const std::vector<BRepOrientation>& orientations
) {
    std::vector<std::vector<BRepRef>> uses(static_cast<size_t>(brep.edge_count()));
    for (int face = 0; face < brep.face_count(); ++face) {
        for (const BRepRef& wire : brep.m_faces[face].wires) {
            for (const BRepRef& edge : brep.wire_edges(wire)) {
                if (!brep.m_edges[edge.index].degenerated) {
                    const BRepOrientation composed =
                        brep_compose(orientations[face], edge.orientation);
                    uses[edge.index].push_back({face, composed});
                }
            }
        }
    }

    for (int i = 0; i < brep.edge_count(); ++i) {
        if (brep.m_edges[i].degenerated)
            continue;

        int balance = 0;
        for (const BRepRef& use : uses[i]) {
            if (use.orientation == FORWARD)
                balance += 1;
            else
                balance -= 1;
        }
        require(
            uses[i].size() >= 2 && balance == 0,
            "open or inconsistently oriented edge " + std::to_string(i)
        );
    }

    return uses;
}

/// Compute inward-pointing unit face binormal vector at the midpoint of edge use.
Vector face_binormal(
    const BRep& brep,
    int edge,
    const BRepRef& use,
    const std::vector<BRepOrientation>& orientations,
    const Vector& tangent
) {
    const BRepOrientation local = brep_compose(orientations[use.index], use.orientation);
    const int index = brep.pcurve_index(edge, use.index, local);
    require(index >= 0, "missing pcurve at a multi-face edge");
    const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
    const Point uv = curve.point_at_middle();
    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[use.index].surface_index].nurbs();
    const std::vector<Vector> derivatives = surface.evaluate(uv[0], uv[1], 1);
    require(derivatives.size() == 3, "undefined normal at a multi-face edge");

    Vector normal = derivatives[2].cross(derivatives[1]);
    require(normal.normalize_self(), "singular normal at a multi-face edge");
    if (orientations[use.index] == REVERSED)
        normal *= -1.0;

    Vector directed_tangent = tangent * -1.0;
    if (use.orientation == FORWARD)
        directed_tangent = tangent;

    Vector binormal = normal.cross(directed_tangent);
    require(binormal.normalize_self(), "undefined face direction at a multi-face edge");
    return binormal;
}

/// Return true when face is trimmed by four linear pcurves forming its full UV domain rectangle.
bool rectangular_trim(const BRep& brep, int face) {
    const BRepFace& region = brep.m_faces[face];
    if (region.wires.size() != 1)
        return false;

    const NurbsSurface& surface = brep.m_surfaces[region.surface_index].nurbs();
    if (surface.dimension() != 3)
        return false;

    const std::vector<BRepRef> uses = brep.wire_edges(region.wires.front());
    if (uses.size() != 4)
        return false;

    std::set<std::pair<int, int>> corners;
    std::vector<std::pair<Point, Point>> boundaries;
    for (const BRepRef& use : uses) {
        if (use.orientation != FORWARD && use.orientation != REVERSED)
            return false;

        const int index = brep.pcurve_index(use.index, face, use.orientation);
        if (index < 0)
            return false;

        const NurbsCurve& pc = brep.m_curves_2d[index].nurbs();
        if (pc.degree() != 1 || pc.cv_count() != 2 || pc.is_rational())
            return false;

        Point a = pc.get_cv(1);
        Point b = pc.get_cv(0);
        if (use.orientation == FORWARD) {
            a = pc.get_cv(0);
            b = pc.get_cv(1);
        }
        boundaries.push_back({a, b});

        int corner[2] = {0, 0};
        for (int d = 0; d < 2; ++d) {
            const std::pair<double, double> domain = surface.domain(d);
            if ((a[d] != domain.first && a[d] != domain.second) ||
                (b[d] != domain.first && b[d] != domain.second))
                return false;
            if (a[d] == domain.second)
                corner[d] = 1;
        }
        if ((a[0] == b[0]) == (a[1] == b[1]) || !corners.insert({corner[0], corner[1]}).second)
            return false;
    }

    for (size_t i = 0; i < boundaries.size(); ++i) {
        const Point& next_start = boundaries[(i + 1) % boundaries.size()].first;
        for (int d = 0; d < 2; ++d) {
            if (boundaries[i].second[d] != next_start[d])
                return false;
        }
    }

    return corners.size() == 4;
}

/// Return true when surface is an exact degree-1 extrusion of height along coordinate axis.
bool extrusion_rows(
    const NurbsSurface& surface,
    int generator,
    int axis,
    double height
) {
    const int angular = 1 - generator;
    if (surface.degree(generator) != 1 || surface.cv_count(generator) != 2)
        return false;

    for (int i = 0; i < surface.cv_count(angular); ++i) {
        const double* a = surface.cv(0, i);
        const double* b = surface.cv(1, i);
        if (generator == 1) {
            a = surface.cv(i, 0);
            b = surface.cv(i, 1);
        }

        double wa = 1.0;
        double wb = 1.0;
        if (surface.is_rational()) {
            wa = a[3];
            wb = b[3];
        }
        if (!(wa > 0.0) || !std::isfinite(wa) || wa != wb)
            return false;

        for (int d = 0; d < 3; ++d) {
            if (d != axis && a[d] != b[d])
                return false;
        }

        double delta = 0.0;
        const bool exact_diff = nurbs_coincidence::exact_difference(b[axis], a[axis], delta);
        const bool exact_prod =
            exact_diff &&
            nurbs_coincidence::exact_products_equal(
                delta,
                1.0,
                height,
                wa
            );
        if (!exact_prod)
            return false;
    }

    return true;
}

/// Return true when surface control point (i, j) projects exactly to Euclidean point.
bool pole_at(
    const NurbsSurface& surface,
    int i,
    int j,
    const Point& point
) {
    const double* cv = surface.cv(i, j);
    double weight = 1.0;
    if (surface.is_rational())
        weight = cv[3];
    if (!(weight > 0.0) || !std::isfinite(weight))
        return false;

    for (int d = 0; d < 3; ++d) {
        const bool eq = nurbs_coincidence::exact_products_equal(
            cv[d],
            1.0,
            point[d],
            weight
        );
        if (!eq)
            return false;
    }

    return true;
}

/// Verify clamped angular knots, boundary poles, and exact extrusion rows on surface.
bool full_generator(
    const NurbsSurface& surface,
    int generator,
    int angular,
    bool reverse,
    int axis,
    const Point& start,
    const Point& end,
    double height
) {
    const std::pair<double, double> domain = surface.domain(angular);
    const std::vector<double>& knots = surface.m_nurbsknot[angular];
    for (int k = 0; k < surface.degree(angular); ++k) {
        const size_t idx = static_cast<size_t>(k);
        if (knots[idx] != domain.first || knots[knots.size() - 1 - idx] != domain.second)
            return false;
    }

    int boundary = 0;
    if (reverse)
        boundary = surface.cv_count(angular) - 1;

    int i = 0;
    int j = boundary;
    int ie = 1;
    int je = boundary;
    if (generator == 1) {
        i = boundary;
        j = 0;
        ie = boundary;
        je = 1;
    }

    const bool forward_poles =
        pole_at(surface, i, j, start) && pole_at(surface, ie, je, end);
    const bool reverse_poles =
        pole_at(surface, i, j, end) && pole_at(surface, ie, je, start);
    if (!forward_poles && !reverse_poles)
        return false;

    const bool forward_ext = extrusion_rows(
        surface,
        generator,
        axis,
        height
    );
    const bool reverse_ext = extrusion_rows(
        surface,
        generator,
        axis,
        -height
    );
    return forward_ext || reverse_ext;
}

/// Extract first angular knot-span rectangle bordering an axial generator seam edge.
bool seam_domain(
    const BRep& brep,
    int edge,
    const BRepRef& use,
    const std::vector<BRepOrientation>& orientations,
    int axis,
    const Point& start,
    const Point& end,
    double height,
    TransverseDomain& region
) {
    if (!rectangular_trim(brep, use.index))
        return false;

    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[use.index].surface_index].nurbs();
    const BRepOrientation local = brep_compose(orientations[use.index], use.orientation);
    const int index = brep.pcurve_index(edge, use.index, local);
    if (index < 0)
        return false;

    const NurbsCurve& pc = brep.m_curves_2d[index].nurbs();
    const Point a = pc.get_cv(0);
    const Point b = pc.get_cv(1);
    int generator = -1;
    if (a[0] == b[0])
        generator = 1;
    else if (a[1] == b[1])
        generator = 0;
    if (generator < 0)
        return false;

    const int angular = 1 - generator;
    const std::pair<double, double> domain = surface.domain(angular);
    const bool reverse = a[angular] == domain.second;
    double expected_angular = domain.first;
    if (reverse)
        expected_angular = domain.second;
    if (a[angular] != expected_angular)
        return false;

    const std::pair<double, double> axial = surface.domain(generator);
    if (std::min(a[generator], b[generator]) != axial.first ||
        std::max(a[generator], b[generator]) != axial.second)
        return false;

    const bool valid_gen = full_generator(
        surface,
        generator,
        angular,
        reverse,
        axis,
        start,
        end,
        height
    );
    if (!valid_gen)
        return false;

    const std::vector<double> spans = surface.get_span_vector(angular);
    if (spans.size() < 2)
        return false;

    std::array<double, 4> rectangle{};
    rectangle[static_cast<size_t>(2 * generator)] = axial.first;
    rectangle[static_cast<size_t>(2 * generator + 1)] = axial.first;
    if (reverse) {
        rectangle[static_cast<size_t>(2 * angular)] = spans[spans.size() - 2];
        rectangle[static_cast<size_t>(2 * angular + 1)] = spans.back();
    } else {
        rectangle[static_cast<size_t>(2 * angular)] = spans.front();
        rectangle[static_cast<size_t>(2 * angular + 1)] = spans[1];
    }
    region = {angular, reverse, rectangle};
    return true;
}

/// Extract exact transverse homogeneous Bezier control offsets leaving an axial seam edge.
bool transverse_prefix(
    const BRep& brep,
    int edge,
    const BRepRef& use,
    const std::vector<BRepOrientation>& orientations,
    int axis,
    const Point& origin,
    const Point& start,
    const Point& end,
    double height,
    TransversePrefix& prefix
) {
    TransverseDomain region{};
    const bool has_domain = seam_domain(
        brep,
        edge,
        use,
        orientations,
        axis,
        start,
        end,
        height,
        region
    );
    if (!has_domain)
        return false;

    const NurbsSurface& surface = brep.m_surfaces[brep.m_faces[use.index].surface_index].nurbs();
    const std::vector<nurbs_interval::Homogeneous> data =
        nurbs_interval::surface_controls(surface, region.rectangle, {0.0, 0.0, 0.0});
    const int first = (axis + 1) % 3;
    const int second = (axis + 2) % 3;
    for (int i = 0; i <= surface.degree(region.angular); ++i) {
        int pole = i;
        if (region.reverse)
            pole = surface.degree(region.angular) - i;
        int offset = pole;
        if (region.angular == 0)
            offset = pole * (surface.degree(1) + 1);
        if (offset >= static_cast<int>(data.size()))
            return false;

        const nurbs_interval::Homogeneous& cv = data[static_cast<size_t>(offset)];
        if (cv[3].lo != cv[3].hi || !(cv[3].lo > 0.0))
            return false;

        std::array<double, 3> control{0.0, 0.0, cv[3].lo};
        for (int j = 0; j < 2; ++j) {
            int d = second;
            if (j == 0)
                d = first;
            const double shift = origin[d] * cv[3].lo;
            const bool exact_shift = nurbs_coincidence::exact_products_equal(
                origin[d],
                cv[3].lo,
                shift,
                1.0
            );
            const bool exact_diff = nurbs_coincidence::exact_difference(
                cv[d].lo,
                shift,
                control[static_cast<size_t>(j)]
            );
            if (cv[d].lo != cv[d].hi || !exact_shift || !exact_diff)
                return false;
        }
        prefix.controls.push_back(control);
    }

    return !prefix.controls.empty() &&
           prefix.controls.front()[0] == 0.0 &&
           prefix.controls.front()[1] == 0.0;
}

/// Certify sign (-1, 0, +1, or 2 for unresolved) of 2D dot or cross product with (a, b).
int projection_sign(
    double x,
    double y,
    double a,
    double b,
    bool cross
) {
    if (x == 0.0 && y == 0.0)
        return 0;
    if (cross && nurbs_coincidence::exact_products_equal(x, b, y, a))
        return 0;

    nurbs_interval::Interval value =
        nurbs_interval::Interval(x) * nurbs_interval::Interval(a) +
        nurbs_interval::Interval(y) * nurbs_interval::Interval(b);
    if (cross) {
        value =
            nurbs_interval::Interval(x) * nurbs_interval::Interval(b) -
            nurbs_interval::Interval(y) * nurbs_interval::Interval(a);
    }

    if (value.lo > 0.0)
        return 1;
    if (value.hi < 0.0)
        return -1;

    return 2;
}

/// Return true when uses represent exactly two faces each visiting edge on two distinct pcurves.
bool seam_occurrences(
    const BRep& brep,
    int edge,
    const std::vector<BRepRef>& uses,
    const std::vector<BRepOrientation>& orientations
) {
    std::map<int, std::set<int>> branches;
    for (const BRepRef& use : uses) {
        const BRepOrientation local = brep_compose(orientations[use.index], use.orientation);
        const int index = brep.pcurve_index(edge, use.index, local);
        if (index < 0 || !branches[use.index].insert(index).second)
            return false;
    }
    if (branches.size() != 2)
        return false;

    for (const std::pair<const int, std::set<int>>& face : branches) {
        if (face.second.size() != 2)
            return false;
    }

    return true;
}

/// Certify unique quadrant sector and representative transverse ray from prefix controls.
bool prefix_direction(
    const TransversePrefix& prefix,
    double a,
    double b,
    int axis,
    Vector& ray,
    std::pair<int, int>& sector
) {
    int along = 0;
    int side = 0;
    for (size_t i = 1; i < prefix.controls.size(); ++i) {
        const std::array<double, 3>& cv = prefix.controls[i];
        const int dot = projection_sign(
            cv[0],
            cv[1],
            a,
            b,
            false
        );
        const int cross = projection_sign(
            cv[0],
            cv[1],
            a,
            b,
            true
        );
        const bool bad_dot = dot == 2 || (dot != 0 && along != 0 && dot != along);
        const bool bad_cross = cross == 2 || (cross != 0 && side != 0 && cross != side);
        if (bad_dot || bad_cross)
            return false;
        if (dot != 0)
            along = dot;
        if (cross != 0)
            side = cross;
    }

    const std::array<double, 3>& tangent = prefix.controls.at(1);
    const int tan_cross = projection_sign(
        tangent[0],
        tangent[1],
        a,
        b,
        true
    );
    if (tan_cross != 0 || along == 0 || side == 0)
        return false;

    const std::array<double, 3>& last = prefix.controls.back();
    const bool last_ok =
        projection_sign(
            last[0],
            last[1],
            a,
            b,
            false
        ) == along &&
        projection_sign(
            last[0],
            last[1],
            a,
            b,
            true
        ) == side;
    if (!last_ok)
        return false;

    const int c1 = (axis + 1) % 3;
    const int c2 = (axis + 2) % 3;
    ray[c1] = last[0];
    ray[c2] = last[1];
    if (!ray.normalize_self())
        return false;

    const bool ray_ok =
        projection_sign(
            ray[c1],
            ray[c2],
            a,
            b,
            false
        ) == along &&
        projection_sign(
            ray[c1],
            ray[c2],
            a,
            b,
            true
        ) == side;
    if (!ray_ok)
        return false;

    sector = {along, side};
    return true;
}

/// Resolve tangent-face ordering at a 4-use axial seam edge via certified Bezier prefixes.
bool certified_transverse_directions(
    const BRep& brep,
    int edge,
    const std::vector<BRepRef>& uses,
    const std::vector<BRepOrientation>& orientations,
    std::vector<Vector>& directions
) {
    if (uses.size() != 4)
        return false;

    const NurbsCurve& world_curve = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    if (world_curve.dimension() != 3 ||
        world_curve.degree() != 1 ||
        world_curve.cv_count() != 2 ||
        world_curve.is_rational())
        return false;

    const Point start = world_curve.get_cv(0);
    const Point end = world_curve.get_cv(1);
    const Point origin = world_curve.point_at_middle();
    int axis = -1;
    for (int d = 0; d < 3; ++d) {
        if (start[d] != end[d]) {
            if (axis >= 0)
                return false;
            axis = d;
        }
    }
    if (axis < 0)
        return false;
    if (!seam_occurrences(
            brep,
            edge,
            uses,
            orientations
        ))
        return false;

    double height = 0.0;
    if (!nurbs_coincidence::exact_difference(end[axis], start[axis], height))
        return false;

    std::vector<TransversePrefix> prefixes(uses.size());
    for (size_t i = 0; i < uses.size(); ++i) {
        const bool ok = transverse_prefix(
            brep,
            edge,
            uses[i],
            orientations,
            axis,
            origin,
            start,
            end,
            height,
            prefixes[i]
        );
        if (!ok)
            return false;
    }

    const std::array<double, 3>& reference = prefixes.front().controls.at(1);
    const double a = reference[0];
    const double b = reference[1];
    if (a == 0.0 && b == 0.0)
        return false;

    std::set<std::pair<int, int>> sectors;
    std::vector<Vector> proposed;
    for (TransversePrefix& prefix : prefixes) {
        Vector ray;
        std::pair<int, int> sector;
        const bool ok = prefix_direction(
            prefix,
            a,
            b,
            axis,
            ray,
            sector
        );
        if (!ok || !sectors.insert(sector).second)
            return false;
        proposed.push_back(ray);
    }

    directions = std::move(proposed);
    return true;
}

/// Pair opposite-oriented edge uses into a symmetric involution by minimum dihedral turn angle.
bool angular_mates(
    const std::vector<BRepRef>& uses,
    const Vector& tangent,
    const std::vector<Vector>& directions,
    std::vector<int>& mates
) {
    constexpr double TWO_PI = 2.0 * std::numbers::pi;
    mates.assign(uses.size(), -1);
    for (size_t i = 0; i < uses.size(); ++i) {
        double best = TWO_PI + 1.0;
        double next = best;
        Vector axis = tangent;
        if (uses[i].orientation == FORWARD)
            axis = tangent * -1.0;

        for (size_t j = 0; j < uses.size(); ++j) {
            if (uses[i].orientation == uses[j].orientation)
                continue;

            double angle = std::atan2(
                axis.dot(directions[i].cross(directions[j])),
                directions[i].dot(directions[j])
            );
            if (angle < 0.0)
                angle += TWO_PI;
            if (angle < best) {
                next = best;
                best = angle;
                mates[i] = static_cast<int>(j);
            } else {
                next = std::min(next, angle);
            }
        }

        if (!(mates[i] >= 0 && best > 1e-7 && next - best > 1e-7))
            return false;
    }

    for (size_t i = 0; i < mates.size(); ++i) {
        if (mates[static_cast<size_t>(mates[i])] != static_cast<int>(i))
            return false;
    }

    return true;
}

/// Compute mate partner index for each face use incident to edge.
std::vector<int> edge_mates(
    const BRep& brep,
    int edge,
    const std::vector<BRepRef>& uses,
    const std::vector<BRepOrientation>& orientations
) {
    if (uses.size() == 2)
        return {1, 0};

    const NurbsCurve& curve = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    Vector tangent = curve.evaluate(curve.domain_middle(), 1)[1];
    require(tangent.normalize_self(), "singular tangent at a multi-face edge");

    std::vector<Vector> directions;
    for (const BRepRef& use : uses) {
        directions.push_back(face_binormal(
            brep,
            edge,
            use,
            orientations,
            tangent
        ));
    }

    std::vector<int> mates;
    if (angular_mates(
            uses,
            tangent,
            directions,
            mates
        ))
        return mates;

    const bool certified =
        certified_transverse_directions(
            brep,
            edge,
            uses,
            orientations,
            directions
        ) &&
        angular_mates(
            uses,
            tangent,
            directions,
            mates
        );
    require(certified, "ambiguous tangent faces at edge " + std::to_string(edge));
    return mates;
}

/// Group paired faces into closed connected BRep shells and provisional single-shell solids.
void build_shells(BRep& brep, const std::vector<BRepOrientation>& orientations) {
    const std::vector<std::vector<BRepRef>> uses = edge_uses(brep, orientations);
    std::vector<std::vector<int>> mates(static_cast<size_t>(brep.edge_count()));
    for (int edge = 0; edge < brep.edge_count(); ++edge) {
        if (!brep.m_edges[edge].degenerated) {
            mates[edge] = edge_mates(
                brep,
                edge,
                uses[edge],
                orientations
            );
        }
    }

    std::vector<bool> visited(static_cast<size_t>(brep.face_count()), false);
    for (int seed = 0; seed < brep.face_count(); ++seed) {
        if (visited[static_cast<size_t>(seed)])
            continue;

        std::vector<int> queue{seed};
        std::vector<BRepRef> faces;
        visited[static_cast<size_t>(seed)] = true;
        for (size_t i = 0; i < queue.size(); ++i) {
            const int face = queue[i];
            faces.push_back({face, orientations[face]});
            for (const BRepRef& wire : brep.m_faces[face].wires) {
                for (const BRepRef& edge : brep.wire_edges(wire)) {
                    for (size_t use = 0; use < uses[edge.index].size(); ++use) {
                        if (uses[edge.index][use].index != face)
                            continue;

                        const int mate_slot = mates[edge.index][use];
                        const BRepRef& mate_use =
                            uses[edge.index][static_cast<size_t>(mate_slot)];
                        const int neighbour = mate_use.index;
                        if (!visited[static_cast<size_t>(neighbour)]) {
                            visited[static_cast<size_t>(neighbour)] = true;
                            queue.push_back(neighbour);
                        }
                    }
                }
            }
        }

        const int shell = brep.add_shell(faces);
        require(
            brep.is_closed(shell),
            "angular face pairing produced an open or nonmanifold shell"
        );
        brep.add_solid({{shell, FORWARD}});
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Shell orientation, nesting, and material regularization
// ═══════════════════════════════════════════════════════════════════════════

/// Return true when UV point uv lies strictly inside face's trimmed region.
bool interior_uv(const brep_classify::Solid& solid, int face, const Point& uv) {
    const NurbsSurface& surface =
        solid.brep.m_surfaces[solid.brep.m_faces[face].surface_index].nurbs();
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const double scale = std::max({
        std::abs(u.first),
        std::abs(u.second),
        std::abs(v.first),
        std::abs(v.second),
        u.second - u.first,
        v.second - v.first,
    });
    const brep_classify::State state = brep_classify::face_uv(
        solid,
        face,
        uv,
        EPSILON * scale * 128.0
    );
    return state == brep_classify::State::Inside;
}

/// Sample interior UV points on face by grid then boundary-offset probes until probe succeeds.
template <typename Probe>
bool visit_face_parameters(const brep_classify::Solid& solid, int face, Probe& probe) {
    const BRep& brep = solid.brep;
    const BRepFace& boundary = brep.m_faces[face];
    const NurbsSurface& surface = brep.m_surfaces[boundary.surface_index].nurbs();
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    for (int i = 1; i < 8; ++i) {
        for (int j = 1; j < 8; ++j) {
            const Point uv(
                u.first + (u.second - u.first) * i / 8.0,
                v.first + (v.second - v.first) * j / 8.0,
                0.0
            );
            if (interior_uv(solid, face, uv) && probe(uv))
                return true;
        }
    }

    const double scale = std::max(u.second - u.first, v.second - v.first);
    for (const BRepRef& edge : brep.wire_edges(boundary.wires.front())) {
        const int index = brep.pcurve_index(edge.index, face, edge.orientation);
        require(index >= 0, "missing probe pcurve");
        const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
        const Point midpoint = curve.point_at_middle();
        const Vector tangent = curve.evaluate(curve.domain_middle(), 1)[1];
        Vector normal(-tangent[1], tangent[0], 0.0);
        if (!normal.normalize_self())
            continue;

        double distance = scale * 0.1;
        for (int i = 0; i < 10; ++i) {
            for (const double sign : {-1.0, 1.0}) {
                const Point uv = midpoint + normal * (distance * sign);
                if (interior_uv(solid, face, uv) && probe(uv))
                    return true;
            }
            distance *= 0.1;
        }
    }

    return false;
}

/// Compute outward-rounded interval control-point bounding box of shell.
std::array<nurbs_interval::Interval, 3> shell_bounds(const BRep& brep, int shell) {
    std::array<nurbs_interval::Interval, 3> bounds;
    bool first = true;
    for (const BRepRef& face : brep.m_shells[shell].faces) {
        const int surf_idx = brep.m_faces[face.index].surface_index;
        const NurbsSurface& surface = brep.m_surfaces[surf_idx].nurbs();
        for (int i = 0; i < surface.cv_count(0); ++i) {
            for (int j = 0; j < surface.cv_count(1); ++j) {
                double x = 0.0;
                double y = 0.0;
                double z = 0.0;
                double w = 0.0;
                const bool got_cv = surface.get_cv_4d(
                    i,
                    j,
                    x,
                    y,
                    z,
                    w
                );
                require(
                    got_cv && std::isfinite(w) && w > 0.0,
                    "shell orientation requires positive finite control weights"
                );
                const double coordinates[3] = {x, y, z};
                for (int d = 0; d < 3; ++d) {
                    const nurbs_interval::Interval coordinate =
                        nurbs_interval::Interval(coordinates[d]) / nurbs_interval::Interval(w);
                    require(
                        nurbs_interval::finite(coordinate),
                        "shell orientation bounds are unresolved"
                    );
                    if (first)
                        bounds[d] = coordinate;
                    else
                        bounds[d] = nurbs_interval::interval_hull(bounds[d], coordinate);
                }
                first = false;
            }
        }
    }

    require(!first, "shell orientation has no control bounds");
    return bounds;
}

/// Record rejection reason text when reason is non-null and return 0 crossing sign.
int reject_crossing(std::string* reason, const std::string& text) {
    if (reason != nullptr)
        *reason = text;
    return 0;
}

/// Return certified first interior crossing sign (-1 or +1) of ray result, or 0 if ambiguous.
int first_crossing(const brep_classify::RayResult& result, std::string* reason = nullptr) {
    if (!result.complete)
        return reject_crossing(reason, "ray_incomplete");
    if (result.hits.empty())
        return reject_crossing(reason, "no_hits");

    const brep_classify::RayHit* first = &result.hits.front();
    for (const brep_classify::RayHit& hit : result.hits) {
        if (hit.distance_enclosure[0] < first->distance_enclosure[0])
            first = &hit;
    }

    if (first->trim != brep_classify::State::Inside)
        return reject_crossing(reason, "first_trim_not_inside");
    if (first->crossing == 0)
        return reject_crossing(reason, "first_crossing_zero");
    if (!(first->distance_enclosure[0] > 0.0))
        return reject_crossing(reason, "first_distance_not_positive");

    for (const brep_classify::RayHit& hit : result.hits) {
        if (&hit != first && !(first->distance_enclosure[1] < hit.distance_enclosure[0]))
            return reject_crossing(reason, "first_distance_not_strictly_before_every_other_hit");
    }

    if (reason != nullptr)
        *reason = "accepted";
    return first->crossing;
}

/// Restrict active ray-classification faces in solid exclusively to shell.
void confine(brep_classify::Solid& solid, int shell) {
    for (brep_classify::Face& face : solid.faces)
        face.active = false;
    for (const BRepRef& face : solid.brep.m_shells[shell].faces)
        solid.faces[face.index].active = true;
}

/// Probe callback shooting exterior rays toward interior UV samples to orient one shell.
struct OutwardRayProbe {
    const brep_classify::Solid* solid = nullptr; // Ray-classification solid workspace.
    const NurbsSurface* surface = nullptr; // Supporting NURBS surface of the probed face.
    const std::array<nurbs_interval::Interval, 3>* bounds = nullptr; // Shell control box.
    const std::array<Vector, 3>* directions = nullptr; // General non-axial ray directions.
    int shell = -1; // Tested shell index.
    int face_index = -1; // Probed face index.
    double reach = 0.0; // Exterior standoff distance beyond box exit.
    double tolerance = 0.0; // Ray-classification tolerance.
    std::vector<OrientationAttempt>* attempts = nullptr; // Optional probe diagnostic log.
    bool orientation = false; // Resulting outward flag when probe returns true.

    /// Shoot candidate exterior rays toward surface(uv) until a certified first crossing resolves.
    bool operator()(const Point& uv) {
        const Point target = surface->point_at(uv[0], uv[1]);
        for (int d = 0; d < 3; ++d) {
            for (int side : {-1, 1}) {
                const Vector toward = (*directions)[static_cast<size_t>(d)] * side;
                double exit_dist = std::numeric_limits<double>::infinity();
                for (int k = 0; k < 3; ++k) {
                    double step = ((*bounds)[k].hi - target[k]) / -toward[k];
                    if (toward[k] > 0.0)
                        step = (target[k] - (*bounds)[k].lo) / toward[k];
                    exit_dist = std::min(exit_dist, step);
                }

                const Point origin = target - toward * (exit_dist + reach);
                bool exterior = false;
                for (int k = 0; k < 3; ++k) {
                    const bool out_k =
                        origin[k] < (*bounds)[k].lo || origin[k] > (*bounds)[k].hi;
                    exterior = exterior || out_k;
                }
                if (!exterior)
                    continue;

                brep_classify::RayResult ray = brep_classify::ray(
                    *solid,
                    origin,
                    target - origin,
                    tolerance
                );
                std::string reason;
                std::string* reason_ptr = nullptr;
                if (attempts != nullptr)
                    reason_ptr = &reason;
                const int crossing = first_crossing(ray, reason_ptr);
                if (attempts != nullptr) {
                    attempts->push_back({
                        shell,
                        face_index,
                        d,
                        side,
                        uv,
                        origin,
                        target,
                        std::move(ray),
                        crossing,
                        std::move(reason),
                    });
                }
                if (crossing != 0) {
                    orientation = crossing < 0;
                    return true;
                }
            }
        }

        return false;
    }
};

/// Return true when shell's face normals point outward into the unbounded exterior.
bool outward(
    const brep_classify::Solid& solid,
    int shell,
    const std::array<nurbs_interval::Interval, 3>& bounds,
    double tolerance,
    std::vector<OrientationAttempt>* attempts
) {
    const BRep& brep = solid.brep;
    const std::array<Vector, 3> directions = {
        Vector(1.0, 0.371, 0.529),
        Vector(-0.217, 1.0, 0.413),
        Vector(0.319, -0.271, 1.0),
    };
    double reach = tolerance;
    for (int d = 0; d < 3; ++d)
        reach = std::max(reach, bounds[d].hi - bounds[d].lo);

    for (const BRepRef& face : brep.m_shells[shell].faces) {
        const int surf_idx = brep.m_faces[face.index].surface_index;
        const NurbsSurface& surface = brep.m_surfaces[surf_idx].nurbs();
        OutwardRayProbe probe{
            &solid,
            &surface,
            &bounds,
            &directions,
            shell,
            face.index,
            reach,
            tolerance,
            attempts,
            false,
        };
        if (visit_face_parameters(solid, face.index, probe))
            return probe.orientation;
    }

    throw std::runtime_error("BRep assembly: shell orientation classification is unresolved");
}

/// Return true when 3D point lies outside box dilated by 2 * tolerance along any axis.
bool point_clear_of_shell_box(
    const Point& point,
    const std::array<nurbs_interval::Interval, 3>& box,
    double tolerance
) {
    for (int d = 0; d < 3; ++d) {
        if (point[d] < box[d].lo - 2.0 * tolerance || point[d] > box[d].hi + 2.0 * tolerance)
            return true;
    }

    return false;
}

/// Probe callback classifying lifted face interior samples of shell i against reference shell j.
struct ContainmentPointProbe {
    const brep_classify::Solid* solid = nullptr; // Active reference-shell classifier.
    const NurbsSurface* support = nullptr; // Supporting surface of sampled face on shell i.
    const std::array<nurbs_interval::Interval, 3>* ref_box = nullptr; // Control box of shell j.
    int shell = -1; // Candidate inner shell index i.
    int ref_shell = -1; // Candidate enclosing shell index j.
    int face_index = -1; // Sampled face index on shell i.
    double tolerance = 0.0; // Point-in-solid classification tolerance.
    std::vector<ContainmentAttempt>* containment = nullptr; // Optional probe diagnostic log.
    brep_classify::State state = brep_classify::State::Unknown; // Resulting point state.

    /// Classify support(uv) against reference shell until Inside or Outside is certified.
    bool operator()(const Point& uv) {
        const Point point = support->point_at(uv[0], uv[1]);
        if (point_clear_of_shell_box(point, *ref_box, tolerance))
            state = brep_classify::State::Outside;
        else
            state = brep_classify::point(*solid, point, tolerance);

        if (containment != nullptr)
            containment->push_back({shell, ref_shell, face_index, uv, point, state});

        return state == brep_classify::State::Inside || state == brep_classify::State::Outside;
    }
};

/// Classify pairwise shell containment matrix inside[i][j] and nesting depth per shell.
void classify_shell_containment(
    const BRep& brep,
    brep_classify::Solid& solid,
    const std::vector<std::array<nurbs_interval::Interval, 3>>& boxes,
    double tolerance,
    std::vector<ContainmentAttempt>* containment,
    std::vector<std::vector<bool>>& inside,
    std::vector<int>& depth
) {
    const int count = brep.shell_count();
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < count; ++j) {
            bool apart = false;
            for (int d = 0; d < 3; ++d) {
                apart =
                    apart ||
                    boxes[i][d].hi + 4.0 * tolerance < boxes[j][d].lo ||
                    boxes[j][d].hi + 4.0 * tolerance < boxes[i][d].lo;
            }
            if (i == j || apart)
                continue;

            confine(solid, j);
            brep_classify::State state = brep_classify::State::Unknown;
            for (const BRepRef& face : brep.m_shells[i].faces) {
                const NurbsSurface& support =
                    brep.m_surfaces[brep.m_faces[face.index].surface_index].nurbs();
                ContainmentPointProbe probe{
                    &solid,
                    &support,
                    &boxes[j],
                    i,
                    j,
                    face.index,
                    tolerance,
                    containment,
                    state,
                };
                if (visit_face_parameters(solid, face.index, probe)) {
                    state = probe.state;
                    break;
                }
                state = probe.state;
            }

            require(
                state == brep_classify::State::Inside || state == brep_classify::State::Outside,
                "shell containment is ambiguous"
            );
            inside[i][j] = state == brep_classify::State::Inside;
            if (inside[i][j])
                depth[i] += 1;
        }
    }
}

/// Orient shells outward and group even-depth outer shells with their immediate cavity shells.
void nest_shells(
    BRep& brep,
    double tolerance,
    std::vector<OrientationAttempt>* attempts,
    std::vector<ContainmentAttempt>* containment
) {
    const int count = brep.shell_count();
    std::vector<std::vector<bool>> inside(
        static_cast<size_t>(count),
        std::vector<bool>(static_cast<size_t>(count), false)
    );
    std::vector<int> depth(static_cast<size_t>(count), 0);
    std::vector<std::array<nurbs_interval::Interval, 3>> boxes;
    for (int i = 0; i < count; ++i)
        boxes.push_back(shell_bounds(brep, i));

    brep_classify::Solid solid(brep);
    classify_shell_containment(
        brep,
        solid,
        boxes,
        tolerance,
        containment,
        inside,
        depth
    );

    std::vector<bool> outer(static_cast<size_t>(count));
    for (int i = 0; i < count; ++i) {
        require(!inside[i][i], "cyclic shell containment");
        for (int j = i + 1; j < count; ++j)
            require(!inside[i][j] || !inside[j][i], "intersecting shell interiors");

        confine(solid, i);
        outer[i] = outward(
            solid,
            i,
            boxes[i],
            tolerance,
            attempts
        );
    }

    for (int i = 0; i < count; ++i) {
        if (!outer[i]) {
            for (BRepRef& face : brep.m_shells[i].faces)
                face.orientation = brep_reverse(face.orientation);
        }
    }

    brep.m_solids.clear();
    for (int i = 0; i < count; ++i) {
        if (depth[i] % 2 != 0)
            continue;

        std::vector<BRepRef> shells{{i, FORWARD}};
        for (int j = 0; j < count; ++j) {
            if (inside[j][i] && depth[j] == depth[i] + 1)
                shells.push_back({j, REVERSED});
        }
        brep.add_solid(shells);
    }
}

/// Return true when every element of counts equals 1.
bool all_counts_equal_one(const std::vector<int>& counts) {
    for (int count : counts) {
        if (count != 1)
            return false;
    }

    return true;
}

/// Extract effective material orientation of every face across all solids in brep.
std::vector<BRepOrientation> material_orientations(const BRep& brep) {
    std::vector<BRepOrientation> result(static_cast<size_t>(brep.face_count()), FORWARD);
    std::vector<int> faces(static_cast<size_t>(brep.face_count()), 0);
    std::vector<int> shells(static_cast<size_t>(brep.shell_count()), 0);

    for (const BRepSolid& solid : brep.m_solids) {
        for (const BRepRef& shell : solid.shells) {
            ++shells[shell.index];
            require(shells[shell.index] == 1, "material shell has multiple solid owners");
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                ++faces[face.index];
                require(faces[face.index] == 1, "material face has multiple shell owners");
                result[face.index] = brep_compose(shell.orientation, face.orientation);
                require(
                    result[face.index] == FORWARD || result[face.index] == REVERSED,
                    "material face has unsupported orientation"
                );
            }
        }
    }

    require(
        all_counts_equal_one(faces) && all_counts_equal_one(shells),
        "material boundary has unowned faces or shells"
    );
    return result;
}

/// Return true when two distinct shells of one solid share at least one topological vertex.
bool shared_solid_shell_contact(const BRep& brep) {
    for (const BRepSolid& solid : brep.m_solids) {
        std::map<int, int> owners;
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                for (const BRepRef& wire : brep.m_faces[face.index].wires) {
                    for (const BRepRef& use : brep.wire_edges(wire)) {
                        const BRepEdge& edge = brep.m_edges[use.index];
                        for (int vtx : {edge.start_vertex, edge.end_vertex}) {
                            const std::pair<std::map<int, int>::iterator, bool> ins =
                                owners.emplace(vtx, shell.index);
                            if (!ins.second && ins.first->second != shell.index)
                                return true;
                        }
                    }
                }
            }
        }
    }

    return false;
}

/// Return true when every solid has manifold 2-use edges and single-cycle vertex links.
bool regular_solid_boundaries(const BRep& brep) {
    for (const BRepSolid& solid : brep.m_solids) {
        BRepShell boundary;
        std::map<int, std::pair<int, int>> incidence;
        for (const BRepRef& shell : solid.shells) {
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation =
                    brep_compose(shell.orientation, face.orientation);
                boundary.faces.push_back({face.index, orientation});
                for (const BRepRef& wire : brep.m_faces[face.index].wires) {
                    for (const BRepRef& edge : brep.wire_edges(wire)) {
                        if (!brep.m_edges[edge.index].degenerated) {
                            ++incidence[edge.index].first;
                            if (brep_compose(orientation, edge.orientation) == FORWARD)
                                incidence[edge.index].second += 1;
                            else
                                incidence[edge.index].second -= 1;
                        }
                    }
                }
            }
        }

        for (const std::pair<const int, std::pair<int, int>>& edge : incidence) {
            if (edge.second.first != 2 || edge.second.second != 0)
                return false;
        }
        if (brep_acceptance::shell_vertex_links(brep, boundary) !=
            brep_acceptance::VertexLinks::Matched)
            return false;
    }

    return true;
}

/// Re-pair and re-nest touching shells from effective material orientations when non-regular.
void regularize_material_shells(
    BRep& brep,
    double tolerance,
    std::vector<OrientationAttempt>* attempts,
    std::vector<ContainmentAttempt>* containment
) {
    const std::vector<BRepOrientation> material = material_orientations(brep);
    if (regular_solid_boundaries(brep))
        return;

    require(
        shared_solid_shell_contact(brep),
        "nonregular material boundary is not a shell contact grouping"
    );
    brep.m_solids.clear();
    brep.m_shells.clear();
    build_shells(brep, material);
    require(brep.is_solid(), "material shell reconstruction is not closed");
    nest_shells(
        brep,
        tolerance,
        attempts,
        containment
    );
    require(brep.is_solid(), "material shell reconstruction has invalid solid topology");
    require(
        material_orientations(brep) == material,
        "material shell reconstruction changed the effective boundary chain"
    );
    require(regular_solid_boundaries(brep), "material shell reconstruction remains nonregular");
}

/// Build shells, nest cavities, and regularize touching shells while tracking failure stage.
void run_assembly_stages(
    Assembly& assembly,
    const std::vector<FaceUse>& faces,
    const std::vector<BRepOrientation>& orientations,
    double tolerance
) {
    const bool observe = env_nonempty("LAIKA_BOOLEAN_FAILURE_OBSERVATION");
    std::vector<OrientationAttempt> attempts;
    std::vector<ContainmentAttempt> containment;
    std::vector<OrientationAttempt>* attempts_ptr = nullptr;
    std::vector<ContainmentAttempt>* containment_ptr = nullptr;
    if (observe) {
        attempts_ptr = &attempts;
        containment_ptr = &containment;
    }

    std::string stage = "build_shells";
    try {
        build_shells(assembly.result, orientations);
        stage = "closed_shell_check";
        require(assembly.result.is_solid(), "reconstructed shells are not closed oriented solids");
        stage = "nest_shells";
        nest_shells(
            assembly.result,
            tolerance,
            attempts_ptr,
            containment_ptr
        );
        stage = "nested_solid_check";
        require(assembly.result.is_solid(), "nested solid topology is invalid");
        stage = "material_shell_regularization";
        regularize_material_shells(
            assembly.result,
            tolerance,
            attempts_ptr,
            containment_ptr
        );
    } catch (const std::exception& failure) {
        TopologyError error(failure.what());
        error.partial = assembly.result;
        error.stage = stage;
        error.orientation_attempts = std::move(attempts);
        error.containment_attempts = std::move(containment);
        error.face_orientations = orientations;
        for (const Source& source : assembly.sources) {
            int input = -1;
            for (size_t i = 0; i < faces.size(); ++i) {
                if (faces[i].brep == source.brep) {
                    input = static_cast<int>(i);
                    break;
                }
            }
            for (const Piece& piece : source.pieces) {
                error.images.push_back({
                    input,
                    source.edge,
                    source.original,
                    source.section,
                    piece.edge,
                    piece.first,
                    piece.last,
                    piece.reversed,
                });
            }
        }
        throw error;
    }
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════════
// Public API
// ═══════════════════════════════════════════════════════════════════════════

/// Construct a parameter correspondence error with full geometric witnesses.
ParameterError::ParameterError(
    const std::string& reason,
    const NurbsCurve& world_curve,
    const NurbsCurve& uv,
    const NurbsSurface& support,
    double distance,
    curve_surface_intersection::ParameterMatch status
) : std::runtime_error(parameter_message(
        reason,
        world_curve,
        uv,
        support,
        distance
    )),
    curve(world_curve),
    pcurve(uv),
    surface(support),
    tolerance(distance),
    match(status) {
}

/// Sew selected faces into nested closed solids while synchronizing coincident edge partitions.
BRep assemble(const std::vector<FaceUse>& faces, double tolerance) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("BRep assembly requires a positive finite tolerance");
    if (faces.empty())
        return {};

    Assembly assembly{{}, {}, {}, {}, {}, tolerance};
    collect(assembly, faces);
    synchronize(assembly);
    partition(assembly);

    std::vector<BRepOrientation> orientations;
    for (const FaceUse& face : faces) {
        copy_face(assembly, face);
        BRepOrientation orientation = face.brep->face_orientation(face.face);
        if (face.reversed)
            orientation = brep_reverse(orientation);
        require(orientation == FORWARD || orientation == REVERSED, "non-boundary face use");
        orientations.push_back(orientation);
    }

    drop_point_edges(assembly, orientations);
    require(assembly.result.is_valid(), "reconstructed face topology is invalid");

    run_assembly_stages(
        assembly,
        faces,
        orientations,
        tolerance
    );
    return assembly.result;
}

} // namespace laika_cpp::brep_assemble
