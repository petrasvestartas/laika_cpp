#include "bop.h"
#include "bop_builder_face.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
#include "bop_gaps.h"
#include "brep_check.h"
#include "brep_boolean.h"
#include "brep_classify.h"
#include "brep_measure.h"
#include "nurbs_memo.h"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>

namespace laika_cpp::bop {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Shared measures
// ═══════════════════════════════════════════════════════════════════════════
/// Whether an operation keeps space that lies in a, in b, in both or in neither.
bool occupied(bool a, bool b, Operation operation) {

    switch (operation) {
    case Operation::Intersection:
        return a && b;
    case Operation::Union:
        return a || b;
    case Operation::Difference:
        return a && !b;
    case Operation::ReverseDifference:
        return b && !a;
    case Operation::Xor:
        return a != b;
    }

    return false;
}

/// The loosest of the operands' vertices, their edges and the fuzzy value.
double operand_tolerance(const DS& ds) {

    double tolerance = std::max(ds.fuzzy, 1e-7);

    for (const Edge& e : ds.edges)
        tolerance = std::max(tolerance, e.tolerance);

    for (const BRep* o : ds.operands)
        for (const BRepVertex& v : o->m_vertices)
            tolerance = std::max(tolerance, v.tolerance);

    return tolerance;
}

/// Surface parameters as a point.
Point uv_point(const std::pair<double, double>& uv) {
    return Point(uv.first, uv.second, 0);
}

/// The signed distance of a point from a surface along its normal at uv.
double height_over(const Surface& s, const std::pair<double, double>& uv, const Point& p) {

    const Vector off = p - s.point_at(uv.first, uv.second);
    const Vector normal = s.normal_at(uv.first, uv.second).normalized();

    return off.dot(normal);
}

/// A vector scaled to unit length, or as it is where it has no direction.
Vector direction(const Vector& v) {

    Vector unit = v;

    if (unit.normalize_self())
        return unit;

    return v;
}

/// How parallel the two faces of a section block are at its middle: the cosine of their normals.
double section_cosine(const DS& ds, const PaveBlock& block) {

    const Section& section = ds.curves[block.curve];
    const Point middle = ds.block_point(block, 0.5);
    const Surface& sa = ds.surface_of(ds.faces[section.face_a]);
    const Surface& sb = ds.surface_of(ds.faces[section.face_b]);
    const std::pair<double, double> a = sa.closest_parameters(middle);
    const std::pair<double, double> b = sb.closest_parameters(middle);
    const Vector na = direction(sa.normal_at(a.first, a.second));
    const Vector nb = direction(sb.normal_at(b.first, b.second));

    return std::abs(na.dot(nb));
}

/// Whether a span is all of its curve.
bool whole(const Span& span) {

    const std::pair<double, double> domain = span.curve->domain();
    const double off = std::abs(span.t0 - domain.first) + std::abs(span.t1 - domain.second);

    return off <= 1e-12 * std::max(1.0, std::abs(domain.second - domain.first));
}

/// The range a span is stored with: empty where it is all of its curve.
std::array<double, 2> stored_range(const Span& span) {

    if (whole(span))
        return {0.0, 0.0};

    return {span.t0, span.t1};
}

// ═══════════════════════════════════════════════════════════════════════════
// Gaps between two faces
// ═══════════════════════════════════════════════════════════════════════════
/// Places of a face and how far another face lies from it at each.
struct Gaps {
    std::vector<Point> points; // Places of the face that lie over the other.
    std::vector<Vector> normals; // Unit normals of the other face there.
    std::vector<double> offs; // Signed distances along those normals.
    std::vector<double> areas; // Shares of the face's area the places stand for, one in all.
};

/// What three shifts and three turns about the middle, each of size one, lift the places by.
std::array<std::vector<double>, 6> rigid_lifts(const Gaps& gaps) {

    const size_t count = gaps.points.size();
    Point centre(0, 0, 0);

    for (size_t k = 0; k < count; ++k)
        for (int d = 0; d < 3; ++d)
            centre[d] += gaps.areas[k] * gaps.points[k][d];

    double size = std::numeric_limits<double>::min();

    for (const Point& p : gaps.points)
        size = std::max(size, p.distance(centre));

    std::array<std::vector<double>, 6> lifts;

    for (size_t k = 0; k < count; ++k) {
        const Vector turn = (gaps.points[k] - centre).cross(gaps.normals[k]) / size;

        for (int d = 0; d < 3; ++d) {
            lifts[d].push_back(gaps.normals[k][d]);
            lifts[d + 3].push_back(turn[d]);
        }
    }

    return lifts;
}

/// The lift from step on with the largest mean square above 1e-4, put in most, or -1.
int widest_lift(
    const Gaps& gaps,
    const std::array<std::vector<double>, 6>& lifts,
    int step,
    double& most
) {

    int best = -1;
    most = 1e-4;

    for (int m = step; m < 6; ++m) {
        double square = 0.0;

        for (size_t k = 0; k < gaps.points.size(); ++k)
            square += gaps.areas[k] * lifts[m][k] * lifts[m][k];

        if (square > most) {
            most = square;
            best = m;
        }
    }

    return best;
}

/// Take the share of an axis, whose mean square is most, out of a lift.
void clear_axis(
    const Gaps& gaps,
    const std::vector<double>& axis,
    double most,
    std::vector<double>& lift
) {

    double along = 0.0;

    for (size_t k = 0; k < axis.size(); ++k)
        along += gaps.areas[k] * axis[k] * lift[k] / most;

    for (size_t k = 0; k < axis.size(); ++k)
        lift[k] -= along * axis[k];
}

/// The most of the gaps that moving one face as a rigid body, not along itself, explains.
double rigid_part(const Gaps& gaps) {

    const size_t count = gaps.points.size();
    std::array<std::vector<double>, 6> lifts = rigid_lifts(gaps);
    std::vector<double> fit(count, 0.0);

    for (int step = 0; step < 6; ++step) {
        double most = 0.0;
        const int best = widest_lift(
            gaps,
            lifts,
            step,
            most
        );

        if (best < 0)
            break;

        std::swap(lifts[step], lifts[best]);
        const std::vector<double>& axis = lifts[step];
        double share = 0.0;

        for (size_t k = 0; k < count; ++k)
            share += gaps.areas[k] * axis[k] * gaps.offs[k] / most;

        for (size_t k = 0; k < count; ++k)
            fit[k] += share * axis[k];

        for (int m = step + 1; m < 6; ++m)
            clear_axis(
                gaps,
                axis,
                most,
                lifts[m]
            );
    }

    double result = 0.0;

    for (double value : fit)
        result = std::max(result, std::abs(value));

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Pieces and votes
// ═══════════════════════════════════════════════════════════════════════════
/// A split face of one operand.
struct Piece {
    int face = -1; // DS face it was cut from.
    std::vector<std::vector<int>> loops; // Uses of that face, the outer loop first.
    std::vector<int> internals; // Uses inside it that cut nothing off.
    std::vector<int> images; // Sorted edge images that tell it from another piece.
    int state = -1; // Against the other operand: 1 in, -1 out, 0 on.
    bool unvoted = false; // Whether no shared edge told the state of its block.
    int twin = -1; // Its same-domain piece of the other operand, or -1.
    int side = 0; // Side of a piece with the same bounds it lies off on: 1 in, -1 out.
    double gap = 0.0; // The most its twin was seen to lie off it, 0 where they are one surface.
    int beyond = 0; // Where all of it lies off its twin's solid: 1 outside, -1 inside, 0 neither.
    Point uv; // Parameters of a point inside it.
    Point point; // The point inside it.
    bool has_point = false; // Whether uv and point are set.
    mutable std::optional<Region> region; // Its region in the parameters of its face.
};

/// The uses of one face while it is cut.
struct FaceCut {
    int id = -1; // DS face index.
    std::vector<EdgeUse>& uses; // Uses of the face, its boundary first.
    std::vector<std::vector<int>> wires; // Uses of each wire.
    std::vector<int> source; // Block of each boundary use.
    std::vector<std::pair<int, Span>> internals; // Blocks the operand holds inside, with pcurves.
    size_t boundary = 0; // Count of boundary uses.
    bool pinched = false; // Whether boundary uses that ran both ways were dropped.
};

/// The loops of a piece as polygons, each in one stretch of the parameters.
struct Layout {
    std::vector<std::vector<xyz>> polygons; // Sampled polygon of each loop.
    std::vector<std::vector<Region::Arc>> pieces; // Pcurve segments of each polygon.
    std::vector<xyz> ends; // Where each loop arrives.
    std::vector<int> winds; // Periodic axis each loop runs around, or -1.
    std::vector<std::vector<std::array<double, 2>>> turns; // Whole periods each use was moved by.
    bool band = false; // Whether any loop runs around.
};

/// The turn of a periodic surface a piece is written in.
struct Turn {
    std::vector<std::vector<std::array<double, 2>>> moves; // Whole periods each use is moved by.
    Surface own; // The surface over a rectangle of its own, valid where the piece needs one.
    std::array<double, 2> centre{}; // Middle of the outer loop.
    bool moved = false; // Whether the piece was laid in one turn.
};

/// A piece at an edge shared with the other operand.
struct Side {
    int piece = -1; // Piece index.
    Vector inward; // Direction from the edge into the piece.
    Vector outward; // Normal of the piece out of its solid.
};

/// What the shared edges say of each piece: counts inside and outside.
struct EdgeVotes {
    std::vector<std::array<int, 2>> clear; // At edges the piece leaves steeply.
    std::vector<std::array<int, 2>> faint; // At edges it leaves along the other operand.
    std::vector<std::pair<int, std::vector<int>>> lone_sections; // Sections of one operand only.
};

/// What is known of a block of pieces joined across edges the other operand does not touch.
struct Verdict {
    int state = 2; // 1 in, -1 out, 2 undecided.
    int first = -1; // First piece with a point inside, or -1.
    int in = 0; // Shared edges that say inside.
    int out = 0; // Shared edges that say outside.
    bool on = false; // Whether a point lay on the other operand.
};

/// How two pieces with the same bounds lie to each other.
enum class Parting {
    Together, // As faces of one surface.
    OneSide, // One off the other on one side only.
    Crossing, // One off the other on both sides.
};

/// The sides points were told against two operands, kept over every reading of one boolean.
struct Answers {
    std::map<std::array<std::uint64_t, 6>, std::pair<brep_classify::State, int>>
        states; // By operand object, looseness, point and tolerance, with the reading that asked.
    int reading = 0; // Readings begun.
    int recalled = 0; // Points an earlier reading had asked.
};

/// The operands as solids and as triangles, each prepared when it is first asked.
struct Operands {
    const DS& ds; // Filled data structure.
    Report& report; // Report failures go to.
    double looseness = 0.0; // Loosest tolerance of the operands.
    std::array<Box, 2> boxes; // Box of each operand's faces.
    std::array<std::unique_ptr<brep_classify::Solid>, 2> solids; // Prepared classifiers.
    std::array<bool, 2> tried{}; // Whether each classifier was asked for.
    std::array<std::vector<std::array<Point, 3>>, 2> triangles; // Triangles for winding numbers.
    std::array<bool, 2> meshed{}; // Whether each operand's triangles were asked for.
    Answers& answers; // Sides told so far.

    /// Measure the operands' boxes and tolerance.
    Operands(const DS& source, Report& out, Answers& told)
        : ds(source),
        report(out),
        looseness(operand_tolerance(source)),
        answers(told) {
        for (const Face& f : ds.faces) {
            Box& box = boxes[f.operand];

            for (int d = 0; d < 3; ++d) {
                box.lo[d] = std::min(box.lo[d], f.box.lo[d]);
                box.hi[d] = std::max(box.hi[d], f.box.hi[d]);
            }
        }
    }

    /// The classifier of an operand, or nullptr where it could not be made.
    const brep_classify::Solid* solid(int o) {

        if (tried[o])
            return solids[o].get();

        tried[o] = true;

        try {
            solids[o] = std::make_unique<brep_classify::Solid>(ds.brep(o), looseness, true);
        } catch (const std::exception& error) {
            report.log.push_back(std::string("classifier: ") + error.what());
        }

        return solids[o].get();
    }

    /// The triangles of an operand, none where it could not be meshed.
    const std::vector<std::array<Point, 3>>& mesh(int o) {

        if (meshed[o])
            return triangles[o];

        meshed[o] = true;

        try {
            triangles[o] = winding_triangles(ds.brep(o));
        } catch (const std::exception& error) {
            report.log.push_back(std::string("winding number: ") + error.what());
        }

        return triangles[o];
    }

    /// The state of a point against operand o, remembered for the next time it is asked.
    brep_classify::State state(
        const brep_classify::Solid& classifier,
        int o,
        const Point& p,
        double tolerance
    ) {

        const std::array<std::uint64_t, 6> key{
            reinterpret_cast<std::uintptr_t>(&ds.brep(o)),
            std::bit_cast<std::uint64_t>(looseness),
            std::bit_cast<std::uint64_t>(p[0]),
            std::bit_cast<std::uint64_t>(p[1]),
            std::bit_cast<std::uint64_t>(p[2]),
            std::bit_cast<std::uint64_t>(tolerance)
        };
        const auto found = answers.states.find(key);

        if (found != answers.states.end()) {
            if (found->second.second < answers.reading)
                ++answers.recalled;

            return found->second.first;
        }

        const brep_classify::State state = brep_classify::point(classifier, p, tolerance);
        answers.states[key] = {state, answers.reading};

        return state;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Builder
// ═══════════════════════════════════════════════════════════════════════════

/// The operands whose NURBS copies are combined, null where they stand for themselves.
struct Origins {
    const BRep* a = nullptr; // First operand as it was given.
    const BRep* b = nullptr; // Second operand as it was given.
};

/// Splits the faces of both operands, sorts the pieces and builds what an operation keeps.
struct Builder {
    const DS& ds; // Filled data structure.
    Report& report; // Report of what fails on the way.
    Origins origins{}; // Operands the tolerances of the edges are read from.
    std::vector<std::vector<EdgeUse>> uses; // Uses of each DS face.
    std::vector<Piece> pieces; // Split faces.
    BRep result; // Shape being built.
    std::map<int, int> vertex_image; // DS vertex to result vertex.
    std::map<int, int> edge_image; // Edge image to result edge.
    std::map<std::pair<int, int>, int> surface_image; // Operand and surface to result surface.
    std::vector<int> surface_operand; // Operand of each surface of the result.
    std::map<std::pair<int, int>, std::array<std::vector<Span>, 2>>
        slots; // Pcurves by edge, surface.
    std::map<const Curve*, int> curve_image; // Shared 3D curve to result curve.
    std::map<const Curve*, int> pcurve_image; // Shared pcurve to result pcurve.
    bool parted = false; // Whether two faces with the same bounds meet and lie apart elsewhere.
    bool mended = false; // Whether cuts were drawn in the data structure after a refusal.
    Answers* answers = nullptr; // Sides told in the readings before this one.

    /// Start from a filled data structure.
    Builder(const DS& source, Report& out, const Origins& given = {})
        : ds(source),
        report(out),
        origins(given) {
    }

    /// An operand as it was given, not the copy its conversion to NURBS left looser.
    const BRep& given_operand(int operand) const {

        const BRep* origin = origins.a;

        if (operand == 1) {
            origin = origins.b;
        }

        if (!origin) {
            return ds.brep(operand);
        }

        return *origin;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Lookups
    // ═══════════════════════════════════════════════════════════════════════════
    /// Whether block b runs the same way as block r of its family.
    bool along(int b, int r) const {

        const PaveBlock& x = ds.blocks[b];
        const PaveBlock& y = ds.blocks[r];

        if (x.first.vertex != x.last.vertex)
            return x.first.vertex == y.first.vertex;

        const Point p = ds.block_point(x, 0.25);

        return p.distance(ds.block_point(y, 0.25)) <= p.distance(ds.block_point(y, 0.75));
    }

    /// The operand a piece was cut from.
    int operand_of(int piece) const {
        return ds.faces[pieces[piece].face].operand;
    }

    /// Whether a face is used against its surface normal.
    bool turned(const Face& f) const {
        return ds.brep(f.operand).face_orientation(f.local) == BRepOrientation::Reversed;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Splitting faces
    // ═══════════════════════════════════════════════════════════════════════════
    /// How fast a surface point moves with u and with v at a place.
    std::array<double, 2> speed_at(const Face& f, const Point& uv) const {

        const std::vector<Vector> d = ds.surface_of(f).evaluate(uv[0], uv[1], 1);

        return {d[2].magnitude(), d[1].magnitude()};
    }

    /// How far the vertices of a block reach in u and v at each end of its pcurve.
    std::array<std::array<double, 2>, 2> vertex_gap(
        const PaveBlock& block,
        const Span& pcurve,
        const Face& f
    ) const {

        const Region& region = f.region;
        const double u = 0.5 * (region.lo[0] + region.hi[0]);
        const double v = 0.5 * (region.lo[1] + region.hi[1]);
        const std::array<std::array<double, 2>, 2> ends{
            speed_at(f, pcurve.at(0.0)),
            speed_at(f, pcurve.at(1.0))
        };
        const std::array<double, 2> middle = speed_at(f, Point(u, v, 0));
        const double first = ds.vertices[block.first.vertex].tolerance;
        const double last = ds.vertices[block.last.vertex].tolerance;
        const double reach = 2.0 * std::max(first, last);
        std::array<std::array<double, 2>, 2> gap{};

        for (int k = 0; k < 2; ++k) {
            const double fastest = std::max({ends[0][k], ends[1][k], middle[k]});

            for (int end = 0; end < 2; ++end) {
                gap[end][k] = reach / std::max(fastest, 1e-300);
                const double here = reach / std::max(ends[end][k], 1e-300);

                if (here < 0.5 * (region.hi[k] - region.lo[k]))
                    gap[end][k] = here;
            }
        }

        return gap;
    }

    /// The use of block b on a face along a pcurve, forwards or backwards.
    EdgeUse use_of(
        int b,
        bool backwards,
        const Span& pcurve,
        bool internal,
        const Face& f
    ) const {

        const PaveBlock& block = ds.blocks[b];
        EdgeUse use;
        use.image = ds.image(b);
        use.start = block.first.vertex;
        use.end = block.last.vertex;

        if (backwards)
            std::swap(use.start, use.end);

        use.pcurve = pcurve;
        use.reversed = backwards == along(b, use.image);
        use.internal = internal;
        use.gap = vertex_gap(block, pcurve, f);

        return use;
    }

    /// Whether a boundary use of a face is no longer the whole edge it came from.
    bool altered(const FaceCut& cut, size_t i) const {

        int same = 0;

        for (size_t k = 0; k < cut.boundary; ++k)
            if (cut.uses[k].image == cut.uses[i].image)
                ++same;

        if (same > 1)
            return true;

        const PaveBlock& b = ds.blocks[cut.source[i]];

        if (b.edge < 0 || ds.edges[b.edge].degenerated)
            return false;

        const Edge& e = ds.edges[b.edge];
        const BRepEdge& edge = ds.brep(e.operand).m_edges[e.local];
        const int v0 = ds.vertex_offset[e.operand] + edge.start_vertex;
        const int v1 = ds.vertex_offset[e.operand] + edge.end_vertex;

        if (e.blocks.size() > 1 || b.common >= 0 || ds.real(v0) != v0 || ds.real(v1) != v1)
            return true;

        const std::pair<int, int> ends(std::min(v0, v1), std::max(v0, v1));

        return ds.block_key(b) != ends;
    }

    /// Whether the boundary of a face passes every vertex with two edges at most.
    bool passes_vertices_once(const FaceCut& cut) const {

        std::map<int, std::vector<int>> incident;

        for (size_t i = 0; i < cut.boundary; ++i) {
            const EdgeUse& use = cut.uses[i];

            if (ds.degenerated(ds.blocks[use.image]))
                continue;

            for (int v : {use.start, use.end}) {
                std::vector<int>& edges = incident[ds.real(v)];

                if (std::find(edges.begin(), edges.end(), use.image) == edges.end())
                    edges.push_back(use.image);

                if (edges.size() > 2)
                    return false;
            }
        }

        return true;
    }

    /// Whether a face keeps the wires it has.
    bool remains_intact(const FaceCut& cut) const {

        if (cut.pinched || cut.uses.size() != cut.boundary)
            return false;

        for (size_t i = 0; i < cut.boundary; ++i)
            if (altered(cut, i))
                return passes_vertices_once(cut);

        return true;
    }

    /// Take the blocks of an edge the operand holds inside a face.
    void take_inside(const Face& f, const BRepRef& use, FaceCut& cut) const {

        const Edge& e = ds.edges[ds.edge_offset[f.operand] + use.index];
        const BRepOrientation forward = BRepOrientation::Forward;

        if (!pcurve_span(
            ds.brep(f.operand),
            use.index,
            f.local,
            forward
        )
            .curve)
            return;

        for (int b : e.blocks) {
            const PaveBlock& block = ds.blocks[b];
            cut.internals.push_back({b, imaged_pcurve(
                b,
                f,
                forward,
                block.first.t,
                block.last.t,
                false
            )});
        }
    }

    /// The parameter of a block's curve nearest p, carried over the seam of a closed curve.
    double block_parameter(const PaveBlock& x, const Point& p) const {

        const Curve& c = ds.block_curve(x);
        const double lo = std::min(x.first.t, x.last.t);
        const double hi = std::max(x.first.t, x.last.t);

        if (c.kind() != Curve::Kind::Nurbs || !c.is_closed())
            return parameter(
                c,
                p,
                lo,
                hi
            );

        const double raw = c.closest_parameter(p);
        const double turn = c.domain().second - c.domain().first;
        double best = raw;

        for (int k = -1; k <= 1; ++k) {
            const double candidate = raw + k * turn;
            const double away = std::max(lo - candidate, candidate - hi);

            if (away < std::max(lo - best, best - hi))
                best = candidate;
        }

        return std::clamp(best, lo, hi);
    }

    /// How far a pcurve on face f strays from the kept curve of r, run in step from ta to tb.
    double strays(
        const PaveBlock& r,
        const Face& f,
        const Span& pcurve,
        double ta,
        double tb,
        int n
    ) const {

        const Surface& s = ds.surface_of(f);
        const Curve& kept = ds.block_curve(r);
        double worst = 0.0;

        for (int i = 0; i < n; ++i) {
            const double w = (i + 0.5) / n;
            const Point uv = pcurve.at(w);
            const Point on = s.point_at(uv[0], uv[1]);
            worst = std::max(worst, on.distance(kept.point_at(ta + w * (tb - ta))));
        }

        return worst;
    }

    /// A use's own pcurve sampled in step with the kept curve of r; empty where they run apart.
    Span resampled(
        int b,
        const PaveBlock& r,
        const Span& own,
        double from,
        double to,
        int n,
        double tolerance
    ) const {

        const Curve& kept = ds.block_curve(r);
        const Curve& here = ds.block_curve(ds.blocks[b]);
        std::vector<Point> points;
        std::vector<double> parameters;

        double sense = 1.0;
        double last = 0.0;

        if (!along(b, ds.image(b)))
            sense = -1.0;

        for (int i = 0; i <= n; ++i) {
            const double t = r.first.t + (r.last.t - r.first.t) * i / n;
            const Point p = kept.point_at(t);
            const double at = block_parameter(ds.blocks[b], p);

            if (here.point_at(at).distance(p) > tolerance)
                return Span{};

            if (i > 0 && (at - last) * sense <= 0.0 && i < n)
                continue;

            if (i == n && (at - last) * sense <= 0.0) {
                points.pop_back();
                parameters.pop_back();
            }

            points.push_back(own.at((at - from) / (to - from)));
            parameters.push_back(t);
            last = at;
        }

        if (points.size() < 4)
            return Span{};

        return owned(Curve(NurbsCurve::create_interpolated(points, parameters)));
    }

    /// The run of a use of block b in step with its kept curve, sampled until within tolerance.
    Span in_step(
        int b,
        const Face& f,
        const Span& own,
        double from,
        double to,
        bool with,
        double tolerance
    ) const {

        const PaveBlock& r = ds.blocks[ds.image(b)];
        double ta = r.first.t;
        double tb = r.last.t;

        if (!with)
            std::swap(ta, tb);

        Span best = own;
        double least = strays(
            r,
            f,
            own,
            ta,
            tb,
            32
        );

        for (int n = 16; n <= 512 && least > tolerance; n *= 2) {
            Span span = resampled(
                b,
                r,
                own,
                from,
                to,
                n,
                tolerance
            );

            if (!span.curve)
                return own;

            if (!with)
                span = span.reversed();

            const double now = strays(
                r,
                f,
                span,
                ta,
                tb,
                2 * n
            );

            if (now < least) {
                best = span;
                least = now;
            }
        }

        return best;
    }

    /// The pcurve of a use of block b on face f, in step with another edge's curve kept for it.
    Span imaged_pcurve(
        int b,
        const Face& f,
        BRepOrientation orientation,
        double from,
        double to,
        bool back
    ) const {

        const PaveBlock& r = ds.blocks[ds.image(b)];
        const Span own = ds.edge_pcurve(
            ds.edges[ds.blocks[b].edge],
            f.local,
            orientation,
            from,
            to
        );

        if (r.edge == ds.blocks[b].edge || !(to != from) || !(r.last.t > r.first.t))
            return own;

        return in_step(
            b,
            f,
            own,
            from,
            to,
            along(b, ds.image(b)) != back,
            std::max(r.tolerance, ds.blocks[b].tolerance)
        );
    }

    /// Take the blocks of a boundary edge into a loop, in the direction the wire runs.
    void take_boundary(
        const Face& f,
        const BRepRef& use,
        FaceCut& cut,
        std::vector<int>& loop
    ) {

        const Edge& e = ds.edges[ds.edge_offset[f.operand] + use.index];

        if (!pcurve_span(
            ds.brep(f.operand),
            use.index,
            f.local,
            use.orientation
        )
            .curve) {
            report.log.push_back("edge without pcurve on its face");

            return;
        }

        const bool back = use.orientation == BRepOrientation::Reversed;
        std::vector<int> blocks = e.blocks;

        if (back)
            std::reverse(blocks.begin(), blocks.end());

        for (int b : blocks) {
            double from = ds.blocks[b].first.t;
            double to = ds.blocks[b].last.t;

            if (back)
                std::swap(from, to);

            const Span pcurve = imaged_pcurve(
                b,
                f,
                use.orientation,
                from,
                to,
                back
            );

            loop.push_back(static_cast<int>(cut.uses.size()));
            cut.uses.push_back(use_of(
                b,
                back,
                pcurve,
                false,
                f
            ));
            cut.source.push_back(b);
        }
    }

    /// Take the wires of a face, split at the paves of their edges.
    void take_wires(const Face& f, FaceCut& cut) {

        const BRep& brep = ds.brep(f.operand);

        for (const BRepRef& wire : brep.m_faces[f.local].wires) {
            std::vector<int> loop;

            for (const BRepRef& use : brep.wire_edges(wire)) {
                if (use.orientation == BRepOrientation::Internal)
                    take_inside(f, use, cut);
                else if (use.orientation != BRepOrientation::External)
                    take_boundary(
                        f,
                        use,
                        cut,
                        loop
                    );
            }

            if (!loop.empty())
                cut.wires.push_back(std::move(loop));
        }
    }

    /// Move the boundary uses of a periodic face into the turn its region has them in.
    void lay_wires(const Face& f, FaceCut& cut) const {

        const bool periodic = f.region.period[0] > 0.0 || f.region.period[1] > 0.0;

        if (!f.region.whole || !periodic)
            return;

        Piece bounds;
        bounds.face = cut.id;
        bounds.loops = cut.wires;
        const Layout l = layout(bounds);

        for (size_t w = 0; w < cut.wires.size(); ++w)
            for (size_t k = 0; k < cut.wires[w].size(); ++k) {
                Span& pcurve = cut.uses[cut.wires[w][k]].pcurve;

                for (int d = 0; d < 2; ++d)
                    pcurve.shift[d] += l.turns[w][k][d];
            }
    }

    /// Whether two boundary uses are different edges that became one, run one each way.
    bool cancel(const FaceCut& cut, size_t i, size_t j) const {

        const EdgeUse& x = cut.uses[i];
        const EdgeUse& y = cut.uses[j];

        if (x.image != y.image || x.reversed == y.reversed)
            return false;

        return ds.blocks[cut.source[i]].edge != ds.blocks[cut.source[j]].edge;
    }

    /// Drop the pairs of boundary uses that bound nothing between them.
    void drop_pinched(FaceCut& cut) const {

        std::vector<bool> gone(cut.uses.size(), false);

        for (size_t i = 0; i < cut.uses.size(); ++i)
            for (size_t j = i + 1; j < cut.uses.size() && !gone[i]; ++j)
                if (!gone[j] && cancel(cut, i, j)) {
                    gone[i] = true;
                    gone[j] = true;
                    cut.pinched = true;
                }

        if (!cut.pinched)
            return;

        for (size_t i = cut.uses.size(); i-- > 0;)
            if (gone[i])
                cut.uses.erase(cut.uses.begin() + i);
    }

    /// Offer a block inside a face once each way.
    void offer(
        int b,
        const Span& pcurve,
        const Face& f,
        FaceCut& cut
    ) const {

        cut.uses.push_back(use_of(
            b,
            false,
            pcurve,
            true,
            f
        ));
        cut.uses.push_back(use_of(
            b,
            true,
            pcurve.reversed(),
            true,
            f
        ));
    }

    /// Offer every block inside a face: the operand's own, the In and the Sc blocks.
    void offer_internals(const Face& f, FaceCut& cut) const {

        for (const std::pair<int, Span>& internal : cut.internals)
            offer(
                internal.first,
                internal.second,
                f,
                cut
            );

        for (const std::vector<int>* blocks : {&f.in_blocks, &f.sc_blocks})
            for (int b : *blocks)
                if (!ds.micro(ds.blocks[b]))
                    offer(
                        b,
                        ds.pcurves.at({b, cut.id}),
                        f,
                        cut
                    );
    }

    /// The loops of the faces a face is cut into.
    std::vector<std::vector<std::vector<int>>> cut_faces(const Face& f, FaceCut& cut) {

        if (remains_intact(cut))
            return {cut.wires};

        const size_t noted = report.log.size();
        std::vector<std::vector<std::vector<int>>> faces = build_faces(
            cut.uses,
            f.region,
            report.log
        );

        for (size_t k = noted; k < report.log.size(); ++k)
            report.log[k] += fmt::format(" (face {}{})", "AB"[f.operand], f.local);

        return faces;
    }

    /// The edges that tell a piece from another, its degenerated ones left out.
    std::vector<int> images_of(const Piece& piece) const {

        std::vector<int> images;

        for (const std::vector<int>& loop : piece.loops)
            for (int k : loop) {
                const int image = uses[piece.face][k].image;

                if (!ds.degenerated(ds.blocks[image]))
                    images.push_back(image);
            }

        std::sort(images.begin(), images.end());
        images.erase(std::unique(images.begin(), images.end()), images.end());

        return images;
    }

    /// Hold a slit, a use inside a face that cuts nothing off, in the piece it lies in.
    void hold_slit(const EdgeUse& use, int index, size_t made) {

        for (size_t k = made; k < pieces.size(); ++k) {
            const std::vector<int>& images = pieces[k].images;

            if (std::binary_search(images.begin(), images.end(), use.image))
                return;
        }

        for (size_t k = made; k < pieces.size(); ++k)
            if (inside_piece(pieces[k], use.pcurve.at(0.5))) {
                std::vector<int>& images = pieces[k].images;
                images.insert(std::upper_bound(images.begin(), images.end(), use.image), use.image);
                pieces[k].internals.push_back(index);

                return;
            }
    }

    /// FillImagesFaces: cut each face of both operands by its In and Sc edges.
    void split_faces() {

        uses.resize(ds.faces.size());

        for (size_t id = 0; id < ds.faces.size(); ++id) {
            const Face& f = ds.faces[id];

            if (f.edges.empty())
                continue;

            FaceCut cut{static_cast<int>(id), uses[id], {}, {}, {}};
            take_wires(f, cut);
            lay_wires(f, cut);
            drop_pinched(cut);
            cut.boundary = cut.uses.size();
            offer_internals(f, cut);
            const size_t made = pieces.size();

            for (std::vector<std::vector<int>>& loops : cut_faces(f, cut)) {
                Piece piece;
                piece.face = cut.id;
                piece.loops = std::move(loops);
                piece.images = images_of(piece);
                pieces.push_back(std::move(piece));
            }

            for (size_t i = cut.boundary; i < cut.uses.size(); i += 2)
                hold_slit(cut.uses[i], static_cast<int>(i), made);
        }
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Regions and points of pieces
    // ═══════════════════════════════════════════════════════════════════════════
    /// Move the holes of a piece that closes into the turn of its outer loop.
    void join_holes(const Region& face, Layout& l) const {

        if (!face.whole || l.band || l.polygons.empty() || l.polygons[0].empty())
            return;

        for (size_t k = 1; k < l.polygons.size() && !l.polygons[k].empty(); ++k) {
            const std::array<double, 2> move = join_turn(
                l.polygons[0],
                face.period,
                l.polygons[k],
                l.pieces[k]
            );

            for (int d = 0; d < 2; ++d) {
                for (std::array<double, 2>& turn : l.turns[k])
                    turn[d] += move[d];

                l.ends[k][d] += move[d];
            }
        }
    }

    /// Lay the loops of a piece out in the parameters of its face.
    Layout layout(const Piece& piece) const {

        const Region& face = ds.faces[piece.face].region;
        std::array<double, 2> period{0.0, 0.0};

        if (face.whole)
            period = face.period;

        Layout l;

        for (const std::vector<int>& loop : piece.loops) {
            l.polygons.emplace_back();
            l.pieces.emplace_back();
            l.ends.emplace_back();
            l.winds.push_back(-1);
            l.turns.emplace_back();

            if (loop.empty())
                continue;

            l.polygons.back() = loop_polygon(
                uses[piece.face],
                loop,
                period,
                &l.ends.back(),
                &l.turns.back(),
                &l.pieces.back()
            );
            l.winds.back() = face.winding(l.polygons.back().front(), l.ends.back());
            l.band = l.band || l.winds.back() >= 0;
        }

        join_holes(face, l);

        return l;
    }

    /// A piece as a region of its face's parameters.
    const Region& region_of(const Piece& piece) const {

        if (piece.region)
            return *piece.region;

        const Region& face = ds.faces[piece.face].region;
        Region region;
        region.eps = face.eps;
        region.whole = face.whole;

        if (face.whole)
            region.period = face.period;

        Layout l = layout(piece);

        for (size_t k = 0; k < l.polygons.size(); ++k) {
            if (l.polygons[k].empty())
                continue;

            if (l.winds[k] >= 0)
                region.period = face.period;

            region.add_loop(std::move(l.polygons[k]), l.winds[k], std::move(l.pieces[k]));
        }

        return piece.region.emplace(std::move(region));
    }

    /// Whether parameters lie inside a piece, moved into its turn where its face is periodic.
    bool inside_piece(const Piece& piece, Point uv) const {

        const Region& face = ds.faces[piece.face].region;
        const Region& region = region_of(piece);

        for (int d = 0; d < 2 && face.whole && !region.loops.empty(); ++d)
            if (face.period[d] > 0.0 && region.period[d] == 0.0) {
                const double middle = 0.5 * (region.lo[d] + region.hi[d]);
                uv[d] += std::round((middle - uv[d]) / face.period[d]) * face.period[d];
            }

        return region.state(uv) == 1;
    }

    /// Find a point inside a piece once; false where it has none.
    bool sample(Piece& piece) {

        if (piece.has_point)
            return true;

        if (!region_of(piece).interior(piece.uv))
            return false;

        piece.point = ds.surface_of(ds.faces[piece.face]).point_at(piece.uv[0], piece.uv[1]);
        piece.has_point = true;

        return true;
    }

    /// Points of a piece spread over it.
    std::vector<Point> places(const Piece& piece) const {

        std::vector<Point> points;
        Point uv;

        if (!region_of(piece).interior(uv, &points))
            return points;

        const Surface& s = ds.surface_of(ds.faces[piece.face]);

        for (Point& p : points)
            p = s.point_at(p[0], p[1]);

        return points;
    }

    /// The normal of a piece out of its solid, at the closest place to a point.
    Vector normal(const Piece& piece, const Point& p) const {

        const Face& f = ds.faces[piece.face];
        const Surface& s = ds.surface_of(f);
        const std::pair<double, double> uv = s.closest_parameters(p);
        Vector n = s.normal_at(uv.first, uv.second);

        if (turned(f))
            n *= -1.0;

        return n;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Same-domain pieces
    // ═══════════════════════════════════════════════════════════════════════════
    /// Make twins of two pieces that lie on each other.
    void twin(int i, int j) {

        pieces[i].twin = j;
        pieces[j].twin = i;
        pieces[i].state = 0;
        pieces[j].state = 0;
    }

    /// Whether the point sampled in a piece lies outside another piece.
    bool sampled_outside(Piece& a, const Piece& b) {

        if (!sample(a))
            return false;

        const std::pair<double, double> uv = ds.surface_of(ds.faces[b.face])
            .closest_parameters(a.point);

        return region_of(b).state(uv_point(uv)) < 0;
    }

    /// The images of a piece without the slits it holds.
    std::vector<int> bounds_without_slits(const Piece& piece) const {

        std::vector<int> held;

        for (int i : piece.internals) {
            held.push_back(uses[piece.face][i].image);
        }

        std::vector<int> out;

        for (int image : piece.images) {
            if (std::find(held.begin(), held.end(), image) == held.end()) {
                out.push_back(image);
            }
        }

        return out;
    }

    /// The edge images of the loops of a piece, without the edges that lie inside it.
    std::vector<int> boundary(const Piece& piece) const {

        std::vector<int> result;

        for (const std::vector<int>& loop : piece.loops)
            for (int k : loop) {
                const int image = uses[piece.face][k].image;

                if (!ds.degenerated(ds.blocks[image]))
                    result.push_back(image);
            }

        std::sort(result.begin(), result.end());
        result.erase(std::unique(result.begin(), result.end()), result.end());

        return result;
    }

    /// Whether every non-slit image of each piece is in the other, or planar boundaries match.
    bool alike(
        const Piece& a,
        const std::vector<int>& rim_a,
        const Piece& b,
        const std::vector<int>& rim_b
    ) const {

        const bool a_in_b = std::includes(
            b.images.begin(),
            b.images.end(),
            rim_a.begin(),
            rim_a.end()
        );
        const bool b_in_a = std::includes(
            a.images.begin(),
            a.images.end(),
            rim_b.begin(),
            rim_b.end()
        );

        if (a_in_b && b_in_a) {
            return true;
        }

        const Surface& first = ds.surface_of(ds.faces[a.face]);
        const Surface& second = ds.surface_of(ds.faces[b.face]);

        if (first.kind() != Surface::Kind::Plane || second.kind() != Surface::Kind::Plane) {
            return false;
        }

        return boundary(a) == boundary(b);
    }

    /// Give a piece the first piece of a same-domain face with the same bounds as its twin.
    void twin_on_face(int i, int face) {

        const std::vector<int> rim = bounds_without_slits(pieces[i]);

        for (size_t k = 0; k < pieces.size(); ++k) {
            const Piece& other = pieces[k];

            if (other.face != face || other.twin >= 0) {
                continue;
            }

            if (!alike(
                pieces[i],
                rim,
                other,
                bounds_without_slits(other)
            )) {
                continue;
            }

            if (sampled_outside(pieces[i], other)) {
                continue;
            }

            if (!sample(pieces[i]) || together(
                    pieces[i],
                    pieces[k],
                    Gaps(),
                    heights(pieces[i], pieces[k])
                ) == Parting::Together)
                twin(i, static_cast<int>(k));

            return;
        }
    }

    /// The loosest of a piece's edges, sections of its face with the other piece's face left out.
    double edge_looseness(const Piece& a, const Piece& b) const {

        double held = 0.0;

        for (int image : a.images) {
            const PaveBlock& block = ds.blocks[image];
            const bool own = block.curve >= 0 && ds.curves[block.curve].face_a == a.face &&
                ds.curves[block.curve].face_b == b.face;

            if (!own)
                held = std::max(held, ds.block_tolerance(block));
        }

        return held;
    }

    /// Whether two pieces with the same bounds lie on one surface, as AreFacesSameDomain asks.
    bool on_one_surface(Piece& a, const Piece& b) {

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];
        const Surface& sb = ds.surface_of(fb);

        if (ds.surface_of(fa).kind() == Surface::Kind::Plane && sb.kind() == Surface::Kind::Plane)
            return true;

        if (!sample(a))
            return false;

        const double held = edge_looseness(a, b);
        const double reach = std::max(fa.tolerance, held) + std::max(fb.tolerance, held) +
            std::max(ds.fuzzy, 1e-7);
        const std::pair<double, double> uv = sb.closest_parameters(a.point);

        if (sb.point_at(uv.first, uv.second).distance(a.point) > reach)
            return false;

        if (region_of(b).state(uv_point(uv)) < 0)
            return false;

        for (const Point& p : places(a))
            if (sb.distance(p) > reach) {
                parted = true;

                return false;
            }

        return true;
    }

    /// Make twins of two pieces with matching non-slit bounds where they lie on each other.
    void twin_by_bounds(
        int i,
        const std::vector<int>& rim_a,
        int j,
        const std::vector<int>& rim_b
    ) {

        Piece& a = pieces[i];
        Piece& b = pieces[j];

        if (a.twin >= 0 || b.twin >= 0 || operand_of(i) == operand_of(j)) {
            return;
        }

        const bool a_in_b = std::includes(
            b.images.begin(),
            b.images.end(),
            rim_a.begin(),
            rim_a.end()
        );
        const bool b_in_a = std::includes(
            a.images.begin(),
            a.images.end(),
            rim_b.begin(),
            rim_b.end()
        );

        if (!a_in_b || !b_in_a || !on_one_surface(a, b)) {
            return;
        }

        const Parting parting = apart(a, b);

        if (parting == Parting::Crossing) {
            parted = true;
        }

        if (parting == Parting::Together) {
            twin(i, j);
        }
    }

    /// FillSameDomainFaces: pair the pieces of both operands that lie on each other.
    void same_domain() {

        for (const std::array<int, 2>& pair : ds.same_domain_pairs()) {
            for (size_t i = 0; i < pieces.size(); ++i) {
                if (pieces[i].face == pair[0] && pieces[i].twin < 0) {
                    twin_on_face(static_cast<int>(i), pair[1]);
                }
            }
        }

        std::vector<int> list;
        std::vector<std::vector<int>> rims;

        for (size_t k = 0; k < pieces.size(); ++k) {
            if (pieces[k].twin < 0 && !pieces[k].images.empty()) {
                list.push_back(static_cast<int>(k));
                rims.push_back(bounds_without_slits(pieces[k]));
            }
        }

        for (size_t i = 0; i < list.size(); ++i) {
            for (size_t j = i + 1; j < list.size(); ++j) {
                twin_by_bounds(
                    list[i],
                    rims[i],
                    list[j],
                    rims[j]
                );
            }
        }
    }

    /// Number of gap samples along a surface direction, at least four per NURBS control point.
    static int gap_grid_count(const Surface& s, const Surface& t, int d) {

        if (s.kind() == Surface::Kind::Nurbs)
            return std::clamp(4 * s.nurbs().cv_count(d), 24, 96);

        if (t.kind() == Surface::Kind::Nurbs)
            return std::clamp(4 * std::max(t.nurbs().cv_count(0), t.nurbs().cv_count(1)), 24, 96);

        return 24;
    }

    /// The gaps between two pieces over an even grid of the first piece's parameters.
    Gaps gaps_between(const Piece& a, const Piece& b) const {

        const Face& face = ds.faces[a.face];
        const Face& other = ds.faces[b.face];
        const Surface& s = ds.surface_of(face);
        const Surface& t = ds.surface_of(other);
        const int nu = gap_grid_count(s, t, 0);
        const int nv = gap_grid_count(s, t, 1);
        const Region region = region_of(a);
        const Region other_region = region_of(b);
        Gaps result;
        double total = 0.0;

        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j) {
                const double u = std::lerp(region.lo[0], region.hi[0], (i + 0.5) / nu);
                const double v = std::lerp(region.lo[1], region.hi[1], (j + 0.5) / nv);

                if (region.state(Point(u, v, 0)) != 1)
                    continue;

                const Point p = s.point_at(u, v);
                const std::pair<double, double> uv = t.closest_parameters(p);

                if (other_region.state(uv_point(uv)) < 0)
                    continue;

                const Vector normal = t.normal_at(uv.first, uv.second).normalized();
                const std::vector<Vector> slopes = s.evaluate(u, v, 1);
                result.points.push_back(p);
                result.normals.push_back(normal);
                result.offs.push_back((p - t.point_at(uv.first, uv.second)).dot(normal));
                result.areas.push_back(slopes[1].cross(slopes[2]).magnitude());
                total += result.areas.back();
            }

        if (!(total > 0.0))
            return Gaps();

        for (double& area : result.areas)
            area /= total;

        return result;
    }

    /// How far off its face an operand itself holds the edges of a piece.
    double given(const Piece& piece, const Face& face) const {

        double result = face.tolerance;

        for (int image : piece.images)
            for (int k : ds.family(image)) {
                const PaveBlock& block = ds.blocks[k];

                if (block.edge < 0 || ds.edges[block.edge].operand != face.operand)
                    continue;

                const BRep& origin = given_operand(face.operand);
                const BRepEdge& edge = origin.m_edges[ds.edges[block.edge].local];
                result = std::max(result, edge.tolerance);
            }

        return result;
    }

    /// Whether the faces of two pieces cross in ripples alone, within bounds both operands hold.
    bool ripples(
        const Piece& a,
        const Piece& b,
        const Gaps& gaps,
        double tight
    ) const {

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];
        const double held = std::min(given(a, fa), given(b, fb));

        if (gaps.points.size() < 64)
            return false;

        for (double off : gaps.offs)
            if (!(std::abs(off) <= held))
                return false;

        return rigid_part(gaps) <= tight;
    }

    /// Whether a place and its gap lie within the tolerance an operand gave an edge of a piece.
    bool on_bound(const Piece& piece, const Point& p, double off) const {

        for (int image : piece.images) {
            const PaveBlock& block = ds.blocks[image];

            if (block.edge < 0)
                continue;

            const double reach = ds.edges[block.edge].tolerance + ds.fuzzy;

            if (std::abs(off) <= reach && ds.off_block(block, p, reach) <= reach)
                return true;
        }

        return false;
    }

    /// Extend above and below by the gaps beyond tight, those on a bound only where no other tells.
    void span_gaps(
        const Piece& piece,
        const Gaps& gaps,
        double tight,
        bool& above,
        bool& below
    ) const {

        bool bound_above = false;
        bool bound_below = false;

        for (size_t i = 0; i < gaps.offs.size(); ++i) {
            const bool up = gaps.offs[i] > tight && !above;
            const bool down = gaps.offs[i] < -tight && !below;

            if (!up && !down)
                continue;

            const bool held = on_bound(piece, gaps.points[i], gaps.offs[i]);
            bound_above = bound_above || (held && up);
            bound_below = bound_below || (held && down);
            above = above || (!held && up);
            below = below || (!held && down);
        }

        if (!above && !below) {
            above = bound_above;
            below = bound_below;
        }
    }

    /// Record which side of the other face each of two non-crossing pieces lies on.
    Parting note_one_side(
        Piece& a,
        Piece& b,
        bool above,
        double tight
    ) {

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];
        a.side = -1;

        if (turned(fb) == above)
            a.side = 1;

        if (!sample(b))
            return Parting::OneSide;

        const Surface& sa = ds.surface_of(fa);
        double off = height_over(sa, sa.closest_parameters(b.point), b.point);

        if (turned(fa))
            off = -off;

        if (off > tight)
            b.side = -1;
        else if (off < -tight)
            b.side = 1;

        return Parting::OneSide;
    }

    /// Whether a crossing of the faces of two pieces bounds the first piece.
    bool crossed_between(const Piece& a, const Piece& b) const {

        for (int image : a.images)
            for (int k : ds.family(image)) {
                const int curve = ds.blocks[k].curve;

                if (curve < 0)
                    continue;

                const int fa = ds.curves[curve].face_a;
                const int fb = ds.curves[curve].face_b;

                if (std::minmax(fa, fb) == std::minmax(a.face, b.face))
                    return true;
            }

        return false;
    }

    /// The most two pieces lie apart by as one, no more than stated where their faces cross.
    double tight_between(const Piece& a, const Piece& b) const {

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];

        if (crossed_between(a, b))
            return fa.tolerance + fb.tolerance + std::max(ds.fuzzy, 1e-7);

        return tight_gap(ds, fa, fb);
    }

    /// The heights of places spread over a piece above the surface of another.
    std::vector<double> heights(const Piece& a, const Piece& b) const {

        const Surface& s = ds.surface_of(ds.faces[b.face]);
        std::vector<double> offs;

        for (const Point& p : places(a))
            offs.push_back(height_over(s, s.closest_parameters(p), p));

        return offs;
    }

    /// Part two pieces that lie on one side beyond their tolerances, else note their gap and side.
    Parting together(
        Piece& a,
        Piece& b,
        Gaps gaps,
        std::vector<double> offs
    ) const {

        const double own = ds.faces[a.face].tolerance + ds.faces[b.face].tolerance;
        double low = 0.0;
        double high = 0.0;

        offs.insert(offs.end(), gaps.offs.begin(), gaps.offs.end());

        for (int pass = 0; pass < 2; ++pass) {
            for (double off : offs) {
                low = std::min(low, off);
                high = std::max(high, off);
            }

            if (!gaps.offs.empty() || std::max(high, -low) <= own)
                break;

            gaps = gaps_between(a, b);
            offs = gaps.offs;
        }

        a.gap = std::max({a.gap, high, -low});
        b.gap = std::max(b.gap, a.gap);
        a.beyond = 0;

        if (high > own && low >= -own)
            a.beyond = 1;

        if (low < -own && high <= own)
            a.beyond = -1;

        if (turned(ds.faces[b.face]))
            a.beyond = -a.beyond;

        b.beyond = a.beyond;

        if (normal(a, a.point).dot(normal(b, a.point)) > 0.0)
            b.beyond = -a.beyond;

        if (a.beyond != 0 && a.gap > own + ds.fuzzy) {
            a.side = -a.beyond;
            b.side = -b.beyond;

            return Parting::OneSide;
        }

        return Parting::Together;
    }

    /// How two pieces with the same bounds lie to each other, noting the side each lies on.
    Parting apart(Piece& a, Piece& b) {

        if (!sample(a))
            return Parting::Together;

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];
        const Surface& sa = ds.surface_of(fa);
        const Surface& sb = ds.surface_of(fb);
        const double tight = tight_between(a, b);
        bool above = false;
        bool below = false;
        const std::vector<double> offs = heights(a, b);

        for (double off : offs) {
            above = above || off > tight;
            below = below || off < -tight;
        }

        Gaps gaps;

        if (sa.kind() == Surface::Kind::Nurbs || sb.kind() == Surface::Kind::Nurbs ||
            (above && below)) {
            gaps = gaps_between(a, b);
            span_gaps(
                a,
                gaps,
                tight,
                above,
                below
            );
        }

        if ((!above && !below) || (above && below && ripples(
                a,
                b,
                gaps,
                tight
            )))
            return together(
                a,
                b,
                gaps,
                offs
            );

        if (above && below)
            return Parting::Crossing;

        return note_one_side(
            a,
            b,
            above,
            tight
        );
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Votes at shared edges
    // ═══════════════════════════════════════════════════════════════════════════
    /// The operands whose faces have each edge image: 1 for a, 2 for b, 3 for both.
    std::map<int, int> block_operands() const {

        std::map<int, int> operands;

        for (const Face& f : ds.faces) {
            const int bit = 1 << f.operand;

            for (int e : f.edges)
                for (int b : ds.edges[e].blocks)
                    operands[ds.image(b)] |= bit;

            for (const std::vector<int>* blocks : {&f.in_blocks, &f.sc_blocks})
                for (int b : *blocks)
                    operands[ds.image(b)] |= bit;
        }

        return operands;
    }

    /// The parameters of a use's middle point p, off its pcurve where that is not on the edge.
    std::pair<double, double> middle_parameters(
        const EdgeUse& use,
        const Surface& s,
        const Point& p
    ) const {

        const PaveBlock& block = ds.blocks[use.image];
        const Curve& c = ds.block_curve(block);
        const double chord = c.point_at(block.first.t).distance(c.point_at(block.last.t));
        const Point uv = use.pcurve.at(0.5);

        const double limit = std::max(ds.block_tolerance(block), 1e-3 * chord);

        if (s.point_at(uv[0], uv[1]).distance(p) > limit) {
            return s.closest_parameters(p);
        }

        return {uv[0], uv[1]};
    }

    /// A piece as it leaves the edge of one of its uses.
    Side side_of(int k, const EdgeUse& use) const {

        const Face& f = ds.faces[pieces[k].face];
        const Surface& s = ds.surface_of(f);
        const PaveBlock& block = ds.blocks[use.image];
        const Curve& c = ds.block_curve(block);
        const double t = 0.5 * (block.first.t + block.last.t);
        const std::pair<double, double> uv = middle_parameters(use, s, c.point_at(t));
        Vector tangent = direction(c.tangent_at(t));
        const Vector normal = direction(s.normal_at(uv.first, uv.second));

        if (use.reversed)
            tangent *= -1.0;

        Side side{k, direction(normal.cross(tangent)), normal};

        if (turned(f))
            side.outward *= -1.0;

        return side;
    }

    /// The pieces at every edge both operands have.
    std::map<int, std::vector<Side>> shared_sides(std::map<int, int>& operands) const {

        std::map<int, std::vector<Side>> around;

        for (size_t k = 0; k < pieces.size(); ++k)
            for (const std::vector<int>& loop : pieces[k].loops)
                for (int i : loop) {
                    const EdgeUse& use = uses[pieces[k].face][i];

                    if (operands[use.image] != 3 || ds.degenerated(ds.blocks[use.image]))
                        continue;

                    around[use.image].push_back(side_of(static_cast<int>(k), use));
                }

        return around;
    }

    /// The side of the other operand that leaves an edge closest to side p, or nullptr.
    const Side* nearest_side(const std::vector<Side>& sides, const Side& p) const {

        const Side* nearest = nullptr;

        for (const Side& q : sides) {
            if (operand_of(q.piece) == operand_of(p.piece))
                continue;

            if (!nearest || p.inward.dot(q.inward) > p.inward.dot(nearest->inward))
                nearest = &q;
        }

        return nearest;
    }

    /// Whether another face leaves an edge as the nearest does and says the opposite.
    bool doubled(const std::vector<Side>& sides, const Side& p, const Side& nearest) const {

        for (const Side& q : sides) {
            if (operand_of(q.piece) == operand_of(p.piece))
                continue;

            if (q.inward.dot(nearest.inward) > 1.0 - 1e-9 && q.outward.dot(nearest.outward) < 0.0)
                return true;
        }

        return false;
    }

    /// Whether a piece is narrower at an edge than the step into it and has no direction there.
    bool thin(const Side& side, const PaveBlock& block) const {

        const Piece& piece = pieces[side.piece];
        const Face& f = ds.faces[piece.face];
        const double step = std::max(2.0 * (ds.block_tolerance(block) + f.tolerance), 5e-6);
        const Point inner = ds.block_point(block, 0.5) + side.inward * step;

        return !inside_piece(piece, uv_point(ds.surface_of(f).closest_parameters(inner)));
    }

    /// Count what one shared edge says of each piece at it.
    void vote(
        int image,
        const std::vector<Side>& sides,
        bool wary,
        EdgeVotes& votes
    ) const {

        const PaveBlock& block = ds.blocks[image];
        std::vector<int> lone;

        for (const Side& p : sides) {
            const Piece& piece = pieces[p.piece];

            if (piece.twin >= 0)
                continue;

            const Side* nearest = nearest_side(sides, p);

            if (!nearest) {
                if (block.edge < 0)
                    lone.push_back(p.piece);

                continue;
            }

            if (piece.side != 0 && pieces[nearest->piece].images == piece.images)
                continue;

            if (doubled(sides, p, *nearest))
                continue;

            if (wary && (thin(p, block) || thin(*nearest, block)))
                continue;

            const double rise = p.inward.dot(nearest->outward);
            size_t side = 1;

            if (rise < 0.0)
                side = 0;

            if (std::abs(rise) > 0.1)
                ++votes.clear[p.piece][side];
            else if (std::abs(rise) > 1e-3)
                ++votes.faint[p.piece][side];
        }

        if (!lone.empty())
            votes.lone_sections.push_back({image, std::move(lone)});
    }

    /// IsInternalFace at every shared edge; a wary count passes over the edges of thin pieces.
    EdgeVotes edge_states(std::map<int, int>& operands, bool wary) const {

        const std::vector<std::array<int, 2>> none(pieces.size(), {0, 0});
        EdgeVotes votes{none, none, {}};
        const std::map<int, std::vector<Side>> around = shared_sides(operands);

        for (const std::pair<const int, std::vector<Side>>& edge : around)
            vote(
                edge.first,
                edge.second,
                wary,
                votes
            );

        return votes;
    }

    /// Whether the clear votes for a block of pieces say both inside and outside.
    static bool divided(const std::vector<int>& group, const EdgeVotes& votes) {

        bool in = false;
        bool out = false;

        for (int k : group) {
            in = in || votes.clear[k][0] > 0;
            out = out || votes.clear[k][1] > 0;
        }

        return in && out;
    }

    /// The votes, counted warily for the blocks of pieces they divide.
    EdgeVotes count_votes(
        const std::map<int, std::vector<int>>& groups,
        std::map<int, int>& operands
    ) const {

        EdgeVotes votes = edge_states(operands, false);
        std::vector<int> open;

        for (const std::pair<const int, std::vector<int>>& group : groups)
            if (divided(group.second, votes))
                open.insert(open.end(), group.second.begin(), group.second.end());

        if (open.empty())
            return votes;

        const EdgeVotes wary = edge_states(operands, true);

        for (int k : open) {
            votes.clear[k] = wary.clear[k];
            votes.faint[k] = wary.faint[k];
        }

        return votes;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Classification
    // ═══════════════════════════════════════════════════════════════════════════
    /// The root of an entry in a union-find forest, halving the path to it.
    static int root(std::vector<int>& parent, int k) {

        while (parent[k] != k) {
            parent[k] = parent[parent[k]];
            k = parent[k];
        }

        return k;
    }

    /// The pieces without twin, joined across the edges only one operand has.
    std::map<int, std::vector<int>> group_unshared_pieces(std::map<int, int>& operands) const {

        std::map<int, std::vector<int>> by_image;

        for (size_t k = 0; k < pieces.size(); ++k) {
            if (pieces[k].twin >= 0)
                continue;

            for (int i : pieces[k].images)
                if (operands[i] != 3)
                    by_image[i].push_back(static_cast<int>(k));
        }

        std::vector<int> parent(pieces.size());
        std::iota(parent.begin(), parent.end(), 0);

        for (const std::pair<const int, std::vector<int>>& edge : by_image)
            for (int k : edge.second) {
                const int target = root(parent, edge.second[0]);
                parent[root(parent, k)] = target;
            }

        std::map<int, std::vector<int>> groups;

        for (size_t k = 0; k < pieces.size(); ++k)
            if (pieces[k].twin < 0)
                groups[root(parent, static_cast<int>(k))].push_back(static_cast<int>(k));

        return groups;
    }

    /// Ask the classifier where a piece lies, at its point and, on the boundary, at more places.
    void ask_places(
        const Piece& piece,
        const brep_classify::Solid& classifier,
        int other,
        Operands& operands,
        Verdict& verdict
    ) const {

        const double tolerance = std::max(ds.faces[piece.face].tolerance, 1e-7) + ds.fuzzy;
        std::vector<Point> points{piece.point};

        for (size_t k = 0; k < points.size() && verdict.state == 2; ++k) {
            const brep_classify::State s = operands.state(
                classifier,
                other,
                points[k],
                tolerance
            );

            if (s == brep_classify::State::Inside)
                verdict.state = 1;
            else if (s == brep_classify::State::Outside)
                verdict.state = -1;
            else if (s == brep_classify::State::Boundary)
                verdict.on = true;

            if (k == 0 && verdict.state == 2)
                for (const Point& p : places(piece))
                    points.push_back(p);
        }
    }

    /// Classify a block of pieces by one of them; false where asking another cannot help.
    bool ask_piece(
        int k,
        int other,
        Operands& operands,
        Verdict& verdict
    ) {

        Piece& piece = pieces[k];

        if (!sample(piece))
            return true;

        if (verdict.first < 0)
            verdict.first = k;

        Box probe;
        probe.add(piece.point);
        const double tolerance = std::max(ds.faces[piece.face].tolerance, 1e-7) + ds.fuzzy;

        if (!operands.boxes[other].overlaps(probe, tolerance)) {
            verdict.state = -1;

            return false;
        }

        const brep_classify::Solid* classifier = operands.solid(other);

        if (!classifier)
            return false;

        try {
            ask_places(
                piece,
                *classifier,
                other,
                operands,
                verdict
            );
        } catch (const std::exception& error) {
            report.log.push_back(std::string("classify: ") + error.what());
        }

        return true;
    }

    /// Classify a block of pieces by how often the other operand winds around its first point.
    void count_turns(int other, Operands& operands, Verdict& verdict) const {

        const std::vector<std::array<Point, 3>>& triangles = operands.mesh(other);

        if (triangles.empty()) {
            report.log.push_back(
                "classification undecided: the other operand has no mesh to count turns in"
            );

            return;
        }

        const double turns = std::abs(winding(triangles, pieces[verdict.first].point));
        verdict.state = -1;

        if (turns > 0.5)
            verdict.state = 1;

        if (verdict.on || std::abs(turns - 0.5) < 0.25)
            report.log.push_back(
                "classification undecided: a piece lies on the other operand where it was sampled"
            );
        else
            report.log.push_back("classified by winding number");
    }

    /// Let the faint votes decide an undecided block of pieces where they agree.
    void take_faint_votes(
        const std::vector<int>& group,
        const EdgeVotes& votes,
        Verdict& verdict
    ) const {

        int in = 0;
        int out = 0;

        for (int k : group) {
            in += votes.faint[k][0];
            out += votes.faint[k][1];
        }

        if (in > 0 && out > 0) {
            verdict.in += in;
            verdict.out += out;
        } else if (in > 0)
            verdict.state = 1;
        else if (out > 0)
            verdict.state = -1;
    }

    /// Hold the verdict against the votes and give the pieces their state.
    void settle(const std::vector<int>& group, const EdgeVotes& votes, Verdict& verdict) {

        const bool conflict = verdict.in > 0 && verdict.out > 0;

        if (verdict.state == 2)
            report.log.push_back("classification undecided: a piece without an interior point");

        if (conflict)
            report.log.push_back(
                fmt::format(
                    "classification conflict: a block of pieces is inside at {} shared edges and "
                        "outside at {}",
                    verdict.in,
                    verdict.out
                )
            );
        else if (verdict.in + verdict.out > 0 && (verdict.in > 0) != (verdict.state == 1)) {
            report.log.push_back("classified at shared edges against the point classifier");
            verdict.state = -1;

            if (verdict.in > 0)
                verdict.state = 1;
        }

        for (int k : group) {
            const std::array<int, 2>& clear = votes.clear[k];
            bool inside = verdict.state == 1;
            pieces[k].unvoted = verdict.in + verdict.out == 0;

            if (conflict && clear[0] != clear[1])
                inside = clear[0] > clear[1];

            pieces[k].state = -1;

            if (inside)
                pieces[k].state = 1;
        }
    }

    /// ComputeState for one block of pieces: votes first, then points, then winding numbers.
    void decide(const std::vector<int>& group, const EdgeVotes& votes, Operands& operands) {

        Verdict verdict;

        for (int k : group) {
            verdict.in += votes.clear[k][0];
            verdict.out += votes.clear[k][1];
        }

        if (verdict.in > 0 && verdict.out == 0)
            verdict.state = 1;
        else if (verdict.out > 0 && verdict.in == 0)
            verdict.state = -1;

        for (int k : group)
            if (verdict.state == 2 && pieces[k].side != 0)
                verdict.state = pieces[k].side;

        const int other = 1 - operand_of(group[0]);

        for (size_t i = 0; i < group.size() && i < 4 && verdict.state == 2; ++i)
            if (!ask_piece(
                group[i],
                other,
                operands,
                verdict
            ))
                break;

        if (verdict.state == 2 && verdict.first >= 0)
            count_turns(other, operands, verdict);

        if (verdict.state == 2 && !verdict.on)
            take_faint_votes(group, votes, verdict);

        settle(group, votes, verdict);
    }

    /// Whether a piece lies off a face of the other operand on both sides of it.
    bool crosses(const Piece& piece, int other) const {

        const Face& fb = ds.faces[other];
        const Surface& sb = ds.surface_of(fb);
        const double tight = tight_gap(ds, ds.faces[piece.face], fb);
        bool above = false;
        bool below = false;

        for (const Point& p : places(piece)) {
            const std::pair<double, double> uv = sb.closest_parameters(p);

            if (fb.region.state(uv_point(uv)) < 0)
                continue;

            const double off = height_over(sb, uv, p);
            above = above || off > tight;
            below = below || off < -tight;
        }

        return above && below;
    }

    /// Whether a piece crosses any of the faces no section was drawn with.
    bool crosses_any(const Piece& piece, const std::vector<int>& unsectioned) const {

        for (int other : unsectioned)
            if (crosses(piece, other))
                return true;

        return false;
    }

    /// Whether anything on the way says that a section may be missing.
    bool sections_doubtful() const {

        if (parted || mended)
            return true;

        for (const std::string& line : ds.log)
            if (line.starts_with("FF incomplete:"))
                return true;

        for (const Piece& piece : pieces)
            for (int i : piece.internals)
                if (ds.blocks[uses[piece.face][i].image].curve >= 0)
                    return true;

        return false;
    }

    /// Whether a point lies on an edge of an operand, where no side can be told.
    bool on_an_edge(int operand, const Point& p, double loose) const {

        for (const Edge& edge : ds.edges) {
            if (edge.operand != operand || edge.degenerated)
                continue;

            for (int b : edge.blocks) {
                const double held = ds.block_tolerance(ds.blocks[b]) + loose;

                if (ds.off_block(ds.blocks[b], p, held) <= held)
                    return true;
            }
        }

        return false;
    }

    /// How closely a piece is held: the tolerance of its face or of its loosest edge.
    double reach_of(const Piece& piece) const {

        double reach = ds.faces[piece.face].tolerance;

        for (int i : piece.images)
            reach = std::max(reach, ds.block_tolerance(ds.blocks[i]));

        return reach;
    }

    /// Whether a block of the uses of a section's first face draws the section at t.
    bool drawn(int k, double t) const {
        const int face = ds.curves[k].face_a;

        for (const EdgeUse& use : uses[face]) {
            const PaveBlock& block = ds.blocks[use.image];

            if (block.curve == k && (block.first.t <= t) != (block.last.t <= t))
                return true;
        }

        return false;
    }

    /// Whether a point lies within the tolerance of an edge or a vertex a face is cut along.
    bool held_by_edges(int face, const Point& p) const {

        for (const EdgeUse& use : uses[face]) {
            const PaveBlock& block = ds.blocks[use.image];
            const double held = ds.block_tolerance(block) + ds.fuzzy;

            if (ds.off_block(block, p, held) <= held)
                return true;

            for (const Pave& end : {block.first, block.last}) {
                const Vertex& v = ds.vertices[ds.real(end.vertex)];

                if (p.distance(v.point) <= v.tolerance + ds.fuzzy)
                    return true;
            }
        }

        return false;
    }

    /// Add the points of a piece a step to either side of the middle of a stretch of a section.
    void add_beside(
        const Piece& piece,
        const Section& c,
        double from,
        double to,
        std::vector<Point>& points
    ) const {

        const double t = 0.5 * (from + to);

        const Face& fa = ds.faces[c.face_a];
        const Face& fb = ds.faces[c.face_b];
        const Point a = c.pcurve_a->point_at(t);
        const Point b = c.pcurve_b->point_at(t);
        const Vector na = direction(ds.surface_of(fa).normal_at(a[0], a[1]));
        const Vector nb = direction(ds.surface_of(fb).normal_at(b[0], b[1]));
        const Vector along = na.cross(nb);
        const double sine = along.magnitude();
        const Surface& own = ds.surface_of(ds.faces[piece.face]);
        Vector across = na.cross(along);

        if (piece.face == c.face_b)
            across = nb.cross(along);

        if (!(sine > 0.0) || fa.region.state(a) != 1 || fb.region.state(b) != 1)
            return;

        if (held_by_edges(c.face_a, c.world->point_at(t)) ||
            held_by_edges(c.face_b, c.world->point_at(t)))
            return;

        across *= 2.0 * (tight_gap(ds, fa, fb) + c.tolerance) / (sine * sine);

        if (c.world->point_at(t).distance(c.world->point_at(from)) < across.magnitude())
            return;

        for (double way : {-1.0, 1.0}) {
            const std::pair<double, double> uv = own.closest_parameters(
                c.world->point_at(t) + across * way
            );

            if (inside_piece(piece, uv_point(uv)))
                points.push_back(own.point_at(uv.first, uv.second));
        }
    }

    /// The largest tolerance the edges of the operands that end at a vertex were given.
    double given(int v) const {
        double tolerance = 0.0;

        for (const PaveBlock& block : ds.blocks)
            if (block.edge >= 0 &&
                (ds.real(block.first.vertex) == v || ds.real(block.last.vertex) == v))
                tolerance = std::max(tolerance, ds.edges[block.edge].tolerance);

        return tolerance;
    }

    /// Whether a stretch of a section is no longer than the tolerance given at a pave it ends at.
    bool within_given(const Section& c, double from, double to) const {
        const double length = c.world->point_at(from).distance(c.world->point_at(to));

        for (const Pave& p : c.paves)
            if ((p.t == from || p.t == to) && length <= given(ds.real(p.vertex)))
                return true;

        return false;
    }

    /// Add the points of a piece beside the sections of its face that no edge draws.
    void add_beside_undrawn(const Piece& piece, std::vector<Point>& points) const {

        for (size_t k = 0; k < ds.curves.size(); ++k) {
            const Section& c = ds.curves[k];

            if (c.face_a != piece.face && c.face_b != piece.face)
                continue;

            std::vector<double> stops{c.world->domain().first};

            for (const Pave& p : c.paves)
                stops.push_back(p.t);

            stops.push_back(c.world->domain().second);

            for (size_t i = 0; i + 1 < stops.size(); ++i) {
                const double t = 0.5 * (stops[i] + stops[i + 1]);

                if (!drawn(static_cast<int>(k), t) && !within_given(c, stops[i], stops[i + 1]))
                    add_beside(
                        piece,
                        c,
                        stops[i],
                        stops[i + 1],
                        points
                    );
            }
        }
    }

    /// Whether any place of a piece or middle of its own edges lies on the other side than it does.
    bool misplaced(
        const Piece& piece,
        const brep_classify::Solid& classifier,
        std::map<int, int>& shared,
        double held,
        Operands& operands
    ) const {

        const int other = 1 - ds.faces[piece.face].operand;
        brep_classify::State wrong = brep_classify::State::Inside;

        if (piece.state == 1)
            wrong = brep_classify::State::Outside;

        const double loose = std::max(held, 1e-7) + ds.fuzzy;
        std::vector<Point> points = places(piece);
        add_beside_undrawn(piece, points);

        for (const Point& p : points)
            if (operands.state(
                classifier,
                other,
                p,
                loose
            ) == wrong && !on_an_edge(other, p, loose))
                return true;

        for (int i : piece.images) {
            if (shared[i] == 3)
                continue;

            const PaveBlock& block = ds.blocks[i];
            const double reach = std::max(ds.block_tolerance(block), 1e-7) + ds.fuzzy;

            if (operands.state(
                classifier,
                other,
                ds.block_point(block, 0.5),
                reach
            ) == wrong)
                return true;
        }

        return false;
    }

    /// Whether a piece shares an edge with the other operand, yet no edge told its block's state.
    static bool unheard(const Piece& piece, std::map<int, int>& shared) {

        if (!piece.unvoted)
            return false;

        for (int i : piece.images)
            if (shared[i] == 3)
                return true;

        return false;
    }

    /// Note a piece that lies on both sides of the other operand, looked for where one may be.
    void check_crossings(std::map<int, int>& shared, Operands& operands) {

        const std::vector<std::vector<int>> unsectioned = ds.unsectioned_faces();
        const bool every = sections_doubtful();
        bool crossed = false;

        for (const Piece& piece : pieces) {
            if (crossed)
                break;

            if (piece.twin >= 0)
                continue;

            double held = ds.faces[piece.face].tolerance;

            if (!every && !crosses_any(piece, unsectioned[piece.face])) {
                std::vector<Point> beside;
                add_beside_undrawn(piece, beside);

                if (unheard(piece, shared))
                    held = reach_of(piece);
                else if (beside.empty())
                    continue;
            }

            const brep_classify::Solid* classifier = operands.solid(
                1 - ds.faces[piece.face].operand
            );

            if (!classifier)
                continue;

            ++report.checked;

            try {
                crossed = misplaced(
                    piece,
                    *classifier,
                    shared,
                    held,
                    operands
                );
            } catch (const std::exception& error) {
                report.log.push_back(std::string("classify: ") + error.what());
            }
        }

        if (crossed)
            report.log.push_back(
                "classification conflict: a piece lies on both sides of the other operand"
            );
    }

    /// Whether every boundary edge of a piece stays within the two vertices of a block.
    bool collapsed(const Piece& piece, const PaveBlock& block) const {

        const Vertex& va = ds.vertices[ds.real(block.first.vertex)];
        const Vertex& vb = ds.vertices[ds.real(block.last.vertex)];

        for (const std::vector<int>& loop : piece.loops)
            for (int u : loop) {
                const PaveBlock& edge = ds.blocks[uses[piece.face][u].image];

                for (double s : {0.0, 0.5, 1.0}) {
                    const Point q = ds.block_point(edge, s);
                    const bool off_a = q.distance(va.point) > va.tolerance + ds.fuzzy;

                    if (off_a && q.distance(vb.point) > vb.tolerance + ds.fuzzy)
                        return false;
                }
            }

        return true;
    }

    /// Whether a section only one operand's pieces have parts two of one state and does no harm.
    bool benign_lone_slit(int image, const std::vector<int>& lone) const {

        if (lone.size() != 2 || lone[0] == lone[1])
            return false;

        const Piece& a = pieces[lone[0]];
        const Piece& b = pieces[lone[1]];
        const PaveBlock& block = ds.blocks[image];

        if (std::abs(a.state) != 1 || a.state != b.state || block.curve < 0)
            return false;

        if (section_cosine(ds, block) > 1.0 - 1e-4)
            return true;

        return collapsed(a, block) || collapsed(b, block);
    }

    /// Tell every piece inside from outside the other operand.
    void classify() {

        std::map<int, int> shared = block_operands();
        const std::map<int, std::vector<int>> groups = group_unshared_pieces(shared);
        const EdgeVotes votes = count_votes(groups, shared);
        Operands operands(ds, report, *answers);

        for (const std::pair<const int, std::vector<int>>& group : groups)
            decide(group.second, votes, operands);

        check_crossings(shared, operands);

        for (const std::pair<int, std::vector<int>>& lone : votes.lone_sections)
            if (!benign_lone_slit(lone.first, lone.second)) {
                report.log.push_back(
                    "classification undecided: a section splits the faces of one operand only"
                );

                return;
            }
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Missing cuts and lost edges
    // ═══════════════════════════════════════════════════════════════════════════
    /// Whether a section runs inside both its faces at t, no edge of theirs and not along them.
    bool uncut_at(int k, double t) const {

        const Section& c = ds.curves[k];

        if (drawn(k, t))
            return false;

        const Face& fa = ds.faces[c.face_a];
        const Face& fb = ds.faces[c.face_b];
        const Point a = c.pcurve_a->point_at(t);
        const Point b = c.pcurve_b->point_at(t);

        if (fa.region.state(a) != 1 || fb.region.state(b) != 1)
            return false;

        const Vector na = ds.surface_of(fa).normal_at(a[0], a[1]).normalized();
        const Vector nb = ds.surface_of(fb).normal_at(b[0], b[1]).normalized();

        if (std::abs(na.dot(nb)) > 1.0 - 1e-4)
            return false;

        return true;
    }

    /// How far a stretch of a section gets from every edge of its two faces.
    double clearance(const Section& c, double from, double to) const {

        double off = 0.0;

        for (double step : {0.25, 0.5, 0.75}) {
            const Point p = c.world->point_at(from + step * (to - from));
            double nearest = 1e300;

            for (int f : {c.face_a, c.face_b})
                for (const EdgeUse& u : uses[f])
                    nearest = std::min(nearest, ds.off_block(ds.blocks[u.image], p, nearest));

            off = std::max(off, nearest);
        }

        return off;
    }

    /// Half the squared clearance of every stretch where two faces cross and neither is cut.
    double uncut() const {

        double area = 0.0;

        for (size_t k = 0; k < ds.curves.size(); ++k) {
            const Section& c = ds.curves[k];
            std::vector<double> stops{c.world->domain().first};

            for (const Pave& p : c.paves)
                stops.push_back(p.t);

            stops.push_back(c.world->domain().second);

            for (size_t i = 0; i + 1 < stops.size(); ++i) {
                if (!uncut_at(static_cast<int>(k), 0.5 * (stops[i] + stops[i + 1])))
                    continue;

                const double off = clearance(c, stops[i], stops[i + 1]);
                area += 0.5 * off * off;
            }
        }

        return area;
    }

    /// The longest part of an operand's edge that no block holds: it became a vertex.
    double vanished() const {

        double longest = 0.0;

        for (const Edge& e : ds.edges) {
            if (e.degenerated)
                continue;

            const Curve& curve = ds.curve_of(e);
            double from = e.t0;

            for (int b : e.blocks) {
                const PaveBlock& block = ds.blocks[b];
                longest = std::max(
                    longest,
                    curve.point_at(from).distance(curve.point_at(block.first.t))
                );
                from = block.last.t;
            }

            longest = std::max(longest, curve.point_at(from).distance(curve.point_at(e.t1)));
        }

        return longest;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Writing the result
    // ═══════════════════════════════════════════════════════════════════════════
    /// The result vertex of a DS vertex, added when first asked.
    int emit_vertex(int v) {

        const auto found = vertex_image.find(v);

        if (found != vertex_image.end())
            return found->second;

        const int made = result.add_vertex(ds.vertices[v].point, ds.vertices[v].tolerance);
        vertex_image[v] = made;

        return made;
    }

    /// The result curve of a shared 3D curve, added when first asked.
    int emit_curve(const std::shared_ptr<const Curve>& curve) {

        const auto found = curve_image.find(curve.get());

        if (found != curve_image.end())
            return found->second;

        const int made = result.add_curve_3d(*curve);
        curve_image[curve.get()] = made;

        return made;
    }

    /// The result edge of an edge image, added when first asked.
    int emit_edge(int image) {

        const auto found = edge_image.find(image);

        if (found != edge_image.end())
            return found->second;

        const PaveBlock& block = ds.blocks[image];
        double tolerance = 0.0;

        for (int b : ds.family(image))
            tolerance = std::max(tolerance, ds.block_tolerance(ds.blocks[b]));

        const int start = emit_vertex(block.first.vertex);
        const int end = emit_vertex(block.last.vertex);
        int curve = -1;
        std::array<double, 2> range{0.0, 0.0};

        if (!ds.degenerated(block)) {
            const Span span = ds.block_span(block);
            curve = emit_curve(span.curve);
            range = stored_range(span);
        }

        const int made = result.add_edge(
            curve,
            start,
            end,
            tolerance,
            range
        );
        edge_image[image] = made;

        return made;
    }

    /// The uses inside a piece, one for each edge.
    std::vector<int> distinct_internals(const Piece& piece) const {

        const std::vector<EdgeUse>& list = uses[piece.face];
        std::vector<int> distinct;
        std::set<int> images;

        for (int i : piece.internals)
            if (images.insert(list[i].image).second)
                distinct.push_back(i);

        return distinct;
    }

    /// Whether an end of a section inside a piece hangs free at a joint.
    bool hangs_free(const EdgeUse& use, const std::map<int, int>& degree) const {

        if (ds.blocks[use.image].edge >= 0)
            return false;

        for (int v : {ds.real(use.start), ds.real(use.end)})
            if (ds.vertices[v].joint && degree.at(v) <= 1)
                return true;

        return false;
    }

    /// The uses inside a piece without the sections that hang free at a joint.
    std::vector<int> held_internals(
        const std::vector<EdgeUse>& list,
        const std::vector<int>& internals,
        const std::vector<int>& held
    ) const {

        std::map<int, int> degree;

        for (int v : held)
            degree[v] += 2;

        for (int i : internals) {
            ++degree[ds.real(list[i].start)];
            ++degree[ds.real(list[i].end)];
        }

        std::vector<int> kept;

        for (int i : internals)
            if (!hangs_free(list[i], degree))
                kept.push_back(i);

        return kept;
    }

    /// The uses inside a piece, trimmed until no section hangs free.
    std::vector<int> trimmed_internals(const Piece& piece, const std::vector<int>& held) const {

        std::vector<int> internals = distinct_internals(piece);
        const size_t most = internals.size();

        for (size_t pass = 0; pass < most; ++pass) {
            std::vector<int> kept = held_internals(uses[piece.face], internals, held);

            if (kept.size() == internals.size())
                break;

            internals = std::move(kept);
        }

        return internals;
    }

    /// Whether two uses share a vertex.
    bool touch(const EdgeUse& x, const EdgeUse& y) const {

        const int v0 = ds.real(x.start);
        const int v1 = ds.real(x.end);
        const int u0 = ds.real(y.start);
        const int u1 = ds.real(y.end);

        return u0 == v0 || u0 == v1 || u1 == v0 || u1 == v1;
    }

    /// The uses joined to use i by vertices, marked as taken.
    std::vector<int> joined_uses(
        const std::vector<EdgeUse>& list,
        const std::vector<int>& internals,
        size_t i,
        std::vector<bool>& taken
    ) const {

        std::vector<int> group{internals[i]};
        taken[i] = true;

        for (size_t q = 0; q < group.size(); ++q)
            for (size_t j = 0; j < internals.size(); ++j)
                if (!taken[j] && touch(list[group[q]], list[internals[j]])) {
                    taken[j] = true;
                    group.push_back(internals[j]);
                }

        return group;
    }

    /// Write the edge of a use and the pcurve it runs along; null where that slot is filled.
    Span* emit_use(
        const EdgeUse& use,
        int surface,
        int& edge,
        std::vector<int>& held
    ) {

        held.push_back(ds.real(use.start));
        held.push_back(ds.real(use.end));
        edge = emit_edge(use.image);
        std::vector<Span>& slot = slots[{edge, surface}][use.reversed];

        if (!slot.empty())
            return nullptr;

        if (use.reversed)
            slot.push_back(use.pcurve.reversed());
        else
            slot.push_back(use.pcurve);

        return &slot.back();
    }

    /// Move a pcurve by whole periods to the middle of the piece it lies in.
    void centre_pcurve(const Surface& s, const Turn& turn, Span& pcurve) const {

        if (!turn.moved)
            return;

        const Point middle = pcurve.at(0.5);

        for (int d = 0; d < 2; ++d) {
            const double period = s.period(d);

            if (period > 0.0)
                pcurve.shift[d] += std::round((turn.centre[d] - middle[d]) / period) * period;
        }
    }

    /// Write the edges inside a piece, a wire for each connected group.
    void emit_internal_wires(
        const Piece& piece,
        int surface,
        const Turn& turn,
        std::vector<BRepRef>& wires,
        std::vector<int>& held
    ) {

        const std::vector<EdgeUse>& list = uses[piece.face];
        const Surface& s = ds.surface_of(ds.faces[piece.face]);
        const std::vector<int> internals = trimmed_internals(piece, held);
        std::vector<bool> taken(internals.size(), false);

        for (size_t i = 0; i < internals.size(); ++i) {
            if (taken[i])
                continue;

            std::vector<BRepRef> refs;

            for (int k : joined_uses(
                list,
                internals,
                i,
                taken
            )) {
                int edge = -1;
                Span* pcurve = emit_use(
                    list[k],
                    surface,
                    edge,
                    held
                );

                if (pcurve)
                    centre_pcurve(s, turn, *pcurve);

                refs.push_back({edge, BRepOrientation::Internal});
            }

            wires.push_back({result.add_wire(refs), BRepOrientation::Forward});
        }
    }

    /// The vertices of a face that its edges and blocks hold, sorted.
    std::vector<int> held_vertices(const Face& f, const std::vector<int>& held) const {

        std::vector<int> all = held;

        for (const std::vector<int>* blocks : {&f.in_blocks, &f.sc_blocks})
            for (int b : *blocks) {
                all.push_back(ds.real(ds.blocks[b].first.vertex));
                all.push_back(ds.real(ds.blocks[b].last.vertex));
            }

        for (int e : f.edges)
            for (const Pave& p : ds.edges[e].paves)
                all.push_back(ds.real(p.vertex));

        std::sort(all.begin(), all.end());

        return all;
    }

    /// Write the vertices of the other operand that lie alone inside a piece.
    void emit_internal_vertices(
        const Piece& piece,
        const Face& source,
        const std::vector<int>& held
    ) {

        if (source.in_vertices.empty())
            return;

        const Face& f = ds.faces[piece.face];
        const Surface& s = ds.surface_of(f);
        const std::vector<int> all = held_vertices(source, held);

        for (int v : source.in_vertices) {
            const int image = ds.real(v);

            if (std::binary_search(all.begin(), all.end(), image))
                continue;

            const Vertex& vertex = ds.vertices[image];
            const std::pair<double, double> uv = s.closest_parameters(vertex.point);
            const double off = s.point_at(uv.first, uv.second).distance(vertex.point);
            const double reach = vertex.tolerance + f.tolerance + std::max(ds.fuzzy, 1e-7);

            if (off <= reach && inside_piece(piece, uv_point(uv)))
                emit_vertex(image);
        }
    }

    /// Move a piece into one turn along axis d, on a surface of its own where it runs past.
    void turn_axis(
        const Surface& s,
        int d,
        Layout& l,
        Turn& turn
    ) const {

        const double period = s.period(d);

        if (!(period > 0.0))
            return;

        const double e = 1e-9 * period;
        double lo = 1e300;
        double hi = -1e300;

        for (const xyz& p : l.polygons[0]) {
            lo = std::min(lo, p[d]);
            hi = std::max(hi, p[d]);
        }

        const double move = -std::floor((lo - s.domain(d).first + e) / period) * period;
        turn.centre[d] = 0.5 * (lo + hi) + move;
        turn.moved = true;

        for (std::vector<std::array<double, 2>>& loop : l.turns)
            for (std::array<double, 2>& use : loop)
                use[d] += move;

        if (!(hi + move > s.domain(d).second + e))
            return;

        Surface own = s;

        if (turn.own.is_valid())
            own = turn.own;

        if (own.set_domain(d, lo + move, hi + move))
            turn.own = own;
    }

    /// The turn a piece that closes on a periodic analytic surface is written in.
    Turn turn_of(const Piece& piece) const {

        const Face& f = ds.faces[piece.face];
        const Surface& s = ds.surface_of(f);
        Turn turn;

        if (!f.region.whole || !(s.period(0) > 0.0 || s.period(1) > 0.0))
            return turn;

        Layout l = layout(piece);

        if (l.band || l.polygons.empty() || l.polygons[0].empty())
            return turn;

        for (int d = 0; d < 2; ++d)
            turn_axis(
                s,
                d,
                l,
                turn
            );

        turn.moves = std::move(l.turns);

        return turn;
    }

    /// The result surface of a face, or the one a piece has of its own.
    int emit_surface(const Face& f, const Surface& own) {

        if (own.is_valid())
            return result.add_surface(own);

        const int source = ds.brep(f.operand).m_faces[f.local].surface_index;
        const std::pair<int, int> key(f.operand, source);
        const auto found = surface_image.find(key);

        if (found != surface_image.end())
            return found->second;

        const int made = result.add_surface(ds.surface_of(f));
        surface_image[key] = made;

        return made;
    }

    /// Write the wire of loop i of a piece.
    int emit_loop(
        const Piece& piece,
        size_t i,
        int surface,
        const Turn& turn,
        std::vector<int>& held
    ) {

        std::vector<BRepRef> refs;

        for (size_t k = 0; k < piece.loops[i].size(); ++k) {
            const EdgeUse& use = uses[piece.face][piece.loops[i][k]];
            int edge = -1;
            Span* pcurve = emit_use(
                use,
                surface,
                edge,
                held
            );
            BRepOrientation orientation = BRepOrientation::Forward;

            if (use.reversed)
                orientation = BRepOrientation::Reversed;

            refs.push_back({edge, orientation});

            if (!pcurve || turn.moves.empty())
                continue;

            for (int d = 0; d < 2; ++d)
                pcurve->shift[d] += turn.moves[i][k][d];
        }

        return result.add_wire(refs);
    }

    /// Write a piece as a face of the result.
    int emit_face(const Piece& piece) {

        const Face& f = ds.faces[piece.face];
        const Turn turn = turn_of(piece);
        const int surface = emit_surface(f, turn.own);
        surface_operand.resize(result.m_surfaces.size(), f.operand);
        std::vector<BRepRef> wires;
        std::vector<int> held;

        for (size_t i = 0; i < piece.loops.size(); ++i)
            wires.push_back({
                emit_loop(
                    piece,
                    i,
                    surface,
                    turn,
                    held
                ),
                BRepOrientation::Forward
            });

        if (!piece.internals.empty())
            emit_internal_wires(
                piece,
                surface,
                turn,
                wires,
                held
            );

        emit_internal_vertices(piece, f, held);

        if (piece.twin >= 0)
            emit_internal_vertices(piece, ds.faces[pieces[piece.twin].face], held);

        if (piece.beyond != 0)
            return result.add_face(surface, wires, f.tolerance);

        return result.add_face(surface, wires, std::max(f.tolerance, piece.gap));
    }

    /// Write a pcurve, shared with its range where it runs with its edge and is not moved.
    int emit_pcurve(const Span& p, std::array<double, 2>& range) {

        if (!(p.t0 < p.t1 && p.shift[0] == 0.0 && p.shift[1] == 0.0))
            return result.add_curve_2d(p.copy());

        range = stored_range(p);
        const auto found = pcurve_image.find(p.curve.get());

        if (found != pcurve_image.end())
            return found->second;

        const int made = result.add_curve_2d(*p.curve);
        pcurve_image[p.curve.get()] = made;

        return made;
    }

    /// Write the pcurves of every edge on every surface, two on a seam.
    void emit_pcurves() {
        for (const std::pair<const std::pair<int, int>, std::array<std::vector<Span>, 2>>& slot :
            slots) {
            const int edge = slot.first.first;
            const int surface = slot.first.second;
            const std::vector<Span>* forward = &slot.second[0];
            const std::vector<Span>* back = &slot.second[1];

            if (forward->empty())
                std::swap(forward, back);

            const Surface& s = result.m_surfaces[surface];
            const std::pair<double, double> u = s.domain(0);
            const std::pair<double, double> v = s.domain(1);
            const double size = std::hypot(u.second - u.first, v.second - v.first);
            const Span& first = forward->front();
            std::array<int, 2> index{-1, -1};
            std::array<std::array<double, 2>, 2> range{};
            index[0] = emit_pcurve(first, range[0]);

            if (!back->empty() && first.at(0.0).distance(back->front().at(0.0)) > 1e-6 * size)
                index[1] = emit_pcurve(back->front(), range[1]);

            result.add_pcurve(
                edge,
                surface,
                index[0],
                index[1],
                range[0],
                range[1]
            );
        }
    }

    /// Whether the first operand's piece of two twins bounds the result, not the second's.
    bool stands(const Piece& piece, Operation operation) const {

        const Piece* first = &piece;

        if (ds.faces[piece.face].operand == 1)
            first = &pieces[piece.twin];

        const bool outer = operation == Operation::Union || operation == Operation::Difference;

        return first->beyond == 0 || (first->beyond > 0) == outer;
    }

    /// Whether the result fills the space behind a piece and the space before it.
    std::array<bool, 2> filled_sides(Piece& piece, Operation operation) {

        const Face& f = ds.faces[piece.face];
        const bool inside = piece.state == 1;

        if (piece.state != 0 && f.operand == 0)
            return {occupied(true, inside, operation), occupied(false, inside, operation)};

        if (piece.state != 0)
            return {occupied(inside, true, operation), occupied(inside, false, operation)};

        if (stands(piece, operation) != (f.operand == 0) || !sample(piece))
            return {false, false};

        const Vector own = normal(piece, piece.point);
        const double sense = own.dot(normal(pieces[piece.twin], piece.point));

        if (f.operand == 1)
            return {
                occupied(sense > 0.0, true, operation),
                occupied(sense < 0.0, false, operation)
            };

        return {occupied(true, sense > 0.0, operation), occupied(false, sense < 0.0, operation)};
    }

    /// BuildRC and BuildShape: write the pieces an operation keeps, then shells and solids.
    void build(Operation operation) {

        std::vector<BRepRef> faces;
        std::vector<int> sides;

        for (Piece& piece : pieces) {
            const std::array<bool, 2> filled = filled_sides(piece, operation);

            if (filled[0] == filled[1])
                continue;

            const Face& f = ds.faces[piece.face];
            BRepOrientation orientation = ds.brep(f.operand).face_orientation(f.local);

            if (filled[1])
                orientation = brep_reverse(orientation);

            faces.push_back({emit_face(piece), orientation});

            if (operation == Operation::Xor)
                sides.push_back(static_cast<int>((f.operand == 1) != (piece.state == 1)));
        }

        emit_pcurves();
        build_solids(result, faces, sides);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Tolerances and section ends
// ═══════════════════════════════════════════════════════════════════════════
/// Raise both reaches to how far the ends of a pcurve lie from the edge's vertices.
void reach_pcurve(
    const BRep& b,
    const BRepEdge& e,
    const BRepCurveOnSurface& pc,
    bool second,
    std::array<double, 2>& reach
) {

    int index = pc.curve_2d_index;

    if (second)
        index = pc.curve_2d_index_2;

    const std::pair<double, double> range = b.pcurve_range(pc, second);
    const Curve2d& curve = b.m_curves_2d[index];
    const Point start = curve.point_at(range.first);
    const Point end = curve.point_at(range.second);
    const Surface& s = b.m_surfaces[pc.surface_index];
    const double off_start = s.point_at(start[0], start[1])
        .distance(b.m_vertices[e.start_vertex].point);
    const double off_end = s.point_at(end[0], end[1]).distance(b.m_vertices[e.end_vertex].point);
    reach[0] = std::max(reach[0], off_start);
    reach[1] = std::max(reach[1], off_end);
}

/// Raise tolerances over the ranges of edges and pcurves, so shared curves stay shared.
void grow_tolerances(BRep& b) {
    for (int i = 0; i < b.edge_count(); ++i) {
        BRepEdge& e = b.m_edges[i];
        BRepVertex& start = b.m_vertices[e.start_vertex];
        BRepVertex& end = b.m_vertices[e.end_vertex];
        const double deviation = brep_check::deviation(b, i);

        if (deviation > e.tolerance + 1e-7)
            e.tolerance = deviation;

        std::array<double, 2> reach{e.tolerance, e.tolerance};

        if (e.curve_3d_index >= 0) {
            const Span span = edge_span(b, i);
            reach[0] = std::max(reach[0], span.at(0.0).distance(start.point));
            reach[1] = std::max(reach[1], span.at(1.0).distance(end.point));
        }

        for (const BRepCurveOnSurface& pc : e.pcurves) {
            reach_pcurve(
                b,
                e,
                pc,
                false,
                reach
            );

            if (pc.curve_2d_index_2 >= 0)
                reach_pcurve(
                    b,
                    e,
                    pc,
                    true,
                    reach
                );
        }

        start.tolerance = std::max(start.tolerance, reach[0]);
        end.tolerance = std::max(end.tolerance, reach[1]);
    }
}

/// Moves the ends of straight section edges to the feet of their vertices.
struct EndSettler {
    BRep& b; // Shape whose edges are moved.
    double tolerance = 0.0; // Distance an end may keep from its vertex.
    std::vector<bool> candidate; // Whether each edge is a straight section between planes.
    std::vector<std::array<std::vector<std::pair<int, bool>>, 2>> neighbours; // Edges at each end.
    bool indexed = false; // Whether neighbours is filled.

    /// Whether an edge is a line between two vertices on plane faces only.
    bool straight_between_planes(const BRepEdge& e) const {

        if (e.degenerated || e.curve_3d_index < 0 || e.start_vertex == e.end_vertex)
            return false;

        if (b.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line)
            return false;

        for (const BRepCurveOnSurface& pc : e.pcurves) {
            if (pc.curve_2d_index_2 >= 0 ||
                b.m_curves_2d[pc.curve_2d_index].kind() != Curve::Kind::Line)
                return false;

            if (b.m_surfaces[pc.surface_index].kind() != Surface::Kind::Plane)
                return false;
        }

        return true;
    }

    /// The uses of a wire that bound its face and have a curve.
    std::vector<BRepRef> bounding_uses(const BRepWire& wire) const {

        std::vector<BRepRef> ring;

        for (const BRepRef& r : wire.edges) {
            const bool bounds = r.orientation == BRepOrientation::Forward ||
                r.orientation == BRepOrientation::Reversed;
            const BRepEdge& e = b.m_edges[r.index];

            if (bounds && !e.degenerated && e.curve_3d_index >= 0)
                ring.push_back(r);
        }

        return ring;
    }

    /// Note the edge that follows an end of use k around a wire.
    void index_end(const std::vector<BRepRef>& ring, size_t k, bool end) {

        const size_t n = ring.size();
        const int edge = ring[k].index;
        int vertex = b.m_edges[edge].start_vertex;

        if (end)
            vertex = b.m_edges[edge].end_vertex;

        const bool leave = (ring[k].orientation == BRepOrientation::Forward) == end;
        size_t next = (k + n - 1) % n;

        if (leave)
            next = (k + 1) % n;

        const BRepRef& other = ring[next];

        if (other.index == edge)
            return;

        const BRepEdge& e = b.m_edges[other.index];
        bool other_end = e.end_vertex == vertex;

        if (e.start_vertex == e.end_vertex)
            other_end = (other.orientation == BRepOrientation::Forward) != leave;

        neighbours[edge][end].push_back({other.index, other_end});
    }

    /// Find the edges next to every candidate, once.
    void index_neighbours() {

        if (indexed)
            return;

        indexed = true;
        neighbours.resize(b.edge_count());

        for (const BRepWire& wire : b.m_wires) {
            const std::vector<BRepRef> ring = bounding_uses(wire);

            if (ring.size() < 2)
                continue;

            for (size_t k = 0; k < ring.size(); ++k) {
                if (!candidate[ring[k].index])
                    continue;

                index_end(ring, k, false);
                index_end(ring, k, true);
            }
        }
    }

    /// Whether moving an end brings it closer to the edges next to it and off none it touches.
    bool settles_corner(
        int edge,
        bool end,
        const Point& before,
        const Point& after
    ) {

        index_neighbours();
        double max_before = 0.0;
        double max_after = 0.0;
        int seen = 0;

        for (const std::pair<int, bool>& next : neighbours[edge][end]) {
            const std::pair<double, double> range = b.edge_range(next.first);
            double t = range.first;

            if (next.second)
                t = range.second;

            const Point q = b.m_curves_3d[b.m_edges[next.first].curve_3d_index].point_at(t);
            const double off_before = before.distance(q);
            const double off_after = after.distance(q);

            if (off_before <= tolerance && off_after > std::max(tolerance, off_before))
                return false;

            max_before = std::max(max_before, off_before);
            max_after = std::max(max_after, off_after);
            ++seen;
        }

        return seen > 0 && max_before > tolerance && max_after < max_before;
    }

    /// The parameter an end of edge i at t moves to, or t.
    double foot(
        int i,
        double t,
        bool end,
        double length
    ) {

        const BRepEdge& e = b.m_edges[i];
        const Curve& line = b.m_curves_3d[e.curve_3d_index];
        int vertex = e.start_vertex;

        if (end)
            vertex = e.end_vertex;

        const BRepVertex& v = b.m_vertices[vertex];
        const Point before = line.point_at(t);
        const Vector off = v.point - before;
        const double move = off.dot(line.x());

        if (!(off.magnitude() > tolerance && std::abs(move) <= std::min(v.tolerance, 0.3 * length)))
            return t;

        if (settles_corner(
            i,
            end,
            before,
            line.point_at(t + move)
        ))
            return t + move;

        return t;
    }

    /// Move the ends of edge i, its pcurves alike.
    void settle(int i) {

        const std::pair<double, double> range = b.edge_range(i);
        const double length = range.second - range.first;
        const double start = foot(
            i,
            range.first,
            false,
            length
        );
        const double end = foot(
            i,
            range.second,
            true,
            length
        );

        if (start == range.first && end == range.second)
            return;

        BRepEdge& e = b.m_edges[i];

        for (BRepCurveOnSurface& pc : e.pcurves) {
            const std::pair<double, double> p = b.pcurve_range(pc, false);
            const double scale = (p.second - p.first) / length;
            pc.range = {
                p.first + (start - range.first) * scale,
                p.second + (end - range.second) * scale
            };
        }

        e.range = {start, end};
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Crossings of pcurves
// ═══════════════════════════════════════════════════════════════════════════
/// One end of an edge use on a face, sampled away from its vertex.
struct UseEnd {
    int vertex = -1; // Vertex at the end.
    int edge = -1; // Edge index.
    double length = 0.0; // Length of the edge.
    const Curve2d* curve = nullptr; // Pcurve of the use.
    std::array<double, 33> t{}; // Parameters, closer together near the vertex.
    std::array<xyz, 33> uv{}; // Points of the pcurve there.
};

/// A use of an edge on a face with its pcurve.
struct PlacedUse {
    BRepRef use; // Edge and orientation.
    const BRepCurveOnSurface* pcurve = nullptr; // Its pcurve on the face's surface.
};

/// The uses that bound a face, have a curve and end at two vertices.
std::vector<PlacedUse> open_uses(const BRep& b, const BRepFace& f) {

    std::vector<PlacedUse> open;

    for (const BRepRef& wire : f.wires)
        for (const BRepRef& use : b.m_wires[wire.index].edges) {
            const BRepEdge& e = b.m_edges[use.index];

            if (use.orientation == BRepOrientation::Internal ||
                use.orientation == BRepOrientation::External)
                continue;

            if (e.degenerated || e.curve_3d_index < 0 || e.start_vertex == e.end_vertex)
                continue;

            const BRepCurveOnSurface* pcurve = b.find_pcurve(use.index, f.surface_index);

            if (pcurve)
                open.push_back({use, pcurve});
        }

    return open;
}

/// The length of an edge over eight chords.
double chord_length(const BRep& b, int edge) {

    const Span span = edge_span(b, edge);
    double length = 0.0;

    for (int k = 0; k < 8; ++k)
        length += span.at(k / 8.0).distance(span.at((k + 1) / 8.0));

    return length;
}

/// The ends of a face's uses where at least two of them meet.
std::vector<UseEnd> use_ends(const BRep& b, const std::vector<PlacedUse>& uses) {

    std::map<int, int> degree;

    for (const PlacedUse& placed : uses) {
        ++degree[b.m_edges[placed.use.index].start_vertex];
        ++degree[b.m_edges[placed.use.index].end_vertex];
    }

    std::vector<UseEnd> ends;

    for (const PlacedUse& placed : uses) {
        const BRepEdge& e = b.m_edges[placed.use.index];

        if (degree[e.start_vertex] < 2 && degree[e.end_vertex] < 2)
            continue;

        const BRepOrientation orientation = placed.use.orientation;
        const BRepCurveOnSurface& pc = *placed.pcurve;
        const std::pair<double, double> range = b.pcurve_range(pc, pc.use_second(orientation));
        const double t0 = range.first;
        const double t1 = range.second;
        UseEnd end;
        end.edge = placed.use.index;
        end.length = chord_length(b, end.edge);
        end.curve = &b.m_curves_2d[pc.index_for(orientation)];

        for (bool last : {false, true}) {
            end.vertex = e.start_vertex;

            if (last)
                end.vertex = e.end_vertex;

            if (degree[end.vertex] < 2)
                continue;

            for (int k = 0; k <= 32; ++k) {
                end.t[k] = t0 + (t1 - t0) * k * k / 2048.0;

                if (last)
                    end.t[k] = t1 - (t1 - t0) * k * k / 2048.0;

                end.uv[k] = end.curve->point(end.t[k]);
            }

            ends.push_back(end);
        }
    }

    return ends;
}

/// Twice the signed area of a triangle in uv.
double signed_area(const xyz& a, const xyz& b, const xyz& c) {
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

/// Whether chord k of one end and chord l of another do not cross.
bool chords_apart(
    const UseEnd& x,
    size_t k,
    const UseEnd& y,
    size_t l
) {

    const xyz& a = x.uv[k - 1];
    const xyz& b = x.uv[k];
    const xyz& c = y.uv[l - 1];
    const xyz& d = y.uv[l];

    if (signed_area(a, b, c) * signed_area(a, b, d) >= 0.0)
        return true;

    return signed_area(c, d, a) * signed_area(c, d, b) >= 0.0;
}

/// Whether the pcurves behind two crossing chords cross, looked for over one stretch, then three.
bool pcurves_cross(
    const UseEnd& x,
    size_t k,
    const UseEnd& y,
    size_t l,
    Point& at
) {

    const size_t last = x.t.size() - 1;

    for (size_t wide = 0; wide < 2; ++wide) {
        const size_t inner = 2 * wide + 1;
        const double x0 = x.t[std::max(k, inner) - wide - 1];
        const double x1 = x.t[std::min(k + wide, last)];
        const double y0 = y.t[std::max(l, inner) - wide - 1];
        const double y1 = y.t[std::min(l + wide, last)];

        if (brep_check::crossing(
            *x.curve,
            x0,
            x1,
            *y.curve,
            y0,
            y1,
            at
        ))
            return true;
    }

    return false;
}

/// Grow the vertex two ends share over the places where their pcurves cross.
void cover_pair(
    const Surface& s,
    const UseEnd& x,
    const UseEnd& y,
    BRepVertex& v
) {

    const double limit = 0.3 * std::min(x.length, y.length);

    for (size_t k = 1; k < x.uv.size(); ++k)
        for (size_t l = 1; l < y.uv.size(); ++l) {
            Point at;

            if (chords_apart(
                x,
                k,
                y,
                l
            ) ||
                !pcurves_cross(
                    x,
                    k,
                    y,
                    l,
                    at
                ))
                continue;

            const double d = s.point_at(at[0], at[1]).distance(v.point);

            if (d > v.tolerance && d < limit)
                v.tolerance = 1.01 * d;
        }
}

/// Whether any pcurve of a face's uses is no line.
bool any_curved(const BRep& b, const std::vector<PlacedUse>& uses) {

    for (const PlacedUse& placed : uses) {
        const int index = placed.pcurve->index_for(placed.use.orientation);

        if (b.m_curves_2d[index].kind() != Curve::Kind::Line)
            return true;
    }

    return false;
}

}

void settle_ends(BRep& b, const std::vector<int>& sections, double tolerance) {

    EndSettler settler{b, tolerance, std::vector<bool>(b.edge_count(), false), {}};
    std::vector<int> lines;

    for (int i : sections)
        if (settler.straight_between_planes(b.m_edges[i])) {
            settler.candidate[i] = true;
            lines.push_back(i);
        }

    for (int i : lines)
        settler.settle(i);
}

void cover_crossings(BRep& b) {
    for (const BRepFace& f : b.m_faces) {
        const std::vector<PlacedUse> uses = open_uses(b, f);

        if (!any_curved(b, uses))
            continue;

        const std::vector<UseEnd> ends = use_ends(b, uses);

        for (size_t i = 0; i < ends.size(); ++i)
            for (size_t j = i + 1; j < ends.size(); ++j)
                if (ends[i].vertex == ends[j].vertex && ends[i].edge != ends[j].edge)
                    cover_pair(
                        b.m_surfaces[f.surface_index],
                        ends[i],
                        ends[j],
                        b.m_vertices[ends[i].vertex]
                    );
    }
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Shapes as a whole
// ═══════════════════════════════════════════════════════════════════════════
/// The check of a result, an edge far looser than the operands allow among its issues.
brep_check::Report checked(const DS& ds, const BRep& result) {

    brep_check::Options options;
    options.reference_tolerance = operand_tolerance(ds);
    const brep_check::Report report = brep_check::check(result, options);
    bool loose = false;

    for (const brep_check::Issue& issue : report.issues)
        loose = loose || issue.reference;

    if (!loose)
        return report;

    for (const BRep* o : ds.operands)
        for (int e = 0; e < o->edge_count(); ++e) {
            const int curve = o->m_edges[e].curve_3d_index;

            if (curve < 0 || o->m_curves_3d[curve].kind() != Curve::Kind::Nurbs)
                continue;

            const double deviation = brep_check::deviation(*o, e, 4096);
            options.reference_tolerance = std::max(
                options.reference_tolerance,
                2.0 / options.reference_factor * deviation
            );
        }

    return brep_check::check(result, options);
}

/// Whether an issue leaves a shape valid as BRep::is_valid takes it.
bool harmless(const brep_check::Issue& issue) {
    switch (issue.status) {
    case brep_check::Status::EdgeUses:
    case brep_check::Status::ShellOpen:
    case brep_check::Status::ShellNotOrientable:
    case brep_check::Status::SolidInsideOut:
    case brep_check::Status::LoopOrientation:
    case brep_check::Status::SameParameter:
    case brep_check::Status::EdgeOffPCurve:
    case brep_check::Status::VertexOffEdge:
    case brep_check::Status::EdgeWithoutPCurve:
        return true;
    default:
        return issue.reference;
    }
}

/// Whether a use of an edge bounds its face.
bool bounds(const BRep& b, const BRepRef& use) {

    if (b.m_edges[use.index].degenerated)
        return false;

    return use.orientation != BRepOrientation::Internal &&
        use.orientation != BRepOrientation::External;
}

/// Whether every edge of a shell runs as often one way as the other.
bool balanced(const BRep& b, const BRepShell& shell) {

    std::map<int, int> balance;

    for (const BRepRef& face : shell.faces)
        for (const BRepRef& wire : b.m_faces[face.index].wires)
            for (const BRepRef& use : b.m_wires[wire.index].edges) {
                if (!bounds(b, use))
                    continue;

                if (brep_compose(face.orientation, use.orientation) == BRepOrientation::Forward)
                    ++balance[use.index];
                else
                    --balance[use.index];
            }

    for (const std::pair<const int, int>& edge : balance)
        if (edge.second != 0)
            return false;

    return true;
}

/// Whether a result is valid and its shells close.
bool closes(const BRep& b, const brep_check::Report& check) {

    if (b.m_faces.empty())
        return false;

    for (const brep_check::Issue& issue : check.issues)
        if (!harmless(issue))
            return false;

    for (const BRepShell& shell : b.m_shells)
        if (!balanced(b, shell))
            return false;

    return true;
}

/// Whether two vertices are equal in place and tolerance.
bool same(const BRepVertex& p, const BRepVertex& q) {
    return xyz(p.point) == xyz(q.point) && p.tolerance == q.tolerance;
}

/// Whether two pcurves are equal in curve, surface and range.
bool same(const BRepCurveOnSurface& p, const BRepCurveOnSurface& q) {

    if (p.surface_index != q.surface_index || p.curve_2d_index != q.curve_2d_index)
        return false;

    return p.curve_2d_index_2 == q.curve_2d_index_2 && p.range == q.range && p.range_2 == q.range_2;
}

/// Whether two wires have the same edges.
bool same(const BRepWire& p, const BRepWire& q) {
    return p.edges == q.edges;
}

/// Whether two faces are equal in surface, wires and tolerance.
bool same(const BRepFace& p, const BRepFace& q) {
    return p.surface_index == q.surface_index && p.wires == q.wires && p.tolerance == q.tolerance;
}

/// Whether two shells have the same faces.
bool same(const BRepShell& p, const BRepShell& q) {
    return p.faces == q.faces;
}

/// Whether two solids have the same shells.
bool same(const BRepSolid& p, const BRepSolid& q) {
    return p.shells == q.shells;
}

/// Whether two curves are equal to the last bit of what defines them.
bool same(const Curve& p, const Curve& q) {

    if (p.kind() != q.kind() || p.domain() != q.domain())
        return false;

    if (!(xyz(p.origin()) == xyz(q.origin()) && xyz(p.x()) == xyz(q.x()) &&
        xyz(p.y()) == xyz(q.y())))
        return false;

    if (p.radius() != q.radius() || p.minor() != q.minor())
        return false;

    if (p.kind() != Curve::Kind::Nurbs)
        return true;

    std::string p_key;
    std::string q_key;
    nurbs_memo::add(p_key, p.nurbs());
    nurbs_memo::add(q_key, q.nurbs());

    return p_key == q_key;
}

/// Whether two surfaces are equal to the last bit of what defines them.
bool same(const Surface& p, const Surface& q) {

    if (p.kind() != q.kind() || p.domain(0) != q.domain(0) || p.domain(1) != q.domain(1))
        return false;

    if (!(xyz(p.origin()) == xyz(q.origin()) && xyz(p.x()) == xyz(q.x())))
        return false;

    if (!(xyz(p.y()) == xyz(q.y()) && xyz(p.z()) == xyz(q.z())))
        return false;

    if (p.radius() != q.radius() || p.minor() != q.minor() || !same(p.profile(), q.profile()))
        return false;

    if (p.kind() != Surface::Kind::Nurbs)
        return true;

    std::string p_key;
    std::string q_key;
    nurbs_memo::add(p_key, p.nurbs());
    nurbs_memo::add(q_key, q.nurbs());

    return p_key == q_key;
}

/// Whether two tables are equal entry by entry.
template <typename T>
bool all_same(const std::vector<T>& p, const std::vector<T>& q) {

    if (p.size() != q.size())
        return false;

    for (size_t k = 0; k < p.size(); ++k)
        if (!same(p[k], q[k]))
            return false;

    return true;
}

/// Whether two edges are equal in curve, vertices, tolerance, ranges and pcurves.
bool same(const BRepEdge& p, const BRepEdge& q) {

    if (p.curve_3d_index != q.curve_3d_index || p.start_vertex != q.start_vertex ||
        p.end_vertex != q.end_vertex)
        return false;

    if (p.tolerance != q.tolerance || p.degenerated != q.degenerated || p.range != q.range)
        return false;

    return all_same(p.pcurves, q.pcurves);
}

/// Whether two shapes are one and the same in every table.
bool identical(const BRep& a, const BRep& b) {

    if (&a == &b)
        return true;

    if (!all_same(a.m_vertices, b.m_vertices) || !all_same(a.m_faces, b.m_faces))
        return false;

    if (a.m_edges.size() != b.m_edges.size())
        return false;

    for (size_t k = 0; k < a.m_edges.size(); ++k)
        if (!same(a.m_edges[k], b.m_edges[k]))
            return false;

    if (!all_same(a.m_wires, b.m_wires) || !all_same(a.m_shells, b.m_shells) ||
        !all_same(a.m_solids, b.m_solids))
        return false;

    if (!all_same(a.m_curves_3d, b.m_curves_3d) || !all_same(a.m_curves_2d, b.m_curves_2d))
        return false;

    return all_same(a.m_surfaces, b.m_surfaces);
}

/// Raise the needed tolerance to the stated one, or say that the stated one is far too loose.
bool tightened(double stated, double size, double& needed) {

    if (stated > 1e-2 * size && stated > 10.0 * needed)
        return true;

    needed = std::max(needed, stated);

    return false;
}

/// Whether any edge or vertex is held loosely against a size.
bool held_loosely(const BRep& b, double size) {

    for (const BRepEdge& edge : b.m_edges)
        if (edge.tolerance > 1e-2 * size)
            return true;

    for (const BRepVertex& vertex : b.m_vertices)
        if (vertex.tolerance > 1e-2 * size)
            return true;

    return false;
}

/// A body held far more loosely than its curves run, at the tolerances they need.
std::optional<BRep> as_it_runs(const BRep& b, double size) {

    if (!held_loosely(b, size))
        return std::nullopt;

    BRep tight = b;

    for (BRepEdge& edge : tight.m_edges)
        edge.tolerance = 1e-7;

    for (BRepVertex& vertex : tight.m_vertices)
        vertex.tolerance = 1e-7;

    grow_tolerances(tight);
    cover_crossings(tight);
    bool changed = false;

    for (int i = 0; i < b.edge_count(); ++i) {
        BRepEdge& edge = tight.m_edges[i];

        if (tightened(b.m_edges[i].tolerance, size, edge.tolerance))
            changed = true;

        for (int v : {edge.start_vertex, edge.end_vertex}) {
            double& tolerance = tight.m_vertices[v].tolerance;
            tolerance = std::max(tolerance, edge.tolerance);
        }
    }

    for (int i = 0; i < b.vertex_count(); ++i)
        if (tightened(b.m_vertices[i].tolerance, size, tight.m_vertices[i].tolerance))
            changed = true;

    if (!changed)
        return std::nullopt;

    return tight;
}

/// Orders vertices along an axis.
struct AlongAxis {
    int axis = 0; // Coordinate compared.

    /// Whether p comes before q.
    bool operator()(const BRepVertex& p, const BRepVertex& q) const {
        return p.point[axis] < q.point[axis];
    }
};

/// The largest extent of a body's vertices.
double extent(const BRep& b) {

    double size = 0.0;

    for (int axis = 0; axis < 3; ++axis) {
        const auto ends = std::minmax_element(
            b.m_vertices.begin(),
            b.m_vertices.end(),
            AlongAxis{axis}
        );
        size = std::max(size, ends.second->point[axis] - ends.first->point[axis]);
    }

    return size;
}

/// Whether the solids of a shape take every face of it, once.
bool solids_only(const BRep& b) {

    std::vector<int> uses(b.m_faces.size(), 0);

    for (const BRepSolid& solid : b.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : b.m_shells[shell.index].faces)
                ++uses[face.index];

    for (int n : uses)
        if (n != 1)
            return false;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Judging the result
// ═══════════════════════════════════════════════════════════════════════════
/// How far the faces of a body are from closing, or not a number where that fails.
double open_gap(const BRep& body, const std::vector<bool>& given, bool weigh) {
    try {
        if (weigh)
            return brep_measure::volume_closure(body, 1e-3, given).closure_error;

        return brep_measure::closure(body, given);
    } catch (const std::exception&) {
        return std::numeric_limits<double>::quiet_NaN();
    }
}

/// The state of a point against a solid, unknown where that fails.
brep_classify::State state_against(
    const brep_classify::Solid& solid,
    const Point& p,
    double tolerance
) {

    if (!solid.valid)
        return brep_classify::State::Unknown;

    try {
        return brep_classify::point(solid, p, tolerance);
    } catch (const std::exception&) {
        return brep_classify::State::Unknown;
    }
}

/// Looks for a reason not to trust the result of a boolean.
struct Judge {
    const BRep& a; // First operand.
    const BRep& b; // Second operand.
    Operation operation; // Operation asked for.
    std::array<double, 2> volumes; // Volumes of the operands.
    const Builder& builder; // Builder that made the result.
    const BRep& result; // Finished result.
    Report& out; // Report to fill.
    std::optional<brep_check::Report> memo; // Check of the result, made once.

    /// The check of the result.
    const brep_check::Report& check() {

        if (!memo)
            memo = checked(builder.ds, result);

        return *memo;
    }

    /// Note the edges of a result that is no closed solid.
    void note_open() {

        std::map<int, int> uses;

        for (const BRepFace& face : result.m_faces)
            for (const BRepRef& wire : face.wires)
                for (const BRepRef& use : result.m_wires[wire.index].edges)
                    if (bounds(result, use))
                        ++uses[use.index];

        int open = 0;

        for (const std::pair<const int, int>& edge : uses)
            open += edge.second % 2;

        out.log.push_back(fmt::format("not solid: {} edges used an odd number of times", open));
        out.failure = "result is not a closed solid";
    }

    /// Fail on the first line of the log that says a piece was not classified.
    void judge_classification() {
        for (const std::string& line : out.log) {
            if (!out.failure.empty())
                return;

            if (line.starts_with("classification conflict"))
                out.failure = "pieces of one block are inside and outside the other operand";
            else if (line.starts_with("classification"))
                out.failure = "a piece could not be told inside from outside the other operand";
        }
    }

    /// Whether the log says that a cut may be missing.
    bool cuts_missing() const {

        for (const std::string& line : out.log)
            if (line.starts_with("face split:") || line.starts_with("FF incomplete:"))
                return true;

        return false;
    }

    /// Whether every piece has a twin.
    bool all_twinned() const {

        for (const Piece& piece : builder.pieces)
            if (piece.twin < 0)
                return false;

        return !builder.pieces.empty();
    }

    /// Whether any section parts faces that are not along each other.
    bool sections_cross() const {

        const DS& ds = builder.ds;

        for (const Face& f : ds.faces)
            for (int b : f.sc_blocks) {
                const PaveBlock& block = ds.blocks[b];

                if (block.curve >= 0 && !ds.micro(block) && section_cosine(ds, block) <= 1.0 - 1e-4)
                    return true;
            }

        return false;
    }

    /// Whether the operation keeps the space on either side of a face of an operand.
    bool keeps_side(int operand, bool in) const {

        if (operand == 0)
            return occupied(true, in, operation) || occupied(false, in, operation);

        return occupied(in, true, operation) || occupied(in, false, operation);
    }

    /// Whether a point of a piece lies on its own operand and where the operation keeps it.
    bool kept_at(
        const std::array<brep_classify::Solid, 2>& solids,
        int operand,
        const Point& p,
        double tolerance
    ) const {

        const brep_classify::State other = state_against(solids[1 - operand], p, tolerance);
        const bool in = other == brep_classify::State::Inside;

        if (!in && other != brep_classify::State::Outside)
            return false;

        if (!keeps_side(operand, in))
            return false;

        return state_against(solids[operand], p, tolerance) == brep_classify::State::Boundary;
    }

    /// Whether the operation keeps a piece at one of nine places of it.
    bool piece_kept(
        const std::array<brep_classify::Solid, 2>& solids,
        const Piece& piece,
        double tolerance
    ) const {

        const Face& f = builder.ds.faces[piece.face];
        const Region& region = builder.region_of(piece);

        for (double s : {1.0 / 6.0, 0.5, 5.0 / 6.0})
            for (double t : {1.0 / 6.0, 0.5, 5.0 / 6.0}) {
                const double u = region.lo[0] + s * (region.hi[0] - region.lo[0]);
                const double v = region.lo[1] + t * (region.hi[1] - region.lo[1]);

                if (!builder.inside_piece(piece, Point(u, v, 0)))
                    continue;

                if (kept_at(
                    solids,
                    f.operand,
                    builder.ds.surface_of(f).point_at(u, v),
                    tolerance
                ))
                    return true;
            }

        return false;
    }

    /// Fail where a result is empty although the operands leave something.
    void judge_empty() {

        const DS& ds = builder.ds;
        bool crossed = operation == Operation::Union || cuts_missing();

        if (!crossed && operation != Operation::Intersection && all_twinned())
            return;

        const bool solid = !a.m_solids.empty() && !b.m_solids.empty();

        if (!crossed && solid)
            crossed = sections_cross();

        if (crossed) {
            out.failure = "result is not a closed solid";

            return;
        }

        if (!solid)
            return;

        const double tolerance = 1.2 * (2.0 * operand_tolerance(ds) + ds.fuzzy);
        const std::array<brep_classify::Solid, 2> solids{
            brep_classify::Solid(a, tolerance, true),
            brep_classify::Solid(b, tolerance, true)
        };

        for (const Piece& piece : builder.pieces)
            if (piece.twin < 0 && piece_kept(solids, piece, tolerance)) {
                out.failure = "result is empty, but part of an operand is kept";

                return;
            }
    }

    /// Fail where the volume cannot be that of the operation.
    void judge_volume(double volume, double gross) {

        if (!std::isfinite(volume)) {
            out.failure = "result solid has non-finite volume";

            return;
        }

        if (volume < 0.0 && std::abs(volume) > 1e-3 * gross) {
            out.failure = "result solid has negative volume";

            return;
        }

        if (!(volume > 0.0) || operation == Operation::Xor)
            return;

        const bool finite = std::isfinite(volumes[0]) && std::isfinite(volumes[1]);

        if (operation == Operation::Union) {
            if (finite && volumes[0] > 0.0 && volumes[1] > 0.0 &&
                volume > (volumes[0] + volumes[1]) * 1.01 + 1e-3 * gross)
                out.failure = "union volume exceeds sum of operands";

            return;
        }

        double bound = volumes[0];

        if (operation == Operation::ReverseDifference)
            bound = volumes[1];

        if (std::isfinite(bound) && bound > 0.0 && volume > bound * 1.01 + 1e-3 * gross)
            out.failure = "result volume exceeds operand";
    }

    /// The edges of the result whose faces all come from one operand.
    std::vector<bool> given_edges() const {

        std::vector<bool> given(result.edge_count(), true);

        for (int e = 0; e < result.edge_count(); ++e) {
            const std::vector<BRepCurveOnSurface>& sides = result.m_edges[e].pcurves;

            for (const BRepCurveOnSurface& side : sides)
                if (builder.surface_operand[side.surface_index] !=
                    builder.surface_operand[sides[0].surface_index])
                    given[e] = false;
        }

        return given;
    }

    /// The loosest edge of an operand that a vertex of the result lies on.
    double loose_edge_at(const BRep& body, const BRepVertex& vertex, double size) const {

        double loose = 0.0;

        if (!(vertex.tolerance > 1e-3 * size))
            return loose;

        for (int e = 0; e < body.edge_count(); ++e) {
            const BRepEdge& edge = body.m_edges[e];

            if (edge.degenerated || !(edge.tolerance > loose))
                continue;

            const Curve curve = body.edge_curve(e);
            const std::pair<double, double> domain = curve.domain();
            const double t = parameter(
                curve,
                vertex.point,
                domain.first,
                domain.second
            );

            if (curve.point_at(t).distance(vertex.point) <= edge.tolerance)
                loose = edge.tolerance;
        }

        return loose;
    }

    /// Fail where the faces of the result are further from closing than their edges allow.
    void judge_closure(double volume, double gross) {

        const double size = std::cbrt(gross);
        const std::vector<bool> given = given_edges();
        double loosest_edge = 0.0;

        for (int e = 0; e < result.edge_count(); ++e)
            if (!given[e] && !result.m_edges[e].degenerated)
                loosest_edge = std::max(loosest_edge, result.m_edges[e].tolerance);

        double loosest_vertex = 0.0;

        for (const BRepVertex& vertex : result.m_vertices)
            loosest_vertex = std::max(loosest_vertex, vertex.tolerance);

        const bool sliver = std::abs(volume) < 1e-4 * gross;

        if (!sliver && !(loosest_vertex > 1e-3 * size))
            return;

        const double left = open_gap(result, given, sliver);
        double allowed = (1e-5 * size + 6.0 * loosest_edge) * size * size;

        if (left > allowed)
            for (const BRep* body : {&a, &b}) {
                allowed += open_gap(*body, std::vector<bool>(body->edge_count(), true), true);

                for (const BRepVertex& vertex : result.m_vertices)
                    allowed += 6.0 * vertex.tolerance * loose_edge_at(*body, vertex, size) * size;
            }

        if (!(left <= allowed))
            out.failure = "the faces of the result do not meet";
    }

    /// The loosest vertex or edge of the operands that a vertex of the result touches.
    double operand_reach(const BRepVertex& vertex) const {

        double reach = 0.0;

        for (const BRep* body : {&a, &b}) {
            for (const BRepVertex& near : body->m_vertices)
                if (near.tolerance > reach &&
                    near.point.distance(vertex.point) <= near.tolerance + vertex.tolerance)
                    reach = near.tolerance;

            for (const BRepEdge& near : body->m_edges) {
                if (!(near.tolerance > reach) || near.curve_3d_index < 0)
                    continue;

                const Curve& curve = body->m_curves_3d[near.curve_3d_index];

                if (curve.closest_point(vertex.point).distance(vertex.point) <=
                    near.tolerance + vertex.tolerance)
                    reach = near.tolerance;
            }
        }

        return reach;
    }

    /// Fail where a vertex covers a wider hole than the operands have there.
    void judge_vertices(double size) {

        const std::vector<double> gaps = brep_measure::vertex_gaps(result);

        for (size_t v = 0; v < gaps.size(); ++v) {
            if (gaps[v] <= 1e-5 * size * size)
                continue;

            const BRepVertex& vertex = result.m_vertices[v];
            const double reach = operand_reach(vertex);

            if (!(gaps[v] <= std::numbers::pi * reach * std::max(reach, vertex.tolerance)))
                out.failure = "a vertex of the result covers a hole";
        }
    }

    /// Fail where the volume of a solid result or the gaps of its boundary cannot be right.
    void judge_solid() {

        double gross = 0.0;
        const double volume = brep_check::solid_volume(result, &gross);
        judge_volume(volume, gross);

        if (out.failure.empty())
            judge_closure(volume, gross);

        if (out.failure.empty())
            judge_vertices(std::cbrt(gross));
    }

    /// Fail on the first intersection of an edge that was not completed.
    void judge_intersections() {
        for (const std::string& line : out.log) {
            if (line.starts_with("EE incomplete:"))
                out.failure = "edge-edge intersection incomplete";
            else if (line.starts_with("EF incomplete:"))
                out.failure = "edge-face intersection incomplete";

            if (!out.failure.empty())
                return;
        }
    }

    /// Fail where an edge vanished or two faces cross uncut, against the smaller operand's size.
    void judge_cuts() {

        const double size = std::cbrt(std::fmin(std::abs(volumes[0]), std::abs(volumes[1])));

        if (builder.vanished() > 0.25 * size) {
            out.failure = "an edge became a vertex";

            return;
        }

        const double uncut = builder.uncut();

        if (uncut > 1e-14 && uncut > 1.5e-3 * size * size)
            out.failure = "two faces cross where neither is cut";
    }

    /// Say whether the result is solid and put the first reason not to trust it in the report.
    void judge() {

        out.solid = !result.m_solids.empty() && closes(result, check());

        if (!out.solid && result.face_count() > 0)
            note_open();

        judge_classification();

        if (out.failure.empty() && result.face_count() == 0)
            judge_empty();

        if (out.failure.empty() && !check().valid())
            out.failure = "result fails the check: " + check().summary();

        if (out.failure.empty() && !result.m_solids.empty())
            judge_solid();

        if (out.failure.empty())
            judge_intersections();

        if (out.failure.empty())
            judge_cuts();
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Steps of apply
// ═══════════════════════════════════════════════════════════════════════════
/// Whether any face of a shape lies on a NURBS surface.
bool has_nurbs_face(const BRep& b) {

    for (const BRepFace& f : b.m_faces)
        if (b.m_surfaces[f.surface_index].kind() == Surface::Kind::Nurbs)
            return true;

    return false;
}

/// Whether a line of the log says that a face with an analytic surface was not split.
bool analytic_split_failed(const BRep& a, const BRep& b, const std::string& line) {

    if (!line.starts_with("face split:"))
        return false;

    const size_t at = line.rfind("(face ");

    if (at == std::string::npos || at + 7 >= line.size())
        return false;

    const BRep* source = &a;

    if (line[at + 6] == 'B')
        source = &b;

    const int face = std::atoi(line.c_str() + at + 7);

    if (face < 0 || face >= source->face_count())
        return false;

    return source->m_surfaces[source->m_faces[face].surface_index].kind() != Surface::Kind::Nurbs;
}

/// Whether a failed boolean may succeed on the NURBS of its operands.
bool should_retry_nurbs(
    const BRep& a,
    const BRep& b,
    const DS& ds,
    const Report& out
) {

    if (!has_nurbs_face(a) && !has_nurbs_face(b))
        return true;

    bool analytic_split = false;

    for (const std::string& line : out.log) {
        if (line.starts_with("FF incomplete:") || line.starts_with("EF incomplete:"))
            return false;

        analytic_split = analytic_split || analytic_split_failed(a, b, line);
    }

    size_t any_nurbs = 0;
    size_t both_nurbs = 0;

    for (const Section& section : ds.curves) {
        const bool on_a = ds.surface_of(ds.faces[section.face_a]).kind() == Surface::Kind::Nurbs;
        const bool on_b = ds.surface_of(ds.faces[section.face_b]).kind() == Surface::Kind::Nurbs;

        if (on_a || on_b)
            ++any_nurbs;

        if (on_a && on_b)
            ++both_nurbs;
    }

    if (both_nurbs <= 1 && 8 * any_nurbs <= ds.curves.size())
        return true;

    return both_nurbs == 0 && analytic_split;
}

/// The operand made anew where there is one, else the operand given.
const BRep& either(const std::optional<BRep>& made, const BRep& given) {

    if (made)
        return *made;

    return given;
}

/// The result where an operand has no faces: the other one, or nothing.
BRep lone_operand(const BRep& a, const BRep& b, Operation operation) {

    if (!a.m_faces.empty() && occupied(true, false, operation))
        return a;

    if (!b.m_faces.empty() && occupied(false, true, operation))
        return b;

    return BRep();
}

/// One of two identical operands where it is a valid solid.
std::optional<BRep> whole_solid(const BRep& a) {

    BRep whole = a;
    grow_tolerances(whole);
    cover_crossings(whole);
    const brep_check::Report check = brep_check::check(whole);

    if (!check.valid() || !solids_only(whole) || !closes(whole, check))
        return std::nullopt;

    if (!(brep_check::solid_volume(whole) > 0.0))
        return std::nullopt;

    return whole;
}

/// The result of two identical operands, or nullopt where it takes the whole algorithm.
std::optional<BRep> of_identical(
    const BRep& a,
    bool same,
    Operation operation,
    Report& out
) {

    if (!same) {
        return std::nullopt;
    }

    if (operation != Operation::Union && operation != Operation::Intersection) {
        return BRep();
    }

    const std::optional<BRep> whole = whole_solid(a);

    if (whole) {
        out.solid = true;
    }

    return whole;
}

/// The result edges that are sections alone, no operand's edge among their family.
std::vector<int> section_edges(const Builder& builder) {

    std::vector<int> sections;

    for (const std::pair<const int, int>& image : builder.edge_image) {
        bool section = true;

        for (int b : builder.ds.family(image.first))
            section = section && builder.ds.blocks[b].edge < 0;

        if (section)
            sections.push_back(image.second);
    }

    return sections;
}

/// The result edges that stand for edges of both operands.
std::vector<int> shared_edges(const Builder& builder) {

    std::vector<int> shared;

    for (const std::pair<const int, int>& image : builder.edge_image) {
        const std::vector<int> family = builder.ds.family(image.first);

        if (family.size() > 1 && !builder.ds.degenerated(builder.ds.blocks[image.first]))
            shared.push_back(image.second);
    }

    return shared;
}

/// Runs a pcurve in step with the curve of its edge without moving it.
struct StepKeeper {
    const Surface& surface; // Surface the pcurve lies on.
    const Curve2d& pcurve; // The pcurve.
    std::pair<double, double> range; // Its range.
    Span edge; // The curve of the edge.

    /// The largest distance between the edge and a curve on the surface over a range.
    double off(const Curve2d& curve, const std::pair<double, double>& over) const {

        double worst = 0.0;

        for (int i = 0; i <= 32; ++i) {
            const Point uv = curve.point_at(std::lerp(over.first, over.second, i / 32.0));
            worst = std::max(worst, surface.point_at(uv[0], uv[1]).distance(edge.at(i / 32.0)));
        }

        return worst;
    }

    /// The parameter of the pcurve near a guess whose point is nearest to the edge at s.
    double foot(double s, double guess) const {

        const Point p = edge.at(s);

        for (int k = 0; k < 20; ++k) {
            const std::vector<Vector> uv = pcurve.evaluate(guess, 1);
            const std::vector<Vector> on = surface.evaluate(uv[0][0], uv[0][1], 1);
            const Vector along = on[2] * uv[1][0] + on[1] * uv[1][1];
            const Vector off = p - Point(on[0][0], on[0][1], on[0][2]);
            const double square = along.dot(along);

            if (!(square > 0.0))
                return guess;

            const double next = std::clamp(
                guess + off.dot(along) / square,
                range.first,
                range.second
            );
            const bool settled = std::abs(next - guess) <= 1e-14 * (range.second - range.first);
            guess = next;

            if (settled)
                return guess;
        }

        return guess;
    }

    /// The feet of n + 1 even places of the edge, the ends of the pcurve at its ends.
    std::vector<double> feet(int n) const {

        std::vector<double> result{range.first};

        for (int i = 1; i < n; ++i) {
            double guess = std::lerp(range.first, range.second, static_cast<double>(i) / n);

            if (i > 1)
                guess = std::min(2.0 * result[i - 1] - result[i - 2], range.second);

            result.push_back(foot(static_cast<double>(i) / n, guess));
        }

        result.push_back(range.second);

        return result;
    }

    /// A curve through the points of the pcurve at its feet, at the parameters of the edge.
    Curve2d through(const std::vector<double>& at) const {

        const double n = static_cast<double>(at.size() - 1);
        std::vector<Point> points;
        std::vector<double> steps;

        for (size_t i = 0; i < at.size(); ++i) {
            points.push_back(pcurve.point_at(at[i]));
            steps.push_back(std::lerp(edge.t0, edge.t1, static_cast<double>(i) / n));
        }

        return Curve2d(NurbsCurve::create_interpolated(points, steps));
    }

    /// The largest distance between that curve and the pcurve half way between the feet.
    double strays(const Curve2d& curve, const std::vector<double>& at) const {

        const double n = static_cast<double>(at.size() - 1);
        double worst = 0.0;

        for (size_t i = 0; i + 1 < at.size(); ++i) {
            const double s = (static_cast<double>(i) + 0.5) / n;
            const Point uv = curve.point_at(std::lerp(edge.t0, edge.t1, s));
            const Point own = pcurve.point_at(foot(s, 0.5 * (at[i] + at[i + 1])));
            const double off = surface.point_at(uv[0], uv[1])
                .distance(surface.point_at(own[0], own[1]));
            worst = std::max(worst, off);
        }

        return worst;
    }

    /// The pcurve run in step with the edge, moved by no more than a tolerance, or nothing.
    std::optional<Curve2d> run(double tolerance) const {

        for (int n = 16; n <= 512; n *= 2) {
            const std::vector<double> at = feet(n);
            const Curve2d curve = through(at);

            if (strays(curve, at) <= tolerance)
                return curve;
        }

        return std::nullopt;
    }
};

/// Put a pcurve of an edge in step with its curve where that brings the two closer.
void put_in_step(
    BRep& b,
    int edge,
    BRepCurveOnSurface& pc,
    bool second
) {

    int* index = &pc.curve_2d_index;
    std::array<double, 2>* range = &pc.range;

    if (second) {
        index = &pc.curve_2d_index_2;
        range = &pc.range_2;
    }

    if (*index < 0)
        return;

    const std::pair<double, double> ends = b.edge_range(edge);
    const Curve2d pcurve = b.m_curves_2d[*index];
    const StepKeeper keeper{
        b.m_surfaces[pc.surface_index],
        pcurve,
        b.pcurve_range(pc, second),
        borrowed(
            b.m_curves_3d[b.m_edges[edge].curve_3d_index],
            ends.first,
            ends.second
        )
    };

    if (keeper.off(pcurve, keeper.range) <= 1e-7)
        return;

    const std::optional<Curve2d> made = keeper.run(1e-8);

    if (!made || !(keeper.off(*made, made->domain()) < keeper.off(pcurve, keeper.range)))
        return;

    *index = b.add_curve_2d(*made);
    *range = {0.0, 0.0};
}

/// SameParameter: run the pcurves of an edge in step with its curve where they are not.
void keep_in_step(BRep& b, int edge) {

    if (brep_check::deviation(b, edge) <= b.m_edges[edge].tolerance + 1e-7)
        return;

    for (BRepCurveOnSurface& pc : b.m_edges[edge].pcurves)
        for (bool second : {false, true})
            put_in_step(
                b,
                edge,
                pc,
                second
            );
}

/// Join the two edges at every joint between section pieces.
void join_sections(const Builder& builder, double fuzzy, BRep& result) {

    std::vector<int> ends(result.vertex_count(), 0);

    for (const BRepEdge& e : result.m_edges) {
        ++ends[e.start_vertex];
        ++ends[e.end_vertex];
    }

    std::vector<bool> keep(result.vertex_count(), false);
    bool joints = false;

    for (const std::pair<const int, int>& image : builder.vertex_image) {
        const bool joint = builder.ds.vertices[image.first].joint;
        keep[image.second] = !joint;
        joints = joints || (joint && ends[image.second] == 2);
    }

    if (joints)
        result = brep_boolean::joined_edges(result, std::max(1e-7, fuzzy), keep);
}

/// The built shape with its section ends settled, its joints joined and its tolerances grown.
BRep finished(const Builder& builder, double fuzzy, Report& out) {

    BRep result = builder.result;

    for (int edge : shared_edges(builder))
        keep_in_step(result, edge);

    settle_ends(result, section_edges(builder), operand_tolerance(builder.ds));

    try {
        join_sections(builder, fuzzy, result);
    } catch (const std::exception& error) {
        out.log.push_back(std::string("joined edges: ") + error.what());
    }

    grow_tolerances(result);
    cover_crossings(result);

    return result;
}

/// Forward declaration for recursive normalization and NURBS retry.
BRep apply_from(
    const Origins& origins,
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy,
    Report* report
);

/// The boolean of the operands' NURBS where that succeeds, else the result there is.
BRep retried(
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy,
    const BRep& result,
    Report& out
) {

    Report plain;
    const BRep through = apply_from(
        Origins{&a, &b},
        a.as_nurbs(false),
        b.as_nurbs(false),
        operation,
        fuzzy,
        &plain
    );

    if (!plain.failure.empty()) {
        return result;
    }

    plain.log.insert(
        plain.log.begin(),
        "analytic operands: " + out.failure + "; result from their NURBS"
    );
    plain.attempts.insert(plain.attempts.begin(), "NURBS operands");
    out = plain;

    return through;
}

/// Remove back-to-back zero-width walls from either operand before filling.
bool close_gaps(
    const BRep& a,
    const BRep& b,
    std::array<std::optional<BRep>, 2>& closed
) {

    closed[0] = without_gaps(a);
    closed[1] = without_gaps(b);

    return closed[0].has_value() || closed[1].has_value();
}

/// The boolean a filled data structure leads to, judged.
BRep built(
    const Origins& origins,
    const DS& ds,
    Operation operation,
    double fuzzy,
    const std::array<double, 2>& volumes,
    bool mended,
    Answers& answers,
    Report& out
) {

    const BRep& a = ds.brep(0);
    const BRep& b = ds.brep(1);
    out.log.insert(out.log.end(), ds.log.begin(), ds.log.end());
    Builder builder(ds, out, origins);
    builder.mended = mended;
    builder.answers = &answers;
    ++answers.reading;
    builder.split_faces();
    builder.same_domain();
    builder.classify();
    builder.build(operation);
    const BRep result = finished(builder, fuzzy, out);
    Judge{a, b, operation, volumes, builder, result, out, std::nullopt}.judge();

    return result;
}

/// The boolean of a data structure with its cuts mended, false where that is refused too.
bool completed(
    const Origins& origins,
    const DS& ds,
    Operation operation,
    double fuzzy,
    const std::array<double, 2>& volumes,
    Answers& answers,
    BRep& result,
    Report& out
) {

    Report whole;
    const BRep through = built(
        origins,
        ds,
        operation,
        fuzzy,
        volumes,
        true,
        answers,
        whole
    );

    if (!whole.failure.empty())
        return false;

    whole.log.insert(
        whole.log.begin(),
        "nearly coincident faces: " + out.failure + "; result with their cuts mended"
    );
    whole.attempts.push_back("cuts mended");
    result = through;
    out = whole;

    return true;
}

/// The judged boolean; where refused, the cuts it lacks are drawn, at last from a rough reading.
BRep mended(
    const Origins& origins,
    const DS& ds,
    Operation operation,
    double fuzzy,
    const std::array<double, 2>& volumes,
    Answers& answers,
    Report& out
) {

    BRep result = built(
        origins,
        ds,
        operation,
        fuzzy,
        volumes,
        false,
        answers,
        out
    );

    if (out.failure.empty())
        return result;

    Feet feet;

    for (bool rough : {false, true}) {
        DS more = ds;
        more.feet = &feet;

        for (bool (*step)(DS&, bool) : {draw_missing_cuts, draw_loose_cuts, join_cuts})
            if (step(more, rough) && completed(
                    origins,
                    more,
                    operation,
                    fuzzy,
                    volumes,
                    answers,
                    result,
                    out
                ))
                return result;
    }

    return result;
}

/// The boolean of two outward solids of given volumes, judged and tried again as NURBS.
BRep combined(
    const Origins& origins,
    const BRep& a,
    const BRep& b,
    bool same,
    Operation operation,
    double fuzzy,
    const std::array<double, 2>& volumes,
    Report& out
) {

    if (const std::optional<BRep> whole = of_identical(
            a,
            same,
            operation,
            out
        )) {
        return *whole;
    }

    std::array<std::optional<BRep>, 2> closed;

    if (close_gaps(a, b, closed)) {
        out.log.push_back("walls of an operand that lie back to back are taken out");
        return apply_from(
            origins,
            either(closed[0], a),
            either(closed[1], b),
            operation,
            fuzzy,
            &out
        );
    }

    const DS ds = fill(a, b, fuzzy);
    Answers answers;
    const BRep result = mended(
        origins,
        ds,
        operation,
        fuzzy,
        volumes,
        answers,
        out
    );
    out.recalled = answers.recalled;

    const bool freeform = a.is_freeform() && b.is_freeform();
    if (out.failure.empty() || freeform || a.face_count() + b.face_count() > 256 ||
        !should_retry_nurbs(
            a,
            b,
            ds,
            out
        )) {
        return result;
    }

    return retried(
        a,
        b,
        operation,
        fuzzy,
        result,
        out
    );
}

/// Orient both operands outward, integrating once when they are identical.
bool orient_outward(
    const BRep& a,
    const BRep& b,
    bool same,
    std::array<double, 2>& volumes,
    std::array<std::optional<BRep>, 2>& oriented
) {

    oriented[0] = brep_measure::outward(a, &volumes[0]);

    if (same) {
        oriented[1] = oriented[0];
        volumes[1] = volumes[0];
    } else {
        oriented[1] = brep_measure::outward(b, &volumes[1]);
    }

    return oriented[0].has_value() || oriented[1].has_value();
}

/// Tighten either operand whose stated tolerances far exceed its actual deviation.
bool tighten_operands(
    const BRep& a,
    const BRep& b,
    std::array<std::optional<BRep>, 2>& tight
) {

    const double size = std::min(extent(a), extent(b));
    tight[0] = as_it_runs(a, size);
    tight[1] = as_it_runs(b, size);

    return tight[0].has_value() || tight[1].has_value();
}

/// A body whose patches are carried on to edges they stop short of, or nothing.
std::optional<BRep> carried_on(const BRep& body) {

    const double size = extent(body);

    if (!held_loosely(body, 0.1 * size))
        return std::nullopt;

    std::optional<BRep> carried = with_patches_reaching(body, 1e-3 * size);

    if (carried)
        grow_tolerances(*carried);

    return carried;
}

/// Carry on the patches of either operand, else tighten either one, and note which.
bool mend_operands(
    const BRep& a,
    const BRep& b,
    std::array<std::optional<BRep>, 2>& mended,
    Report& out
) {

    mended = {carried_on(a), carried_on(b)};

    if (mended[0] || mended[1]) {
        out.log.push_back("a patch that stops short of its edges is carried on to them");

        return true;
    }

    if (tighten_operands(a, b, mended)) {
        out.log.push_back("an operand is taken as it runs, not as loosely as it is held");

        return true;
    }

    return false;
}

/// Return report when non-null, otherwise fallback.
Report& active_report(Report* report, Report& fallback) {
    if (report) {
        return *report;
    }

    return fallback;
}

/// The boolean of two operands or of the NURBS copies of their origins.
BRep apply_from(
    const Origins& origins,
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy,
    Report* report
) {

    const nurbs_memo::Scope memo_scope;
    const bool same = identical(a, b);
    std::array<double, 2> volumes{0.0, 0.0};
    std::array<std::optional<BRep>, 2> oriented;

    if (orient_outward(
        a,
        b,
        same,
        volumes,
        oriented
    )) {
        return apply_from(
            origins,
            either(oriented[0], a),
            either(oriented[1], b),
            operation,
            fuzzy,
            report
        );
    }

    Report local;
    Report& out = active_report(report, local);

    if (a.m_faces.empty() || b.m_faces.empty()) {
        return lone_operand(a, b, operation);
    }

    std::array<std::optional<BRep>, 2> mended;

    if (mend_operands(
        a,
        b,
        mended,
        out
    )) {
        return apply_from(
            origins,
            either(mended[0], a),
            either(mended[1], b),
            operation,
            fuzzy,
            report
        );
    }

    return combined(
        origins,
        a,
        b,
        same,
        operation,
        fuzzy,
        volumes,
        out
    );
}

/// Return the power of two that brings a fuzzy value nearest 1e-7 while a coordinate resolves 1e-9.
double enlargement(const BRep& a, const BRep& b, double fuzzy) {

    if (!(fuzzy > 0.0))
        return 1.0;

    double reach = 0.0;

    for (const BRep* operand : {&a, &b})
        for (const BRepVertex& v : operand->m_vertices)
            for (int k = 0; k < 3; ++k)
                reach = std::max(reach, std::abs(v.point[k]));

    const double ulp = std::numeric_limits<double>::epsilon();
    double factor = 1.0;

    while (fuzzy * factor * std::numbers::sqrt2 < 1e-7 && 2.0 * factor * reach * ulp <= 1e-9)
        factor *= 2.0;

    return factor;
}

/// Distance from a point to the stretch of its curve an edge uses.
double edge_distance(const BRep& body, const BRepEdge& edge, const Point& point) {
    const Curve& curve = body.m_curves_3d[edge.curve_3d_index];
    const double t = Curve::wrapped(curve.closest_parameter(point), edge.range[0], curve.period());

    if (t <= edge.range[1])
        return curve.point_at(t).distance(point);

    return std::min(
        curve.point_at(edge.range[0]).distance(point),
        curve.point_at(edge.range[1]).distance(point)
    );
}

/// Largest tolerance among the vertices and edges of a body within a reach of a point.
double given_at(const BRep& body, const Point& point, double reach) {
    double most = 0.0;

    for (const BRepVertex& vertex : body.m_vertices)
        if (vertex.point.distance(point) <= reach)
            most = std::max(most, vertex.tolerance);

    for (const BRepEdge& edge : body.m_edges)
        if (edge.curve_3d_index >= 0 && edge_distance(body, edge, point) <= reach)
            most = std::max(most, edge.tolerance);

    return most;
}

/// A result element with its tolerance set against the fuzzy value and what both operands give.
Loosest measured(
    const BRep& a,
    const BRep& b,
    int index,
    const Point& point,
    double tolerance,
    double fuzzy
) {
    Loosest loosest;
    loosest.index = index;
    loosest.tolerance = tolerance;
    const double given = given_at(a, point, tolerance) + given_at(b, point, tolerance);
    loosest.given = std::max(given, fuzzy);

    if (tolerance > 0.0)
        loosest.ratio = tolerance / loosest.given;

    return loosest;
}

/// Index of the vertex of the largest tolerance in a body, or -1 where it holds none.
int loosest_vertex_of(const BRep& body) {
    int best = -1;

    for (int i = 0; i < static_cast<int>(body.m_vertices.size()); ++i)
        if (best < 0 || body.m_vertices[i].tolerance > body.m_vertices[best].tolerance)
            best = i;

    return best;
}

/// Index of the 3D edge of the largest tolerance in a body, or -1 where it holds none.
int loosest_edge_of(const BRep& body) {
    int best = -1;

    for (int i = 0; i < static_cast<int>(body.m_edges.size()); ++i) {
        if (body.m_edges[i].curve_3d_index < 0)
            continue;

        if (best < 0 || body.m_edges[i].tolerance > body.m_edges[best].tolerance)
            best = i;
    }

    return best;
}

/// Name the vertex and the edge of the largest tolerance of an accepted result in the report.
void name_loosest(
    const BRep& a,
    const BRep& b,
    const BRep& result,
    double fuzzy,
    Report* report
) {

    if (!report)
        return;

    report->loosest_vertex = {};
    report->loosest_edge = {};

    if (!report->failure.empty())
        return;

    const int vertex = loosest_vertex_of(result);
    const int edge = loosest_edge_of(result);

    if (vertex >= 0) {
        const BRepVertex& v = result.m_vertices[vertex];
        report->loosest_vertex = measured(
            a,
            b,
            vertex,
            v.point,
            v.tolerance,
            fuzzy
        );
    }

    if (edge >= 0) {
        const BRepEdge& e = result.m_edges[edge];
        const Curve& curve = result.m_curves_3d[e.curve_3d_index];
        const Point middle = curve.point_at(0.5 * (e.range[0] + e.range[1]));
        report->loosest_edge = measured(
            a,
            b,
            edge,
            middle,
            e.tolerance,
            fuzzy
        );
    }
}

/// Combine two solids enlarged by a power of two and shrink the result back to their size.
BRep apply_enlarged(
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy,
    double factor,
    Report* report
) {
    const Point origin(0.0, 0.0, 0.0);
    const BRep large_a = a.transformed(Xform::scale_uniform(origin, factor));
    const BRep large_b = b.transformed(Xform::scale_uniform(origin, factor));
    BRep result = apply_from(
        Origins{},
        large_a,
        large_b,
        operation,
        fuzzy * factor,
        report
    );
    result.transform(Xform::scale_uniform(origin, 1.0 / factor));

    if (report) {
        report->log.insert(
            report->log.begin(),
            "combined " + std::to_string(std::llround(factor)) + " times enlarged"
        );
    }

    return result;
}

}

BRep apply(
    const BRep& a,
    const BRep& b,
    Operation operation,
    double fuzzy,
    Report* report
) {

    // Every fixed length of the boolean, 1e-7 and those made from it, is sized for a fuzzy value of
    // 1e-7. A caller who passes less states that the operands are that much smaller, so they are
    // enlarged to that size, combined there, and the result is shrunk again. A power of two changes
    // no digit of a coordinate.
    const double factor = enlargement(a, b, fuzzy);
    BRep result;

    if (factor == 1.0) {
        result = apply_from(
            Origins{},
            a,
            b,
            operation,
            fuzzy,
            report
        );
    } else {
        result = apply_enlarged(
            a,
            b,
            operation,
            fuzzy,
            factor,
            report
        );
    }

    name_loosest(
        a,
        b,
        result,
        fuzzy,
        report
    );

    return result;
}

}
