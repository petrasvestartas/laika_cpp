#include "bop.h"
#include "bop_builder_face.h"
#include "bop_builder_solid.h"
#include "bop_ds.h"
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
#include <tuple>

namespace laika_cpp::bop {
namespace {

bool occupied(bool a, bool b, Operation operation) {
    switch (operation) {
        case Operation::Intersection: return a && b;
        case Operation::Union: return a || b;
        case Operation::Difference: return a && !b;
        case Operation::ReverseDifference: return b && !a;
        case Operation::Xor: return a != b;
    }
    return false;
}

/// The loosest of the operands' vertices, their edges and the fuzzy value
double operand_tolerance(const DS& ds) {
    double tolerance = std::max(ds.fuzzy, 1e-7);
    for (const Edge& e : ds.edges)
        tolerance = std::max(tolerance, e.tolerance);
    for (const BRep* o : ds.operands)
        for (const BRepVertex& v : o->m_vertices)
            tolerance = std::max(tolerance, v.tolerance);
    return tolerance;
}

/// A split face: loops of uses of its DS face, its state against the other operand (1 in, -1 out, 0 on) and its same-domain twin
struct Piece {
    int face = -1;
    std::vector<std::vector<int>> loops;
    std::vector<int> internals;
    std::vector<int> images;
    int state = -1;
    int twin = -1;
    int side = 0; // where it lies off a piece with the same bounds on one side only: inside (1) or outside (-1) the other operand
    Point uv, point;
    bool has_point = false;
    mutable std::optional<Region> region;
};

/// Places of a face and how far another face lies from it at each.
struct Gaps {
    std::vector<Point> points; // Places of the face that lie over the other.
    std::vector<Vector> normals; // Unit normals of the other face there.
    std::vector<double> offs; // Signed distances along those normals.
    std::vector<double> areas; // Shares of the face's area the places stand for, one in all.
};

/// What three shifts and three turns about the middle, each moving the face by at most one, lift its places by.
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

/// The most of the gaps that moving one face as a rigid body explains, leaving out motions that slide it along itself.
double rigid_part(const Gaps& gaps) {
    const size_t count = gaps.points.size();
    std::array<std::vector<double>, 6> lifts = rigid_lifts(gaps);
    std::vector<double> fit(count, 0.0);

    for (int step = 0; step < 6; ++step) {
        int best = -1;
        double most = 1e-4;

        for (int m = step; m < 6; ++m) {
            double square = 0.0;

            for (size_t k = 0; k < count; ++k)
                square += gaps.areas[k] * lifts[m][k] * lifts[m][k];

            if (square > most) {
                most = square;
                best = m;
            }
        }

        if (best < 0)
            break;

        std::swap(lifts[step], lifts[best]);
        const std::vector<double>& axis = lifts[step];
        double share = 0.0;

        for (size_t k = 0; k < count; ++k)
            share += gaps.areas[k] * axis[k] * gaps.offs[k] / most;

        for (size_t k = 0; k < count; ++k)
            fit[k] += share * axis[k];

        for (int m = step + 1; m < 6; ++m) {
            double along = 0.0;

            for (size_t k = 0; k < count; ++k)
                along += gaps.areas[k] * axis[k] * lifts[m][k] / most;

            for (size_t k = 0; k < count; ++k)
                lifts[m][k] -= along * axis[k];
        }
    }

    double result = 0.0;

    for (double value : fit)
        result = std::max(result, std::abs(value));

    return result;
}

struct Builder {
    const DS& ds;
    Report& report;
    std::vector<std::vector<EdgeUse>> uses;
    std::vector<Piece> pieces;
    BRep result;
    std::map<int, int> vertex_image, edge_image;
    std::map<std::pair<int, int>, int> surface_image;
    std::vector<int> surface_operand; // of each surface of the result
    std::map<std::pair<int, int>, std::array<std::vector<Span>, 2>> slots;
    std::map<const Curve*, int> curve_image, pcurve_image; // shared curves of the operands and sections -> result pools // (result edge, result surface) -> pcurves of forward and reversed uses

    Builder(const DS& source, Report& out) : ds(source), report(out) {}

    int image(int b) const { return ds.image(b); }

    /// Whether block b runs the same way as block r of its family
    bool along(int b, int r) const {
        const PaveBlock &x = ds.blocks[b], &y = ds.blocks[r];
        if (x.first.vertex != x.last.vertex)
            return x.first.vertex == y.first.vertex;
        const Point p = ds.block_point(x, 0.25);
        return p.distance(ds.block_point(y, 0.25)) <= p.distance(ds.block_point(y, 0.75));
    }

    EdgeUse use_of(int b, bool backwards, Span pcurve, bool internal, const Face& f) const {
        const PaveBlock& block = ds.blocks[b];
        const int r = image(b);
        // The tolerance of its vertices in u and in v, where the surface runs fastest of its ends and the middle of the face: a pole stretches no parameter.
        std::array<double, 2> gap{};
        for (const Point& uv : {pcurve.at(0.0), pcurve.at(1.0), Point(0.5 * (f.region.lo[0] + f.region.hi[0]), 0.5 * (f.region.lo[1] + f.region.hi[1]), 0)}) {
            const std::vector<Vector> d = ds.surface_of(f).evaluate(uv[0], uv[1], 1);
            for (int k = 0; k < 2; ++k)
                gap[k] = std::max(gap[k], d[2 - k].magnitude());
        }
        for (double& g : gap)
            g = 2.0 * std::max(ds.vertices[block.first.vertex].tolerance, ds.vertices[block.last.vertex].tolerance) / std::max(g, 1e-300);
        return {r, backwards ? block.last.vertex : block.first.vertex, backwards ? block.first.vertex : block.last.vertex,
            std::move(pcurve), backwards == along(b, r), internal, gap};
    }

    bool face_remains_intact(const Face& f, const std::vector<EdgeUse>& list, const std::vector<int>& source, size_t boundary) const {
        if (list.size() != boundary)
            return false;
        const BRep& brep = ds.brep(f.operand);
        bool changed = false;
        for (size_t i = 0; i < boundary && !changed; ++i) {
            const PaveBlock& b = ds.blocks[source[i]];
            changed = std::count_if(list.begin(), list.begin() + static_cast<std::ptrdiff_t>(boundary), [&](const EdgeUse& u) { return u.image == list[i].image; }) > 1;
            if (changed || b.edge < 0 || ds.edges[b.edge].degenerated)
                continue;
            const Edge& e = ds.edges[b.edge];
            const int v0 = ds.vertex_offset[e.operand] + brep.m_edges[e.local].start_vertex, v1 = ds.vertex_offset[e.operand] + brep.m_edges[e.local].end_vertex;
            changed = e.blocks.size() > 1 || b.common >= 0 || ds.real(v0) != v0 || ds.real(v1) != v1 || ds.block_key(b) != std::minmax({v0, v1});
        }
        if (!changed)
            return true;
        std::map<int, std::vector<int>> incident;
        for (size_t i = 0; i < boundary; ++i) {
            if (ds.degenerated(ds.blocks[list[i].image]))
                continue;
            for (int v : {list[i].start, list[i].end}) {
                std::vector<int>& edges = incident[ds.real(v)];
                if (std::find(edges.begin(), edges.end(), list[i].image) == edges.end())
                    edges.push_back(list[i].image);
                if (edges.size() > 2)
                    return false;
            }
        }
        return true;
    }

    /// FillImagesFaces: each face of both operands cut by its In and Sc edges
    void split_faces() {
        uses.resize(ds.faces.size());
        for (size_t id = 0; id < ds.faces.size(); ++id) {
            const Face& f = ds.faces[id];
            if (f.edges.empty())
                continue;
            const BRep& brep = ds.brep(f.operand);
            std::vector<EdgeUse>& list = uses[id];
            std::vector<std::vector<int>> wires;
            std::vector<int> source;
            std::vector<std::pair<int, Span>> prior_internals;
            for (const BRepRef& wire : brep.m_faces[f.local].wires) {
                std::vector<int> loop;
                for (const BRepRef& use : brep.wire_edges(wire)) {
                    if (use.orientation == BRepOrientation::External)
                        continue;
                    const Edge& e = ds.edges[ds.edge_offset[f.operand] + use.index];
                    if (use.orientation == BRepOrientation::Internal) {
                        if (!pcurve_span(brep, use.index, f.local, BRepOrientation::Forward).curve)
                            continue;
                        for (int b : e.blocks)
                            prior_internals.push_back({b, ds.edge_pcurve(e, f.local, BRepOrientation::Forward, ds.blocks[b].first.t, ds.blocks[b].last.t)});
                        continue;
                    }
                    if (!pcurve_span(brep, use.index, f.local, use.orientation).curve) {
                        report.log.push_back("edge without pcurve on its face");
                        continue;
                    }
                    const bool back = use.orientation == BRepOrientation::Reversed;
                    std::vector<int> blocks = e.blocks;
                    if (back)
                        std::reverse(blocks.begin(), blocks.end());
                    for (int b : blocks) {
                        const PaveBlock& block = ds.blocks[b];
                        loop.push_back(static_cast<int>(list.size()));
                        list.push_back(use_of(b, back, ds.edge_pcurve(e, f.local, use.orientation, back ? block.last.t : block.first.t, back ? block.first.t : block.last.t), false, f));
                        source.push_back(b);
                    }
                }
                if (!loop.empty())
                    wires.push_back(std::move(loop));
            }
            // The boundary in the turn its region has it in: each edge from where the one before it ends, a hole beside its outer loop.
            if (f.region.whole && (f.region.period[0] > 0.0 || f.region.period[1] > 0.0)) {
                Piece bounds;
                bounds.face = static_cast<int>(id);
                bounds.loops = wires;
                const Layout l = layout(bounds);
                for (size_t w = 0; w < wires.size(); ++w)
                    for (size_t k = 0; k < wires[w].size(); ++k)
                        for (int d = 0; d < 2; ++d)
                            list[wires[w][k]].pcurve.shift[d] += l.turns[w][k][d];
            }
            // Two edges of the face that became one edge, run one each way, bound nothing between them: both uses go and the loops are built anew.
            std::vector<bool> gone(list.size(), false);
            for (size_t i = 0; i < list.size(); ++i)
                for (size_t j = i + 1; j < list.size() && !gone[i]; ++j)
                    if (!gone[j] && list[i].image == list[j].image && list[i].reversed != list[j].reversed && ds.blocks[source[i]].edge != ds.blocks[source[j]].edge)
                        gone[i] = gone[j] = true;
            const bool pinched = std::find(gone.begin(), gone.end(), true) != gone.end();
            for (size_t i = list.size(); i-- > 0 && pinched;)
                if (gone[i])
                    list.erase(list.begin() + i);
            const size_t boundary = list.size();
            for (const auto& [b, pcurve] : prior_internals) {
                list.push_back(use_of(b, false, pcurve, true, f));
                list.push_back(use_of(b, true, pcurve.reversed(), true, f));
            }
            for (const std::vector<int>* blocks : {&f.in_blocks, &f.sc_blocks})
                for (int b : *blocks) {
                    if (ds.micro(ds.blocks[b]))
                        continue;
                    const Span& pcurve = ds.pcurves.at({b, static_cast<int>(id)});
                    list.push_back(use_of(b, false, pcurve, true, f));
                    list.push_back(use_of(b, true, pcurve.reversed(), true, f));
                }
            std::vector<std::vector<std::vector<int>>> faces;
            if (!pinched && face_remains_intact(f, list, source, boundary))
                faces.push_back(wires);
            else {
                const size_t noted = report.log.size();
                faces = build_faces(list, f.region, report.log);
                for (size_t k = noted; k < report.log.size(); ++k)
                    report.log[k] += std::string(" (face ") + "AB"[f.operand] + std::to_string(f.local) + ")";
            }
            const size_t made = pieces.size();
            for (auto& loops : faces) {
                Piece piece;
                piece.face = static_cast<int>(id);
                piece.loops = std::move(loops);
                // The edges that tell a piece from another (BOPTools_Set): not the degenerated ones, which each face has of its own.
                for (const auto& loop : piece.loops)
                    for (int k : loop)
                        if (!ds.degenerated(ds.blocks[list[k].image]))
                            piece.images.push_back(list[k].image);
                std::sort(piece.images.begin(), piece.images.end());
                piece.images.erase(std::unique(piece.images.begin(), piece.images.end()), piece.images.end());
                pieces.push_back(std::move(piece));
            }
            // An In or Sc edge that cuts nothing off, a slit, is an edge of the piece it lies in all the same (PerformInternalShapes): it tells the piece from another.
            for (size_t i = boundary; i < list.size(); i += 2) {
                const auto holds = [&](const Piece& piece) { return std::binary_search(piece.images.begin(), piece.images.end(), list[i].image); };
                if (std::any_of(pieces.begin() + made, pieces.end(), holds))
                    continue;
                for (size_t k = made; k < pieces.size(); ++k)
                    if (inside_piece(pieces[k], list[i].pcurve.at(0.5))) {
                        pieces[k].images.insert(std::upper_bound(pieces[k].images.begin(), pieces[k].images.end(), list[i].image), list[i].image);
                        pieces[k].internals.push_back(static_cast<int>(i));
                        break;
                    }
            }
        }
    }

    /// The loops of a piece as polygons, where each arrives and which periodic direction it runs around. On an analytic surface every loop is in one piece, its uses moved by whole periods (turns), and the holes of a piece that closes lie in the turn of its outer loop.
    struct Layout {
        std::vector<std::vector<xyz>> polygons;
        std::vector<std::vector<Region::Arc>> pieces;
        std::vector<xyz> ends;
        std::vector<int> winds;
        std::vector<std::vector<std::array<double, 2>>> turns;
        bool band = false;
    };

    Layout layout(const Piece& piece) const {
        const Region& whole = ds.faces[piece.face].region;
        Layout l;
        for (const auto& loop : piece.loops) {
            l.ends.emplace_back();
            l.turns.emplace_back();
            l.pieces.emplace_back();
            l.polygons.push_back(loop.empty() ? std::vector<xyz>{} : loop_polygon(uses[piece.face], loop, whole.whole ? whole.period : std::array<double, 2>{0.0, 0.0}, &l.ends.back(), &l.turns.back(), &l.pieces.back()));
            l.winds.push_back(loop.empty() ? -1 : whole.winding(l.polygons.back().front(), l.ends.back()));
            l.band = l.band || l.winds.back() >= 0;
        }
        for (size_t k = 1; k < l.polygons.size() && whole.whole && !l.band && !l.polygons[0].empty() && !l.polygons[k].empty(); ++k) {
            const std::array<double, 2> move = join_turn(l.polygons[0], whole.period, l.polygons[k], l.pieces[k]);
            for (int d = 0; d < 2; ++d) {
                for (std::array<double, 2>& turn : l.turns[k])
                    turn[d] += move[d];
                l.ends[k][d] += move[d];
            }
        }
        return l;
    }

    /// A piece as a region of its face's parameters
    const Region& region_of(const Piece& piece) const {
        if (piece.region)
            return *piece.region;
        const Face& f = ds.faces[piece.face];
        Region region;
        region.eps = f.region.eps;
        // On an analytic surface a piece is laid out in any turn: a point of the surface is looked for in each.
        if (f.region.whole)
            region.period = f.region.period, region.whole = true;
        Layout l = layout(piece);
        for (size_t k = 0; k < l.polygons.size(); ++k) {
            if (l.polygons[k].empty())
                continue;
            if (l.winds[k] >= 0)
                region.period = f.region.period;
            region.add_loop(std::move(l.polygons[k]), l.winds[k], std::move(l.pieces[k]));
        }
        return piece.region.emplace(std::move(region));
    }

    bool inside_piece(const Piece& piece, Point uv) const {
        const Face& f = ds.faces[piece.face];
        const Region& region = region_of(piece);
        for (int d = 0; d < 2 && f.region.whole && !region.loops.empty(); ++d)
            if (f.region.period[d] > 0.0 && region.period[d] == 0.0)
                uv[d] += std::round((0.5 * (region.lo[d] + region.hi[d]) - uv[d]) / f.region.period[d]) * f.region.period[d];
        return region.state(uv) == 1;
    }

    bool sample(Piece& piece) {
        if (piece.has_point)
            return true;
        if (!region_of(piece).interior(piece.uv))
            return false;
        piece.point = ds.surface_of(ds.faces[piece.face]).point_at(piece.uv[0], piece.uv[1]);
        piece.has_point = true;
        return true;
    }

    /// Points of a piece spread over it
    std::vector<Point> places(const Piece& piece) const {
        std::vector<Point> points;
        Point uv;
        region_of(piece).interior(uv, &points);
        for (Point& p : points)
            p = ds.surface_of(ds.faces[piece.face]).point_at(p[0], p[1]);
        return points;
    }

    bool parted = false; // two faces with the same bounds meet at a point and lie apart at others

    /// Whether a piece lies off a face of the other operand, over that face, on both sides by more than their tolerances, the fuzzy value and 1e-6: the two cross, whether or not a section was drawn
    bool crosses(const Piece& piece, int other) const {
        const Face &fa = ds.faces[piece.face], &fb = ds.faces[other];
        const Surface& sb = ds.surface_of(fb);
        const double tight = fa.tolerance + fb.tolerance + std::max(ds.fuzzy, 1e-7) + 1e-6;
        bool above = false, below = false;
        for (const Point& p : places(piece)) {
            const auto [u, v] = sb.closest_parameters(p);
            if (fb.region.state(Point(u, v, 0)) < 0)
                continue;
            const double off = (p - sb.point_at(u, v)).dot(sb.normal_at(u, v).normalized());
            above = above || off > tight;
            below = below || off < -tight;
        }
        return above && below;
    }

    Vector normal(const Piece& piece, const Point& p) const {
        const Face& f = ds.faces[piece.face];
        const Surface& s = ds.surface_of(f);
        const auto [u, v] = s.closest_parameters(p);
        Vector n = s.normal_at(u, v);
        if (ds.brep(f.operand).face_orientation(f.local) == BRepOrientation::Reversed)
            n *= -1.0;
        return n;
    }

    /// FillSameDomainFaces: pieces of faces on one surface bounded by the same edge images; of any two faces, where both are planes or a point inside one lies on the other (AreFacesSameDomain)
    void same_domain() {
        for (const auto& [fa, fb] : ds.same_domain_pairs())
            for (Piece& a : pieces)
                if (a.face == fa && a.twin < 0)
                    for (size_t k = 0; k < pieces.size(); ++k)
                        if (pieces[k].face == fb && pieces[k].twin < 0 && pieces[k].images == a.images) {
                            if (sample(a)) {
                                const auto [u, v] = ds.surface_of(ds.faces[fb]).closest_parameters(a.point);
                                if (region_of(pieces[k]).state(Point(u, v, 0)) < 0)
                                    continue;
                            }
                            a.twin = static_cast<int>(k);
                            pieces[k].twin = static_cast<int>(&a - pieces.data());
                            a.state = pieces[k].state = 0;
                            break;
                        }
        std::map<std::vector<int>, std::vector<int>> by_images;
        for (size_t k = 0; k < pieces.size(); ++k)
            if (pieces[k].twin < 0 && !pieces[k].images.empty())
                by_images[pieces[k].images].push_back(static_cast<int>(k));
        for (const auto& [unused, list] : by_images)
            for (size_t i = 0; i < list.size(); ++i)
                for (size_t j = i + 1; j < list.size(); ++j) {
                    Piece &a = pieces[list[i]], &b = pieces[list[j]];
                    const Face &fa = ds.faces[a.face], &fb = ds.faces[b.face];
                    if (a.twin >= 0 || b.twin >= 0 || fa.operand == fb.operand)
                        continue;
                    const Surface& sb = ds.surface_of(fb);
                    if (ds.surface_of(fa).kind() != Surface::Kind::Plane || sb.kind() != Surface::Kind::Plane) {
                        if (!sample(a))
                            continue;
                        // The faces as far off their surfaces as their edges are (the edge tolerances AreFacesSameDomain adds); a section of the two tells how well they were intersected, no more.
                        double held = 0.0;
                        for (int image : a.images)
                            if (const PaveBlock& block = ds.blocks[image]; block.curve < 0 || ds.curves[block.curve].face_a != a.face || ds.curves[block.curve].face_b != b.face)
                                held = std::max(held, ds.block_tolerance(block));
                        const double reach = std::max(fa.tolerance, held) + std::max(fb.tolerance, held) + std::max(ds.fuzzy, 1e-7);
                        const auto [u, v] = sb.closest_parameters(a.point);
                        if (sb.point_at(u, v).distance(a.point) > reach || region_of(b).state(Point(u, v, 0)) < 0)
                            continue;
                        // Faces that cross between their bounds, and no section was found, may meet right at the point.
                        const std::vector<Point> spread = places(a);
                        if (std::any_of(spread.begin(), spread.end(), [&](const Point& p) { return sb.distance(p) > reach; })) {
                            parted = true;
                            continue;
                        }
                    }
                    if (const int part = apart(a, b)) {
                        parted = parted || part > 1;
                        continue;
                    }
                    a.twin = list[j];
                    b.twin = list[i];
                    a.state = b.state = 0;
                }
    }

    /// The gaps between a face and another over the places where both lie, on an even grid of its parameters.
    Gaps gaps_between(const Face& face, const Face& other) const {

        constexpr int n = 24;
        const Surface& s = ds.surface_of(face);
        const Surface& t = ds.surface_of(other);
        const Region& region = face.region;
        Gaps result;
        double whole = 0.0;

        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                const double u = std::lerp(region.lo[0], region.hi[0], (i + 0.5) / n);
                const double v = std::lerp(region.lo[1], region.hi[1], (j + 0.5) / n);
                if (region.state(Point(u, v, 0)) != 1)
                    continue;

                const Point p = s.point_at(u, v);
                const std::pair<double, double> uv = t.closest_parameters(p);

                if (other.region.state(Point(uv.first, uv.second, 0)) < 0)
                    continue;

                const Vector normal = t.normal_at(uv.first, uv.second).normalized();
                const std::vector<Vector> slopes = s.evaluate(u, v, 1);
                result.points.push_back(p);
                result.normals.push_back(normal);
                result.offs.push_back((p - t.point_at(uv.first, uv.second)).dot(normal));
                result.areas.push_back(slopes[1].cross(slopes[2]).magnitude());
                whole += result.areas.back();
            }

        if (!(whole > 0.0))
            return Gaps();

        for (double& area : result.areas)
            area /= whole;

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
                const BRepEdge& edge = ds.brep(face.operand).m_edges[ds.edges[block.edge].local];
                result = std::max(result, edge.tolerance);
            }

        return result;
    }

    /// Whether the faces of two pieces with the same bounds cross in ripples alone: nowhere further apart than either operand holds those bounds, and by no more than a tolerance through a shift or a turn.
    bool ripples(const Piece& a, const Piece& b, double tight) const {

        const Face& fa = ds.faces[a.face];
        const Face& fb = ds.faces[b.face];
        const double held = std::min(given(a, fa), given(b, fb));
        const Gaps gaps = gaps_between(fa, fb);
        if (gaps.points.size() < 64)
            return false;

        for (double off : gaps.offs)
            if (!(std::abs(off) <= held))
                return false;

        return rigid_part(gaps) <= tight;
    }

    /// Whether pieces with the same bounds lie apart as faces of one surface do not (what their edges grew to holds the edges together, not the faces): 1 where one lies off the other on one side only by more than their faces' own tolerances, the fuzzy value and 1e-6, and each takes the side of the other's face where it lies; 2 where they cross each other by more than that, unless in ripples alone.
    int apart(Piece& a, Piece& b) {
        if (!sample(a))
            return 0;
        const Face &fa = ds.faces[a.face], &fb = ds.faces[b.face];
        const Surface& sb = ds.surface_of(fb);
        const double tight = fa.tolerance + fb.tolerance + std::max(ds.fuzzy, 1e-7) + 1e-6;
        bool above = false, below = false;
        for (const Point& p : places(a)) {
            const auto [u, v] = sb.closest_parameters(p);
            const double off = (p - sb.point_at(u, v)).dot(sb.normal_at(u, v).normalized());
            above = above || off > tight;
            below = below || off < -tight;
        }
        if (!above && !below)
            return 0;
        if (above && below && ripples(a, b, tight))
            return 0;
        if (above && below)
            return 2;
        const auto outward = [&](const Face& f, const Surface& s, const Point& p) {
            const auto [u, v] = s.closest_parameters(p);
            const double off = (p - s.point_at(u, v)).dot(s.normal_at(u, v).normalized());
            return ds.brep(f.operand).face_orientation(f.local) == BRepOrientation::Reversed ? -off : off;
        };
        a.side = (ds.brep(fb.operand).face_orientation(fb.local) == BRepOrientation::Reversed) == above ? 1 : -1;
        if (sample(b))
            if (const double off = outward(fa, ds.surface_of(fa), b.point); std::abs(off) > tight)
                b.side = off > 0.0 ? -1 : 1;
        return 1;
    }

    /// Per piece the count of shared edges that say inside and outside, those it leaves steeply and those it leaves almost along the other operand; and the sections only one operand's pieces have
    struct EdgeVotes {
        std::vector<std::array<int, 2>> clear, faint;
        std::vector<std::pair<int, std::vector<int>>> lone_sections;
    };

    /// BOPTools_AlgoTools::MinStep3D, GetFaceDir: whether a piece is narrower at an edge than the step into it, and has no direction there
    bool thin(const Piece& piece, const PaveBlock& block, const Vector& inward) const {
        const Face& f = ds.faces[piece.face];
        const double step = std::max(2.0 * (ds.block_tolerance(block) + f.tolerance), 5e-6);
        const auto [u, v] = ds.surface_of(f).closest_parameters(ds.block_point(block, 0.5) + inward * step);
        return !inside_piece(piece, Point(u, v, 0));
    }

    /// BOPTools_AlgoTools::IsInternalFace: at an edge shared with the other operand, a piece is inside it when it leaves the edge below the nearest of that operand's faces there. A wary count passes over the edges where one of the two is thin.
    EdgeVotes edge_states(std::map<int, int>& operands, bool wary) {
        struct Side {
            int piece;
            Vector inward, outward;
        };
        std::map<int, std::vector<Side>> around;
        for (size_t k = 0; k < pieces.size(); ++k) {
            const Piece& piece = pieces[k];
            const Face& f = ds.faces[piece.face];
            const Surface& s = ds.surface_of(f);
            for (const auto& loop : piece.loops)
                for (int i : loop) {
                    const EdgeUse& use = uses[piece.face][i];
                    const PaveBlock& block = ds.blocks[use.image];
                    if (operands[use.image] != 3 || ds.degenerated(block))
                        continue;
                    const Curve& c = ds.block_curve(block);
                    const double t = 0.5 * (block.first.t + block.last.t);
                    const Point p = c.point_at(t);
                    Point uv = use.pcurve.at(0.5);
                    if (s.point_at(uv[0], uv[1]).distance(p) > 1e-3 * c.point_at(block.first.t).distance(c.point_at(block.last.t))) {
                        const auto [u, v] = s.closest_parameters(p);
                        uv = Point(u, v, 0);
                    }
                    Vector along = c.tangent_at(t), normal = s.normal_at(uv[0], uv[1]);
                    along.normalize_self();
                    normal.normalize_self();
                    if (use.reversed)
                        along *= -1.0;
                    Vector inward = normal.cross(along);
                    inward.normalize_self();
                    around[use.image].push_back({static_cast<int>(k), inward, ds.brep(f.operand).face_orientation(f.local) == BRepOrientation::Reversed ? normal * -1.0 : normal});
                }
        }
        // A piece that leaves a shared edge almost along the other operand's face there is told by the edges it leaves steeply, where it has any; shallow edges that disagree tell nothing.
        const std::vector<std::array<int, 2>> none(pieces.size(), {0, 0});
        EdgeVotes votes{none, none, {}};
        for (const auto& [image, sides] : around) {
            std::vector<int> lone_pieces;
            for (const Side& p : sides) {
                if (pieces[p.piece].twin >= 0)
                    continue;
                const Side* nearest = nullptr;
                for (const Side& q : sides)
                    if (ds.faces[pieces[q.piece].face].operand != ds.faces[pieces[p.piece].face].operand && (!nearest || p.inward.dot(q.inward) > p.inward.dot(nearest->inward)))
                        nearest = &q;
                // A piece off one with the same bounds on one side only is told by that side, not by how the two leave edges they hold only within the edges' tolerances.
                if (nearest && pieces[p.piece].side != 0 && pieces[nearest->piece].images == pieces[p.piece].images)
                    continue;
                // A wall without thickness, or a cusp, leaves the edge as two faces that say the opposite: it tells nothing.
                const bool doubled = nearest && std::any_of(sides.begin(), sides.end(), [&](const Side& q) {
                    return ds.faces[pieces[q.piece].face].operand != ds.faces[pieces[p.piece].face].operand && q.inward.dot(nearest->inward) > 1.0 - 1e-9 && q.outward.dot(nearest->outward) < 0.0;
                });
                const bool told = nearest && !doubled && !(wary && (thin(pieces[p.piece], ds.blocks[image], p.inward) || thin(pieces[nearest->piece], ds.blocks[image], nearest->inward)));
                const double height = told ? p.inward.dot(nearest->outward) : 0.0;
                if (!nearest && ds.blocks[image].edge < 0)
                    lone_pieces.push_back(p.piece);
                if (std::abs(height) > 1e-3)
                    ++(std::abs(height) > 0.1 ? votes.clear : votes.faint)[p.piece][height < 0.0 ? 0 : 1];
            }
            if (!lone_pieces.empty())
                votes.lone_sections.push_back({image, std::move(lone_pieces)});
        }
        return votes;
    }

    std::map<int, int> block_operands() const {
        std::map<int, int> operands;
        for (const Face& f : ds.faces) {
            for (int e : f.edges)
                for (int b : ds.edges[e].blocks)
                    operands[image(b)] |= 1 << f.operand;
            for (const std::vector<int>* blocks : {&f.in_blocks, &f.sc_blocks})
                for (int b : *blocks)
                    operands[image(b)] |= 1 << f.operand;
        }
        return operands;
    }

    std::map<int, std::vector<int>> group_unshared_pieces(std::map<int, int>& operands) const {
        std::vector<int> parent(pieces.size());
        std::iota(parent.begin(), parent.end(), 0);
        const auto root = [&](int k) {
            while (parent[k] != k)
                k = parent[k] = parent[parent[k]];
            return k;
        };
        std::map<int, std::vector<int>> by_image;
        for (size_t k = 0; k < pieces.size(); ++k)
            if (pieces[k].twin < 0)
                for (int i : pieces[k].images)
                    if (operands[i] != 3)
                        by_image[i].push_back(static_cast<int>(k));
        for (const auto& [unused, list] : by_image)
            for (int k : list)
                parent[root(k)] = root(list[0]);
        std::map<int, std::vector<int>> groups;
        for (size_t k = 0; k < pieces.size(); ++k)
            if (pieces[k].twin < 0)
                groups[root(static_cast<int>(k))].push_back(static_cast<int>(k));
        return groups;
    }

    bool benign_lone_slit(int img, const std::vector<int>& lp) const {
        if (lp.size() != 2 || lp[0] == lp[1] || std::abs(pieces[lp[0]].state) != 1 || pieces[lp[0]].state != pieces[lp[1]].state || ds.blocks[img].curve < 0)
            return false;
        const PaveBlock& pb = ds.blocks[img];
        const Vertex &va = ds.vertices[ds.real(pb.first.vertex)], &vb = ds.vertices[ds.real(pb.last.vertex)];
        const auto covered = [&](int pk) {
            for (const auto& loop : pieces[pk].loops)
                for (int u : loop) {
                    const PaveBlock& eb = ds.blocks[uses[pieces[pk].face][u].image];
                    for (double s : {0.0, 0.5, 1.0}) {
                        const Point q = ds.block_point(eb, s);
                        if (q.distance(va.point) > va.tolerance + ds.fuzzy && q.distance(vb.point) > vb.tolerance + ds.fuzzy)
                            return false;
                    }
                }
            return true;
        };
        const Section& sc = ds.curves[pb.curve];
        const Point mid = ds.block_point(pb, 0.5);
        const Surface &sa = ds.surface_of(ds.faces[sc.face_a]), &sb = ds.surface_of(ds.faces[sc.face_b]);
        const auto [ua, va_uv] = sa.closest_parameters(mid);
        const auto [ub, vb_uv] = sb.closest_parameters(mid);
        Vector na = sa.normal_at(ua, va_uv), nb = sb.normal_at(ub, vb_uv);
        na.normalize_self();
        nb.normalize_self();
        return std::abs(na.dot(nb)) > 1.0 - 1e-4 || covered(lp[0]) || covered(lp[1]);
    }

    /// BOPTools_AlgoTools::ComputeState for blocks of pieces joined across edges the other operand does not touch
    void classify() {
        std::map<int, int> operands = block_operands();
        const std::map<int, std::vector<int>> groups = group_unshared_pieces(operands);
        EdgeVotes told = edge_states(operands, false);
        const auto divided = [&](const auto& group) {
            const auto says = [&](int side) { return std::any_of(group.second.begin(), group.second.end(), [&](int k) { return told.clear[k][side] > 0; }); };
            return says(0) && says(1);
        };
        if (std::any_of(groups.begin(), groups.end(), divided)) {
            const EdgeVotes wary = edge_states(operands, true);
            for (const auto& group : groups)
                if (divided(group))
                    for (int k : group.second)
                        told.clear[k] = wary.clear[k], told.faint[k] = wary.faint[k];
        }
        const auto& [votes, faint_votes, lone_sections] = told;
        std::array<Box, 2> op_box;
        for (const Face& f : ds.faces)
            for (int d = 0; d < 3; ++d) {
                op_box[f.operand].lo[d] = std::min(op_box[f.operand].lo[d], f.box.lo[d]);
                op_box[f.operand].hi[d] = std::max(op_box[f.operand].hi[d], f.box.hi[d]);
            }
        std::array<std::unique_ptr<brep_classify::Solid>, 2> solids;
        std::array<bool, 2> tried_solid{};
        std::array<std::vector<std::array<Point, 3>>, 2> triangles;
        std::array<bool, 2> meshed{};
        const double solid_tol = operand_tolerance(ds);
        const auto get_solid = [&](int o) -> const brep_classify::Solid* {
            if (!tried_solid[o]) {
                tried_solid[o] = true;
                try {
                    solids[o] = std::make_unique<brep_classify::Solid>(ds.brep(o), solid_tol, true);
                } catch (const std::exception& error) {
                    report.log.push_back(std::string("classifier: ") + error.what());
                }
            }
            return solids[o].get();
        };
        // A point asked again, as the middle of an edge between two pieces is, takes the answer it had.
        std::map<std::array<std::uint64_t, 5>, brep_classify::State> asked;
        const auto state_at = [&](const brep_classify::Solid& classifier, int other, const Point& p, double tolerance) {
            const std::array<std::uint64_t, 5> key{static_cast<std::uint64_t>(other), std::bit_cast<std::uint64_t>(p[0]), std::bit_cast<std::uint64_t>(p[1]), std::bit_cast<std::uint64_t>(p[2]), std::bit_cast<std::uint64_t>(tolerance)};
            if (const auto found = asked.find(key); found != asked.end())
                return found->second;
            return asked[key] = brep_classify::point(classifier, p, tolerance);
        };
        for (const auto& [unused, group] : groups) {
            const int other = 1 - ds.faces[pieces[group[0]].face].operand;
            int state = 2, first = -1, in = 0, out = 0;
            bool on = false;
            for (int k : group) {
                in += votes[k][0];
                out += votes[k][1];
            }
            if ((in > 0) != (out > 0))
                state = in > 0 ? 1 : -1;
            for (int k : group)
                if (state == 2 && pieces[k].side != 0)
                    state = pieces[k].side;
            for (size_t i = 0; i < group.size() && i < 4 && state == 2; ++i) {
                Piece& piece = pieces[group[i]];
                if (!sample(piece))
                    continue;
                if (first < 0)
                    first = group[i];
                const double tolerance = std::max(ds.faces[piece.face].tolerance, 1e-7) + ds.fuzzy;
                Box probe;
                probe.add(piece.point);
                if (!op_box[other].overlaps(probe, tolerance)) {
                    state = -1;
                    break;
                }
                const brep_classify::Solid* classifier = get_solid(other);
                if (!classifier)
                    break;
                try {
                    std::vector<Point> points{piece.point};
                    for (size_t k = 0; k < points.size() && state == 2; ++k) {
                        const brep_classify::State s = state_at(*classifier, other, points[k], tolerance);
                        state = s == brep_classify::State::Inside ? 1 : s == brep_classify::State::Outside ? -1 : 2;
                        on = on || s == brep_classify::State::Boundary;
                        if (k == 0 && state == 2)
                            for (const Point& p : places(piece))
                                points.push_back(p);
                    }
                } catch (const std::exception& error) {
                    report.log.push_back(std::string("classify: ") + error.what());
                }
            }
            if (state == 2 && first >= 0) {
                try {
                    if (!meshed[other]) {
                        meshed[other] = true;
                        triangles[other] = winding_triangles(ds.brep(other));
                    }
                } catch (const std::exception& error) {
                    report.log.push_back(std::string("winding number: ") + error.what());
                }
                if (!triangles[other].empty()) {
                    const double turns = std::abs(winding(triangles[other], pieces[first].point));
                    state = turns > 0.5 ? 1 : -1;
                    report.log.push_back(on || std::abs(turns - 0.5) < 0.25 ? "classification undecided: a piece lies on the other operand where it was sampled" : "classified by winding number");
                } else
                    report.log.push_back("classification undecided: the other operand has no mesh to count turns in");
            }
            if (state == 2 && !on) {
                int faint_in = 0, faint_out = 0;
                for (int k : group) {
                    faint_in += faint_votes[k][0];
                    faint_out += faint_votes[k][1];
                }
                if ((faint_in > 0) != (faint_out > 0))
                    state = faint_in > 0 ? 1 : -1;
                else if (faint_in > 0 && faint_out > 0) {
                    in += faint_in;
                    out += faint_out;
                }
            }
            if (state == 2)
                report.log.push_back("classification undecided: a piece without an interior point");
            if (in > 0 && out > 0)
                report.log.push_back("classification conflict: a block of pieces is inside at " + std::to_string(in) + " shared edges and outside at " + std::to_string(out));
            else if (in + out > 0 && (in > 0) != (state == 1)) {
                report.log.push_back("classified at shared edges against the point classifier");
                state = in > 0 ? 1 : -1;
            }
            for (int k : group)
                pieces[k].state = in > 0 && out > 0 && votes[k][0] != votes[k][1] ? (votes[k][0] > votes[k][1] ? 1 : -1) : state == 1 ? 1 : -1;
        }
        const std::vector<std::vector<int>> unsectioned = ds.unsectioned_faces();
        const auto uncut_across = [&](const Piece& piece) {
            const std::vector<int>& paired = unsectioned[piece.face];
            return std::any_of(paired.begin(), paired.end(), [&](int other) { return crosses(piece, other); });
        };
        bool crossed = false;
        const auto torn = [&](const Piece& piece) { return std::any_of(piece.internals.begin(), piece.internals.end(), [&](int i) { return ds.blocks[uses[piece.face][i].image].curve >= 0; }); };
        const bool every = parted || std::any_of(ds.log.begin(), ds.log.end(), [](const std::string& line) { return line.rfind("FF incomplete:", 0) == 0; }) || std::any_of(pieces.begin(), pieces.end(), torn);
        for (Piece& piece : pieces) {
            const brep_classify::Solid* classifier = piece.twin < 0 && !crossed && (every || uncut_across(piece)) ? get_solid(1 - ds.faces[piece.face].operand) : nullptr;
            if (!classifier)
                continue;
            const auto ask = [&](const Point& p, double tolerance) {
                crossed = crossed || state_at(*classifier, 1 - ds.faces[piece.face].operand, p, std::max(tolerance, 1e-7) + ds.fuzzy) == (piece.state == 1 ? brep_classify::State::Outside : brep_classify::State::Inside);
            };
            try {
                for (const Point& p : places(piece))
                    ask(p, ds.faces[piece.face].tolerance);
                for (int i : piece.images)
                    if (operands[i] != 3)
                        ask(ds.block_point(ds.blocks[i], 0.5), ds.block_tolerance(ds.blocks[i]));
            } catch (const std::exception& error) {
                report.log.push_back(std::string("classify: ") + error.what());
            }
        }
        if (crossed)
            report.log.push_back("classification conflict: a piece lies on both sides of the other operand");
        if (std::any_of(lone_sections.begin(), lone_sections.end(), [&](const auto& ls) { return !benign_lone_slit(ls.first, ls.second); }))
            report.log.push_back("classification undecided: a section splits the faces of one operand only");
    }

    /// Where two faces cross and neither is cut: half the square of how far each stretch of a section inside both its faces, no edge of theirs, gets from them all
    double uncut() const {
        double area = 0.0;
        for (size_t k = 0; k < ds.curves.size(); ++k) {
            const Section& c = ds.curves[k];
            std::vector<double> stops{c.world->domain().first};
            for (const Pave& p : c.paves)
                stops.push_back(p.t);
            stops.push_back(c.world->domain().second);
            for (size_t i = 0; i + 1 < stops.size(); ++i) {
                const double t = 0.5 * (stops[i] + stops[i + 1]);
                const auto made = [&](const EdgeUse& u) {
                    const PaveBlock& block = ds.blocks[u.image];
                    return block.curve == static_cast<int>(k) && (block.first.t <= t) != (block.last.t <= t);
                };
                const Point a = c.pcurve_a->point_at(t), b = c.pcurve_b->point_at(t);
                if (std::any_of(uses[c.face_a].begin(), uses[c.face_a].end(), made) || ds.faces[c.face_a].region.state(a) != 1 || ds.faces[c.face_b].region.state(b) != 1
                    || std::abs(ds.surface_of(ds.faces[c.face_a]).normal_at(a[0], a[1]).normalized().dot(ds.surface_of(ds.faces[c.face_b]).normal_at(b[0], b[1]).normalized())) > 1.0 - 1e-4)
                    continue;
                double off = 0.0;
                for (double step : {0.25, 0.5, 0.75}) {
                    const Point p = c.world->point_at(stops[i] + step * (stops[i + 1] - stops[i]));
                    double nearest = 1e300;
                    for (int f : {c.face_a, c.face_b})
                        for (const EdgeUse& u : uses[f])
                            nearest = std::min(nearest, ds.off_block(ds.blocks[u.image], p, nearest));
                    off = std::max(off, nearest);
                }
                area += 0.5 * off * off;
            }
        }
        return area;
    }

    /// The longest part of an operand's edge that no block of it holds: it became a vertex
    double vanished() const {
        double longest = 0.0;
        for (const Edge& e : ds.edges) {
            double from = e.t0;
            const auto part = [&](double to) { longest = std::max(longest, ds.curve_of(e).point_at(from).distance(ds.curve_of(e).point_at(to))); };
            for (size_t k = 0; !e.degenerated && k <= e.blocks.size(); ++k) {
                part(k < e.blocks.size() ? ds.blocks[e.blocks[k]].first.t : e.t1);
                from = k < e.blocks.size() ? ds.blocks[e.blocks[k]].last.t : e.t1;
            }
        }
        return longest;
    }

    int emit_vertex(int v) {
        const auto found = vertex_image.find(v);
        if (found != vertex_image.end())
            return found->second;
        return vertex_image[v] = result.add_vertex(ds.vertices[v].point, ds.vertices[v].tolerance);
    }

    /// Whether a span is all of its curve
    static bool whole(const Span& span) {
        const auto [t0, t1] = span.curve->domain();
        return std::abs(span.t0 - t0) + std::abs(span.t1 - t1) <= 1e-12 * std::max(1.0, std::abs(t1 - t0));
    }

    int emit_edge(int r) {
        const auto found = edge_image.find(r);
        if (found != edge_image.end())
            return found->second;
        const PaveBlock& block = ds.blocks[r];
        double tolerance = 0.0;
        for (int b : ds.family(r))
            tolerance = std::max(tolerance, ds.block_tolerance(ds.blocks[b]));
        const int v0 = emit_vertex(block.first.vertex), v1 = emit_vertex(block.last.vertex);
        if (ds.degenerated(block))
            return edge_image[r] = result.add_edge(-1, v0, v1, tolerance);
        // A split edge is its curve with a new range: the curve goes into the result once.
        const Span span = ds.block_span(block);
        auto shared = curve_image.find(span.curve.get());
        if (shared == curve_image.end())
            shared = curve_image.emplace(span.curve.get(), result.add_curve_3d(*span.curve)).first;
        return edge_image[r] = result.add_edge(shared->second, v0, v1, tolerance, whole(span) ? std::array<double, 2>{0.0, 0.0} : std::array<double, 2>{span.t0, span.t1});
    }

    void emit_internal_wires(const Piece& piece, const Surface& s, int surface, bool shifted_turn, const std::array<double, 2>& period_center,
                             std::vector<BRepRef>& wires, std::vector<int>& held_vertices) {
        if (piece.internals.empty())
            return;
        std::vector<int> unique_internals;
        for (int idx : piece.internals) {
            const int img = uses[piece.face][idx].image;
            if (std::none_of(unique_internals.begin(), unique_internals.end(), [&](int other) { return uses[piece.face][other].image == img; }))
                unique_internals.push_back(idx);
        }
        for (bool trimmed = true; trimmed;) {
            std::map<int, int> deg;
            for (int v : held_vertices)
                deg[v] += 2;
            for (int idx : unique_internals) {
                ++deg[ds.real(uses[piece.face][idx].start)];
                ++deg[ds.real(uses[piece.face][idx].end)];
            }
            const size_t before = unique_internals.size();
            unique_internals.erase(std::remove_if(unique_internals.begin(), unique_internals.end(), [&](int idx) {
                const EdgeUse& u = uses[piece.face][idx];
                if (ds.blocks[u.image].edge >= 0)
                    return false;
                const int v0 = ds.real(u.start), v1 = ds.real(u.end);
                return (ds.vertices[v0].joint && deg[v0] <= 1) || (ds.vertices[v1].joint && deg[v1] <= 1);
            }), unique_internals.end());
            trimmed = unique_internals.size() != before;
        }
        std::vector<bool> taken(unique_internals.size(), false);
        for (size_t i = 0; i < unique_internals.size(); ++i) {
            if (taken[i])
                continue;
            taken[i] = true;
            std::vector<size_t> group = {i};
            for (size_t q = 0; q < group.size(); ++q) {
                const EdgeUse& cur = uses[piece.face][unique_internals[group[q]]];
                const int v0 = ds.real(cur.start), v1 = ds.real(cur.end);
                for (size_t j = 0; j < unique_internals.size(); ++j) {
                    if (taken[j])
                        continue;
                    const EdgeUse& next = uses[piece.face][unique_internals[j]];
                    const int u0 = ds.real(next.start), u1 = ds.real(next.end);
                    if (u0 == v0 || u0 == v1 || u1 == v0 || u1 == v1) {
                        taken[j] = true;
                        group.push_back(j);
                    }
                }
            }
            std::vector<BRepRef> refs;
            for (size_t k : group) {
                const EdgeUse& use = uses[piece.face][unique_internals[k]];
                held_vertices.insert(held_vertices.end(), {ds.real(use.start), ds.real(use.end)});
                const int edge = emit_edge(use.image);
                refs.push_back({edge, BRepOrientation::Internal});
                auto& slot = slots[{edge, surface}][use.reversed];
                if (slot.empty()) {
                    slot.push_back(use.reversed ? use.pcurve.reversed() : use.pcurve);
                    const Point mid = slot.back().at(0.5);
                    for (int d = 0; d < 2 && shifted_turn; ++d)
                        if (s.period(d) > 0.0)
                            slot.back().shift[d] += std::round((period_center[d] - mid[d]) / s.period(d)) * s.period(d);
                }
            }
            wires.push_back({result.add_wire(refs), BRepOrientation::Forward});
        }
    }

    void emit_internal_vertices(const Piece& piece, const Surface& s, double face_tol, const std::vector<int>& held_vertices) {
        for (int fid : {piece.face, piece.twin >= 0 ? pieces[piece.twin].face : -1}) {
            if (fid < 0 || ds.faces[fid].in_vertices.empty())
                continue;
            const Face& src = ds.faces[fid];
            std::vector<int> blocked = held_vertices;
            for (const std::vector<int>* blocks : {&src.in_blocks, &src.sc_blocks})
                for (int b : *blocks)
                    blocked.insert(blocked.end(), {ds.real(ds.blocks[b].first.vertex), ds.real(ds.blocks[b].last.vertex)});
            for (int e : src.edges)
                for (const Pave& p : ds.edges[e].paves)
                    blocked.push_back(ds.real(p.vertex));
            std::sort(blocked.begin(), blocked.end());
            for (int v : src.in_vertices) {
                const int rv = ds.real(v);
                if (std::binary_search(blocked.begin(), blocked.end(), rv))
                    continue;
                const auto [u, w] = s.closest_parameters(ds.vertices[rv].point);
                if (s.point_at(u, w).distance(ds.vertices[rv].point) <= ds.vertices[rv].tolerance + face_tol + std::max(ds.fuzzy, 1e-7) && inside_piece(piece, Point(u, w, 0)))
                    emit_vertex(rv);
            }
        }
    }

    int emit_face(const Piece& piece) {
        const Face& f = ds.faces[piece.face];
        const BRep& brep = ds.brep(f.operand);
        const int source = brep.m_faces[f.local].surface_index;
        // A piece that closes on a periodic analytic surface is written in one turn: the one its outer loop starts in from the surface's rectangle, and where it runs past that, on the surface over a rectangle of its own.
        const Surface& s = brep.m_surfaces[source];
        Layout l;
        Surface own;
        std::array<double, 2> period_center{};
        bool shifted_turn = false;
        if (f.region.whole && (s.period(0) > 0.0 || s.period(1) > 0.0) && !(l = layout(piece)).band && !l.polygons.empty() && !l.polygons[0].empty())
            for (int d = 0; d < 2; ++d) {
                const double period = s.period(d), e = 1e-9 * period;
                if (!(period > 0.0))
                    continue;
                double lo = 1e300, hi = -1e300;
                for (const xyz& p : l.polygons[0])
                    lo = std::min(lo, p[d]), hi = std::max(hi, p[d]);
                const double move = -std::floor((lo - s.domain(d).first + e) / period) * period;
                period_center[d] = 0.5 * (lo + hi) + move;
                shifted_turn = true;
                for (auto& loop : l.turns)
                    for (std::array<double, 2>& turn : loop)
                        turn[d] += move;
                if (hi + move > s.domain(d).second + e) {
                    if (!own.is_valid())
                        own = s;
                    own.set_domain(d, lo + move, hi + move);
                }
            }
        else
            l.turns.clear();
        int surface = 0;
        if (own.is_valid())
            surface = result.add_surface(own);
        else {
            auto found = surface_image.find({f.operand, source});
            if (found == surface_image.end())
                found = surface_image.emplace(std::make_pair(f.operand, source), result.add_surface(s)).first;
            surface = found->second;
        }
        surface_operand.resize(result.m_surfaces.size(), f.operand);
        std::vector<BRepRef> wires;
        std::vector<int> held_vertices;
        for (size_t i = 0; i < piece.loops.size(); ++i) {
            std::vector<BRepRef> refs;
            for (size_t k = 0; k < piece.loops[i].size(); ++k) {
                const EdgeUse& use = uses[piece.face][piece.loops[i][k]];
                held_vertices.insert(held_vertices.end(), {ds.real(use.start), ds.real(use.end)});
                const int edge = emit_edge(use.image);
                refs.push_back({edge, use.reversed ? BRepOrientation::Reversed : BRepOrientation::Forward});
                auto& slot = slots[{edge, surface}][use.reversed];
                if (!slot.empty())
                    continue;
                slot.push_back(use.reversed ? use.pcurve.reversed() : use.pcurve);
                for (int d = 0; d < 2 && !l.turns.empty(); ++d)
                    slot.back().shift[d] += l.turns[i][k][d];
            }
            wires.push_back({result.add_wire(refs), BRepOrientation::Forward});
        }
        emit_internal_wires(piece, s, surface, shifted_turn, period_center, wires, held_vertices);
        emit_internal_vertices(piece, s, f.tolerance, held_vertices);
        return result.add_face(surface, wires, f.tolerance);
    }

    /// BOPAlgo_BOP::BuildRC and BuildShape: the pieces each operation keeps, oriented, then shells and solids
    void build(Operation operation) {
        std::vector<BRepRef> faces;
        std::vector<int> sides; // The cut of a symmetric difference each face bounds: 0 of a - b, 1 of b - a.
        for (Piece& piece : pieces) {
            const Face& f = ds.faces[piece.face];
            bool minus, plus;
            if (piece.state == 0) {
                if (f.operand == 1)
                    continue;
                if (!sample(piece))
                    continue;
                const double sense = normal(piece, piece.point).dot(normal(pieces[piece.twin], piece.point));
                minus = occupied(true, sense > 0.0, operation);
                plus = occupied(false, sense < 0.0, operation);
            } else {
                const bool inside = piece.state == 1;
                minus = f.operand == 0 ? occupied(true, inside, operation) : occupied(inside, true, operation);
                plus = f.operand == 0 ? occupied(false, inside, operation) : occupied(inside, false, operation);
            }
            if (minus == plus)
                continue;
            const BRepOrientation o = ds.brep(f.operand).face_orientation(f.local);
            faces.push_back({emit_face(piece), plus ? brep_reverse(o) : o});
            if (operation == Operation::Xor)
                sides.push_back((f.operand == 1) != (piece.state == 1));
        }
        for (auto& [key, pair] : slots) {
            const auto& [edge, surface] = key;
            std::vector<Span> forward = pair[0], back = pair[1];
            if (forward.empty())
                std::swap(forward, back);
            const Surface& s = result.m_surfaces[surface];
            const double span = std::hypot(s.domain(0).second - s.domain(0).first, s.domain(1).second - s.domain(1).first);
            const bool seam = !back.empty() && forward[0].at(0.0).distance(back[0].at(0.0)) > 1e-6 * span;
            // A pcurve running with its edge and not moved by a period is shared with its range; one that runs against it or was moved gets a curve of its own.
            std::array<int, 2> index{-1, -1};
            std::array<std::array<double, 2>, 2> range{};
            for (int k = 0; k < (seam ? 2 : 1); ++k) {
                const Span& p = k ? back[0] : forward[0];
                if (p.t0 < p.t1 && p.shift[0] == 0.0 && p.shift[1] == 0.0) {
                    auto shared = pcurve_image.find(p.curve.get());
                    if (shared == pcurve_image.end())
                        shared = pcurve_image.emplace(p.curve.get(), result.add_curve_2d(*p.curve)).first;
                    index[k] = shared->second;
                    range[k] = whole(p) ? std::array<double, 2>{0.0, 0.0} : std::array<double, 2>{p.t0, p.t1};
                } else
                    index[k] = result.add_curve_2d(p.copy());
            }
            result.add_pcurve(edge, surface, index[0], index[1], range[0], range[1]);
        }
        build_solids(result, faces, sides);
    }
};

/// BRepLib::UpdateTolerances as BRep::update_tolerances, on the edges' and pcurves' ranges so that the shared curves stay shared
void grow_tolerances(BRep& b) {
    for (int i = 0; i < b.edge_count(); ++i) {
        BRepEdge& e = b.m_edges[i];
        BRepVertex& vs = b.m_vertices[e.start_vertex];
        BRepVertex& ve = b.m_vertices[e.end_vertex];
        if (const double d = brep_check::deviation(b, i); d > e.tolerance + 1e-7)
            e.tolerance = d;
        std::array<double, 2> reach{e.tolerance, e.tolerance};
        if (e.curve_3d_index >= 0) {
            const Span c = edge_span(b, i);
            reach = {std::max(reach[0], c.at(0.0).distance(vs.point)), std::max(reach[1], c.at(1.0).distance(ve.point))};
        }
        for (const BRepCurveOnSurface& pc : e.pcurves)
            for (bool second : {false, true}) {
                if (second && pc.curve_2d_index_2 < 0)
                    continue;
                const auto [t0, t1] = b.pcurve_range(pc, second);
                const Curve2d& p = b.m_curves_2d[second ? pc.curve_2d_index_2 : pc.curve_2d_index];
                const Point a = p.point_at(t0), z = p.point_at(t1);
                const Surface& s = b.m_surfaces[pc.surface_index];
                reach = {std::max(reach[0], s.point_at(a[0], a[1]).distance(vs.point)), std::max(reach[1], s.point_at(z[0], z[1]).distance(ve.point))};
            }
        vs.tolerance = std::max(vs.tolerance, reach[0]);
        ve.tolerance = std::max(ve.tolerance, reach[1]);
    }
}

}

void settle_ends(BRep& b, const std::vector<int>& sections, double tolerance) {
    std::vector<bool> candidate(b.edge_count(), false);
    std::vector<int> linear_sections;
    for (int i : sections) {
        const BRepEdge& e = b.m_edges[i];
        if (e.degenerated || e.curve_3d_index < 0 || e.start_vertex == e.end_vertex || b.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line
            || std::any_of(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& pc) {
                return pc.curve_2d_index_2 >= 0 || b.m_curves_2d[pc.curve_2d_index].kind() != Curve::Kind::Line || b.m_surfaces[pc.surface_index].kind() != Surface::Kind::Plane;
            }))
            continue;
        candidate[i] = true;
        linear_sections.push_back(i);
    }
    if (linear_sections.empty())
        return;
    std::vector<std::array<std::vector<std::pair<int, bool>>, 2>> neighbours;
    bool indexed = false;
    const auto ensure_neighbours = [&]() {
        if (indexed)
            return;
        indexed = true;
        neighbours.resize(b.edge_count());
        std::vector<BRepRef> ring;
        for (const BRepWire& w : b.m_wires) {
            ring.clear();
            for (const BRepRef& r : w.edges)
                if ((r.orientation == BRepOrientation::Forward || r.orientation == BRepOrientation::Reversed)
                    && !b.m_edges[r.index].degenerated && b.m_edges[r.index].curve_3d_index >= 0)
                    ring.push_back(r);
            const size_t n = ring.size();
            if (n < 2)
                continue;
            for (size_t k = 0; k < n; ++k) {
                const int edge = ring[k].index;
                if (!candidate[edge])
                    continue;
                for (int end = 0; end < 2; ++end) {
                    const int vtx = end ? b.m_edges[edge].end_vertex : b.m_edges[edge].start_vertex;
                    const bool leave = (ring[k].orientation == BRepOrientation::Forward) == static_cast<bool>(end);
                    const BRepRef& nb = ring[leave ? (k + 1) % n : (k + n - 1) % n];
                    if (nb.index == edge)
                        continue;
                    const BRepEdge& ej = b.m_edges[nb.index];
                    const bool nb_end = ej.start_vertex != ej.end_vertex
                        ? ej.end_vertex == vtx
                        : ((nb.orientation == BRepOrientation::Forward) != leave);
                    neighbours[edge][end].push_back({nb.index, nb_end});
                }
            }
        }
    };
    const auto settles_corner = [&](int edge, bool end, const Point& before, const Point& after) {
        ensure_neighbours();
        double max_before = 0.0, max_after = 0.0;
        int seen = 0;
        for (const auto& [nb_edge, nb_end] : neighbours[edge][end]) {
            const BRepEdge& ej = b.m_edges[nb_edge];
            const auto [r0, r1] = b.edge_range(nb_edge);
            const Point q = b.m_curves_3d[ej.curve_3d_index].point_at(nb_end ? r1 : r0);
            const double db = before.distance(q), da = after.distance(q);
            if (db <= tolerance && da > std::max(tolerance, db))
                return false;
            max_before = std::max(max_before, db);
            max_after = std::max(max_after, da);
            ++seen;
        }
        return seen > 0 && max_before > tolerance && max_after < max_before;
    };
    for (int i : linear_sections) {
        BRepEdge& e = b.m_edges[i];
        const Curve& line = b.m_curves_3d[e.curve_3d_index];
        const auto [t0, t1] = b.edge_range(i);
        const auto foot = [&](double t, bool end, const BRepVertex& v) {
            const Point before = line.point_at(t);
            const Vector off = v.point - before;
            const double move = off.dot(line.x());
            if (!(off.magnitude() > tolerance && std::abs(move) <= std::min(v.tolerance, 0.3 * (t1 - t0))))
                return t;
            return settles_corner(i, end, before, line.point_at(t + move)) ? t + move : t;
        };
        const double s0 = foot(t0, false, b.m_vertices[e.start_vertex]), s1 = foot(t1, true, b.m_vertices[e.end_vertex]);
        if (s0 == t0 && s1 == t1)
            continue;
        for (BRepCurveOnSurface& pc : e.pcurves) {
            const auto [p0, p1] = b.pcurve_range(pc, false);
            const double scale = (p1 - p0) / (t1 - t0);
            pc.range = {p0 + (s0 - t0) * scale, p1 + (s1 - t1) * scale};
        }
        e.range = {s0, s1};
    }
}

void cover_crossings(BRep& b) {
    struct End {
        int vertex, edge;
        double length;
        const Curve2d* curve;
        std::array<double, 33> t;
        std::array<xyz, 33> uv;
    };
    for (const BRepFace& f : b.m_faces) {
        const Surface& s = b.m_surfaces[f.surface_index];
        std::map<int, int> degree;
        bool any_curved = false;
        std::vector<std::pair<BRepRef, const BRepCurveOnSurface*>> valid_uses;
        for (const BRepRef& wire : f.wires)
            for (const BRepRef& use : b.m_wires[wire.index].edges) {
                const BRepEdge& e = b.m_edges[use.index];
                const BRepCurveOnSurface* pc = b.find_pcurve(use.index, f.surface_index);
                if (use.orientation == BRepOrientation::Internal || use.orientation == BRepOrientation::External || e.degenerated || e.curve_3d_index < 0 || e.start_vertex == e.end_vertex || !pc)
                    continue;
                ++degree[e.start_vertex];
                ++degree[e.end_vertex];
                any_curved = any_curved || b.m_curves_2d[pc->index_for(use.orientation)].kind() != Curve::Kind::Line;
                valid_uses.push_back({use, pc});
            }
        if (!any_curved)
            continue;
        std::vector<End> ends;
        for (const auto& [use, pc] : valid_uses) {
            const BRepEdge& e = b.m_edges[use.index];
            if (degree[e.start_vertex] < 2 && degree[e.end_vertex] < 2)
                continue;
            const auto [t0, t1] = b.pcurve_range(*pc, pc->use_second(use.orientation));
            const Curve2d& p = b.m_curves_2d[pc->index_for(use.orientation)];
            const Span c = edge_span(b, use.index);
            double length = 0.0;
            for (int k = 0; k < 8; ++k)
                length += c.at(k / 8.0).distance(c.at((k + 1) / 8.0));
            for (bool last : {false, true}) {
                const int vtx = last ? e.end_vertex : e.start_vertex;
                if (degree[vtx] < 2)
                    continue;
                ends.push_back({vtx, use.index, length, &p, {}, {}});
                for (int k = 0; k <= 32; ++k) {
                    ends.back().t[k] = last ? t1 - (t1 - t0) * k * k / 2048.0 : t0 + (t1 - t0) * k * k / 2048.0;
                    ends.back().uv[k] = p.point(ends.back().t[k]);
                }
            }
        }
        const auto side = [](const xyz& a, const xyz& b, const xyz& c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]); };
        for (size_t i = 0; i < ends.size(); ++i)
            for (size_t j = i + 1; j < ends.size(); ++j) {
                const End &x = ends[i], &y = ends[j];
                if (x.vertex != y.vertex || x.edge == y.edge)
                    continue;
                BRepVertex& v = b.m_vertices[x.vertex];
                const double limit = 0.3 * std::min(x.length, y.length);
                for (size_t k = 1; k < x.uv.size(); ++k)
                    for (size_t l = 1; l < y.uv.size(); ++l) {
                        if (side(x.uv[k - 1], x.uv[k], y.uv[l - 1]) * side(x.uv[k - 1], x.uv[k], y.uv[l]) >= 0.0 || side(y.uv[l - 1], y.uv[l], x.uv[k - 1]) * side(y.uv[l - 1], y.uv[l], x.uv[k]) >= 0.0)
                            continue;
                        // Chords cross where curves only run close: the curves are asked.
                        Point at;
                        bool met = false;

                        for (size_t wide = 0; wide < 2 && !met; ++wide) {
                            const size_t inner = 2 * wide + 1;
                            const size_t last = x.t.size() - 1;
                            met = brep_check::crossing(
                                *x.curve,
                                x.t[std::max(k, inner) - wide - 1],
                                x.t[std::min(k + wide, last)],
                                *y.curve,
                                y.t[std::max(l, inner) - wide - 1],
                                y.t[std::min(l + wide, last)],
                                at
                            );
                        }

                        if (!met)
                            continue;

                        const double d = s.point_at(at[0], at[1]).distance(v.point);
                        if (d > v.tolerance && d < limit)
                            v.tolerance = 1.01 * d;
                    }
            }
    }
}

namespace {

/// The check of a result, once for closes() and for what makes it untrustworthy although it closes: brep_check's statuses, an edge far looser than the operands allow (their vertices, and their edges as far as they run from their faces) among them
brep_check::Report checked(const DS& ds, const BRep& result) {
    brep_check::Options options;
    options.reference_tolerance = operand_tolerance(ds);
    const brep_check::Report report = brep_check::check(result, options);
    if (std::ranges::none_of(report.issues, &brep_check::Issue::reference))
        return report;
    // The 23 points an edge's tolerance is measured at may all miss where it runs off its faces; more find it, and twice as far is the most a piece of it is loose.
    for (const BRep* o : ds.operands)
        for (int e = 0; e < o->edge_count(); ++e)
            if (const int c = o->m_edges[e].curve_3d_index; c >= 0 && o->m_curves_3d[c].kind() == Curve::Kind::Nurbs)
                options.reference_tolerance = std::max(options.reference_tolerance, 2.0 / options.reference_factor * brep_check::deviation(*o, e, 4096));
    return brep_check::check(result, options);
}

/// A valid result whose shells close: every edge of a shell run as often one way as the other. Two parts of a solid that touch along an edge share it four times, as BOPAlgo_BuilderSolid leaves them, which BRep::is_solid does not take.
bool closes(const BRep& b, const brep_check::Report& check) {
    using brep_check::Status;
    // BRep::is_valid, read off the one check: an edge looser than the operands allow is no issue of its.
    const bool valid = !b.m_faces.empty() && std::all_of(check.issues.begin(), check.issues.end(), [](const brep_check::Issue& issue) {
        return issue.status == Status::EdgeUses || issue.status == Status::ShellOpen || issue.status == Status::ShellNotOrientable || issue.status == Status::SolidInsideOut
            || issue.status == Status::LoopOrientation || issue.status == Status::SameParameter || issue.status == Status::EdgeOffPCurve || issue.status == Status::VertexOffEdge
            || issue.status == Status::EdgeWithoutPCurve || issue.reference;
    });
    if (!valid)
        return false;
    for (const BRepShell& shell : b.m_shells) {
        std::map<int, int> balance;
        for (const BRepRef& face : shell.faces)
            for (const BRepRef& wire : b.m_faces[face.index].wires)
                for (const BRepRef& use : b.m_wires[wire.index].edges)
                    if (!b.m_edges[use.index].degenerated && use.orientation != BRepOrientation::Internal && use.orientation != BRepOrientation::External)
                        balance[use.index] += brep_compose(face.orientation, use.orientation) == BRepOrientation::Forward ? 1 : -1;
        if (std::any_of(balance.begin(), balance.end(), [](const auto& e) { return e.second != 0; }))
            return false;
    }
    return true;
}

bool empty(const BRep& b) {
    return b.m_faces.empty();
}

/// Whether two shapes are one and the same: equal in every table, tolerance, curve and surface
bool identical(const BRep& a, const BRep& b) {
    const auto all = [](const auto& p, const auto& q, const auto& key) { return std::ranges::equal(p, q, {}, key, key); };
    const auto bytes = [](const auto& nurbs) {
        std::string key;
        nurbs_memo::add(key, nurbs);
        return key;
    };
    const auto vertex = [](const BRepVertex& v) { return std::pair(xyz(v.point), v.tolerance); };
    const auto pcurve = [](const BRepCurveOnSurface& c) { return std::tie(c.surface_index, c.curve_2d_index, c.curve_2d_index_2, c.range, c.range_2); };
    const auto edge = [](const BRepEdge& e) { return std::tie(e.curve_3d_index, e.start_vertex, e.end_vertex, e.tolerance, e.degenerated, e.range); };
    const auto face = [](const BRepFace& f) { return std::tie(f.surface_index, f.wires, f.tolerance); };
    const auto curve = [&](const Curve& c) {
        return std::tuple(c.kind(), xyz(c.origin()), xyz(c.x()), xyz(c.y()), c.radius(), c.minor(), c.domain(), c.kind() == Curve::Kind::Nurbs ? bytes(c.nurbs()) : "");
    };
    const auto surface = [&](const Surface& s) {
        return std::tuple(s.kind(), xyz(s.origin()), xyz(s.x()), xyz(s.y()), xyz(s.z()), s.radius(), s.minor(), s.domain(0), s.domain(1), curve(s.profile()), s.kind() == Surface::Kind::Nurbs ? bytes(s.nurbs()) : "");
    };
    return &a == &b || (all(a.m_vertices, b.m_vertices, vertex) && all(a.m_edges, b.m_edges, edge) && all(a.m_faces, b.m_faces, face)
        && std::ranges::equal(a.m_edges, b.m_edges, [&](const BRepEdge& p, const BRepEdge& q) { return all(p.pcurves, q.pcurves, pcurve); })
        && all(a.m_wires, b.m_wires, &BRepWire::edges) && all(a.m_shells, b.m_shells, &BRepShell::faces) && all(a.m_solids, b.m_solids, &BRepSolid::shells)
        && all(a.m_curves_3d, b.m_curves_3d, curve) && all(a.m_curves_2d, b.m_curves_2d, curve) && all(a.m_surfaces, b.m_surfaces, surface));
}

/// A body held far more loosely than it runs, by what counts against a size, as a result would hold it: the looseness stated hides cuts its curves show
std::optional<BRep> as_it_runs(const BRep& b, double size) {
    const auto loose = [&](const auto& part) { return part.tolerance > 1e-2 * size; };
    if (std::none_of(b.m_edges.begin(), b.m_edges.end(), loose) && std::none_of(b.m_vertices.begin(), b.m_vertices.end(), loose))
        return std::nullopt;
    BRep tight = b;
    for (BRepEdge& edge : tight.m_edges)
        edge.tolerance = 1e-7;
    for (BRepVertex& vertex : tight.m_vertices)
        vertex.tolerance = 1e-7;
    grow_tolerances(tight);
    cover_crossings(tight);
    bool changed = false;
    const auto keep = [&](const auto& stated, auto& needed) {
        if (loose(stated) && stated.tolerance > 10.0 * needed.tolerance)
            changed = true;
        else
            needed.tolerance = std::max(needed.tolerance, stated.tolerance);
    };
    for (int i = 0; i < b.edge_count(); ++i) {
        BRepEdge& edge = tight.m_edges[i];
        keep(b.m_edges[i], edge);
        for (int v : {edge.start_vertex, edge.end_vertex})
            tight.m_vertices[v].tolerance = std::max(tight.m_vertices[v].tolerance, edge.tolerance);
    }
    for (int i = 0; i < b.vertex_count(); ++i)
        keep(b.m_vertices[i], tight.m_vertices[i]);
    return changed ? std::optional(tight) : std::nullopt;
}

/// The largest extent of a body's vertices
double extent(const BRep& b) {
    double size = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const auto [low, high] = std::minmax_element(b.m_vertices.begin(), b.m_vertices.end(), [&](const BRepVertex& p, const BRepVertex& q) { return p.point[axis] < q.point[axis]; });
        size = std::max(size, high->point[axis] - low->point[axis]);
    }
    return size;
}

/// Whether the solids of a shape take every face of it, once
bool solids_only(const BRep& b) {
    std::vector<int> uses(b.m_faces.size(), 0);
    for (const BRepSolid& solid : b.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : b.m_shells[shell.index].faces)
                ++uses[face.index];
    return std::all_of(uses.begin(), uses.end(), [](int n) { return n == 1; });
}

void check_empty_result(const BRep& a, const BRep& b, Operation operation, const DS& ds, const Builder& builder, Report& out) {
    bool crossed = operation == Operation::Union;

    for (const std::string& line : out.log)
        crossed = crossed || line.rfind("face split:", 0) == 0 || line.rfind("FF incomplete:", 0) == 0;

    bool all_twinned = !builder.pieces.empty();

    for (const Piece& piece : builder.pieces)
        if (piece.twin < 0)
            all_twinned = false;

    if (!crossed && operation != Operation::Intersection && all_twinned)
        return;
    if (!crossed && !a.m_solids.empty() && !b.m_solids.empty())
        for (const Face& f : ds.faces)
            for (int blk : f.sc_blocks) {
                const PaveBlock& pb = ds.blocks[blk];
                if (crossed || pb.curve < 0 || ds.micro(pb))
                    continue;
                const Section& sc = ds.curves[pb.curve];
                const Point mid = ds.block_point(pb, 0.5);
                const Surface &sa = ds.surface_of(ds.faces[sc.face_a]), &sb = ds.surface_of(ds.faces[sc.face_b]);
                const auto [ua, va] = sa.closest_parameters(mid);
                const auto [ub, vb] = sb.closest_parameters(mid);
                Vector na = sa.normal_at(ua, va), nb = sb.normal_at(ub, vb);
                na.normalize_self();
                nb.normalize_self();
                crossed = std::abs(na.dot(nb)) <= 1.0 - 1e-4;
            }
    if (crossed) {
        out.failure = "result is not a closed solid";
        return;
    }
    if (a.m_solids.empty() || b.m_solids.empty())
        return;
    const double tolerance = 1.2 * (2.0 * operand_tolerance(ds) + ds.fuzzy);
    const std::array<brep_classify::Solid, 2> solids{brep_classify::Solid(a, tolerance, true), brep_classify::Solid(b, tolerance, true)};
    const auto state = [&](int o, const Point& p) {
        try {
            return solids[o].valid ? brep_classify::point(solids[o], p, tolerance) : brep_classify::State::Unknown;
        } catch (const std::exception&) {
            return brep_classify::State::Unknown;
        }
    };
    for (const Piece& piece : builder.pieces) {
        const Face& f = ds.faces[piece.face];
        const Region& region = builder.region_of(piece);
        for (double s : {1.0 / 6.0, 0.5, 5.0 / 6.0})
            for (double t : {1.0 / 6.0, 0.5, 5.0 / 6.0}) {
                const Point uv(region.lo[0] + s * (region.hi[0] - region.lo[0]), region.lo[1] + t * (region.hi[1] - region.lo[1]), 0);
                if (!out.failure.empty() || piece.twin >= 0 || !builder.inside_piece(piece, uv))
                    continue;
                const Point p = ds.surface_of(f).point_at(uv[0], uv[1]);
                const brep_classify::State other = state(1 - f.operand, p);
                const bool in = other == brep_classify::State::Inside;
                if ((in || other == brep_classify::State::Outside) && (f.operand == 0 ? occupied(true, in, operation) || occupied(false, in, operation) : occupied(in, true, operation) || occupied(in, false, operation)) && state(f.operand, p) == brep_classify::State::Boundary)
                    out.failure = "result is empty, but part of an operand is kept";
            }
    }
}

void check_volume_and_closure(const BRep& a, const BRep& b, Operation operation, double volume_a, double volume_b, const BRep& result, const Builder& builder, Report& out) {
    double gross = 0.0;
    const double vol = brep_check::solid_volume(result, &gross);
    if (!std::isfinite(vol))
        out.failure = "result solid has non-finite volume";
    else if (vol < 0.0 && std::abs(vol) > 1e-3 * gross)
        out.failure = "result solid has negative volume";
    else if (vol > 0.0 && operation != Operation::Xor) {
        if (operation == Operation::Intersection || operation == Operation::Difference || operation == Operation::ReverseDifference) {
            const double bound = operation == Operation::ReverseDifference ? volume_b : volume_a;
            if (std::isfinite(bound) && bound > 0.0 && vol > bound * 1.01 + 1e-3 * gross)
                out.failure = "result volume exceeds operand";
        }
        if (out.failure.empty() && operation == Operation::Union && std::isfinite(volume_a) && std::isfinite(volume_b) && volume_a > 0.0 && volume_b > 0.0 && vol > (volume_a + volume_b) * 1.01 + 1e-3 * gross)
            out.failure = "union volume exceeds sum of operands";
    }
    const double size = std::cbrt(gross);
    double loosest_edge = 0.0, loosest_vertex = 0.0;
    std::vector<bool> given(result.edge_count(), false);
    for (int e = 0; e < result.edge_count(); ++e) {
        const std::vector<BRepCurveOnSurface>& sides = result.m_edges[e].pcurves;
        given[e] = std::all_of(sides.begin(), sides.end(), [&](const BRepCurveOnSurface& side) { return builder.surface_operand[side.surface_index] == builder.surface_operand[sides[0].surface_index]; });
        loosest_edge = given[e] || result.m_edges[e].degenerated ? loosest_edge : std::max(loosest_edge, result.m_edges[e].tolerance);
    }
    for (const BRepVertex& vertex : result.m_vertices)
        loosest_vertex = std::max(loosest_vertex, vertex.tolerance);
    if (out.failure.empty() && (std::abs(vol) < 1e-4 * gross || loosest_vertex > 1e-3 * size)) {
        const auto open = [](const BRep& body, const std::vector<bool>& edges, bool weigh) {
            try {
                return weigh ? brep_measure::volume_closure(body, 1e-3, edges).closure_error : brep_measure::closure(body, edges);
            } catch (const std::exception&) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        };
        const double left = open(result, given, std::abs(vol) < 1e-4 * gross);
        double allowed = (1e-5 * size + 6.0 * loosest_edge) * size * size;
        if (left > allowed)
            for (const BRep* body : {&a, &b}) {
                allowed += open(*body, std::vector<bool>(body->edge_count(), true), true);
                for (const BRepVertex& vertex : result.m_vertices) {
                    double loose = 0.0;
                    for (int e = 0; e < body->edge_count(); ++e)
                        if (const BRepEdge& edge = body->m_edges[e]; !edge.degenerated && edge.tolerance > loose && vertex.tolerance > 1e-3 * size) {
                            const Curve curve = body->edge_curve(e);
                            const auto [lo, hi] = curve.domain();
                            loose = curve.point_at(parameter(curve, vertex.point, lo, hi)).distance(vertex.point) <= edge.tolerance ? edge.tolerance : loose;
                        }
                    allowed += 6.0 * vertex.tolerance * loose * size;
                }
            }
        if (!(left <= allowed))
            out.failure = "the faces of the result do not meet";
    }
    const std::vector<double> gaps = out.failure.empty() ? brep_measure::vertex_gaps(result) : std::vector<double>();
    for (size_t v = 0; v < gaps.size(); ++v)
        if (!(gaps[v] <= 1e-5 * size * size)) {
            const BRepVertex& vertex = result.m_vertices[v];
            double reach = 0.0;
            for (const BRep* body : {&a, &b}) {
                for (const BRepVertex& near : body->m_vertices)
                    if (near.tolerance > reach && near.point.distance(vertex.point) <= near.tolerance + vertex.tolerance)
                        reach = near.tolerance;
                for (const BRepEdge& near : body->m_edges)
                    if (near.tolerance > reach && near.curve_3d_index >= 0 && body->m_curves_3d[near.curve_3d_index].closest_point(vertex.point).distance(vertex.point) <= near.tolerance + vertex.tolerance)
                        reach = near.tolerance;
            }
            if (!(gaps[v] <= std::numbers::pi * reach * std::max(reach, vertex.tolerance)))
                out.failure = "a vertex of the result covers a hole";
        }
}

bool should_retry_nurbs(const BRep& a, const BRep& b, const DS& ds, const Report& out) {
    const auto has_nurbs_face = [](const BRep& m) {
        return std::any_of(m.m_faces.begin(), m.m_faces.end(), [&](const BRepFace& f) {
            return m.m_surfaces[f.surface_index].kind() == Surface::Kind::Nurbs;
        });
    };
    if (!has_nurbs_face(a) && !has_nurbs_face(b))
        return true;
    bool incomplete = false, analytic_split = false;
    for (const std::string& line : out.log) {
        incomplete = incomplete || line.rfind("FF incomplete:", 0) == 0 || line.rfind("EF incomplete:", 0) == 0;
        if (line.rfind("face split:", 0) == 0)
            if (const size_t at = line.rfind("(face "); at != std::string::npos && at + 7 < line.size()) {
                const BRep& src = line[at + 6] == 'B' ? b : a;
                const int loc = std::atoi(line.c_str() + at + 7);
                if (loc >= 0 && loc < src.face_count() && src.m_surfaces[src.m_faces[loc].surface_index].kind() != Surface::Kind::Nurbs)
                    analytic_split = true;
            }
    }
    size_t nurbs_sc = 0, nurbs_nn = 0;
    for (const Section& sc : ds.curves) {
        const bool na = ds.surface_of(ds.faces[sc.face_a]).kind() == Surface::Kind::Nurbs;
        const bool nb = ds.surface_of(ds.faces[sc.face_b]).kind() == Surface::Kind::Nurbs;
        nurbs_sc += na || nb;
        nurbs_nn += na && nb;
    }
    return !incomplete && ((nurbs_nn <= 1 && 8 * nurbs_sc <= ds.curves.size()) || (nurbs_nn == 0 && analytic_split));
}

}

BRep apply(const BRep& a, const BRep& b, Operation operation, double fuzzy, Report* report) {
    const nurbs_memo::Scope memo_scope;
    double volume_a = 0.0, volume_b = 0.0;
    if (const std::optional<BRep> ta = brep_measure::outward(a, &volume_a), tb = brep_measure::outward(b, &volume_b); ta || tb)
        return apply(ta ? *ta : a, tb ? *tb : b, operation, fuzzy, report);
    Report local;
    Report& out = report ? *report : local;
    if (empty(a) || empty(b)) {
        const bool keep_a = !empty(a) && (operation == Operation::Union || operation == Operation::Xor || operation == Operation::Difference);
        const bool keep_b = !empty(b) && (operation == Operation::Union || operation == Operation::Xor || operation == Operation::ReverseDifference);
        return keep_a ? a : keep_b ? b : BRep();
    }
    const double size = std::min(extent(a), extent(b));
    if (const std::optional<BRep> ta = as_it_runs(a, size), tb = as_it_runs(b, size); ta || tb) {
        out.log.push_back("an operand is taken as it runs, not as loosely as it is held");
        return apply(ta ? *ta : a, tb ? *tb : b, operation, fuzzy, report);
    }
    if (identical(a, b)) {
        if (operation != Operation::Union && operation != Operation::Intersection)
            return BRep();
        BRep whole = a;
        grow_tolerances(whole);
        cover_crossings(whole);
        const brep_check::Report check = brep_check::check(whole);
        if (check.valid() && solids_only(whole) && closes(whole, check) && brep_check::solid_volume(whole) > 0.0) {
            out.solid = true;
            return whole;
        }
    }
    const DS ds = fill(a, b, fuzzy);
    out.log.insert(out.log.end(), ds.log.begin(), ds.log.end());
    Builder builder(ds, out);
    builder.split_faces();
    builder.same_domain();
    builder.classify();
    builder.build(operation);
    BRep result = builder.result;
    std::vector<int> sections;
    for (const auto& [block, edge] : builder.edge_image) {
        const std::vector<int> family = ds.family(block);
        if (std::all_of(family.begin(), family.end(), [&](int f) { return ds.blocks[f].edge < 0; }))
            sections.push_back(edge);
    }
    settle_ends(result, sections, operand_tolerance(ds));
    try {
        std::vector<bool> keep(result.vertex_count(), false);
        std::vector<int> ends(result.vertex_count(), 0);
        for (const BRepEdge& e : result.m_edges) {
            ++ends[e.start_vertex];
            ++ends[e.end_vertex];
        }
        bool joints = false;
        for (const auto& [v, image] : builder.vertex_image) {
            keep[image] = !ds.vertices[v].joint;
            joints = joints || (ds.vertices[v].joint && ends[image] == 2);
        }
        if (joints)
            result = brep_boolean::joined_edges(result, std::max(1e-7, fuzzy), keep);
    } catch (const std::exception& error) {
        out.log.push_back(std::string("joined edges: ") + error.what());
    }
    grow_tolerances(result);
    cover_crossings(result);
    std::optional<brep_check::Report> memo;
    const auto check = [&]() -> const brep_check::Report& {
        if (!memo)
            memo = checked(ds, result);
        return *memo;
    };
    out.solid = !result.m_solids.empty() && closes(result, check());
    if (!out.solid && result.face_count() > 0) {
        std::map<int, int> uses;
        for (const BRepFace& face : result.m_faces)
            for (const BRepRef& wire : face.wires)
                for (const BRepRef& use : result.m_wires[wire.index].edges)
                    if (!result.m_edges[use.index].degenerated && use.orientation != BRepOrientation::Internal && use.orientation != BRepOrientation::External)
                        ++uses[use.index];
        int open = 0;
        for (const auto& [edge, count] : uses)
            open += count % 2;
        out.log.push_back("not solid: " + std::to_string(open) + " edges used an odd number of times");
        out.failure = "result is not a closed solid";
    }
    for (const std::string& line : out.log)
        if (out.failure.empty() && line.rfind("classification", 0) == 0)
            out.failure = line.rfind("classification conflict", 0) == 0 ? "pieces of one block are inside and outside the other operand" : "a piece could not be told inside from outside the other operand";
    if (out.failure.empty() && result.face_count() == 0)
        check_empty_result(a, b, operation, ds, builder, out);
    if (out.failure.empty())
        out.failure = check().valid() ? "" : "result fails the check: " + check().summary();
    if (out.failure.empty() && !result.m_solids.empty())
        check_volume_and_closure(a, b, operation, volume_a, volume_b, result, builder, out);
    if (out.failure.empty())
        for (const std::string& line : out.log)
            if (line.rfind("EE incomplete:", 0) == 0 || line.rfind("EF incomplete:", 0) == 0) {
                out.failure = line[1] == 'E' ? "edge-edge intersection incomplete" : "edge-face intersection incomplete";
                break;
            }
    if (const double lost = out.failure.empty() ? builder.vanished() : 0.0; lost > 0.25 * std::cbrt(std::fmin(std::abs(volume_a), std::abs(volume_b))))
        out.failure = "an edge became a vertex";
    if (const double uncut = out.failure.empty() ? builder.uncut() : 0.0; uncut > 1e-14) {
        const double s = std::cbrt(std::fmin(std::abs(volume_a), std::abs(volume_b)));
        if (uncut > 1.5e-3 * s * s)
            out.failure = "two faces cross where neither is cut";
    }
    if (!out.failure.empty() && should_retry_nurbs(a, b, ds, out) && (!a.is_freeform() || !b.is_freeform()) && a.face_count() + b.face_count() <= 256) {
        Report plain;
        const BRep through = apply(a.as_nurbs(false), b.as_nurbs(false), operation, fuzzy, &plain);
        if (plain.failure.empty()) {
            plain.log.insert(plain.log.begin(), "analytic operands: " + out.failure + "; result from their NURBS");
            out = plain;
            return through;
        }
    }
    return result;
}

}
