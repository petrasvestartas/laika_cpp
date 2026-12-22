#include "bop_builder_face.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <tuple>

namespace laika_cpp::bop {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Uv measures
// ═══════════════════════════════════════════════════════════════════════════
/// Return the direction of a use at an end, by its chord to where it leaves its tangent.
double heading(const Span& c, bool at_end, double tolerance) {

    double place = 0.0;
    double t = c.t0;

    if (at_end) {
        place = 1.0;
        t = c.t1;
    }

    const Point end = c.at(place);
    const std::vector<Vector> d = c.curve->evaluate(t, 2);
    const double speed = std::hypot(d[1][0], d[1][1]);
    const double cross = std::abs(d[1][0] * d[2][1] - d[1][1] * d[2][0]);
    const double bend = cross / std::max(speed * speed * speed, 1e-300);
    const double turn = std::acos(1.0 / (1.0 + tolerance * bend));
    double first = 1e-4;

    if (turn > 0.0)
        first = std::min(turn / (bend * speed * std::abs(c.t1 - c.t0)), 0.05);

    for (double f : {first, 1e-4, 1e-3, 1e-2, 1e-1}) {
        double dx = 0.0;
        double dy = 0.0;

        if (at_end) {
            const Point q = c.at(1.0 - f);
            dx = end[0] - q[0];
            dy = end[1] - q[1];
        } else {
            const Point q = c.at(f);
            dx = q[0] - end[0];
            dy = q[1] - end[1];
        }

        if (std::hypot(dx, dy) > 1e-13)
            return std::atan2(dy, dx);
    }

    return 0.0;
}

/// Return the clockwise angle from an arriving heading to a leaving one, in (0, 2 pi].
double clockwise(double arriving, double leaving) {

    const double full = 2.0 * std::numbers::pi;
    double angle = std::fmod(arriving + std::numbers::pi - leaving, full);

    if (angle < 0.0)
        angle += full;

    if (angle < 1e-14)
        return full;

    return angle;
}

/// Return the area a pcurve piece sweeps about a point over [a, b] by 3-point Gauss-Legendre.
double swept_estimate(
    const Region::Arc& arc,
    const xyz& about,
    double a,
    double b
) {

    const std::array<double, 3> places{-0.5 * std::sqrt(0.6), 0.0, 0.5 * std::sqrt(0.6)};
    const std::array<double, 3> weights{5.0 / 36.0, 8.0 / 36.0, 5.0 / 36.0};
    double sum = 0.0;

    for (int k = 0; k < 3; ++k) {
        const std::vector<Vector> d = arc.curve->evaluate(0.5 * (a + b) + places[k] * (b - a), 1);
        const double x = d[0][0] + arc.turn[0] - about[0];
        const double y = d[0][1] + arc.turn[1] - about[1];
        sum += weights[k] * (b - a) * (x * d[1][1] - y * d[1][0]);
    }

    return sum;
}

/// Return the area a pcurve piece sweeps about a point, halved until two estimates agree.
double swept(
    const Region::Arc& arc,
    const xyz& about,
    double t0,
    double t1,
    double slack,
    int depth
) {

    const double mid = 0.5 * (t0 + t1);
    const double low = swept_estimate(
        arc,
        about,
        t0,
        mid
    );
    const double high = swept_estimate(
        arc,
        about,
        mid,
        t1
    );
    const double whole = swept_estimate(
        arc,
        about,
        t0,
        t1
    );
    const double halves = low + high;

    if (depth == 0 || std::abs(halves - whole) <= slack)
        return halves;

    const double before = swept(
        arc,
        about,
        t0,
        mid,
        slack,
        depth - 1
    );
    const double after = swept(
        arc,
        about,
        mid,
        t1,
        slack,
        depth - 1
    );

    return before + after;
}

/// Return the signed area of a loop, of a thin one with its arcs, zero within rounding.
double area(const std::vector<xyz>& polygon, const std::vector<Region::Arc>& pieces) {

    double sum = 0.0;
    double length = 0.0;
    double reach = 0.0;

    for (size_t k = 0; k < polygon.size(); ++k) {
        const xyz a = polygon[k] - polygon[0];
        const xyz b = polygon[(k + 1) % polygon.size()] - polygon[0];
        sum += 0.5 * (a[0] * b[1] - b[0] * a[1]);
        length += (b - a).length();
        reach = std::max({reach, std::abs(polygon[k][0]), std::abs(polygon[k][1])});
    }

    const bool thin = std::abs(sum) < 4e-3 * length * length;

    for (size_t k = 0; k < pieces.size() && thin; ++k) {
        if (!pieces[k].curve)
            continue;

        sum += swept(
            pieces[k],
            polygon[k],
            pieces[k].t0,
            pieces[k].t1,
            1e-12 * length * length,
            40
        );
    }

    if (std::abs(sum) > length * (1e-12 * length + 1e-15 * reach))
        return sum;

    return 0.0;
}

/// Return whether a use alone bounds an area in uv.
bool encloses(const std::vector<EdgeUse>& uses, int use) {

    std::vector<Region::Arc> arcs;
    const std::vector<xyz> polygon = loop_polygon(
        uses,
        {use},
        {0.0, 0.0},
        nullptr,
        nullptr,
        &arcs
    );

    return area(polygon, arcs) != 0.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Use placement
// ═══════════════════════════════════════════════════════════════════════════
/// Move internal pcurves by whole periods so their middles lie in the region.
void shift_onto_region(std::vector<EdgeUse>& uses, const Region& region) {

    for (EdgeUse& use : uses) {
        if (!use.internal)
            continue;

        const Point mid = use.pcurve.at(0.5);

        for (int d = 0; d < 2; ++d) {
            if (region.period[d] <= 0.0)
                continue;

            const double offset = mid[d] - region.lo[d] + region.eps;
            use.pcurve.shift[d] -= std::floor(offset / region.period[d]) * region.period[d];
        }
    }
}

/// Return the vertices of seams and closed edges, which have several places in uv.
std::set<int> shared_places(const std::vector<EdgeUse>& uses) {

    std::set<int> places;

    for (size_t i = 0; i < uses.size(); ++i) {
        const EdgeUse& a = uses[i];

        if (a.start == a.end)
            places.insert(a.start);

        for (size_t j = i + 1; j < uses.size(); ++j) {
            const EdgeUse& b = uses[j];

            if (!a.internal && !b.internal && a.image == b.image)
                places.insert({a.start, a.end});
        }
    }

    return places;
}

/// Return the vertex at an end of a use.
int vertex_at(const EdgeUse& use, bool at_end) {

    if (at_end)
        return use.end;

    return use.start;
}

/// Return the uv point at an end of a use.
Point point_at(const EdgeUse& use, bool at_end) {

    if (at_end)
        return use.pcurve.at(1.0);

    return use.pcurve.at(0.0);
}

// ═══════════════════════════════════════════════════════════════════════════
// Loop walking
// ═══════════════════════════════════════════════════════════════════════════
/// Uses around a vertex that an internal use leaves from.
struct Fan {
    int arriving = -1; // Boundary use that arrives at the vertex.
    int leaving = -1; // Boundary use that leaves the vertex.
    int bounds = 0; // Number of boundary ends at the vertex.
    int inner = 0; // Number of internal uses leaving the vertex.
};

/// Walker that joins edge uses into closed loops, turning the least clockwise at every vertex.
struct Walker {
    std::vector<EdgeUse>& uses; // Edge uses to walk.
    const Region& region; // Region of the face being split.
    std::set<int> places; // Vertices with several places in uv.
    double close = 0.0; // Distance in uv within which two ends are one.
    double node = 0.0; // Distance in uv within which two ends share a vertex.
    std::vector<xyz> p0; // Start of each use in uv.
    std::vector<xyz> p1; // End of each use in uv.
    std::vector<double> out; // Heading each use leaves its start by.
    std::vector<double> in; // Heading each use arrives at its end by.
    std::vector<int> twin; // Opposite traversal of each internal use, or -1.
    std::vector<bool> alive; // Whether each use takes part.
    std::vector<bool> used; // Whether each use lies on a loop.
    std::vector<std::vector<int>> loops; // Closed loops of use indices.

    /// Construct a walker over uses already moved onto the region.
    Walker(std::vector<EdgeUse>& edge_uses, const Region& face_region)
        : uses(edge_uses), region(face_region), places(shared_places(edge_uses)) {

        const double width = region.hi[0] - region.lo[0];
        const double height = region.hi[1] - region.lo[1];
        const double diag = std::hypot(width, height);
        close = 1e-6 * diag + 10.0 * region.eps;
        node = 1e-3 * diag + 10.0 * region.eps;
        p0.resize(uses.size());
        p1.resize(uses.size());
        out.resize(uses.size());
        in.resize(uses.size());
        twin.assign(uses.size(), -1);
        alive.assign(uses.size(), true);
        used.assign(uses.size(), false);
    }

    /// Return how far two ends at vertex v lie apart in uv beyond the gaps a and b.
    double apart(
        int v,
        const xyz& p,
        const xyz& q,
        const std::array<double, 2>& a,
        const std::array<double, 2>& b,
        bool turned
    ) const {

        std::array<double, 2> d{0.0, 0.0};

        for (int k = 0; k < 2; ++k) {
            const double period = region.period[k];
            double step = p[k] - q[k];

            if (turned && period > 0.0)
                step = std::remainder(step, period);

            step = std::abs(step);

            if (places.count(v) || (period > 0.0 && !(step < 0.5 * period)))
                d[k] = std::max(step - a[k] - b[k], 0.0);
        }

        return std::hypot(d[0], d[1]);
    }

    /// Return whether an end of use k lies beside q, a place of the same vertex.
    bool at_node(size_t k, bool at_end, const xyz& q) const {

        xyz p = p0[k];

        if (at_end)
            p = p1[k];

        const double distance = apart(
            vertex_at(uses[k], at_end),
            p,
            q,
            uses[k].gap,
            {0.0, 0.0},
            true
        );

        return distance <= node;
    }

    /// Return the whole periods between two points where the region runs on past a period.
    std::array<double, 2> whole_turn(const Point& from, const Point& to) const {

        std::array<double, 2> turn{0.0, 0.0};

        for (int d = 0; d < 2; ++d) {
            const double period = region.period[d];

            if (period > 0.0 && region.hi[d] - region.lo[d] > period + region.eps)
                turn[d] = std::round((to[d] - from[d]) / period) * period;
        }

        return turn;
    }

    /// Move use i into the turn of a placed use it meets, far or near, and return whether one does.
    bool place_use(size_t i, bool far, const std::vector<bool>& placed) {

        for (size_t k = 0; k < uses.size(); ++k) {
            for (int ends = 0; ends < 4 && placed[k]; ++ends) {
                const bool own_end = (ends & 1) != 0;
                const bool other_end = (ends & 2) != 0;
                const int v = vertex_at(uses[i], own_end);

                if (v != vertex_at(uses[k], other_end))
                    continue;

                const Point own = point_at(uses[i], own_end);
                const Point other = point_at(uses[k], other_end);
                const std::array<double, 2> turn = whole_turn(own, other);

                if ((turn[0] != 0.0 || turn[1] != 0.0) != far)
                    continue;

                const double distance = apart(
                    v,
                    other,
                    {own[0] + turn[0], own[1] + turn[1], 0},
                    uses[i].gap,
                    uses[k].gap,
                    false
                );

                if (distance > node)
                    continue;

                uses[i].pcurve.shift[0] += turn[0];
                uses[i].pcurve.shift[1] += turn[1];
                return true;
            }
        }

        return false;
    }

    /// Move every internal use into the turn of the uses it ends on.
    void place_internal_uses() {

        std::vector<bool> placed(uses.size());

        for (size_t i = 0; i < uses.size(); ++i)
            placed[i] = !uses[i].internal;

        bool moved = true;

        for (size_t pass = 0; pass <= uses.size() && moved; ++pass) {
            moved = false;

            for (int far = 0; far < 2 && !moved; ++far) {
                for (size_t i = 0; i < uses.size(); ++i) {
                    if (placed[i] || !place_use(i, far == 1, placed))
                        continue;

                    placed[i] = true;
                    moved = true;
                }
            }
        }
    }

    /// Return the index of the opposite traversal of internal use i, or -1.
    int find_twin(size_t i) const {

        int found = -1;

        for (size_t j = 0; j < uses.size(); ++j) {
            if (j == i || !uses[i].internal || !uses[j].internal)
                continue;

            if (uses[j].image == uses[i].image && uses[j].reversed != uses[i].reversed)
                found = static_cast<int>(j);
        }

        return found;
    }

    /// Measure the ends, headings and twin of every use.
    void measure() {

        std::map<int, double> held;

        for (const EdgeUse& use : uses) {
            const double gap = std::max(use.gap[0], use.gap[1]);

            for (int v : {use.start, use.end})
                held[v] = std::min(held.try_emplace(v, 1e300).first->second, gap);
        }

        for (size_t i = 0; i < uses.size(); ++i) {
            p0[i] = uses[i].pcurve.at(0.0);
            p1[i] = uses[i].pcurve.at(1.0);
            out[i] = heading(uses[i].pcurve, false, held[uses[i].start]);
            in[i] = heading(uses[i].pcurve, true, held[uses[i].end]);
            twin[i] = find_twin(i);
        }
    }

    /// Take a use and its twin out of the walk.
    void drop_pair(size_t i) {
        alive[i] = false;
        alive[twin[i]] = false;
    }

    /// Return whether internal use i is alive with its twin.
    bool is_paired(size_t i) const {
        return alive[i] && uses[i].internal && twin[i] >= 0;
    }

    /// Drop closed internal uses that shrink to a point.
    void drop_points() {

        for (size_t i = 0; i < uses.size(); ++i) {
            if (!is_paired(i) || uses[i].start != uses[i].end || p0[i].distance(p1[i]) > close)
                continue;

            if (p0[i].distance(uses[i].pcurve.at(0.5)) > close)
                continue;

            if (!encloses(uses, static_cast<int>(i)))
                drop_pair(i);
        }
    }

    /// Return the number of living ends at vertex v beside q.
    int degree(int v, const xyz& q) const {

        int count = 0;

        for (size_t k = 0; k < uses.size(); ++k) {
            if (!alive[k])
                continue;

            if (uses[k].start == v && at_node(k, false, q))
                ++count;

            if (uses[k].end == v && at_node(k, true, q))
                ++count;
        }

        return count;
    }

    /// Drop internal uses that dangle, until none does.
    void prune_dangling() {

        bool pruned = true;

        for (size_t pass = 0; pass <= uses.size() && pruned; ++pass) {
            pruned = false;

            for (size_t i = 0; i < uses.size(); ++i) {
                if (!is_paired(i))
                    continue;

                if (degree(uses[i].start, p0[i]) > 2 && degree(uses[i].end, p1[i]) > 2)
                    continue;

                drop_pair(i);
                pruned = true;
            }
        }
    }

    /// Return the uses around the start of use i.
    Fan fan_at_start(size_t i) const {

        Fan fan;
        const int v = uses[i].start;

        for (size_t k = 0; k < uses.size(); ++k) {
            if (!alive[k])
                continue;

            const bool leaves = uses[k].start == v && at_node(k, false, p0[i]);
            const bool arrives = uses[k].end == v && at_node(k, true, p0[i]);

            if (uses[k].internal) {
                fan.inner += leaves;
                continue;
            }

            fan.bounds += leaves + arrives;

            if (leaves)
                fan.leaving = static_cast<int>(k);

            if (arrives)
                fan.arriving = static_cast<int>(k);
        }

        return fan;
    }

    /// Return the heading of use i held between the two boundary uses of its fan.
    double refined_heading(size_t i, const Fan& fan, double sector) const {

        const double arriving = in[fan.arriving];
        const double inward = out[fan.leaving] + 1e-14;
        double angle = out[i];

        if (fan.inner == 1)
            angle = inward;

        for (double f : {0.3, 0.2, 0.1, 0.05, 1e-2, 1e-3}) {
            const Point q = uses[i].pcurve.at(f);
            const double chord = std::atan2(q[1] - p0[i][1], q[0] - p0[i][0]);

            if (clockwise(arriving, chord) < sector)
                angle = chord;
        }

        if (angle != out[i] || fan.inner != 2 || clockwise(arriving, out[i]) <= sector)
            return angle;

        if (clockwise(arriving, inward) < sector)
            return inward;

        return out[fan.leaving] + sector * 0.5;
    }

    /// Turn internal uses that leave along the boundary to between its two uses.
    void refine_headings() {

        for (size_t i = 0; i < uses.size(); ++i) {
            if (!alive[i] || !uses[i].internal)
                continue;

            const Fan fan = fan_at_start(i);

            if (fan.bounds != 2 || fan.arriving < 0 || fan.leaving < 0)
                continue;

            const double sector = clockwise(in[fan.arriving], out[fan.leaving]);

            if (clockwise(in[fan.arriving], out[i]) < sector)
                continue;

            const double angle = refined_heading(i, fan, sector);

            if (twin[i] >= 0 && angle != out[i])
                in[twin[i]] = angle + std::numbers::pi;

            out[i] = angle;
        }
    }

    /// Cut the closed tail off a walk into the loops and return whether there was one.
    bool cut_closed_tail(std::vector<int>& walk) {

        const int cur = walk.back();

        for (size_t i = walk.size(); i-- > 0;) {
            if (uses[walk[i]].start != uses[cur].end)
                continue;

            const double distance = apart(
                uses[cur].end,
                p0[walk[i]],
                p1[cur],
                uses[cur].gap,
                {0.0, 0.0},
                false
            );

            if (distance > close || (i + 1 == walk.size() && !encloses(uses, cur)))
                continue;

            std::vector<int> tail(walk.begin() + static_cast<std::ptrdiff_t>(i), walk.end());
            walk.resize(i);

            if (tail.size() != 2 || twin[tail[0]] != tail[1])
                loops.push_back(std::move(tail));

            return true;
        }

        return false;
    }

    /// Return the free uses that start at the vertex a walk has arrived at.
    std::vector<int> ways_on(const std::vector<int>& walk) const {

        std::vector<int> ways;

        for (size_t k = 0; k < uses.size(); ++k) {
            const int way = static_cast<int>(k);

            if (!alive[k] || (used[k] && way != walk.front()))
                continue;

            if (uses[k].start == uses[walk.back()].end)
                ways.push_back(way);
        }

        return ways;
    }

    /// Return whether only the return of use cur leaves where it arrives, others a period away.
    bool is_wrapped(int cur, const std::vector<int>& ways) const {

        double onward = 1e300;

        for (int k : ways) {
            if (k == twin[cur])
                continue;

            const double distance = apart(
                uses[cur].end,
                p0[k],
                p1[cur],
                uses[cur].gap,
                {0.0, 0.0},
                false
            );
            onward = std::min(onward, distance);
        }

        return onward > node;
    }

    /// Return the ways that leave from the place nearest to where use cur arrives.
    std::vector<int> nearest_ways(int cur, const std::vector<int>& ways) const {

        const bool wrapped = is_wrapped(cur, ways);
        std::vector<double> distances;
        double nearest = 1e300;

        for (int k : ways) {
            distances.push_back(apart(
                uses[cur].end,
                p0[k],
                p1[cur],
                uses[k].gap,
                uses[cur].gap,
                wrapped
            ));
            nearest = std::min(nearest, distances.back());
        }

        std::vector<int> kept;

        for (size_t w = 0; w < ways.size(); ++w)
            if (!(distances[w] > nearest + close))
                kept.push_back(ways[w]);

        return kept;
    }

    /// Return the use that continues a walk, or -1.
    int next_use(const std::vector<int>& walk) const {

        const int cur = walk.back();
        int best = -1;
        double best_angle = 1e300;
        int only_inside = -1;
        int inside_count = 0;

        for (int k : nearest_ways(cur, ways_on(walk))) {
            double angle = 3.0 * std::numbers::pi;

            if (k != twin[cur])
                angle = clockwise(in[cur], out[k]);

            if (angle < best_angle) {
                best_angle = angle;
                best = k;
            }

            if (uses[k].internal && k != twin[cur]) {
                only_inside = k;
                ++inside_count;
            }
        }

        if (!uses[cur].internal && inside_count == 1)
            return only_inside;

        return best;
    }

    /// Walk from a use until its loop closes and return whether it does.
    bool walk_from(size_t start) {

        std::vector<int> walk{static_cast<int>(start)};
        used[start] = true;

        for (size_t step = 0; step <= 2 * uses.size(); ++step) {
            if (cut_closed_tail(walk)) {
                if (walk.empty())
                    return true;

                continue;
            }

            const int next = next_use(walk);

            if (next < 0)
                return false;

            if (next == walk.front()) {
                loops.push_back(std::move(walk));
                return true;
            }

            used[next] = true;
            walk.push_back(next);
        }

        return false;
    }

    /// Join the uses into loops, logging every walk that stays open.
    void build_loops(std::vector<std::string>& log) {

        place_internal_uses();
        measure();
        drop_points();
        prune_dangling();
        refine_headings();

        for (size_t s = 0; s < uses.size(); ++s) {
            if (used[s] || !alive[s])
                continue;

            if (!walk_from(s))
                log.push_back("face split: open loop");
        }
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Face assembly
// ═══════════════════════════════════════════════════════════════════════════
/// Closed loop of uses with its samples in uv.
struct Loop {
    std::vector<int> uses; // Use indices in walking order.
    std::vector<xyz> polygon; // Samples in uv.
    std::vector<Region::Arc> pieces; // Pcurve piece of each polygon segment.
    xyz end; // Where the last use arrives.
    double area = 0.0; // Signed area in uv.
    int winding = -1; // Periodic direction it runs once around, or -1.
};

/// Loop around a periodic surface, by its level across the period.
struct Ring {
    double level = 0.0; // Mean parameter across the period.
    bool below = false; // Whether it bounds its face from below.
    int loop = -1; // Loop index.
};

/// Order of rings by level, of two at one level first the one bounding from above.
struct RingOrder {
    double close = 0.0; // Difference within which two levels are one.

    /// Return whether ring x comes before ring y.
    bool operator()(const Ring& x, const Ring& y) const {

        if (std::abs(x.level - y.level) > close)
            return x.level < y.level;

        return std::tie(x.below, x.loop) < std::tie(y.below, y.loop);
    }
};

/// Face of the split with the region its outer boundary encloses.
struct SplitFace {
    std::vector<std::vector<int>> loops; // Loops of use indices, outer first.
    int outer = -1; // Outer loop index, -1 for a band.
    std::vector<int> images; // Sorted edge images of the outer loop.
    Region region; // Region inside the outer boundary.
};

/// Return the sorted edge images of a loop.
std::vector<int> loop_images(const std::vector<EdgeUse>& uses, const std::vector<int>& loop) {

    std::vector<int> images;

    for (int k : loop)
        images.push_back(uses[k].image);

    std::sort(images.begin(), images.end());

    return images;
}

/// Sample the loops of a walk and measure their areas and windings.
std::vector<Loop> sampled_loops(const Walker& walker) {

    const Region& region = walker.region;
    std::array<double, 2> period{0.0, 0.0};

    if (region.whole)
        period = region.period;

    std::vector<Loop> loops(walker.loops.size());

    for (size_t i = 0; i < loops.size(); ++i) {
        Loop& loop = loops[i];
        loop.uses = walker.loops[i];
        loop.polygon = loop_polygon(
            walker.uses,
            loop.uses,
            period,
            &loop.end,
            nullptr,
            &loop.pieces
        );

        if (!region.whole)
            loop.end = walker.p1[loop.uses.back()];

        loop.area = area(loop.polygon, loop.pieces);
        loop.winding = region.winding(loop.polygon.front(), loop.end);
    }

    return loops;
}

/// Return the loops around the surface in order across the period.
std::vector<Ring> sorted_rings(const std::vector<Loop>& loops, double close) {

    std::vector<Ring> rings;

    for (size_t i = 0; i < loops.size(); ++i) {
        const Loop& loop = loops[i];
        const int d = loop.winding;

        if (d < 0)
            continue;

        double level = 0.0;

        for (const xyz& p : loop.polygon)
            level += p[1 - d] / loop.polygon.size();

        const bool forward = loop.end[d] > loop.polygon.front()[d];
        rings.push_back({level, forward == (d == 0), static_cast<int>(i)});
    }

    std::sort(rings.begin(), rings.end(), RingOrder{close});

    return rings;
}

/// Return the face between two loops around the surface.
SplitFace band_face(const Region& region, const Loop& below, const Loop& above) {

    SplitFace face;
    face.loops = {below.uses, above.uses};
    face.region.eps = region.eps;
    face.region.period = region.period;
    face.region.add_loop(below.polygon, below.winding, below.pieces);
    face.region.add_loop(above.polygon, above.winding, above.pieces);

    return face;
}

/// Pair the loops around the surface into bands, logging every one left over.
std::vector<SplitFace> band_faces(
    const Region& region,
    const std::vector<Loop>& loops,
    double close,
    std::vector<std::string>& log
) {

    std::vector<SplitFace> faces;
    const std::vector<Ring> rings = sorted_rings(loops, close);

    for (size_t k = 0; k < rings.size(); ++k) {
        const Loop& loop = loops[rings[k].loop];
        const bool paired = rings[k].below && k + 1 < rings.size() && !rings[k + 1].below;

        if (!paired || loops[rings[k + 1].loop].winding != loop.winding) {
            log.push_back("face split: a loop around the surface without its partner");
            continue;
        }

        faces.push_back(band_face(region, loop, loops[rings[k + 1].loop]));
        ++k;
    }

    return faces;
}

/// Return the face inside a counterclockwise loop.
SplitFace outer_face(
    const std::vector<EdgeUse>& uses,
    const Region& region,
    const Loop& loop,
    int index
) {

    SplitFace face;
    face.loops = {loop.uses};
    face.outer = index;
    face.images = loop_images(uses, loop.uses);
    face.region.eps = region.eps;
    face.region.whole = region.whole;

    if (region.whole)
        face.region.period = region.period;

    face.region.add_loop(loop.polygon, -1, loop.pieces);

    return face;
}

/// Return a positive count where a polygon lies inside a region.
int inside_count(const Region& region, const std::vector<xyz>& polygon) {

    const size_t n = polygon.size();

    if (n > 6) {
        const int first = region.state(polygon[0]);
        const int second = region.state(polygon[n / 3]);
        const int third = region.state(polygon[2 * n / 3]);

        if (first == second && second == third && first != 0)
            return first;
    }

    int count = 0;

    for (const xyz& p : polygon)
        count += region.state(p);

    return count;
}

/// Return the index of the smallest face that holds a hole, a band last, or -1.
int face_around(
    const std::vector<SplitFace>& faces,
    const std::vector<Loop>& loops,
    const Loop& hole,
    const std::vector<int>& images
) {

    int best = -1;

    for (size_t f = 0; f < faces.size(); ++f) {
        const int outer = faces[f].outer;

        if (outer >= 0 && faces[f].images == images)
            continue;

        if (inside_count(faces[f].region, hole.polygon) <= 0)
            continue;

        const bool first = best < 0 || faces[best].outer < 0;

        if (first || (outer >= 0 && loops[outer].area < loops[faces[best].outer].area))
            best = static_cast<int>(f);
    }

    return best;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Face splitting
// ═══════════════════════════════════════════════════════════════════════════
std::vector<xyz> loop_polygon(
    const std::vector<EdgeUse>& uses,
    const std::vector<int>& loop,
    const std::array<double, 2>& period,
    xyz* end,
    std::vector<std::array<double, 2>>* turns,
    std::vector<Region::Arc>* pieces
) {

    std::vector<xyz> polygon;
    std::vector<Region::Arc> arcs;

    for (int i : loop) {
        const Span& c = uses[i].pcurve;
        std::array<double, 2> turn{0.0, 0.0};

        for (int d = 0; d < 2 && !polygon.empty(); ++d)
            if (period[d] > 0.0)
                turn[d] = std::round((polygon.back()[d] - c.at(0.0)[d]) / period[d]) * period[d];

        sample(
            *c.curve,
            c.t0,
            c.t1,
            {c.shift[0] + turn[0], c.shift[1] + turn[1]},
            polygon,
            arcs
        );

        if (turns)
            turns->push_back(turn);
    }

    if (end)
        *end = polygon.back();

    if (met(polygon.back(), polygon.front()))
        polygon.pop_back();

    if (pieces)
        *pieces = std::move(arcs);

    return polygon;
}

std::vector<std::vector<std::vector<int>>> build_faces(
    std::vector<EdgeUse>& uses,
    const Region& region,
    std::vector<std::string>& log
) {

    shift_onto_region(uses, region);
    Walker walker(uses, region);
    walker.build_loops(log);

    const std::vector<Loop> loops = sampled_loops(walker);
    std::vector<SplitFace> split = band_faces(
        region,
        loops,
        walker.close,
        log
    );

    for (size_t i = 0; i < loops.size(); ++i)
        if (loops[i].winding < 0 && loops[i].area > 0.0)
            split.push_back(outer_face(
                uses,
                region,
                loops[i],
                static_cast<int>(i)
            ));

    for (const Loop& loop : loops) {
        if (loop.winding >= 0 || loop.area >= 0.0)
            continue;

        const int best = face_around(
            split,
            loops,
            loop,
            loop_images(uses, loop.uses)
        );

        if (best >= 0)
            split[best].loops.push_back(loop.uses);
        else
            log.push_back("face split: hole outside every outer loop");
    }

    std::vector<std::vector<std::vector<int>>> faces;

    for (SplitFace& face : split)
        faces.push_back(std::move(face.loops));

    return faces;
}

}
