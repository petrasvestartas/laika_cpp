#include "bop_builder_face.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

namespace laika_cpp::bop {
namespace {

/// Angle2D: the direction of a use at its end, by its chord to where it has left its tangent by the tolerance there: of uses tangent to each other the one that bends more turns more
double heading(const Span& c, bool at_end, double tolerance) {
    const Point end = c.at(at_end ? 1.0 : 0.0);
    const std::vector<Vector> d = c.curve->evaluate(at_end ? c.t1 : c.t0, 2);
    const double speed = std::hypot(d[1][0], d[1][1]), bend = std::abs(d[1][0] * d[2][1] - d[1][1] * d[2][0]) / std::max(speed * speed * speed, 1e-300);
    const double turn = std::acos(1.0 / (1.0 + tolerance * bend));
    for (double f : {turn > 0.0 ? std::min(turn / (bend * speed * std::abs(c.t1 - c.t0)), 0.05) : 1e-4, 1e-4, 1e-3, 1e-2, 1e-1}) {
        const Point q = c.at(at_end ? 1.0 - f : f);
        const double dx = at_end ? end[0] - q[0] : q[0] - end[0], dy = at_end ? end[1] - q[1] : q[1] - end[1];
        if (std::hypot(dx, dy) > 1e-13)
            return std::atan2(dy, dx);
    }
    return 0.0;
}

/// The area a pcurve piece sweeps about a point, halved until two estimates agree: beside a pole it turns within a hair of its range
double swept(const Region::Arc& arc, const xyz& about, double t0, double t1, double slack, int depth) {
    const auto estimate = [&](double a, double b) {
        double sum = 0.0;
        for (const auto& [at, weight] : {std::pair{-0.5 * std::sqrt(0.6), 5.0 / 36.0}, std::pair{0.0, 8.0 / 36.0}, std::pair{0.5 * std::sqrt(0.6), 5.0 / 36.0}}) {
            const std::vector<Vector> d = arc.curve->evaluate(0.5 * (a + b) + at * (b - a), 1);
            sum += weight * (b - a) * ((d[0][0] + arc.turn[0] - about[0]) * d[1][1] - (d[0][1] + arc.turn[1] - about[1]) * d[1][0]);
        }
        return sum;
    };
    const double mid = 0.5 * (t0 + t1), halves = estimate(t0, mid) + estimate(mid, t1);
    if (depth == 0 || std::abs(halves - estimate(t0, t1)) <= slack)
        return halves;
    return swept(arc, about, t0, mid, slack, depth - 1) + swept(arc, about, mid, t1, slack, depth - 1);
}

/// The area of a loop: its polygon's, and of a thin one, whose chords cut off more than it holds, also that between the chords and their curves. Zero only within the rounding of its own length: PerformAreas makes a face of the smallest loop
double area(const std::vector<xyz>& polygon, const std::vector<Region::Arc>& pieces) {
    double sum = 0.0, round = 0.0, reach = 0.0;
    for (size_t k = 0; k < polygon.size(); ++k) {
        const xyz a = polygon[k] - polygon[0], b = polygon[(k + 1) % polygon.size()] - polygon[0];
        sum += 0.5 * (a[0] * b[1] - b[0] * a[1]);
        round += (b - a).length();
        reach = std::max({reach, std::abs(polygon[k][0]), std::abs(polygon[k][1])});
    }
    const bool thin = std::abs(sum) < 4e-3 * round * round;
    for (size_t k = 0; k < pieces.size() && thin; ++k)
        sum += !pieces[k].curve ? 0.0 : swept(pieces[k], polygon[k], pieces[k].t0, pieces[k].t1, 1e-12 * round * round, 40);
    return std::abs(sum) > round * (1e-12 * round + 1e-15 * reach) ? sum : 0.0;
}

}

std::vector<xyz> loop_polygon(const std::vector<EdgeUse>& uses, const std::vector<int>& loop, const std::array<double, 2>& period, xyz* end, std::vector<std::array<double, 2>>* turns, std::vector<Region::Arc>* pieces) {
    std::vector<xyz> polygon;
    std::vector<Region::Arc> arcs;
    for (int i : loop) {
        const Span& c = uses[i].pcurve;
        std::array<double, 2> turn{0.0, 0.0};
        for (int d = 0; d < 2 && !polygon.empty(); ++d)
            if (period[d] > 0.0)
                turn[d] = std::round((polygon.back()[d] - c.at(0.0)[d]) / period[d]) * period[d];
        sample(*c.curve, c.t0, c.t1, {c.shift[0] + turn[0], c.shift[1] + turn[1]}, polygon, arcs);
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

std::vector<std::vector<std::vector<int>>> build_faces(std::vector<EdgeUse>& uses, const Region& region, std::vector<std::string>& log) {
    const size_t n = uses.size();
    for (EdgeUse& use : uses) {
        if (!use.internal)
            continue;
        const Point mid = use.pcurve.at(0.5);
        for (int d = 0; d < 2; ++d)
            if (region.period[d] > 0.0)
                use.pcurve.shift[d] -= std::floor((mid[d] - region.lo[d] + region.eps) / region.period[d]) * region.period[d];
    }
    // WireSplitter's aVertMap: only a vertex of a seam, of a closed or of a degenerated edge has several places in uv.
    std::set<int> places;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i; j < n; ++j)
            if (i == j ? uses[i].start == uses[i].end : !uses[i].internal && !uses[j].internal && uses[i].image == uses[j].image)
                places.insert({uses[i].start, uses[i].end});
    // How far two ends at vertex v lie apart in uv beyond its tolerance in u and in v, whole periods aside where the surface may have turned.
    const auto apart = [&](int v, const xyz& p, const xyz& q, const std::array<double, 2>& a, const std::array<double, 2>* b = nullptr, bool turned = true) {
        double d[2];
        for (int k = 0; k < 2; ++k) {
            d[k] = std::abs(turned && region.period[k] > 0.0 ? std::remainder(p[k] - q[k], region.period[k]) : p[k] - q[k]);
            const bool met = !places.count(v) && (region.period[k] <= 0.0 || d[k] < 0.5 * region.period[k]);
            d[k] = met ? 0.0 : std::max(d[k] - a[k] - (b ? (*b)[k] : 0.0), 0.0);
        }
        return std::hypot(d[0], d[1]);
    };
    // A face that runs on past a period holds a place of its surface once in every turn: an internal use lies in the turn of the uses it ends on, the one it was given in where they are met there.
    std::vector<bool> placed(n);
    for (size_t i = 0; i < n; ++i)
        placed[i] = !uses[i].internal;
    for (bool moved = true; moved;) {
        moved = false;
        for (int far = 0; far < 2 && !moved; ++far)
            for (size_t i = 0; i < n; ++i)
                for (size_t k = 0; k < n && !placed[i]; ++k)
                    for (int ends = 0; ends < 4 && placed[k] && !placed[i]; ++ends) {
                        if ((ends & 1 ? uses[i].end : uses[i].start) != (ends & 2 ? uses[k].end : uses[k].start))
                            continue;
                        const Point own = uses[i].pcurve.at(ends & 1 ? 1.0 : 0.0), other = uses[k].pcurve.at(ends & 2 ? 1.0 : 0.0);
                        std::array<double, 2> turn{0.0, 0.0};
                        for (int d = 0; d < 2; ++d)
                            if (region.period[d] > 0.0 && region.hi[d] - region.lo[d] > region.period[d] + region.eps)
                                turn[d] = std::round((other[d] - own[d]) / region.period[d]) * region.period[d];
                        if ((turn[0] != 0.0 || turn[1] != 0.0) != (far == 1))
                            continue;
                        if (apart(ends & 1 ? uses[i].end : uses[i].start, other, {own[0] + turn[0], own[1] + turn[1], 0}, uses[i].gap, &uses[k].gap, false) > 1e-3 * std::hypot(region.hi[0] - region.lo[0], region.hi[1] - region.lo[1]) + 10.0 * region.eps)
                            continue;
                        uses[i].pcurve.shift[0] += turn[0];
                        uses[i].pcurve.shift[1] += turn[1];
                        placed[i] = moved = true;
                    }
    }
    std::vector<xyz> p0(n), p1(n);
    std::vector<double> out(n), in(n);
    std::vector<int> twin(n, -1);
    std::map<int, double> held; // Tolerance2D, one for all the uses of a vertex
    for (const EdgeUse& use : uses)
        for (int v : {use.start, use.end})
            held[v] = std::min(held.try_emplace(v, 1e300).first->second, std::max(use.gap[0], use.gap[1]));
    for (size_t i = 0; i < n; ++i) {
        p0[i] = uses[i].pcurve.at(0.0);
        p1[i] = uses[i].pcurve.at(1.0);
        out[i] = heading(uses[i].pcurve, false, held[uses[i].start]);
        in[i] = heading(uses[i].pcurve, true, held[uses[i].end]);
        for (size_t j = 0; j < n; ++j)
            if (j != i && uses[i].internal && uses[j].internal && uses[j].image == uses[i].image && uses[j].reversed != uses[i].reversed)
                twin[i] = static_cast<int>(j);
    }
    const double diag = std::hypot(region.hi[0] - region.lo[0], region.hi[1] - region.lo[1]);
    const double near = 1e-6 * diag + 10.0 * region.eps, node = 1e-3 * diag + 10.0 * region.eps;
    const auto encloses = [&](int use) {
        std::vector<Region::Arc> arcs;
        const std::vector<xyz> polygon = loop_polygon(uses, {use}, {0.0, 0.0}, nullptr, nullptr, &arcs);
        return area(polygon, arcs) != 0.0;
    };
    std::vector<bool> alive(n, true);
    for (size_t i = 0; i < n; ++i)
        if (alive[i] && uses[i].internal && twin[i] >= 0 && uses[i].start == uses[i].end
            && p0[i].distance(p1[i]) <= near
            && p0[i].distance(uses[i].pcurve.at(0.5)) <= near
            && !encloses(static_cast<int>(i)))
            alive[i] = alive[twin[i]] = false;
    const auto degree = [&](int v, const xyz& q) {
        int count = 0;
        for (size_t k = 0; k < n; ++k)
            if (alive[k])
                count += (uses[k].start == v && apart(v, p0[k], q, uses[k].gap) <= node) + (uses[k].end == v && apart(v, p1[k], q, uses[k].gap) <= node);
        return count;
    };
    for (bool pruned = true; pruned;) {
        pruned = false;
        for (size_t i = 0; i < n; ++i)
            if (alive[i] && uses[i].internal && twin[i] >= 0
                && (degree(uses[i].start, p0[i]) <= 2 || degree(uses[i].end, p1[i]) <= 2)) {
                alive[i] = alive[twin[i]] = false;
                pruned = true;
            }
    }
    const auto clockwise = [](double arriving, double leaving) {
        double angle = std::fmod(arriving + Tolerance::PI - leaving, 2.0 * Tolerance::PI);
        if (angle < 0.0)
            angle += 2.0 * Tolerance::PI;
        return angle < 1e-14 ? 2.0 * Tolerance::PI : angle;
    };
    // RefineAngles: at a vertex of two boundary uses an internal use leaves between them. One that leaves along the boundary is measured farther out, by its chord, and the only one there is put just inside.
    for (size_t i = 0; i < n; ++i) {
        if (!alive[i] || !uses[i].internal)
            continue;
        int arriving = -1, leaving = -1, bounds = 0, inner = 0;
        for (size_t k = 0; k < n; ++k) {
            if (!alive[k])
                continue;
            const bool leaves = uses[k].start == uses[i].start && apart(uses[i].start, p0[k], p0[i], uses[k].gap) <= node, arrives = uses[k].end == uses[i].start && apart(uses[i].start, p1[k], p0[i], uses[k].gap) <= node;
            if (uses[k].internal)
                inner += leaves;
            else {
                bounds += leaves + arrives;
                leaving = leaves ? static_cast<int>(k) : leaving;
                arriving = arrives ? static_cast<int>(k) : arriving;
            }
        }
        if (bounds != 2 || arriving < 0 || leaving < 0)
            continue;
        const double sector = clockwise(in[arriving], out[leaving]);
        if (clockwise(in[arriving], out[i]) < sector)
            continue;
        double angle = inner == 1 ? out[leaving] + 1e-14 : out[i];
        for (double f : {0.3, 0.2, 0.1, 0.05, 1e-2, 1e-3}) {
            const Point q = uses[i].pcurve.at(f);
            const double chord = std::atan2(q[1] - p0[i][1], q[0] - p0[i][0]);
            if (clockwise(in[arriving], chord) < sector)
                angle = chord;
        }
        if (angle == out[i] && inner == 2) {
            const double half = clockwise(in[arriving], out[i]);
            angle = half <= sector ? out[i] : (clockwise(in[arriving], out[leaving] + 1e-14) < sector ? out[leaving] + 1e-14 : out[leaving] + sector * 0.5);
        }
        if (twin[i] >= 0 && angle != out[i])
            in[twin[i]] = angle + Tolerance::PI;
        out[i] = angle;
    }
    std::vector<bool> used(n, false);
    std::vector<std::vector<int>> loops;
    for (size_t s = 0; s < n; ++s) {
        if (used[s] || !alive[s])
            continue;
        std::vector<int> loop{static_cast<int>(s)};
        used[s] = true;
        int cur = static_cast<int>(s);
        bool closed = false;
        for (size_t step = 0; step <= 2 * n; ++step) {
            bool popped = false;
            for (size_t i = loop.size(); i-- > 0;) {
                if (uses[loop[i]].start != uses[cur].end || apart(uses[cur].end, p0[loop[i]], p1[cur], uses[cur].gap, nullptr, false) > near)
                    continue;
                if (i + 1 == loop.size() && !encloses(cur))
                    continue;
                std::vector<int> sub(loop.begin() + static_cast<std::ptrdiff_t>(i), loop.end());
                loop.resize(i);
                if (!(sub.size() == 2 && twin[sub[0]] == sub[1]))
                    loops.push_back(std::move(sub));
                if (loop.empty())
                    closed = true;
                else
                    cur = loop.back();
                popped = true;
                break;
            }
            if (closed)
                break;
            if (popped)
                continue;
            const int head = loop.front();
            // The next use leaves from where this one arrives; where only its own return does, the surface is periodic there and the others leave a whole period away.
            double onward = 1e300, nearest = 1e300;
            for (size_t k = 0; k < n; ++k)
                if (alive[k] && (!used[k] || static_cast<int>(k) == head) && uses[k].start == uses[cur].end && static_cast<int>(k) != twin[cur])
                    onward = std::min(onward, apart(uses[cur].end, p0[k], p1[cur], uses[cur].gap, nullptr, false));
            const bool wrapped = onward > node;
            const auto distance = [&](size_t k) { return apart(uses[cur].end, p0[k], p1[cur], uses[k].gap, &uses[cur].gap, wrapped); };
            for (size_t k = 0; k < n; ++k)
                if (alive[k] && (!used[k] || static_cast<int>(k) == head) && uses[k].start == uses[cur].end)
                    nearest = std::min(nearest, distance(k));
            int best = -1;
            double best_angle = 1e300;
            int only_inside = -1;
            int inside_count = 0;
            for (size_t k = 0; k < n; ++k) {
                if (!alive[k] || (used[k] && static_cast<int>(k) != head) || uses[k].start != uses[cur].end || distance(k) > nearest + near)
                    continue;
                double angle = clockwise(in[cur], out[k]);
                if (static_cast<int>(k) == twin[cur])
                    angle = 3.0 * Tolerance::PI;
                if (angle < best_angle) {
                    best_angle = angle;
                    best = static_cast<int>(k);
                }
                if (uses[k].internal && static_cast<int>(k) != twin[cur]) {
                    only_inside = static_cast<int>(k);
                    ++inside_count;
                }
            }
            if (!uses[cur].internal && inside_count == 1 && only_inside != best)
                best = only_inside;
            if (best < 0)
                break;
            if (best == head) {
                loops.push_back(std::move(loop));
                closed = true;
                break;
            }
            used[best] = true;
            loop.push_back(best);
            cur = best;
        }
        if (!closed)
            log.push_back("face split: open loop");
    }
    std::vector<std::vector<xyz>> polygons;
    std::vector<std::vector<Region::Arc>> pieces(loops.size());
    std::vector<xyz> ends(loops.size());
    std::vector<double> areas;
    const std::array<double, 2> turn = region.whole ? region.period : std::array<double, 2>{0.0, 0.0};
    for (size_t i = 0; i < loops.size(); ++i) {
        polygons.push_back(loop_polygon(uses, loops[i], turn, &ends[i], nullptr, &pieces[i]));
        if (!region.whole)
            ends[i] = p1[loops[i].back()];
        areas.push_back(area(polygons.back(), pieces[i]));
    }
    const auto images = [&](const std::vector<int>& loop) {
        std::vector<int> result;
        for (int k : loop)
            result.push_back(uses[k].image);
        std::sort(result.begin(), result.end());
        return result;
    };
    std::vector<std::vector<std::vector<int>>> faces;
    std::vector<int> outer_of;
    // A loop that runs once around a periodic surface closes no area: with the next such loop across the period it bounds a band (the face lies to its left).
    std::vector<int> winds(loops.size(), -1);
    std::vector<std::tuple<double, bool, int>> around; // level across the period, whether the face lies above, loop
    for (size_t i = 0; i < loops.size(); ++i) {
        winds[i] = region.winding(polygons[i].front(), ends[i]);
        if (winds[i] < 0)
            continue;
        double level = 0.0;
        for (const xyz& p : polygons[i])
            level += p[1 - winds[i]] / polygons[i].size();
        around.push_back({level, (ends[i][winds[i]] > polygons[i].front()[winds[i]]) == (winds[i] == 0), static_cast<int>(i)});
    }
    // Two ways along one edge lie at one level to rounding: the one whose face lies below comes first.
    std::sort(around.begin(), around.end(), [&](const auto& x, const auto& y) {
        return std::abs(std::get<0>(x) - std::get<0>(y)) > near ? std::get<0>(x) < std::get<0>(y) : std::tie(std::get<1>(x), std::get<2>(x)) < std::tie(std::get<1>(y), std::get<2>(y));
    });
    std::vector<Region> bands;
    for (size_t k = 0; k < around.size(); ++k) {
        const auto [level, below, i] = around[k];
        const int d = winds[i], partner = below && k + 1 < around.size() && !std::get<1>(around[k + 1]) ? std::get<2>(around[k + 1]) : -1;
        if (partner >= 0 && winds[partner] == d) {
            outer_of.push_back(-static_cast<int>(bands.size()) - 1);
            faces.push_back({loops[i], loops[partner]});
            Region band;
            band.eps = region.eps;
            band.period = region.period;
            band.add_loop(polygons[i], d, pieces[i]);
            band.add_loop(polygons[partner], d, pieces[partner]);
            bands.push_back(std::move(band));
            ++k;
        } else
            log.push_back("face split: a loop around the surface without its partner");
    }
    for (size_t i = 0; i < loops.size(); ++i)
        if (winds[i] < 0 && areas[i] > 0.0) {
            outer_of.push_back(static_cast<int>(i));
            faces.push_back({loops[i]});
        }
    std::vector<Region> outer_regions(outer_of.size());
    std::vector<std::vector<int>> outer_images(outer_of.size());
    for (size_t f = 0; f < outer_of.size(); ++f)
        if (outer_of[f] >= 0) {
            outer_images[f] = images(loops[outer_of[f]]);
            outer_regions[f].eps = region.eps;
            outer_regions[f].whole = region.whole;
            if (region.whole)
                outer_regions[f].period = region.period;
            outer_regions[f].add_loop(polygons[outer_of[f]], -1, pieces[outer_of[f]]);
        } else
            outer_regions[f] = bands[-outer_of[f] - 1];
    for (size_t i = 0; i < loops.size(); ++i) {
        if (winds[i] >= 0 || areas[i] >= 0.0)
            continue;
        int best = -1;
        const std::vector<int> own = images(loops[i]);
        for (size_t f = 0; f < outer_of.size(); ++f) {
            // The same edges walked the other way bound the face on the other side, not a hole of it.
            if (outer_of[f] >= 0 && outer_images[f] == own)
                continue;
            const Region& r = outer_regions[f];
            int inside = 0;
            const auto& poly = polygons[i];
            if (poly.size() > 6) {
                const int s0 = r.state(poly[0]), s1 = r.state(poly[poly.size() / 3]), s2 = r.state(poly[2 * poly.size() / 3]);
                if (s0 == s1 && s1 == s2 && s0 != 0)
                    inside = s0;
            }
            if (inside == 0)
                for (const xyz& p : poly)
                    inside += r.state(p);
            // A band holds a hole only when no closed loop inside it does.
            if (inside > 0 && (best < 0 || outer_of[best] < 0 || (outer_of[f] >= 0 && areas[outer_of[f]] < areas[outer_of[best]])))
                best = static_cast<int>(f);
        }
        if (best >= 0)
            faces[best].push_back(loops[i]);
        else
            log.push_back("face split: hole outside every outer loop");
    }
    return faces;
}

}
